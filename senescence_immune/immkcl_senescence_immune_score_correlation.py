"""Senescence-score and immune-score correlation for hiPSC-imMKCL (Figure 5B).

Computes Scanpy module scores (``sc.tl.score_genes``) across all 15,298 cells
with ``ctrl_size=100``, ``n_bins=25``, ``random_state=1``, ``use_raw=False``,
and ``ctrl_as_ref=True``. Each score keeps its own gene list and draws its own
control genes. The scores are computed once across the entire dataset and are
not recomputed within individual day groups.

Pearson correlation is the main result; Spearman correlation and both p-values
are also recorded across five cell sets: Day 0, Day 2, Day 3, Day 2 pooled
with Day 3, and all cells.

Senescence-score genes: CDKN1A, CDKN2A, TNF, IL6ST, SERPINE2, GADD45A, S100A11.

Immune-score genes: ISG15, CCL5, IFI27, IFI6, IFIT3, IFITM3, RALB, RSAD2.

The expression input is the RECODE-significant matrix (``04_qc_recode_10x_denoised.pickle``).
This script applies median library-size scaling and log2(x+1), without z-scoring genes.

Run from the repository root:
``MPLBACKEND=Agg python senescence_immune/immkcl_senescence_immune_score_correlation.py --help``.
"""

from __future__ import annotations

import argparse
import re
from collections.abc import Callable, Iterator
from datetime import datetime
from importlib.metadata import version
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # save to a file; do not open a window
import anndata as ad  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402
import scanpy.tools._score_genes as score_genes_module  # noqa: E402
from matplotlib.axes import Axes  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from numpy.typing import NDArray  # noqa: E402
from scipy import stats  # noqa: E402

from gprism.configs import PreprocessConfig  # noqa: E402
from gprism.core.tab0.preprocess import run_preprocessing  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DENOISED_PICKLE = REPO_ROOT / "data/hiPSC-imMKCL/04_qc_recode_10x_denoised.pickle"
DEFAULT_RAW_H5AD = REPO_ROOT / "data/hiPSC-imMKCL/02_qc_filtered.h5ad"
DEFAULT_OUTPUT_DIR = Path(__file__).resolve().parent

# Expected median library size of the RECODE-denoised matrix, rounded to 1 decimal place.
EXPECTED_SIZE_FACTOR_1DP = 17729.1
EXPECTED_SHAPE = (15298, 15917)
EXPECTED_SCANPY_VERSION = "1.12.1"
# Recomputed score must match score_genes. Both use float64 means.
SCORE_ATOL = 1e-8

SENESCENCE_GENES: tuple[str, ...] = (
    "CDKN1A",
    "CDKN2A",
    "TNF",
    "IL6ST",
    "SERPINE2",
    "GADD45A",
    "S100A11",
)
IMMUNE_GENES: tuple[str, ...] = (
    "ISG15",
    "CCL5",
    "IFI27",
    "IFI6",
    "IFIT3",
    "IFITM3",
    "RALB",
    "RSAD2",
)
SENESCENCE_SCORE = "senescence_score"
IMMUNE_SCORE = "immune_score"

# Scanpy score_genes arguments.
CTRL_SIZE = 100
N_BINS = 25
RANDOM_STATE = 1
CTRL_AS_REF = True

# Same sampling-day colors as dimensionality_reduction/sc_pca_plots.py.
SAMPLING_DAY_COLORS: dict[str, str] = {
    "Day0": "#0000FF",
    "Day2": "#008000",
    "Day3": "#FF0000",
}
DAY_LEGEND_LABELS: dict[str, str] = {
    "Day0": "Day 0",
    "Day2": "Day 2",
    "Day3": "Day 3",
}
DAY_PREFIX = re.compile(r"^(Day0|Day2|Day3)_")

# Scatter marker area in points^2 and transparency.
POINT_SIZE = 2.5
POINT_ALPHA = 0.25
FIGURE_DPI = 200
AXIS_MARGIN = 0.04

# group id, panel title, days included
CELL_GROUPS: tuple[tuple[str, str, tuple[str, ...]], ...] = (
    ("Day0", "Day 0", ("Day0",)),
    ("Day2", "Day 2", ("Day2",)),
    ("Day3", "Day 3", ("Day3",)),
    ("Day2_and_Day3", "Day 2 and Day 3", ("Day2", "Day3")),
    ("All", "All days", ("Day0", "Day2", "Day3")),
)

YieldedControls = list[pd.Index]


def _fail(message: str) -> None:
    """Stop with a message. No substitute result is written."""
    raise RuntimeError(message)


def _check_constants() -> None:
    """Reject duplicate genes, a changed Scanpy version, or an empty group."""
    if len(set(SENESCENCE_GENES)) != len(SENESCENCE_GENES):
        _fail("SENESCENCE_GENES contains a duplicate name.")
    if len(set(IMMUNE_GENES)) != len(IMMUNE_GENES):
        _fail("IMMUNE_GENES contains a duplicate name.")
    overlap = sorted(set(SENESCENCE_GENES) & set(IMMUNE_GENES))
    if overlap:
        _fail(f"A gene is in both scores: {overlap}")
    group_ids = [group_id for group_id, _, _ in CELL_GROUPS]
    if len(set(group_ids)) != len(group_ids):
        _fail("CELL_GROUPS contains a duplicate group id.")
    for group_id, _, days in CELL_GROUPS:
        if len(days) == 0 or any(day not in SAMPLING_DAY_COLORS for day in days):
            _fail(f"{group_id} must list Day0, Day2, or Day3.")
    scanpy_version = version("scanpy")
    if scanpy_version != EXPECTED_SCANPY_VERSION:
        _fail(
            "This script was checked against Scanpy "
            f"{EXPECTED_SCANPY_VERSION} score_genes. "
            f"This environment has Scanpy {scanpy_version}."
        )


def _require_genes(columns: pd.Index, genes: tuple[str, ...], label: str) -> None:
    """Stop if any requested gene is absent from the columns."""
    missing = [gene for gene in genes if gene not in columns]
    if missing:
        _fail(f"{label} is missing genes: {missing}")


def load_denoised_counts(denoised_pickle: Path) -> pd.DataFrame:
    """Load the RECODE-significant count matrix (cells x genes, not yet scaled).

    Returns
    -------
    pandas.DataFrame
        Float counts. Rows are cell ids, columns are gene symbols.
    """
    if not denoised_pickle.is_file():
        _fail(f"Denoised count matrix not found: {denoised_pickle}")
    df = pd.read_pickle(denoised_pickle)
    if not isinstance(df, pd.DataFrame):
        _fail(f"Expected a DataFrame in {denoised_pickle}, got {type(df).__name__}.")
    if df.shape != EXPECTED_SHAPE:
        _fail(f"Expected shape {EXPECTED_SHAPE}, got {df.shape}.")
    if not df.index.is_unique or not df.columns.is_unique:
        _fail("Cell ids or gene symbols are not unique in the denoised matrix.")
    values = df.to_numpy()
    # GUARD: negative RECODE values -> stop. Do not clip them here.
    if np.isnan(values).any() or np.isinf(values).any():
        _fail("Denoised counts contain NaN or infinity.")
    n_negative = int((values < 0).sum())
    if n_negative:
        _fail(
            f"Denoised counts have {n_negative} negative entries. "
            "Refusing to clip them before log2."
        )
    _require_genes(df.columns, SENESCENCE_GENES, "Denoised matrix")
    _require_genes(df.columns, IMMUNE_GENES, "Denoised matrix")
    return df


def _day_from_cell_id(cell_id: str) -> str:
    """Return Day0, Day2, or Day3 from a ``DayN_`` barcode prefix."""
    match = DAY_PREFIX.match(str(cell_id))
    if match is None:
        _fail(f"Cell id {cell_id!r} does not start with Day0_, Day2_, or Day3_.")
    return match.group(1)


def load_aligned_days(cell_ids: pd.Index, raw_h5ad: Path) -> NDArray[np.str_]:
    """Return the sampling day of each cell, in ``cell_ids`` order.

    The day is read from the cell-id prefix and checked against ``obs['day']``
    in the raw UMI file. Expression values in that file are not used.

    Parameters
    ----------
    cell_ids : pandas.Index
        Cell ids of the denoised matrix, in that row order.
    raw_h5ad : Path
        Path to the QC-filtered raw UMI AnnData file.

    Returns
    -------
    ndarray of shape (n_cells,)
        ``Day0``, ``Day2``, or ``Day3``.
    """
    if not raw_h5ad.is_file():
        _fail(f"Raw UMI file not found: {raw_h5ad}")
    raw = ad.read_h5ad(raw_h5ad, backed="r")
    try:
        if "day" not in raw.obs.columns:
            _fail("Raw UMI AnnData has no obs['day'] column.")
        if not raw.obs_names.is_unique:
            _fail("Raw UMI cell ids are not unique.")
        missing = cell_ids.difference(raw.obs_names)
        extra = raw.obs_names.difference(cell_ids)
        if len(missing) or len(extra):
            _fail(
                "Raw UMI cells and the denoised matrix do not match. "
                f"Missing from raw: {len(missing)}. Extra in raw: {len(extra)}."
            )
        cell_pos = raw.obs_names.get_indexer(cell_ids)
        if np.any(cell_pos < 0):
            _fail("Failed to align raw UMI cells to the denoised matrix.")
        days = np.array([_day_from_cell_id(cell_id) for cell_id in cell_ids], dtype=object)
        obs_day = raw.obs["day"].astype(str).iloc[cell_pos].to_numpy()
        if not np.array_equal(days, obs_day):
            _fail("Day prefix on the cell id does not match obs['day'] in the raw UMI file.")
    finally:
        raw.file.close()
    return days.astype(str)


def scale_and_log2(counts: pd.DataFrame) -> tuple[pd.DataFrame, float]:
    """Apply median library-size scaling and log2(x+1). QC stays off.

    Parameters
    ----------
    counts : pandas.DataFrame
        Non-negative RECODE-significant counts.

    Returns
    -------
    log_df : pandas.DataFrame
        log2(size-scaled counts + 1), float32, same cells and genes.
    size_factor : float
        Median library size. Must round to 17729.1.
    """
    totals = counts.to_numpy(dtype=np.float32).sum(axis=1, keepdims=True)
    size_factor = float(np.median(totals))
    if round(size_factor, 1) != EXPECTED_SIZE_FACTOR_1DP:
        _fail(
            f"Size factor rounded to 1 decimal is {round(size_factor, 1)}, "
            f"not the expected value {EXPECTED_SIZE_FACTOR_1DP}."
        )
    config = PreprocessConfig(
        filter_cells=False,
        filter_max_genes=False,
        filter_genes=False,
        filter_mt=False,
        library_size_scaling=True,
        size_factor=size_factor,
        log_transform=True,
        sampling_enabled=False,
    )
    log_df = run_preprocessing(counts, config)
    if log_df.shape != counts.shape:
        _fail(f"log2 matrix shape {log_df.shape} does not match the input {counts.shape}.")
    if not log_df.index.equals(counts.index) or not log_df.columns.equals(counts.columns):
        _fail("log2 matrix cell ids or gene order changed during scaling.")
    logged = log_df.to_numpy()
    if not np.isfinite(logged).all():
        _fail("log2 expression contains NaN or infinity.")
    return log_df, size_factor


def _record_score_genes_bins() -> tuple[YieldedControls, Callable[[], None]]:
    """Wrap Scanpy's bin sampler so this ``score_genes`` call is recorded.

    The wrapper yields the same objects Scanpy would have yielded. It does not
    draw a second random sample.
    """
    recorded: YieldedControls = []
    original = score_genes_module._score_genes_bins

    def recording_bins(*args: object, **kwargs: object) -> Iterator[pd.Index]:
        for genes in original(*args, **kwargs):
            recorded.append(pd.Index(genes))
            yield genes

    def restore() -> None:
        score_genes_module._score_genes_bins = original

    score_genes_module._score_genes_bins = recording_bins
    return recorded, restore


def _column_positions(var_names: pd.Index, genes: pd.Index) -> NDArray[np.intp]:
    """Integer column positions. Stop if any gene is absent."""
    positions = var_names.get_indexer(genes)
    if np.any(positions < 0):
        missing = list(genes[positions < 0])
        _fail(f"Genes missing while recomputing the score: {missing}")
    return positions


def _assert_score_matches_control_mean(
    adata: ad.AnnData,
    genes: tuple[str, ...],
    control_genes: pd.Index,
    score: NDArray[np.float64],
    score_name: str,
) -> float:
    """Stop unless the score is mean(targets) minus mean(recorded controls).

    Returns
    -------
    float
        Maximum absolute difference across cells.
    """
    overlap = [gene for gene in genes if gene in control_genes]
    if overlap:
        _fail(f"{score_name} control genes still include target genes: {overlap}")
    target_names = pd.Index(genes).intersection(adata.var_names)
    if len(target_names) != len(genes):
        _fail(f"{score_name} genes missing from the matrix passed to score_genes.")
    target_pos = _column_positions(adata.var_names, target_names)
    control_pos = _column_positions(adata.var_names, control_genes)
    # score_i = mean of the target genes minus mean of the recorded control genes.
    means_list = score_genes_module._nan_means(adata.X[:, target_pos], axis=1, dtype="float64")
    means_control = score_genes_module._nan_means(adata.X[:, control_pos], axis=1, dtype="float64")
    recomputed = np.asarray(means_list).ravel() - np.asarray(means_control).ravel()
    max_abs = float(np.max(np.abs(recomputed - score)))
    if max_abs > SCORE_ATOL:
        _fail(
            f"Recomputed {score_name} disagrees with score_genes. "
            f"Max absolute difference is {max_abs}."
        )
    return max_abs


def compute_module_score(
    log_df: pd.DataFrame,
    genes: tuple[str, ...],
    score_name: str,
) -> tuple[NDArray[np.float64], pd.Index, float]:
    """Score every cell and record the control genes used for that score.

    Parameters
    ----------
    log_df : pandas.DataFrame
        Library-size-scaled log2(x+1), cells by genes.
    genes : tuple of str
        Genes averaged in this score.
    score_name : str
        Name stored in ``adata.obs`` during the Scanpy call.

    Returns
    -------
    score : ndarray of shape (n_cells,)
        Same row order as ``log_df``.
    control_genes : Index
        Control genes subtracted by this call.
    max_abs_diff : float
        Largest absolute gap between ``score_genes`` and the recomputed difference.
    """
    if len(genes) == 0 or len(set(genes)) != len(genes):
        _fail(f"{score_name} gene list must be non-empty and unique.")
    _require_genes(log_df.columns, genes, "log2 matrix")
    adata = ad.AnnData(np.asarray(log_df.to_numpy(), dtype=np.float32))
    adata.obs_names = pd.Index(log_df.index.astype(str))
    adata.var_names = pd.Index(log_df.columns.astype(str))

    recorded, restore = _record_score_genes_bins()
    try:
        sc.tl.score_genes(
            adata,
            gene_list=list(genes),
            ctrl_size=CTRL_SIZE,
            n_bins=N_BINS,
            score_name=score_name,
            random_state=RANDOM_STATE,
            use_raw=False,
            ctrl_as_ref=CTRL_AS_REF,
            copy=False,
        )
    finally:
        restore()

    if not recorded:
        _fail(f"{score_name}: score_genes did not return any control-gene groups.")
    # GUARD: Scanpy warns and continues when a target bin has no controls.
    empty_groups = sum(len(genes_in_bin) == 0 for genes_in_bin in recorded)
    if empty_groups:
        _fail(
            f"{score_name}: {empty_groups} expression bin(s) returned no control genes. "
            "Refusing to subtract a control set that skips those bins."
        )
    control_genes = pd.Index([], dtype="string")
    for genes_in_bin in recorded:
        control_genes = control_genes.union(genes_in_bin)
    if len(control_genes) == 0:
        _fail(f"{score_name}: the control-gene set is empty.")

    score = adata.obs[score_name].to_numpy(dtype=np.float64)
    if score.shape != (log_df.shape[0],):
        _fail(f"{score_name} length {score.shape} does not match {log_df.shape[0]} cells.")
    n_bad = int((~np.isfinite(score)).sum())
    # GUARD: non-finite score -> stop.
    if n_bad:
        _fail(f"{score_name} has {n_bad} non-finite values.")
    max_abs_diff = _assert_score_matches_control_mean(
        adata, genes, control_genes, score, score_name
    )
    return score, control_genes, max_abs_diff


def _group_mask(days: NDArray[np.str_], included: tuple[str, ...]) -> NDArray[np.bool_]:
    """Cells whose sampling day is one of ``included``."""
    mask = np.zeros(len(days), dtype=bool)
    for day in included:
        mask |= days == day
    return mask


def correlation_table(
    days: NDArray[np.str_],
    senescence_score: NDArray[np.float64],
    immune_score: NDArray[np.float64],
) -> pd.DataFrame:
    """Pearson and Spearman correlation of the two scores in each cell set.

    The p-values are the usual correlation tests. They treat cells as
    independent observations.

    Returns
    -------
    pandas.DataFrame
        One row per cell set, in the same order as ``CELL_GROUPS``.
    """
    if len(days) != len(senescence_score) or len(days) != len(immune_score):
        _fail("Day labels and scores have different lengths.")
    rows: list[dict[str, object]] = []
    for group_id, _title, included in CELL_GROUPS:
        mask = _group_mask(days, included)
        x_values = senescence_score[mask]
        y_values = immune_score[mask]
        n_cells = int(mask.sum())
        if n_cells < 3:
            _fail(f"{group_id} has {n_cells} cells. A correlation needs at least 3.")
        if np.std(x_values) == 0 or np.std(y_values) == 0:
            _fail(f"{group_id}: one score does not vary, so the correlation is undefined.")
        pearson = stats.pearsonr(x_values, y_values)
        spearman = stats.spearmanr(x_values, y_values)
        row: dict[str, object] = {
            "group": group_id,
            "days": "+".join(included),
            "n_cells": n_cells,
        }
        for day in SAMPLING_DAY_COLORS:
            row[f"n_{day}"] = int((mask & (days == day)).sum())
        row["pearson_r"] = float(pearson.statistic)
        row["pearson_p"] = float(pearson.pvalue)
        row["spearman_r"] = float(spearman.statistic)
        row["spearman_p"] = float(spearman.pvalue)
        for column in ("pearson_r", "pearson_p", "spearman_r", "spearman_p"):
            if not np.isfinite(float(row[column])):
                _fail(f"{group_id}: {column} is not finite.")
        rows.append(row)
    return pd.DataFrame(rows)


def _limits(values: NDArray[np.floating]) -> tuple[float, float]:
    """Axis limits with a small margin around the full score range."""
    low = float(np.min(values))
    high = float(np.max(values))
    if not np.isfinite(low) or not np.isfinite(high) or high <= low:
        _fail("Score axis limits are undefined.")
    pad = AXIS_MARGIN * (high - low)
    return low - pad, high + pad


def _legend_handles() -> list[Line2D]:
    """Day legend markers, independent of any one axes."""
    return [
        Line2D(
            [0],
            [0],
            marker="o",
            color="none",
            markerfacecolor=color,
            markeredgecolor="none",
            markersize=6,
            label=DAY_LEGEND_LABELS[day],
        )
        for day, color in SAMPLING_DAY_COLORS.items()
    ]


def _scatter_group(
    ax: Axes,
    senescence_score: NDArray[np.floating],
    immune_score: NDArray[np.floating],
    days: NDArray[np.str_],
    mask: NDArray[np.bool_],
) -> None:
    """Draw one point per selected cell, colored by sampling day."""
    for day, color in SAMPLING_DAY_COLORS.items():
        selected = mask & (days == day)
        if not np.any(selected):
            continue
        ax.scatter(
            senescence_score[selected],
            immune_score[selected],
            s=POINT_SIZE,
            c=color,
            alpha=POINT_ALPHA,
            linewidths=0,
            rasterized=True,
        )


def plot_score_panels(
    days: NDArray[np.str_],
    senescence_score: NDArray[np.float64],
    immune_score: NDArray[np.float64],
    correlations: pd.DataFrame,
    path: Path,
    *,
    x_limits: tuple[float, float] | None = None,
    y_limits: tuple[float, float] | None = None,
    suptitle: str = "Senescence score and immune score",
    note: str | None = None,
) -> None:
    """Five scatters with shared limits. Each panel has its own y-axis label and ticks.

    Pearson r, Spearman r, and n sit on one line under each title so that a
    single panel can be cropped for the paper.

    Parameters
    ----------
    x_limits, y_limits : tuple of float, optional
        Axis limits. The default uses the scores passed in this call.
    suptitle : str
        Figure title.
    note : str, optional
        Extra line above the gene-list footer.
    """
    if list(correlations["group"]) != [group_id for group_id, _, _ in CELL_GROUPS]:
        _fail("Correlation table is not in the same order as the figure panels.")
    if x_limits is None:
        x_limits = _limits(senescence_score)
    if y_limits is None:
        y_limits = _limits(immune_score)
    fig, axes = plt.subplots(1, 5, figsize=(16.8, 4.6), sharex=True, sharey=True)
    for ax, (group_id, title, included), row in zip(
        axes, CELL_GROUPS, correlations.itertuples(index=False), strict=True
    ):
        if row.group != group_id:
            _fail("Figure panel and correlation row do not refer to the same cell set.")
        mask = _group_mask(days, included)
        _scatter_group(ax, senescence_score, immune_score, days, mask)
        ax.axhline(0.0, color="#bdbdbd", linewidth=0.6, zorder=0)
        ax.axvline(0.0, color="#bdbdbd", linewidth=0.6, zorder=0)
        ax.set_xlim(x_limits)
        ax.set_ylim(y_limits)
        ax.set_title(title, fontsize=11, pad=18)
        ax.text(
            0.5,
            1.02,
            (
                f"Pearson r={row.pearson_r:.3f} , "
                f"Spearman r={row.spearman_r:.3f} (n={row.n_cells})"
            ),
            transform=ax.transAxes,
            ha="center",
            va="bottom",
            fontsize=6.5,
            clip_on=False,
        )
        ax.set_xlabel("Senescence score")
        ax.set_ylabel("Immune score")
        ax.tick_params(axis="y", labelleft=True)
    fig.legend(
        handles=_legend_handles(),
        loc="upper left",
        bbox_to_anchor=(0.99, 0.93),
        frameon=True,
        fontsize=8,
        borderaxespad=0.0,
    )
    fig.suptitle(suptitle, fontsize=14)
    senescence_line = "Senescence score genes: " + ", ".join(SENESCENCE_GENES)
    immune_line = "Immune score genes: " + ", ".join(IMMUNE_GENES)
    footer = senescence_line + "\n" + immune_line
    if note is not None:
        footer = note + "\n" + footer
    fig.text(0.5, 0.01, footer, ha="center", va="bottom", fontsize=7)
    fig.tight_layout(rect=(0.0, 0.11 if note else 0.08, 0.94, 0.90))
    fig.savefig(path, dpi=FIGURE_DPI, bbox_inches="tight")
    plt.close(fig)


def _write_settings(
    path: Path,
    *,
    denoised_pickle: Path,
    raw_h5ad: Path,
    size_factor: float,
    senescence_controls: pd.Index,
    immune_controls: pd.Index,
    senescence_max_abs: float,
    immune_max_abs: float,
) -> None:
    """Plain-text record of the run. Both scores use every cell."""
    shared_controls = senescence_controls.intersection(immune_controls)
    lines = [
        "imMKCL senescence score and immune score",
        f"Date: {datetime.now().isoformat(timespec='seconds')}",
        f"Denoised counts: {denoised_pickle.name}",
        f"Day labels checked against: {raw_h5ad.name}",
        f"Shape: {EXPECTED_SHAPE[0]} cells x {EXPECTED_SHAPE[1]} genes",
        f"Size factor: {size_factor:.6f} (1 d.p. {round(size_factor, 1)})",
        "Scaling: library size to the median, then log2(x+1). No z-score.",
        "QC filters: off",
        f"Scanpy: {version('scanpy')}",
        f"NumPy: {np.__version__}",
        f"pandas: {pd.__version__}",
        f"SciPy: {version('scipy')}",
        f"score_genes: ctrl_size={CTRL_SIZE}, n_bins={N_BINS}, "
        f"random_state={RANDOM_STATE}, use_raw=False, ctrl_as_ref={CTRL_AS_REF}",
        "Each score draws its own control genes. Scores are computed once on all cells.",
        f"Senescence score genes: {', '.join(SENESCENCE_GENES)}",
        f"Immune score genes: {', '.join(IMMUNE_GENES)}",
        f"Senescence control genes: {len(senescence_controls)}",
        f"Immune control genes: {len(immune_controls)}",
        f"Control genes used by both scores: {len(shared_controls)}",
        "Cell sets: Day0; Day2; Day3; Day2 and Day3 pooled; all cells.",
        "Main result: Pearson r. The table also has Spearman r and both p-values.",
        "P-values treat cells as independent. A small r can still have a small p-value.",
        f"Score check atol: {SCORE_ATOL}",
        f"Max abs senescence-score difference: {senescence_max_abs:.3e}",
        f"Max abs immune-score difference: {immune_max_abs:.3e}",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description=(
            "Compute senescence and immune module scores across all hiPSC-imMKCL "
            "cells and evaluate correlations across sampling-day groups (Figure 5B)."
        )
    )
    parser.add_argument(
        "--denoised-pickle",
        type=Path,
        default=DEFAULT_DENOISED_PICKLE,
        help="Path to RECODE-denoised raw-scale count matrix (04_qc_recode_10x_denoised.pickle).",
    )
    parser.add_argument(
        "--raw-h5ad",
        type=Path,
        default=DEFAULT_RAW_H5AD,
        help="Path to QC-filtered raw UMI AnnData (02_qc_filtered.h5ad) for day-label verification.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help="Destination folder for outputs (default: senescence_immune/).",
    )
    return parser.parse_args()


def main() -> None:
    """Score every cell once, then correlate the two scores in five cell sets."""
    args = parse_args()
    denoised_pickle = args.denoised_pickle.expanduser().resolve()
    raw_h5ad = args.raw_h5ad.expanduser().resolve()
    output_dir = args.output_dir.expanduser().resolve()

    _check_constants()
    output_dir.mkdir(parents=True, exist_ok=True)
    counts = load_denoised_counts(denoised_pickle)
    days = load_aligned_days(counts.index, raw_h5ad)
    log_df, size_factor = scale_and_log2(counts)
    if not np.array_equal(
        pd.Index(log_df.index.astype(str)).to_numpy(),
        counts.index.astype(str).to_numpy(),
    ):
        _fail("log2 cell ids are not in the same order as the day labels.")

    senescence_score, senescence_controls, senescence_max_abs = compute_module_score(
        log_df, SENESCENCE_GENES, SENESCENCE_SCORE
    )
    immune_score, immune_controls, immune_max_abs = compute_module_score(
        log_df, IMMUNE_GENES, IMMUNE_SCORE
    )
    cells = pd.DataFrame(
        {
            "cell_id": pd.Index(log_df.index.astype(str)).to_numpy(),
            "day": days,
            SENESCENCE_SCORE: senescence_score,
            IMMUNE_SCORE: immune_score,
        }
    )
    cells.to_csv(output_dir / "cell_scores.csv", index=False)

    correlations = correlation_table(days, senescence_score, immune_score)
    correlations.to_csv(output_dir / "score_correlation.csv", index=False)
    plot_score_panels(
        days,
        senescence_score,
        immune_score,
        correlations,
        output_dir / "senescence_vs_immune_score.png",
    )
    control_rows = [{"score": SENESCENCE_SCORE, "gene": gene} for gene in senescence_controls] + [
        {"score": IMMUNE_SCORE, "gene": gene} for gene in immune_controls
    ]
    pd.DataFrame(control_rows).to_csv(output_dir / "control_genes.csv", index=False)
    _write_settings(
        output_dir / "run_settings.txt",
        denoised_pickle=denoised_pickle,
        raw_h5ad=raw_h5ad,
        size_factor=size_factor,
        senescence_controls=senescence_controls,
        immune_controls=immune_controls,
        senescence_max_abs=senescence_max_abs,
        immune_max_abs=immune_max_abs,
    )
    print(correlations.to_string(index=False))
    print(
        f"Control genes: senescence {len(senescence_controls)}, "
        f"immune {len(immune_controls)}, "
        f"shared {len(senescence_controls.intersection(immune_controls))}."
    )
    print(f"Wrote {output_dir}")


if __name__ == "__main__":
    main()
