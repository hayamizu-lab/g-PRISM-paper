"""1x4 PCA scatter plots for hiPSC-imMKCL single-cell data (Figures 1B–D).

The input pickle is already size-factor scaled and log2(x+1)-transformed
(cells x genes). This script does not repeat those steps. It applies the
same gene-wise z-score as ``dimensionality_reduction/dimred_plots.py`` (scanpy
``sc.pp.scale``), then scanpy PCA with 50 components, and draws PC1 vs PC2.

PC1 is sign-flipped with ``infer_pc1_flip`` (default markers HMGA1 and TUBB1).
PC2 is flipped only for appearance (``infer_pc2_flip``). Genes listed in
``--color-genes`` change the colors only; they do not move the axes.

Run from the repository root:
``python dimensionality_reduction/sc_pca_plots.py --help``.

- with_recode (Figure 1D): dimensionality_reduction/imMKCL_pca/pca_1x4_with_recode.png
  - input: 04_recode_external_sfscaling_log2.pickle
  - shape: 15,298 × 15,917 (PC1: 28.7%, PC2: 9.8%)
- without_recode (Figures 1B–C): dimensionality_reduction/imMKCL_pca/pca_1x4_without_recode.png
  - input: 03_scanpy_only.pickle
  - shape: 15,298 × 21,802 (PC1: 4.5%, PC2: 1.2%)
"""

from __future__ import annotations

import argparse
import json
import re
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # save to a file; do not open a window
import anndata as ad  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402
from matplotlib.axes import Axes  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402
from numpy.typing import NDArray  # noqa: E402

from gprism.core.tab1.pc1_direction import infer_pc1_flip  # noqa: E402
from gprism.core.tab1.pc2_direction import infer_pc2_flip  # noqa: E402

# Panel geometry matching dimensionality_reduction/imMKCL_tsne_umap/combined_all.png.
PANEL_WIDTH_IN: float = 4.5
PANEL_HEIGHT_IN: float = 4.0
AXIS_LABEL_FONTSIZE: float = 8.0
SCATTER_POINT_SIZE: float = 2.0
SAMPLING_DAY_TITLE: str = "Sampling Day"
# log2(x+1) after size-factor scaling stays well below this. A larger max
# means the pickle is still on the raw-count scale.
LOG2_VALUE_MAX: float = 50.0

# Same day colors as dimensionality_reduction/dimred_plots.py.
SAMPLING_DAY_COLORS: dict[str, str] = {
    "Day0": "#0000FF",
    "Day2": "#008000",
    "Day3": "#FF0000",
}
_LABEL_RE = re.compile(r"^[A-Za-z0-9_-]+$")


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(
        description=(
            "PCA of a size-factor-scaled, log2(x+1) single-cell pickle and a "
            "1x4 scatter: sampling day plus three genes."
        )
    )
    parser.add_argument(
        "--input",
        type=str,
        required=True,
        help="cells x genes pickle, already size-factor scaled and log2(x+1)",
    )
    parser.add_argument(
        "--output-dir",
        type=str,
        default="./dimensionality_reduction/imMKCL_pca",
        help="output directory",
    )
    parser.add_argument(
        "--label",
        type=str,
        required=True,
        help="short name used in the PNG and JSON filenames (e.g. with_recode)",
    )
    parser.add_argument(
        "--color-genes",
        nargs=3,
        default=["HMGA1", "NFE2", "TUBB1"],
        metavar="GENE",
        help="three genes colored on panels 2, 3, and 4 (default: HMGA1 NFE2 TUBB1)",
    )
    parser.add_argument(
        "--pc1-immaturity-gene",
        type=str,
        default="HMGA1",
        help="immaturity marker used only to choose the PC1 sign",
    )
    parser.add_argument(
        "--pc1-maturity-gene",
        type=str,
        default="TUBB1",
        help="maturity marker used only to choose the PC1 sign",
    )
    parser.add_argument("--n-pcs", type=int, default=50, help="number of principal components")
    parser.add_argument("--random-state", type=int, default=0, help="scanpy PCA random seed")
    parser.add_argument("--dpi", type=int, default=300, help="figure DPI")
    return parser.parse_args()


def sampling_day_labels(cell_names: NDArray[np.object_]) -> NDArray[np.object_]:
    """Return the Day token (text before the first '_') for every cell name."""
    labels = np.asarray([str(name).split("_", 1)[0] for name in cell_names], dtype=object)
    unknown = sorted({str(label) for label in labels if str(label) not in SAMPLING_DAY_COLORS})
    if unknown:
        known = ", ".join(SAMPLING_DAY_COLORS)
        raise ValueError(
            f"Cell-name prefix(es) {unknown} have no color. "
            f"Expected the text before '_' to be one of: {known}."
        )
    return labels


def expression_of(
    columns: NDArray[np.object_],
    matrix: NDArray[np.floating],
    gene: str,
) -> NDArray[np.floating]:
    """Return the column of ``matrix`` whose name equals ``gene``."""
    hits = np.flatnonzero(columns == gene)
    if hits.size != 1:
        raise ValueError(
            f"Gene {gene!r} matched {hits.size} columns (expected exactly 1). "
            "Matching is case-sensitive."
        )
    return np.asarray(matrix[:, int(hits[0])], dtype=np.float64)


def _scatter_day(
    ax: Axes,
    coords: NDArray[np.floating],
    days: NDArray[np.object_],
    *,
    xlabel: str,
    ylabel: str,
) -> None:
    present = {str(day) for day in days}
    for day, color in SAMPLING_DAY_COLORS.items():
        if day not in present:
            continue
        mask = days == day
        ax.scatter(
            coords[mask, 0],
            coords[mask, 1],
            s=SCATTER_POINT_SIZE,
            c=color,
            label=day,
            linewidths=0,
        )
    ax.set_title(SAMPLING_DAY_TITLE)
    ax.set_xlabel(xlabel, fontsize=AXIS_LABEL_FONTSIZE)
    ax.set_ylabel(ylabel, fontsize=AXIS_LABEL_FONTSIZE)
    ax.legend(
        loc="best",
        markerscale=4.0,
        frameon=True,
        framealpha=0.9,
        fontsize=7,
    )


def _scatter_gene(
    fig: Figure,
    ax: Axes,
    coords: NDArray[np.floating],
    values: NDArray[np.floating],
    *,
    gene: str,
    xlabel: str,
    ylabel: str,
) -> None:
    order = np.argsort(values)  # paint high-expression cells on top
    sc_plot = ax.scatter(
        coords[order, 0],
        coords[order, 1],
        s=SCATTER_POINT_SIZE,
        c=values[order],
        cmap="viridis",
        linewidths=0,
    )
    ax.set_title(gene)
    ax.set_xlabel(xlabel, fontsize=AXIS_LABEL_FONTSIZE)
    ax.set_ylabel(ylabel, fontsize=AXIS_LABEL_FONTSIZE)
    fig.colorbar(sc_plot, ax=ax, fraction=0.046, pad=0.04)


def main() -> int:
    """Load a log2 pickle, run scanpy PCA, and write the 1x4 figure."""
    args = parse_args()
    if not _LABEL_RE.fullmatch(args.label):
        raise ValueError(f"--label {args.label!r} must contain only letters, digits, '_' and '-'.")
    if args.n_pcs < 2:
        raise ValueError(f"--n-pcs must be at least 2, got {args.n_pcs}.")

    input_path = Path(args.input).expanduser().resolve()
    output_dir = Path(args.output_dir).expanduser().resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    color_genes = [str(gene) for gene in args.color_genes]

    print(f"[1/4] Loading {input_path}", flush=True)
    frame = pd.read_pickle(input_path)
    if not isinstance(frame, pd.DataFrame):
        raise TypeError(
            f"{input_path} loaded as {type(frame).__name__}, expected a pandas DataFrame "
            "(cells x genes)."
        )
    matrix = frame.to_numpy(dtype=np.float32, copy=True)
    columns = np.asarray(frame.columns, dtype=object)
    cell_names = np.asarray(frame.index, dtype=object)
    del frame
    print(f"      shape: n_cells={matrix.shape[0]}, n_genes={matrix.shape[1]}", flush=True)

    # GUARD: raw UMI counts must not be treated as log2 expression.
    value_max = float(np.nanmax(matrix))
    if not np.isfinite(value_max) or value_max > LOG2_VALUE_MAX:
        raise ValueError(
            f"Maximum entry is {value_max:.6g}. Expected a size-factor-scaled "
            f"log2(x+1) matrix (entries stay below {LOG2_VALUE_MAX:g}). "
            "This script does not apply size-factor scaling or log2."
        )

    days = sampling_day_labels(cell_names)
    needed = list(dict.fromkeys([*color_genes, args.pc1_immaturity_gene, args.pc1_maturity_gene]))
    expressions = {gene: expression_of(columns, matrix, gene) for gene in needed}

    print("[2/4] Gene-wise z-score (mean 0, variance 1), then PCA", flush=True)
    adata = ad.AnnData(matrix)
    del matrix
    sc.pp.scale(adata, zero_center=True, max_value=None)
    sc.tl.pca(adata, n_comps=args.n_pcs, random_state=args.random_state)
    scores = np.asarray(adata.obsm["X_pca"], dtype=np.float64)
    variance_ratio = np.asarray(adata.uns["pca"]["variance_ratio"], dtype=np.float64)
    pc1_pct = float(variance_ratio[0]) * 100.0
    pc2_pct = float(variance_ratio[1]) * 100.0
    print(f"      variance explained: PC1 {pc1_pct:.1f}%, PC2 {pc2_pct:.1f}%", flush=True)

    coords = scores[:, :2].copy()
    flip_pc1 = infer_pc1_flip(
        coords[:, 0],
        expressions[args.pc1_immaturity_gene],
        expressions[args.pc1_maturity_gene],
    )
    flip_pc2 = infer_pc2_flip(coords[:, 1])
    if flip_pc1:
        coords[:, 0] = -coords[:, 0]
    if flip_pc2:
        coords[:, 1] = -coords[:, 1]
    print(f"      flips -> PC1: {flip_pc1}, PC2: {flip_pc2}", flush=True)

    xlabel = f"PC1 ({pc1_pct:.1f} %)"
    ylabel = f"PC2 ({pc2_pct:.1f} %)"

    print("[3/4] Plotting", flush=True)
    fig, axes = plt.subplots(
        1,
        4,
        figsize=(PANEL_WIDTH_IN * 4, PANEL_HEIGHT_IN),
    )
    _scatter_day(axes[0], coords, days, xlabel=xlabel, ylabel=ylabel)
    for ax, gene in zip(axes[1:], color_genes, strict=True):
        _scatter_gene(
            fig,
            ax,
            coords,
            expressions[gene],
            gene=gene,
            xlabel=xlabel,
            ylabel=ylabel,
        )
    fig.tight_layout()
    out_path = output_dir / f"pca_1x4_{args.label}.png"
    fig.savefig(out_path, dpi=args.dpi)
    plt.close(fig)
    print(f"      wrote {out_path}", flush=True)

    print("[4/4] Writing the run log", flush=True)
    run_log = {
        "input_file": str(input_path),
        "label": args.label,
        "n_cells": int(scores.shape[0]),
        "n_genes": int(adata.n_vars),
        "input_matrix": (
            "pickle, cells x genes, already size-factor scaled and log2(x+1); "
            "this script does not repeat those steps"
        ),
        "preprocessing_for_pca": (
            "gene-wise z-score (scanpy sc.pp.scale, zero_center=True, max_value=None)"
        ),
        "pca": {
            "method": "scanpy sc.tl.pca",
            "n_comps": int(args.n_pcs),
            "random_state": int(args.random_state),
            "variance_ratio_pc1": float(variance_ratio[0]),
            "variance_ratio_pc2": float(variance_ratio[1]),
        },
        "axis_orientation": {
            "pc1_flipped": bool(flip_pc1),
            "pc2_flipped": bool(flip_pc2),
            "pc1_immaturity_gene": args.pc1_immaturity_gene,
            "pc1_maturity_gene": args.pc1_maturity_gene,
            "pc1_rule": ("infer_pc1_flip: negate PC1 when corr(PC1, maturity - immaturity) < 0"),
            "pc2_rule": "infer_pc2_flip: negate PC2 when scipy.stats.skew(PC2) < 0",
        },
        "coloring": {
            "sampling_day_title": SAMPLING_DAY_TITLE,
            "sampling_day_colors": SAMPLING_DAY_COLORS,
            "color_genes": color_genes,
            "gene_expression_source": "log2(x+1) after size-factor scaling (pre-z-score)",
            "gene_cmap": "viridis",
            "point_size": SCATTER_POINT_SIZE,
        },
        "figure": {
            "path": str(out_path),
            "figsize_in": [PANEL_WIDTH_IN * 4, PANEL_HEIGHT_IN],
            "dpi": int(args.dpi),
        },
        "library_versions": {
            "scanpy": version("scanpy"),
            "anndata": version("anndata"),
            "scikit-learn": version("scikit-learn"),
            "numpy": version("numpy"),
            "matplotlib": version("matplotlib"),
        },
        "timestamp": datetime.now(timezone.utc).isoformat(),
    }
    log_path = output_dir / f"run_log_{args.label}.json"
    log_path.write_text(json.dumps(run_log, indent=2) + "\n", encoding="utf-8")
    print(f"      wrote {log_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
