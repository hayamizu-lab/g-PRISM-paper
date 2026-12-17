"""1x3 PCA scatter plots for the hPSC-LV-CM bulk RNA-seq matrix (Figure 1E).

The calculation matches g-PRISM preprocessing and PCA on the bulk input
(50 samples x 16,383 genes, gene filtering off):

  library-size scaling (target = median total) -> log2(x + 1)
  -> gene-wise z-score (mean 0, variance 1) -> PCA with 2 components.

PC1 is sign-flipped with ``infer_pc1_flip``, using the orientation markers
(default HMGA1 and TNNT2), so the coloring genes can change without moving
the axis. PC2 is flipped only for appearance (``infer_pc2_flip``).

Run from the repository root:
``python dimensionality_reduction/bulk_pca_plots.py --help``.
"""

from __future__ import annotations

import argparse
import json
import re
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # save to a file; do not open a window
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from numpy.typing import NDArray

from gprism.configs import PreprocessConfig
from gprism.core.tab0.preprocess import run_preprocessing
from gprism.core.tab1.pc1_direction import infer_pc1_flip
from gprism.core.tab1.pc2_direction import infer_pc2_flip
from gprism.core.tab1.pca import run_pca
from gprism.io.data_loader import load_count_matrix

# Panel geometry matching dimensionality_reduction/imMKCL_tsne_umap/combined_all.png.
PANEL_WIDTH_IN: float = 4.5
PANEL_HEIGHT_IN: float = 4.0
AXIS_LABEL_FONTSIZE: float = 8.0
LEGEND_FONTSIZE: float = 7.0
# Larger than the single-cell panels (s=2) so 50 bulk samples stay visible.
# Chosen to match the prototype bulk PCA scatter.
SCATTER_POINT_SIZE: float = 40.0
SAMPLING_DAY_TITLE: str = "Sampling Day"

# Legend colors of the prototype bulk PCA (blue -> red along sampling day).
SAMPLING_DAY_COLORS: dict[int, str] = {
    0: "#1a4db8",
    2: "#0d8a84",
    4: "#3aa84a",
    6: "#8fbf2f",
    10: "#f0d020",
    15: "#f0b020",
    20: "#f08a18",
    40: "#e85a28",
    60: "#d62828",
}

_DAY_RE = re.compile(r"\bDay\s+(\d+)\b", re.IGNORECASE)


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(
        description=(
            "PCA of the hPSC-LV-CM bulk matrix (no gene filter) and a 1x3 "
            "scatter: sampling day, immaturity gene, maturity gene."
        )
    )
    parser.add_argument("--input", type=str, required=True, help="cells x genes CSV")
    parser.add_argument(
        "--output-dir", type=str, default="./dimensionality_reduction/LVCM_pca", help="output directory"
    )
    parser.add_argument(
        "--immaturity-gene",
        type=str,
        default="POU5F1",
        help="gene colored on the middle panel",
    )
    parser.add_argument(
        "--maturity-gene",
        type=str,
        default="TNNT2",
        help="gene colored on the right panel",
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
        default="TNNT2",
        help="maturity marker used only to choose the PC1 sign",
    )
    parser.add_argument("--dpi", type=int, default=300, help="figure DPI")
    return parser.parse_args()


def sampling_day(label: str) -> int:
    """Return the integer sampling day from a sample label such as 'Heart 28 Day 0 H9'."""
    match = _DAY_RE.search(str(label))
    if match is None:
        raise ValueError(
            f"Sample label {label!r} has no 'Day <number>' token, "
            "so it cannot be colored by sampling day."
        )
    return int(match.group(1))


def expression_of(
    columns: NDArray[np.object_],
    matrix: NDArray[np.floating],
    gene: str,
) -> NDArray[np.floating]:
    """Return the column of ``matrix`` whose name matches ``gene`` (case-insensitive)."""
    gene_upper = gene.upper()
    hits = [i for i, name in enumerate(columns) if str(name).upper() == gene_upper]
    if len(hits) != 1:
        raise ValueError(
            f"Gene {gene!r} matched {len(hits)} columns (expected exactly 1). "
            "Matching ignores case."
        )
    return np.asarray(matrix[:, hits[0]], dtype=np.float64)


def _scatter_day(
    ax: Axes,
    coords: NDArray[np.floating],
    days: NDArray[np.int_],
    *,
    xlabel: str,
    ylabel: str,
) -> None:
    unknown = sorted({int(day) for day in days if int(day) not in SAMPLING_DAY_COLORS})
    if unknown:
        known = ", ".join(str(day) for day in sorted(SAMPLING_DAY_COLORS))
        raise ValueError(f"Sampling day(s) {unknown} have no color. Known days: {known}.")
    for day in sorted({int(d) for d in days}):
        mask = days == day
        ax.scatter(
            coords[mask, 0],
            coords[mask, 1],
            s=SCATTER_POINT_SIZE,
            c=SAMPLING_DAY_COLORS[day],
            label=f"Day {day}",
            linewidths=0,
        )
    ax.set_title(SAMPLING_DAY_TITLE)
    ax.set_xlabel(xlabel, fontsize=AXIS_LABEL_FONTSIZE)
    ax.set_ylabel(ylabel, fontsize=AXIS_LABEL_FONTSIZE)
    # Two short columns sit in the empty upper-right corner. A single column
    # of nine days is tall enough to cover the later-day points.
    ax.legend(
        loc="upper right",
        ncols=2,
        markerscale=0.9,
        frameon=True,
        framealpha=0.9,
        fontsize=LEGEND_FONTSIZE,
        labelspacing=0.15,
        handletextpad=0.3,
        columnspacing=0.6,
        borderpad=0.25,
        handlelength=1.2,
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
    order = np.argsort(values)  # paint high-expression samples on top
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
    """Load the bulk matrix, run PCA, and write the 1x3 figure."""
    args = parse_args()
    input_path = Path(args.input).expanduser().resolve()
    output_dir = Path(args.output_dir).expanduser().resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    print(f"[1/4] Loading {input_path}", flush=True)
    raw = load_count_matrix(input_path, matrix_orientation="cells_x_genes")
    print(f"      shape: n_samples={raw.shape[0]}, n_genes={raw.shape[1]}", flush=True)

    print("[2/4] Library-size scaling + log2(x+1); gene filtering off", flush=True)
    config = PreprocessConfig(
        filter_cells=False,
        filter_max_genes=False,
        filter_genes=False,
        filter_mt=False,
        library_size_scaling=True,
        size_factor=None,
        log_transform=True,
        sampling_enabled=False,
    )
    expr = run_preprocessing(raw, config, progress_cb=print)
    # GUARD: filters are off -> the matrix size must stay 50 x 16383 (or whatever was loaded).
    if expr.shape != raw.shape:
        raise RuntimeError(
            f"Preprocessing changed the matrix from {raw.shape} to {expr.shape}. "
            "This script expects library-size scaling and log2 only."
        )

    sample_ids = [str(label) for label in expr.index]
    days = np.asarray([sampling_day(label) for label in sample_ids], dtype=np.int64)
    columns = np.asarray(expr.columns, dtype=object)
    matrix = expr.to_numpy(dtype=np.float64)

    color_imm = expression_of(columns, matrix, args.immaturity_gene)
    color_mat = expression_of(columns, matrix, args.maturity_gene)
    orient_imm = expression_of(columns, matrix, args.pc1_immaturity_gene)
    orient_mat = expression_of(columns, matrix, args.pc1_maturity_gene)

    print("[3/4] PCA (centering and scaling on)", flush=True)
    scores, variance_ratio = run_pca(matrix, centering=True, scaling=True, n_components=2)
    pc1_pct = float(variance_ratio[0]) * 100.0
    pc2_pct = float(variance_ratio[1]) * 100.0
    print(f"      variance explained: PC1 {pc1_pct:.1f}%, PC2 {pc2_pct:.1f}%", flush=True)

    coords = np.asarray(scores[:, :2], dtype=np.float64)
    flip_pc1 = infer_pc1_flip(coords[:, 0], orient_imm, orient_mat)
    flip_pc2 = infer_pc2_flip(coords[:, 1])
    if flip_pc1:
        coords[:, 0] = -coords[:, 0]
    if flip_pc2:
        coords[:, 1] = -coords[:, 1]
    print(f"      flips -> PC1: {flip_pc1}, PC2: {flip_pc2}", flush=True)

    xlabel = f"PC1 ({pc1_pct:.1f} %)"
    ylabel = f"PC2 ({pc2_pct:.1f} %)"

    print("[4/4] Plotting", flush=True)
    fig, axes = plt.subplots(
        1,
        3,
        figsize=(PANEL_WIDTH_IN * 3, PANEL_HEIGHT_IN),
    )
    _scatter_day(axes[0], coords, days, xlabel=xlabel, ylabel=ylabel)
    _scatter_gene(
        fig,
        axes[1],
        coords,
        color_imm,
        gene=args.immaturity_gene,
        xlabel=xlabel,
        ylabel=ylabel,
    )
    _scatter_gene(
        fig,
        axes[2],
        coords,
        color_mat,
        gene=args.maturity_gene,
        xlabel=xlabel,
        ylabel=ylabel,
    )
    fig.tight_layout()
    # Gene names in the filename so a second coloring (e.g. POU5F1) does not
    # replace the figure already written for another gene.
    out_path = output_dir / f"pca_1x3_{args.immaturity_gene}_{args.maturity_gene}.png"
    fig.savefig(out_path, dpi=args.dpi)
    plt.close(fig)
    print(f"      wrote {out_path}", flush=True)

    run_log = {
        "input_file": str(input_path),
        "n_samples": int(expr.shape[0]),
        "n_genes": int(expr.shape[1]),
        "preprocessing": (
            "library-size scaling (median total) + log2(x+1); "
            "gene filtering off; then gene-wise z-score inside PCA"
        ),
        "pca": {
            "method": "gprism.core.tab1.pca.run_pca",
            "n_components": 2,
            "centering": True,
            "scaling": True,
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
            "sampling_day_colors": {str(k): v for k, v in SAMPLING_DAY_COLORS.items()},
            "immaturity_gene": args.immaturity_gene,
            "maturity_gene": args.maturity_gene,
            "gene_expression_source": "log2(x+1) after library-size scaling (pre-z-score)",
            "gene_cmap": "viridis",
            "point_size": SCATTER_POINT_SIZE,
        },
        "figure": {
            "path": str(out_path),
            "figsize_in": [PANEL_WIDTH_IN * 3, PANEL_HEIGHT_IN],
            "dpi": int(args.dpi),
        },
        "timestamp": datetime.now(timezone.utc).isoformat(),
    }
    log_path = output_dir / f"run_log_{args.immaturity_gene}_{args.maturity_gene}.json"
    log_path.write_text(json.dumps(run_log, indent=2) + "\n", encoding="utf-8")
    print(f"      wrote {log_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
