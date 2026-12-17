"""Generate 2D PCA / t-SNE / UMAP plots for preprocessed scRNA-seq data.

Pipeline (the input h5ad must already be preprocessed up through library-size
scaling + log2(x+1)):

  Step 5: gene-wise z-score standardization (mean 0, variance 1)
          -- skipped when ``--skip-zstd`` is passed.
  Step 6: PCA (scanpy ``sc.tl.pca``)
  Step 7: 2D PCA / t-SNE / UMAP

For each method, three scatter plots are produced (batch / maturity gene /
immaturity gene coloring), and a 3x3 combined figure is written alongside the
nine individual panels and a ``run_log.json`` recording all parameters and
library versions used.

Axis-orientation rules (applied only at plot time -- the t-SNE / UMAP
computations themselves still see the *un-flipped* PCA embedding so that the
embedding shape is faithful):

  - First-axis flip (PCA, t-SNE, UMAP): same rule as ``infer_pc1_flip`` in
    ``core/tab1/pc1_direction.py`` -- negate the first axis when
    ``corr(axis1, maturity - immaturity) < 0``, so immature cells sit on the
    left and mature cells on the right for every method.
  - Second-axis flip (PCA only): negate PC2 when its skewness is negative, so
    the densely populated side ends up at the bottom and the sparse tail at
    the top.

This CLI deliberately avoids importing ``gprism`` -- the PC1-flip helper is
re-implemented locally as a short function (mirroring
``core/tab1/pc1_direction.py``).
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import anndata
import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc
import sklearn
import umap
from matplotlib.figure import Figure
from numpy.typing import NDArray
from scipy import sparse
from scipy.stats import skew

BATCH_COLORS: dict[str, str] = {
    "Day0": "#0000FF",  # blue
    "Day2": "#008000",  # green
    "Day3": "#FF0000",  # red
}

PANEL_WIDTH_IN: float = 4.5
PANEL_HEIGHT_IN: float = 4.0
SCATTER_POINT_SIZE: float = 2.0
AXIS_LABEL_FONTSIZE: float = 8.0
BATCH_PANEL_TITLE: str = "Sampling Day"


# ---------------------------------------------------------------------------
# Axis-flip rules.
# `infer_pc1_flip` is a local copy of core/tab1/pc1_direction.py and is reused
# (by analogy) for the first axis of t-SNE and UMAP as well, so that all three
# methods plot immature cells on the left and mature cells on the right.
# `infer_y_flip_by_skew` is applied to PC2 only (for visual balance).
# ---------------------------------------------------------------------------


def infer_pc1_flip(
    pc1: NDArray[np.floating],
    imm_expr: NDArray[np.floating] | None,
    mat_expr: NDArray[np.floating] | None,
) -> bool:
    """Decide whether to negate PC1 so immature cells sit on the left.

    Parameters
    ----------
    pc1 : np.ndarray, shape (n_cells,)
        Raw PC1 scores.
    imm_expr, mat_expr : np.ndarray or None, shape (n_cells,)
        Per-cell expression of the immaturity / maturity marker gene
        (log1p-transformed, pre-z-score). ``None`` if not provided.

    Returns
    -------
    bool
        True when PC1 should be sign-flipped.
    """
    # r = corr(PC1, maturity - immaturity); flip if r < 0
    if imm_expr is not None and mat_expr is not None:
        diff = mat_expr - imm_expr
        corr = np.corrcoef(pc1, diff)[0, 1]
        return bool(corr < 0)
    if imm_expr is not None:
        corr = np.corrcoef(pc1, imm_expr)[0, 1]
        return bool(corr > 0)
    if mat_expr is not None:
        corr = np.corrcoef(pc1, mat_expr)[0, 1]
        return bool(corr < 0)
    return False


def infer_y_flip_by_skew(y: NDArray[np.floating]) -> bool:
    """Flip the vertical axis if the dense side sits on top.

    Uses sample skewness as a cheap proxy for asymmetry: positive skew means
    the distribution has a tail on the high side (sparse points on top, dense
    on bottom -- already balanced), so no flip is needed; negative skew means
    the dense cluster sits on top and a flip improves visual balance.

    Parameters
    ----------
    y : np.ndarray, shape (n_cells,)
        Per-cell coordinate along the vertical axis (e.g. PC2).

    Returns
    -------
    bool
        True when the axis should be negated.
    """
    # skew(y) < 0  =>  dense cluster is on top  =>  flip so it falls to the bottom
    return bool(skew(y) < 0)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Run z-score + PCA/t-SNE/UMAP on a preprocessed scRNA-seq h5ad and "
            "emit 9 colored scatter plots plus a 3x3 combined figure."
        )
    )
    parser.add_argument("--input", type=str, required=True, help="preprocessed h5ad path")
    parser.add_argument(
        "--output-dir",
        type=str,
        default="./dimensionality_reduction/imMKCL_tsne_umap",
        help="output directory",
    )
    parser.add_argument(
        "--maturity-gene", type=str, default="TUBB1", help="maturity marker gene symbol"
    )
    parser.add_argument(
        "--immaturity-gene", type=str, default="HMGA1", help="immaturity marker gene symbol"
    )
    parser.add_argument("--n-pcs", type=int, default=50, help="number of principal components")
    parser.add_argument("--perplexity", type=float, default=30.0, help="t-SNE perplexity")
    parser.add_argument(
        "--tsne-learning-rate",
        type=str,
        default="auto",
        help="t-SNE learning rate ('auto' or a float as string)",
    )
    parser.add_argument("--n-neighbors", type=int, default=15, help="UMAP n_neighbors")
    parser.add_argument("--min-dist", type=float, default=0.5, help="UMAP min_dist")
    parser.add_argument("--umap-metric", type=str, default="euclidean", help="UMAP distance metric")
    parser.add_argument("--random-state", type=int, default=0, help="common random seed")
    parser.add_argument("--dpi", type=int, default=300, help="figure DPI")
    parser.add_argument(
        "--format", type=str, default="png", choices=["png", "pdf", "svg"], help="image format"
    )
    parser.add_argument(
        "--skip-zstd",
        action="store_true",
        help="skip the gene-wise z-score standardization (use log1p values directly)",
    )
    return parser.parse_args()


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _to_dense_1d(x: NDArray[np.floating] | sparse.spmatrix) -> NDArray[np.floating]:
    """Return a 1-D dense float array regardless of sparse/dense input."""
    # x is (n_cells, 1) when sliced as adata[:, gene].X; flatten to (n_cells,).
    dense = x.toarray() if isinstance(x, sparse.spmatrix) else np.asarray(x)
    return dense.reshape(-1).astype(np.float64, copy=False)


def _parse_tsne_learning_rate(value: str) -> str | float:
    if value == "auto":
        return "auto"
    try:
        return float(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(
            f"--tsne-learning-rate must be 'auto' or a float, got {value!r}"
        ) from exc


def _extract_batch_labels(adata: anndata.AnnData) -> NDArray[np.object_]:
    """Return the batch label for every cell (first '_'-separated token)."""
    return np.asarray(adata.obs_names.str.split("_", n=1).str[0].to_numpy(), dtype=object)


def _gene_expression(adata: anndata.AnnData, gene: str) -> NDArray[np.floating]:
    """Per-cell log1p expression of ``gene`` (read from ``adata.raw``).

    The pipeline always stashes the log1p values in ``adata.raw`` before any
    z-score scaling, so this returns the pre-z-score expression regardless of
    whether ``--skip-zstd`` was passed.
    """
    if adata.raw is None:
        # GUARD: adata.raw is required by the pipeline -> abort.
        raise RuntimeError(
            "adata.raw is not set; this is set automatically before z-score scaling."
        )
    if gene not in adata.raw.var_names:
        raise ValueError(f"gene {gene!r} not found in adata.raw.var_names")
    return _to_dense_1d(adata.raw[:, gene].X)


# ---------------------------------------------------------------------------
# Plot primitives
# ---------------------------------------------------------------------------


def _scatter_batch(
    ax: plt.Axes,
    coords: NDArray[np.floating],
    batches: NDArray[np.object_],
    *,
    title: str,
    xlabel: str,
    ylabel: str,
) -> None:
    for label in np.unique(batches):
        mask = batches == label
        color = BATCH_COLORS.get(str(label), "#888888")
        ax.scatter(
            coords[mask, 0],
            coords[mask, 1],
            s=SCATTER_POINT_SIZE,
            c=color,
            label=str(label),
            linewidths=0,
        )
    ax.set_title(title)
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
    ax: plt.Axes,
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


def _save_single_panel(
    plot_fn,  # callable populating a single Axes
    out_path: Path,
    dpi: int,
) -> None:
    fig, ax = plt.subplots(figsize=(PANEL_WIDTH_IN, PANEL_HEIGHT_IN))
    plot_fn(fig, ax)
    fig.tight_layout()
    fig.savefig(out_path, dpi=dpi)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Main pipeline
# ---------------------------------------------------------------------------


def main() -> int:
    args = parse_args()

    tsne_lr = _parse_tsne_learning_rate(args.tsne_learning_rate)

    input_path = Path(args.input).expanduser().resolve()
    output_dir = Path(args.output_dir).expanduser().resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    print(f"[1/7] Loading {input_path}", flush=True)
    adata = sc.read_h5ad(input_path)
    print(f"      shape: n_cells={adata.n_obs}, n_genes={adata.n_vars}", flush=True)

    # Gene-name validation up-front.
    for gene in (args.maturity_gene, args.immaturity_gene):
        if gene not in adata.var_names:
            print(
                f"ERROR: gene {gene!r} not found in adata.var_names (input file: {input_path})",
                file=sys.stderr,
            )
            return 3

    print("[2/7] Extracting batch labels from obs_names", flush=True)
    adata.obs["batch"] = _extract_batch_labels(adata)
    unique_batches = sorted(np.unique(adata.obs["batch"].to_numpy()).tolist())
    print(f"      batches found: {unique_batches}", flush=True)
    unknown_batches = [b for b in unique_batches if b not in BATCH_COLORS]
    if unknown_batches:
        print(
            f"      WARNING: batches {unknown_batches} are not in BATCH_COLORS; "
            "they will be drawn in gray.",
            flush=True,
        )

    # Stash the log1p (pre-z-score) values so gene coloring can use them later.
    adata.raw = adata.copy()

    if args.skip_zstd:
        print("[3/7] Skipping z-score standardization (--skip-zstd)", flush=True)
        preprocessing_label = "skipped (log1p values used directly)"
    else:
        print("[3/7] z-score standardization (gene-wise, mean=0, var=1)", flush=True)
        sc.pp.scale(adata, zero_center=True, max_value=None)
        preprocessing_label = "z-score standardization (scanpy sc.pp.scale, zero_center=True)"

    print(f"[4/7] PCA (n_comps={args.n_pcs}, random_state={args.random_state})", flush=True)
    sc.tl.pca(adata, n_comps=args.n_pcs, random_state=args.random_state)
    x_pca = np.asarray(adata.obsm["X_pca"])
    # variance_ratio[k] = (variance explained by PC_{k+1}) / (total variance)
    pca_variance_ratio = np.asarray(adata.uns["pca"]["variance_ratio"])
    pc1_pct = float(pca_variance_ratio[0]) * 100.0
    pc2_pct = float(pca_variance_ratio[1]) * 100.0
    print(f"      variance explained: PC1 {pc1_pct:.1f}%, PC2 {pc2_pct:.1f}%", flush=True)

    print(
        f"[5/7] t-SNE (n_pcs={args.n_pcs}, perplexity={args.perplexity}, "
        f"learning_rate={tsne_lr!r})",
        flush=True,
    )
    sc.tl.tsne(
        adata,
        n_pcs=args.n_pcs,
        perplexity=args.perplexity,
        learning_rate=tsne_lr,
        random_state=args.random_state,
    )
    x_tsne = np.asarray(adata.obsm["X_tsne"])

    print(
        f"[6/7] Neighbors (n_neighbors={args.n_neighbors}, metric={args.umap_metric}) "
        f"+ UMAP (min_dist={args.min_dist})",
        flush=True,
    )
    sc.pp.neighbors(
        adata,
        n_neighbors=args.n_neighbors,
        n_pcs=args.n_pcs,
        metric=args.umap_metric,
        random_state=args.random_state,
    )
    sc.tl.umap(adata, min_dist=args.min_dist, random_state=args.random_state)
    x_umap = np.asarray(adata.obsm["X_umap"])

    # Axis orientation for plotting only (does not affect the embeddings used
    # by downstream steps). Use log1p values for the correlations.
    mat_expr = _gene_expression(adata, args.maturity_gene)
    imm_expr = _gene_expression(adata, args.immaturity_gene)

    flip_pc1 = infer_pc1_flip(x_pca[:, 0], imm_expr, mat_expr)
    flip_tsne1 = infer_pc1_flip(x_tsne[:, 0], imm_expr, mat_expr)
    flip_umap1 = infer_pc1_flip(x_umap[:, 0], imm_expr, mat_expr)
    flip_pc2 = infer_y_flip_by_skew(x_pca[:, 1])

    x_pca_for_plot = x_pca[:, :2].copy()
    if flip_pc1:
        x_pca_for_plot[:, 0] = -x_pca_for_plot[:, 0]
    if flip_pc2:
        x_pca_for_plot[:, 1] = -x_pca_for_plot[:, 1]

    x_tsne_for_plot = x_tsne.copy()
    if flip_tsne1:
        x_tsne_for_plot[:, 0] = -x_tsne_for_plot[:, 0]

    x_umap_for_plot = x_umap.copy()
    if flip_umap1:
        x_umap_for_plot[:, 0] = -x_umap_for_plot[:, 0]

    print(
        f"      flips -> PC1: {flip_pc1}, PC2: {flip_pc2}, "
        f"t-SNE1: {flip_tsne1}, UMAP1: {flip_umap1}",
        flush=True,
    )

    print("[7/7] Plotting", flush=True)
    batches = np.asarray(adata.obs["batch"].to_numpy(), dtype=object)
    # Reuse the log1p values already loaded above for axis-flip correlations.
    mat_color = mat_expr
    imm_color = imm_expr

    methods = [
        (
            "pca",
            "PCA",
            x_pca_for_plot,
            f"PC1 ({pc1_pct:.1f} %)",
            f"PC2 ({pc2_pct:.1f} %)",
        ),
        ("tsne", "t-SNE", x_tsne_for_plot, "t-SNE 1", "t-SNE 2"),
        ("umap", "UMAP", x_umap_for_plot, "UMAP 1", "UMAP 2"),
    ]

    ext = args.format

    # Individual panels.
    for slug, _title, coords, xlabel, ylabel in methods:
        _save_single_panel(
            lambda fig, ax, c=coords, xl=xlabel, yl=ylabel: _scatter_batch(
                ax, c, batches, title=BATCH_PANEL_TITLE, xlabel=xl, ylabel=yl
            ),
            output_dir / f"{slug}_batch.{ext}",
            args.dpi,
        )
        _save_single_panel(
            lambda fig, ax, c=coords, xl=xlabel, yl=ylabel, v=mat_color: _scatter_gene(
                fig,
                ax,
                c,
                v,
                gene=args.maturity_gene,
                xlabel=xl,
                ylabel=yl,
            ),
            output_dir / f"{slug}_{args.maturity_gene}.{ext}",
            args.dpi,
        )
        _save_single_panel(
            lambda fig, ax, c=coords, xl=xlabel, yl=ylabel, v=imm_color: _scatter_gene(
                fig,
                ax,
                c,
                v,
                gene=args.immaturity_gene,
                xlabel=xl,
                ylabel=yl,
            ),
            output_dir / f"{slug}_{args.immaturity_gene}.{ext}",
            args.dpi,
        )

    # Combined 3x3 figure (columns: Day | immaturity gene | maturity gene).
    fig, axes = plt.subplots(
        3,
        3,
        figsize=(PANEL_WIDTH_IN * 3, PANEL_HEIGHT_IN * 3),
    )
    for row, (_slug, _title, coords, xlabel, ylabel) in enumerate(methods):
        _scatter_batch(
            axes[row, 0],
            coords,
            batches,
            title=BATCH_PANEL_TITLE,
            xlabel=xlabel,
            ylabel=ylabel,
        )
        _scatter_gene(
            fig,
            axes[row, 1],
            coords,
            imm_color,
            gene=args.immaturity_gene,
            xlabel=xlabel,
            ylabel=ylabel,
        )
        _scatter_gene(
            fig,
            axes[row, 2],
            coords,
            mat_color,
            gene=args.maturity_gene,
            xlabel=xlabel,
            ylabel=ylabel,
        )
    fig.tight_layout()
    fig.savefig(output_dir / f"combined_all.{ext}", dpi=args.dpi)
    plt.close(fig)

    # run_log.json
    run_log = {
        "input_file": str(input_path),
        "n_cells": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "preprocessing": preprocessing_label,
        "pca": {
            "method": "scanpy sc.tl.pca",
            "n_comps": int(args.n_pcs),
            "random_state": int(args.random_state),
            "variance_ratio_pc1": float(pca_variance_ratio[0]),
            "variance_ratio_pc2": float(pca_variance_ratio[1]),
        },
        "tsne": {
            "method": "scanpy sc.tl.tsne (backend: sklearn.manifold.TSNE)",
            "n_pcs": int(args.n_pcs),
            "perplexity": float(args.perplexity),
            "learning_rate": tsne_lr,
            "random_state": int(args.random_state),
        },
        "neighbors": {
            "method": "scanpy sc.pp.neighbors",
            "n_neighbors": int(args.n_neighbors),
            "n_pcs": int(args.n_pcs),
            "metric": args.umap_metric,
            "random_state": int(args.random_state),
        },
        "umap": {
            "method": "scanpy sc.tl.umap (backend: umap-learn)",
            "min_dist": float(args.min_dist),
            "n_components": 2,
            "random_state": int(args.random_state),
        },
        "axis_orientation": {
            "pca": {"axis1_flipped": bool(flip_pc1), "axis2_flipped": bool(flip_pc2)},
            "tsne": {"axis1_flipped": bool(flip_tsne1), "axis2_flipped": False},
            "umap": {"axis1_flipped": bool(flip_umap1), "axis2_flipped": False},
            "axis1_rule": (
                "infer_pc1_flip (mirror of core/tab1/pc1_direction.py): negate axis1 "
                "when corr(axis1, maturity - immaturity) < 0"
            ),
            "axis2_rule": (
                "infer_y_flip_by_skew (PCA only): negate axis2 when scipy.stats.skew(axis2) < 0"
            ),
        },
        "coloring": {
            "batch_column": "batch",
            "batch_colors": BATCH_COLORS,
            "maturity_gene": args.maturity_gene,
            "immaturity_gene": args.immaturity_gene,
            "gene_expression_source": "adata.raw.X (log1p-transformed, pre-z-score)",
        },
        "library_versions": {
            "scanpy": sc.__version__,
            "anndata": anndata.__version__,
            "umap-learn": umap.__version__,
            "scikit-learn": sklearn.__version__,
            "numpy": np.__version__,
            "matplotlib": matplotlib.__version__,
        },
        "timestamp": datetime.now(timezone.utc).isoformat(),
    }
    with (output_dir / "run_log.json").open("w", encoding="utf-8") as fh:
        json.dump(run_log, fh, indent=2, ensure_ascii=False)

    print(f"Done. Outputs in {output_dir}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
