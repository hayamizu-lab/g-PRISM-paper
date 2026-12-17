# Trajectory Inference Comparison Results (Figure 4)

Precomputed outputs of the trajectory-inference comparison on the RECODE-denoised, normalized hiPSC-imMKCL scRNA-seq matrix (`15,298 cells × 15,917 genes`). Scripts live in the parent folder [`../`](../). Intermediate R objects (`.rds`) and the shared HDF5 matrix (`.h5`) are excluded from Git.

This folder contains **all six experimental runs** (Slingshot seeds 1–5, Monocle 3, and principal curves in 2, 20, 50, and 100 PCA dimensions). The panels reproduced as **Figure 4A–C** are marked below; the remaining PNG and CSV files are the complete experimental record, including plots and tables that did not appear in the main figure.

## Figure 4 panels (manuscript)

| Manuscript | File |
|---|---|
| **Figure 4A, left** (Slingshot, two branched lineages) | `slingshot/seed_1/native_pseudotime_lineage_2.png` |
| **Figure 4A, left** (Slingshot, one unbranched lineage) | `slingshot/seed_2/native_pseudotime_lineage_1.png` |
| **Figure 4A, left** (Slingshot, two branched lineages) | `slingshot/seed_4/native_pseudotime_lineage_1.png` |
| **Figure 4A, right** (marker kinetics vs Slingshot / g-PRISM PC1) | `slingshot/seed_2/lineage_1_kinetics.png` |
| **Figure 4B, left** (UMAP principal graph colored by Monocle 3 pseudotime) | `monocle3/plot_cells_pseudotime.png` |
| **Figure 4B, right** (marker kinetics vs Monocle 3 / g-PRISM PC1) | `monocle3/kinetics.png` |
| **Figure 4C, top left** (20D principal curve, `smooth_spline`) | `princurve20d/smooth_spline_curve_pseudotime.png` |
| **Figure 4C, top right** (marker kinetics, `smooth_spline`) | `princurve20d/smooth_spline_kinetics.png` |
| **Figure 4C, bottom left** (20D principal curve, `lowess`) | `princurve20d/lowess_curve_pseudotime.png` |
| **Figure 4C, bottom right** (marker kinetics, `lowess`) | `princurve20d/lowess_kinetics.png` |

Slingshot `native_pseudotime_lineage_*.png` files draw **every inferred lineage as a black curve**. The filename suffix (`lineage_1` or `lineage_2`) indicates **which lineage’s Slingshot pseudotime colors the cells** (cells missing on that lineage are gray). It does **not** mean that only one curve was fitted.

---

## Slingshot (`slingshot/`) — Figure 4A and all five seeds

Random seeds `1`–`5` were run on the same truncated SVD (first two unscaled, centered PCs). Seeds 1, 4, and 5 produced two branched lineages; seeds 2 and 3 produced a single unbranched curve. `run_log.txt` records package versions, SVD diagnostics, `Mclust` model, and lineage counts for every seed. The `later_day_curve_command` lines in that log record the pre-reorganization path (`scripts/TI_comparison/output/v2/`); replace it with `trajectory_comparison/results/` (and run from the repository root after generating `trajectory_comparison/data/imMKCL_comparison.h5`) if running that optional command.

Each `seed_N/` directory contains:

- `native_pseudotime_lineage_*.png` — Slingshot native PCA plot, one PNG per lineage (cells colored by that lineage’s Slingshot pseudotime)
- `native_clusters_mst.png` — Gaussian-mixture clusters and the minimum spanning tree
- `cluster_labels.csv`, `pca_scores.csv` — cluster assignment and the shared two-dimensional PCA scores
- `lineage_*_curve.csv`, `lineage_*_pseudotime.csv` — curve coordinates and per-cell pseudotime

Seeds 1 and 2 additionally contain marker-kinetics (`*_kinetics.png`) and day-colored embedding (`curves.png`) plots generated during the Figure 4A preparation pass.

---

## Monocle 3 (`monocle3/`) — Figure 4B and companion outputs

- `plot_cells_pseudotime.png` — UMAP principal graph colored by Monocle 3 pseudotime (**Figure 4B, left**)
- `plot_cells_day.png`, `plot_cells_partition.png` — the same `plot_cells()` graph colored by sampling day or partition
- `umap_day.png`, `umap_pseudotime.png` — UMAP embeddings without the principal graph (sampling day; oriented Monocle 3 pseudotime)
- `kinetics.png` — marker kinetics vs Monocle 3 / g-PRISM PC1 (**Figure 4B, right**)
- `cell_annotations.csv` — per-cell day, cluster, partition, raw and oriented pseudotime, and UMAP coordinates
- `pseudotime.csv`, `umap.csv`, `umap_pseudotime.csv` — the same quantities as separate tables
- `run_log.txt` — package versions, partition/cluster counts, graph summary, and orientation correlation

---

## Principal curves (`princurve20d/`, `princurve50d/`, `princurve100d/`, `princurve/`)

Open-curve `smooth_spline` and `lowess` fits (`princurve` 2.1.6). **Figure 4C uses the 20-dimensional fit** (`princurve20d/`). Fits in 50- and 100-dimensional PCA spaces produced nearly identical pseudotimes (Pearson correlation with the corresponding 20-dimensional pseudotime ≈ 0.999 for `smooth_spline` and ≈ 0.9997 for `lowess`), as stated in the manuscript. The 2-dimensional fit (`princurve/`) is the PC1–PC2 control.

Each dimensionality folder contains, for both smoothers:

- `*_curve_pseudotime.png` — PC1–PC2 projection of the fitted curve, cells colored by that curve’s pseudotime
- `*_curve.png` — the same embedding colored by sampling day
- `*_kinetics.png` — marker kinetics vs that curve’s pseudotime / g-PRISM PC1
- `*_curve.csv`, `*_pseudotime.csv`, `*_scores.csv` — curve coordinates, per-cell pseudotime, and PC1–PC2 scores used for plotting

Plus:

- `pc_scores_{20,50,100}.csv` and `variance_ratio_{20,50,100}.csv` — the PCA scores actually used for the fit (20D / 50D / 100D only)
- `pca_alignment.txt` — sign alignment of PC1/PC2 against the stored 20D scores (50D / 100D only)
- `run_log.txt` — iterations, wall-clock time (50D / 100D), convergence, and correlation with `TUBB1 − HMGA1`
