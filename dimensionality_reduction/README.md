# Dimensionality Reduction (Figures 1B–E and S1)

Scripts and precomputed figures for PCA, t-SNE, and UMAP visualizations. Run all commands from the repository root with `g-prism` installed (add `umap-learn` and `h5py` for `dimred_plots.py`).

## Figures 1B–D — hiPSC-imMKCL PCA (`imMKCL_pca/`)

- **Figures 1B–C (without RECODE):** `imMKCL_pca/pca_1x4_without_recode.png` (1B: sampling day; 1C: `HMGA1`, `NFE2`, `TUBB1`)
- **Figure 1D (with RECODE):** `imMKCL_pca/pca_1x4_with_recode.png`

Inputs are median library-size-scaled, $\log_2(x+1)$-transformed matrices derived from GEO [GSE355912](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE355912) (see root [README](../README.md)):

```bash
python dimensionality_reduction/sc_pca_plots.py \
  --input data/hiPSC-imMKCL/04_recode_external_sfscaling_log2.pickle \
  --output-dir dimensionality_reduction/imMKCL_pca \
  --label with_recode \
  --color-genes HMGA1 NFE2 TUBB1 \
  --pc1-immaturity-gene HMGA1 \
  --pc1-maturity-gene TUBB1 \
  --n-pcs 50 --random-state 0 --dpi 300

python dimensionality_reduction/sc_pca_plots.py \
  --input data/hiPSC-imMKCL/03_scanpy_only.pickle \
  --output-dir dimensionality_reduction/imMKCL_pca \
  --label without_recode \
  --color-genes HMGA1 NFE2 TUBB1 \
  --pc1-immaturity-gene HMGA1 \
  --pc1-maturity-gene TUBB1 \
  --n-pcs 50 --random-state 0 --dpi 300
```

## Figure 1E — hPSC-LV-CM Bulk PCA (`LVCM_pca/`)

- **Figure 1E:** `LVCM_pca/pca_1x3_POU5F1_TNNT2.png`

```bash
python dimensionality_reduction/bulk_pca_plots.py \
  --input data/hPSC-LV-CM/GSE203375_norm_counts_TPM.csv \
  --output-dir dimensionality_reduction/LVCM_pca \
  --immaturity-gene POU5F1 \
  --maturity-gene TNNT2 \
  --pc1-immaturity-gene HMGA1 \
  --pc1-maturity-gene TNNT2 \
  --dpi 300
```

## Figures S1A–B — hiPSC-imMKCL t-SNE and UMAP (`imMKCL_tsne_umap/`)

- **Figure S1A (t-SNE):** `imMKCL_tsne_umap/tsne_batch.png`, `tsne_HMGA1.png`, `tsne_TUBB1.png`
- **Figure S1B (UMAP):** `imMKCL_tsne_umap/umap_batch.png`, `umap_HMGA1.png`, `umap_TUBB1.png`

```bash
python dimensionality_reduction/dimred_plots.py \
  --input data/hiPSC-imMKCL/04_recode_external_sfscaling_log2.h5ad \
  --output-dir dimensionality_reduction/imMKCL_tsne_umap \
  --immaturity-gene HMGA1 \
  --maturity-gene TUBB1 \
  --n-pcs 50 --perplexity 30 --n-neighbors 15 --min-dist 0.5 \
  --random-state 0 --dpi 300
```
