# g-PRISM-paper

This repository provides the analysis scripts and precomputed outputs corresponding to the figures (both main and supplementary) in the following manuscript.

> **Paper**: Takumu Maehashi, Yukino Kawai, Si Jing Chen, Yasuo Harada, Takuya Yamamoto, Naoya Takayama, Koji Eto, and Momoko Hayamizu, "Characterizing transcriptome dynamics during human iPSC-derived megakaryocyte maturation with g-PRISM: a simple and versatile framework".


## Related Resources

- g-PRISM software: [hayamizu-lab/g-PRISM-app](https://github.com/hayamizu-lab/g-PRISM-app)
- Interactive results browser: [g-PRISM Supplementary Results](https://g-prism.hayamizu-lab.jp/)
- Datasets: hiPSC-imMKCL scRNA-seq ([GSE355912](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE355912)) and hPSC-LV-CM bulk RNA-seq ([GSE203375](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE203375))
- For full methodological and technical details, please refer to the STAR Methods and Key Resources Table in the manuscript.

Contact: Momoko Hayamizu (hayamizu@waseda.jp)

## Datasets and Running the Scripts

- **hPSC-LV-CM bulk RNA-seq:** The NCBI preprocessed TPM matrix (with one sample removed as an outlier) is in [`data/hPSC-LV-CM/`](data/hPSC-LV-CM/).
- **hiPSC-imMKCL scRNA-seq:** Large count matrices (`.h5ad` / `.pickle`) are not stored on GitHub. Download the raw 10x Genomics matrices (Day 0, Day 2, Day 3) from GEO ([GSE355912](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE355912)) and run `g-prism-qc-recode-10x` from [g-PRISM-app](https://github.com/hayamizu-lab/g-PRISM-app) to obtain the QC-filtered and RECODE-denoised matrices (`02_qc_filtered.h5ad`, `04_qc_recode_10x_denoised.pickle` / `.h5ad`).
- To re-run the Python scripts, install [g-PRISM-app](https://github.com/hayamizu-lab/g-PRISM-app) in your Python environment; for the R trajectory-inference comparison, restore the pinned R environment in [`trajectory_comparison/`](trajectory_comparison/) with `renv::restore()`. Exact commands for each analysis are provided in the `README.md` inside each analysis folder.
- **Tested software versions** (listed here for convenience; see the STAR Methods and Key Resources Table in the manuscript for full details): Python 3.12.14 (`scanpy` 1.12.1, `screcode` 2.2.0, `umap-learn` 0.5.12, `scikit-learn` 1.8.0); R 4.6.1 / Bioconductor 3.23 (`monocle3` 1.4.27, `slingshot` 2.20.0, `princurve` 2.1.6; pinned in [`trajectory_comparison/renv.lock`](trajectory_comparison/renv.lock)).


## Figures and Corresponding Files

| Figure | Description | Scripts | Results (+ Run log files) |
|---|---|---|---|
| **Figure 1B, 1C** | hiPSC-imMKCL PCA without RECODE (1B: sampling day; 1C: `HMGA1`, `NFE2`, `TUBB1`) | [`dimensionality_reduction/`](dimensionality_reduction/) (`sc_pca_plots.py`) | [`dimensionality_reduction/imMKCL_pca/`](dimensionality_reduction/imMKCL_pca/) (`pca_1x4_without_recode.png`) |
| **Figure 1D** | hiPSC-imMKCL PCA with RECODE (sampling day and `HMGA1`, `NFE2`, `TUBB1`) | [`dimensionality_reduction/`](dimensionality_reduction/) (`sc_pca_plots.py`) | [`dimensionality_reduction/imMKCL_pca/`](dimensionality_reduction/imMKCL_pca/) (`pca_1x4_with_recode.png`) |
| **Figure 1E** | hPSC-LV-CM bulk PCA (sampling day, `POU5F1`, `TNNT2`) | [`dimensionality_reduction/`](dimensionality_reduction/) (`bulk_pca_plots.py`) | [`dimensionality_reduction/LVCM_pca/`](dimensionality_reduction/LVCM_pca/) (`pca_1x3_POU5F1_TNNT2.png`) |
| **Figure 3A** | hiPSC-imMKCL individual-gene kinetics (16 markers) | Obtained directly with [g-PRISM-app](https://github.com/hayamizu-lab/g-PRISM-app) | Browse all 15,917 genes on [g-PRISM Supplementary Results](https://g-prism.hayamizu-lab.jp/) |
| **Figure 3B** | hiPSC-imMKCL Global Dynamics Map (15,917 genes) | [`global_dynamics/`](global_dynamics/) (`export_global_dynamics.py`) | [`global_dynamics/hiPSC-imMKCL/`](global_dynamics/hiPSC-imMKCL/) (HTML preview: https://g-prism.hayamizu-lab.jp/dataset1_hiPSC-imMKCL-scRNAseq/global_dynamics_map) |
| **Figure 4A–C** | Comparison with Slingshot (4A), Monocle 3 (4B), and 20D principal curves (4C) | [`trajectory_comparison/`](trajectory_comparison/) | [`trajectory_comparison/results/`](trajectory_comparison/results/) |
| **Figure 5A** | Immune- and senescence-associated gene kinetics (12 genes) | Obtained directly with [g-PRISM-app](https://github.com/hayamizu-lab/g-PRISM-app) | Browse all 15,917 genes on [g-PRISM Supplementary Results](https://g-prism.hayamizu-lab.jp/) |
| **Figure 5B** | Correlation between immune and senescence module scores (Day 2, Day 3) | [`senescence_immune/`](senescence_immune/) (`immkcl_senescence_immune_score_correlation.py`) | [`senescence_immune/`](senescence_immune/) |
| **Figure 6A** | hPSC-LV-CM individual-gene kinetics (9 markers) | Obtained directly with [g-PRISM-app](https://github.com/hayamizu-lab/g-PRISM-app) | Browse all 16,383 genes on [g-PRISM Supplementary Results](https://g-prism.hayamizu-lab.jp/) |
| **Figure 6B** | hPSC-LV-CM Global Dynamics Map (16,383 genes) | [`global_dynamics/`](global_dynamics/) (`export_global_dynamics.py`) | [`global_dynamics/hPSC-LV-CM/`](global_dynamics/hPSC-LV-CM/) (HTML preview: https://g-prism.hayamizu-lab.jp/dataset2_hPSC-LV-CM-bulkRNAseq/global_dynamics_map) |
| **Figure S1A, S1B** | hiPSC-imMKCL t-SNE (S1A) and UMAP (S1B) with RECODE | [`dimensionality_reduction/`](dimensionality_reduction/) (`dimred_plots.py`) | [`dimensionality_reduction/imMKCL_tsne_umap/`](dimensionality_reduction/imMKCL_tsne_umap/) |
| **Figure S2** | RECODE diagnostic report for hiPSC-imMKCL | `g-prism-qc-recode-10x` in [g-PRISM-app](https://github.com/hayamizu-lab/g-PRISM-app) | [`recode_evaluation/03_recode_report.png`](recode_evaluation/03_recode_report.png) |
| **Figure S3A–C** | Individual-gene kinetics without vs. with RECODE (10 genes) | [`recode_evaluation/`](recode_evaluation/) (`export_pc1.py` + `g-prism-batch`) | [`recode_evaluation/without_recode/`](recode_evaluation/without_recode/), [`recode_evaluation/with_recode/`](recode_evaluation/with_recode/) |


## License


Released under the [MIT License](LICENSE). Copyright (c) 2026 Momoko Hayamizu.
