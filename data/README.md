# Data

## 1. hPSC-LV-CM Bulk RNA-seq (`hPSC-LV-CM/`)

- **Source:** Dark et al. (2023), GEO accession [GSE203375](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE203375).
- `GSE203375_norm_counts_TPM.csv`: NCBI-generated TPM count matrix (50 samples × 16,383 genes, after excluding outlier sample `H9.h32.d60`).
- `GSE203375_norm_counts_TPM_keymarkers.txt` and `GSE203375_norm_counts_TPM_markers_validonly.txt`: Marker gene lists examined in the manuscript.

## 2. hiPSC-imMKCL Single-Cell RNA-seq (GEO: GSE355912)

Large scRNA-seq count matrices (`.h5ad` / `.pickle`) are not stored on GitHub. Download the raw 10x Genomics matrices (Day 0, Day 2, Day 3) from GEO accession [GSE355912](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE355912) and preprocess them with `g-prism-qc-recode-10x` from [g-PRISM-app](https://github.com/hayamizu-lab/g-PRISM-app) (see the root [README](../README.md)).
