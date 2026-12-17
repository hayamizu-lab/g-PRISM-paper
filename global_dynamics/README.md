# Global Dynamics Maps (Figures 3B and 6B)

`export_global_dynamics.py` invokes [g-PRISM-app](https://github.com/hayamizu-lab/g-PRISM-app) with the manuscript settings to produce each 600 dpi Global Dynamics Map PNG, gene-level CSV table, and settings summary TXT.

## Precomputed Outputs

- **Figure 3B (hiPSC-imMKCL):** `hiPSC-imMKCL/04_qc_recode_10x_denoised_global_dynamics_map.png` (and `.csv` / `.txt`)
- **Figure 6B (hPSC-LV-CM):** `hPSC-LV-CM/GSE203375_norm_counts_TPM_global_dynamics_map.png` (and `.csv` / `.txt`)

## Reproduction Commands

Run from the repository root with `g-prism` installed. For hiPSC-imMKCL, pass the raw-scale RECODE-denoised `.h5ad` matrix produced by `g-prism-qc-recode-10x` (the script applies library-size scaling and $\log_2(x+1)$ internally):

```bash
# Figure 3B (hiPSC-imMKCL)
python global_dynamics/export_global_dynamics.py \
  --dataset immkcl \
  --input /path/to/04_qc_recode_10x_denoised.h5ad

# Figure 6B (hPSC-LV-CM; uses data/hPSC-LV-CM/GSE203375_norm_counts_TPM.csv by default)
python global_dynamics/export_global_dynamics.py --dataset lvcm
```
