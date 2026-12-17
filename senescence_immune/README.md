# Senescence and Immune Module Score Correlation (Figure 5B)

Computes Scanpy module scores (`sc.tl.score_genes`) for the senescence-associated (7 genes) and immune-associated (8 genes) gene sets across all 15,298 hiPSC-imMKCL cells and evaluates their correlation across sampling-day groups (Day 2 and Day 3 panels are shown in Figure 5B).

## Precomputed Outputs

- `senescence_vs_immune_score.png` — Five-panel scatter plot (Day 0, Day 2, Day 3, Day 2 + Day 3, and all cells; Day 2 and Day 3 correspond to Figure 5B)
- `score_correlation.csv` — Pearson and Spearman correlations and p-values for each cell set
- `cell_scores.csv` — Per-cell senescence and immune module scores
- `control_genes.csv` — Reference control genes sampled for each score
- `run_settings.txt` — Record of run parameters and numerical verification

## Reproduction Command

Run from the repository root with `g-prism` installed, passing the raw-scale RECODE-denoised pickle and the QC-filtered raw UMI AnnData (used only to verify sampling-day labels):

```bash
MPLBACKEND=Agg python senescence_immune/immkcl_senescence_immune_score_correlation.py \
  --denoised-pickle /path/to/04_qc_recode_10x_denoised.pickle \
  --raw-h5ad /path/to/02_qc_filtered.h5ad \
  --output-dir senescence_immune
```
