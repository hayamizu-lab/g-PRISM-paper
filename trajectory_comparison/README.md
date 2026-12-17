# Trajectory Inference Comparison (Figure 4)

Comparison of g-PRISM PC1 pseudotime against **Slingshot** (Figure 4A), **Monocle 3** (Figure 4B), and **principal curves (`princurve`)** (Figure 4C) on the RECODE-denoised, normalized hiPSC-imMKCL scRNA-seq matrix (15,298 cells × 15,917 genes).

Precomputed outputs from all experimental runs—including Slingshot seeds 1–5, Monocle 3, and principal curves in 2, 20, 50, and 100 PCA dimensions—are stored in [`results/`](results/). See [`results/README.md`](results/README.md) for the file-level mapping to Figure 4A–C.

For method parameters and software versions, see the STAR Methods and Key Resources Table in the manuscript (exact R package versions are pinned in `renv.lock`).

## Reproduction Commands

1. Restore the pinned R library once:

   ```bash
   cd trajectory_comparison
   Rscript -e 'renv::restore()'
   cd ..
   ```

2. From the repository root (with your Python environment containing `g-prism` and `h5py` active), export the shared HDF5 file and 20D PCA scores:

   ```bash
   python trajectory_comparison/export_imMKCL_for_comparison.py \
     --input data/hiPSC-imMKCL/04_recode_external_sfscaling_log2.pickle
   python trajectory_comparison/princurve/export_pc_scores_20.py
   ```

3. Run the R comparison scripts inside `trajectory_comparison/` (outputs are written to `trajectory_comparison/output/`, which is gitignored; each R script invokes `plot_comparison.py` via `python3` on `PATH` or `GPRISM_PYTHON`):

   ```bash
   cd trajectory_comparison
   Rscript slingshot/run_slingshot.R
   Rscript monocle3/run_monocle3.R
   Rscript princurve/run_princurve_20d.R
   ```

   To generate the Slingshot marker-kinetics panel for seed 2 (Figure 4A, right):

   ```bash
   python plot_comparison.py kinetics \
     --pseudotime output/slingshot/seed_2/lineage_1_pseudotime.csv \
     --output output/slingshot/seed_2/lineage_1_kinetics.png \
     --method-name "Slingshot pseudotime (seed 2)"
   ```

Sensitivity checks in 2D (`princurve/run_princurve.R`), 50D (`princurve/export_pc_scores_50.py` + `run_princurve_50d.R`), and 100D (`princurve/export_pc_scores_100.py` + `run_princurve_100d.R`) can be run in the same way.
