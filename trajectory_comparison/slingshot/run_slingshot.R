# Slingshot on the shared log2 matrix, following the current vignette:
# PCA with centering and scale. = FALSE, then mclust's Gaussian mixture on the
# first two components, then slingshot. The cluster count is not set to 9.
# mclust's own default searches 1 through 9 and BIC picks the model.
# Five seeds are run. Only those two components are used, so the PCA is a
# truncated SVD (irlba) of the same centered, unscaled matrix. The scores are
# computed once and reused; the seed affects only mclust.

source(file.path(dirname(dirname(normalizePath(
  sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
))), "read_h5.R"))

root <- comparison_dir()
data <- read_comparison_h5(file.path(root, "data", "imMKCL_comparison.h5"))
tubb1 <- gene_column(data, "TUBB1")
hmga1 <- gene_column(data, "HMGA1")
output_dir <- file.path(root, "output", "slingshot")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
plot_script <- file.path(root, "plot_comparison.py")

# prcomp defines component scores as u * d after subtracting column means
# and without scaling columns. irlba uses the same two steps for nv components.
truncated_pca <- function(expression, start_seed) {
  center <- colMeans(expression)
  set.seed(start_seed)
  decomposition <- irlba::irlba(
    expression,
    nv = 2,
    nu = 2,
    center = center
  )
  list(
    center = center,
    decomposition = decomposition,
    scores = sweep(decomposition$u, 2, decomposition$d, `*`)
  )
}

align_signs <- function(reference, other) {
  aligned <- other
  for (j in seq_len(ncol(reference))) {
    if (sum(reference[, j] * other[, j]) < 0) {
      aligned[, j] <- -other[, j]
    }
  }
  aligned
}

relative_rmse <- function(reference, other) {
  sqrt(mean((reference - other)^2)) / sqrt(mean(reference^2))
}

# ||A^T u - v d|| / d for the centered matrix A. Exact singular vectors have 0.
relative_singular_residual <- function(expression, fit) {
  left <- fit$decomposition$u
  at_u <- crossprod(expression, left) - tcrossprod(fit$center, colSums(left))
  residual <- at_u - sweep(fit$decomposition$v, 2, fit$decomposition$d, `*`)
  sqrt(colSums(residual^2)) / fit$decomposition$d
}

# A small full SVD guards the claim that this truncation matches prcomp.
verify_irlba_matches_prcomp <- function() {
  set.seed(1)
  toy <- matrix(stats::rnorm(50 * 20), nrow = 50, ncol = 20)
  full <- stats::prcomp(toy, center = TRUE, scale. = FALSE)
  partial <- truncated_pca(toy, start_seed = 1)
  aligned <- align_signs(full$x[, 1:2, drop = FALSE], partial$scores)
  score_error <- max(abs(full$x[, 1:2] - aligned)) / max(abs(full$x[, 1:2]))
  singular_values <- partial$decomposition$d
  sdev_error <- max(abs(
    full$sdev[1:2] - singular_values / sqrt(nrow(toy) - 1)
  ))
  if (score_error > 1e-6 || sdev_error > 1e-6) {
    stop(
      "irlba does not match prcomp on the test matrix. ",
      "score_error=", score_error, " sdev_error=", sdev_error
    )
  }
  score_error
}

variance_proportions <- function(expression, fit) {
  n_cells <- nrow(expression)
  total_ss <- sum(expression^2) - n_cells * sum(fit$center^2)
  fit$decomposition$d^2 / total_ss
}

message("Checking that truncated PCA matches prcomp on a small matrix")
prcomp_score_error <- verify_irlba_matches_prcomp()
message("Truncated PCA of the shared matrix (irlba start seed 1)")
pca <- truncated_pca(data$expression, start_seed = 1)
message("Second truncated PCA (irlba start seed 2) to check convergence")
pca_check <- truncated_pca(data$expression, start_seed = 2)
aligned_check <- align_signs(pca$scores, pca_check$scores)
score_rmse <- c(
  relative_rmse(pca$scores[, 1], aligned_check[, 1]),
  relative_rmse(pca$scores[, 2], aligned_check[, 2])
)
singular_value_difference <- abs(pca$decomposition$d - pca_check$decomposition$d) /
  pca$decomposition$d
residuals <- relative_singular_residual(data$expression, pca)
if (any(score_rmse > 1e-4) || any(singular_value_difference > 1e-5) || any(residuals > 1e-5)) {
  stop(
    "Truncated PCA did not agree across starts or left a large residual. ",
    "score_rmse=", paste(score_rmse, collapse = ","),
    " singular_value_difference=", paste(singular_value_difference, collapse = ","),
    " residual=", paste(residuals, collapse = ",")
  )
}
rm(pca_check, aligned_check)
scores <- pca$scores
colnames(scores) <- c("PC1", "PC2")
variance_ratio <- variance_proportions(data$expression, pca)
message(
  "PC1 residual=", residuals[1],
  " PC2 residual=", residuals[2],
  " PC1 rmse=", score_rmse[1],
  " PC2 rmse=", score_rmse[2]
)

# Mclust evaluates mclustBIC in the caller's environment, so attaching the
# package is required. The model search itself is still mclust's default.
library(mclust)

# Figures from the Slingshot vignette. cex is smaller than the vignette default
# because that example has 300 cells and this matrix has 15,298.
save_native_plots <- function(sce, seed_dir) {
  pca <- SingleCellExperiment::reducedDim(sce, "PCA")
  sds <- slingshot::SlingshotDataSet(sce)
  pseudotime <- slingshot::slingPseudotime(sce)
  clusters <- SummarizedExperiment::colData(sce)$GMM
  if (max(clusters) > 9) {
    stop("mclust returned more than 9 clusters, so the vignette Set1 palette does not cover them.")
  }
  grDevices::png(
    file.path(seed_dir, "native_clusters_mst.png"),
    width = 7, height = 7, units = "in", res = 200
  )
  graphics::plot(
    pca,
    col = RColorBrewer::brewer.pal(9, "Set1")[clusters],
    pch = 16,
    asp = 1,
    cex = 0.25,
    xlab = "PC1",
    ylab = "PC2"
  )
  graphics::lines(sds, lwd = 2, type = "lineages", col = "black")
  grDevices::dev.off()

  gradient <- grDevices::colorRampPalette(
    RColorBrewer::brewer.pal(11, "Spectral")[-6]
  )(100)
  for (lineage in seq_len(ncol(pseudotime))) {
    values <- pseudotime[, lineage]
    present <- is.finite(values)
    if (sum(present) < 2) {
      stop("Lineage ", lineage, " has fewer than 2 finite pseudotime values.")
    }
    grDevices::png(
      file.path(seed_dir, paste0("native_pseudotime_lineage_", lineage, ".png")),
      width = 7, height = 7, units = "in", res = 200
    )
    graphics::plot(pca, type = "n", asp = 1, xlab = "PC1", ylab = "PC2")
    if (any(!present)) {
      graphics::points(
        pca[!present, , drop = FALSE],
        col = "grey80",
        pch = 16,
        cex = 0.25
      )
    }
    graphics::points(
      pca[present, , drop = FALSE],
      col = gradient[cut(values[present], breaks = 100)],
      pch = 16,
      cex = 0.25
    )
    graphics::lines(sds, lwd = 2, col = "black")
    grDevices::dev.off()
  }
}

run_one_seed <- function(seed) {
  set.seed(seed)
  # G is left unset, so Mclust uses its default search (G = 1:9).
  message("mclust seed ", seed)
  fit <- mclust::Mclust(scores)
  if (is.null(fit) || is.null(fit$classification)) {
    stop("Mclust failed for seed ", seed, ".")
  }
  clustering <- fit$classification
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(logcounts = t(data$expression)),
    reducedDims = S4Vectors::SimpleList(PCA = scores)
  )
  colnames(sce) <- data$cell_id
  SummarizedExperiment::colData(sce)$GMM <- clustering
  sce <- slingshot::slingshot(sce, clusterLabels = "GMM", reducedDim = "PCA")
  curves <- slingshot::slingCurves(sce)
  pseudotime_matrix <- slingshot::slingPseudotime(sce)
  n_lineages <- ncol(pseudotime_matrix)
  seed_dir <- file.path(output_dir, paste0("seed_", seed))
  dir.create(seed_dir, recursive = TRUE, showWarnings = FALSE)

  curve_paths <- character(n_lineages)
  for (lineage in seq_len(n_lineages)) {
    lineage_name <- colnames(pseudotime_matrix)[lineage]
    oriented <- orient_pseudotime(pseudotime_matrix[, lineage], tubb1, hmga1)
    lineage_label <- paste0("lineage_", lineage)
    utils::write.csv(
      data.frame(cell_id = data$cell_id, pseudotime = oriented$pseudotime),
      file.path(seed_dir, paste0(lineage_label, "_pseudotime.csv")),
      row.names = FALSE
    )
    curve <- curves[[lineage_name]]
    ordered_curve <- curve$s[curve$ord, , drop = FALSE]
    curve_path <- file.path(seed_dir, paste0(lineage_label, "_curve.csv"))
    utils::write.csv(
      data.frame(PC1 = ordered_curve[, 1], PC2 = ordered_curve[, 2]),
      curve_path,
      row.names = FALSE
    )
    curve_paths[lineage] <- curve_path
    message(
      "seed ", seed, " ", lineage_label,
      " flipped=", oriented$flipped,
      " correlation=", oriented$correlation
    )
  }
  coords_path <- file.path(seed_dir, "pca_scores.csv")
  utils::write.csv(
    data.frame(cell_id = data$cell_id, PC1 = scores[, 1], PC2 = scores[, 2]),
    coords_path,
    row.names = FALSE
  )
  utils::write.csv(
    data.frame(cell_id = data$cell_id, cluster = clustering),
    file.path(seed_dir, "cluster_labels.csv"),
    row.names = FALSE
  )
  # The RDS is the package object. lines() and the pseudotime values can be
  # redrawn from it without repeating mclust.
  saveRDS(slingshot::SlingshotDataSet(sce), file.path(seed_dir, "slingshot.rds"))
  save_native_plots(sce, seed_dir)
  later_command <- c(
    plot_script, "embedding",
    "--coords", coords_path,
    "--output", file.path(seed_dir, "curves_immature_left.png"),
    "--x-column", "PC1",
    "--y-column", "PC2",
    "--x-label", "PC 1",
    "--y-label", "PC 2",
    "--color", "day",
    "--title", "Sampling Day",
    "--flip-x", "immature-left",
    "--flip-y", "pc2-density"
  )
  for (curve_path in curve_paths) {
    later_command <- c(later_command, "--curve", curve_path)
  }
  c(
    paste("seed:", seed),
    paste("mclust_G:", fit$G),
    paste("mclust_modelName:", fit$modelName),
    paste("mclust_G_search: default 1:9"),
    paste("n_lineages:", n_lineages),
    paste("later_day_curve_command:", paste(later_command, collapse = " "))
  )
}

log_lines <- c(
  paste("slingshot", as.character(utils::packageVersion("slingshot"))),
  paste("mclust", as.character(utils::packageVersion("mclust"))),
  paste("R", paste(R.version$major, R.version$minor, sep = ".")),
  "pca: irlba truncated SVD, nv = 2",
  "pca center: TRUE",
  "pca scale.: FALSE",
  paste("irlba", as.character(utils::packageVersion("irlba"))),
  paste("irlba_tol:", format(formals(irlba::irlba)$tol, digits = 8), "(irlba default)"),
  paste("irlba_iter:", pca$decomposition$iter),
  paste("irlba_mprod:", pca$decomposition$mprod),
  "pca reused across seeds: TRUE",
  paste("prcomp_test_score_error:", format(prcomp_score_error, digits = 8)),
  paste("pc1_relative_residual:", format(residuals[1], digits = 8)),
  paste("pc2_relative_residual:", format(residuals[2], digits = 8)),
  paste("two_start_pc1_relative_rmse:", format(score_rmse[1], digits = 8)),
  paste("two_start_pc2_relative_rmse:", format(score_rmse[2], digits = 8)),
  paste("pca_variance_PC1:", round(variance_ratio[1], 6)),
  paste("pca_variance_PC2:", round(variance_ratio[2], 6)),
  "cluster count: not specified; BIC inside mclust",
  "seeds: 1, 2, 3, 4, 5",
  "native pseudotime colors: slingshot's own pseudotime, before TUBB1-HMGA1 orientation",
  "native pseudotime missing cells: grey80",
  "native curves: lines(SlingshotDataSet), every lineage on each pseudotime panel",
  "native clusters: RColorBrewer Set1 and lines(type = 'lineages')",
  "native point cex: 0.25",
  "day-colored immature-left figure: not drawn; the command is logged per seed"
)
for (seed in c(1, 2, 3, 4, 5)) {
  log_lines <- c(log_lines, run_one_seed(seed))
}
writeLines(log_lines, file.path(output_dir, "run_log.txt"))
message("Wrote ", file.path(output_dir, "run_log.txt"))
