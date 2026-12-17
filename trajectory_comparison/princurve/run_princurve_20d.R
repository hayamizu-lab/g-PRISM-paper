# Fit open principal curves in the g-PRISM PC1-PC20 score space.
# The plotted curve is the first two coordinates of that 20-dimensional curve.
# Smoothers, thresh, maxit, and stretch match the 2-dimensional run.
# The 20 scores are not scaled again.

source(file.path(dirname(dirname(normalizePath(
  sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
))), "read_h5.R"))

root <- comparison_dir()
data <- read_comparison_h5(file.path(root, "data", "imMKCL_comparison.h5"))
tubb1 <- gene_column(data, "TUBB1")
hmga1 <- gene_column(data, "HMGA1")
output_dir <- file.path(root, "output", "princurve20d")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
scores_path <- file.path(output_dir, "pc_scores_20.csv")
if (!file.exists(scores_path)) {
  stop("PC1-PC20 scores not found: ", scores_path)
}
score_table <- utils::read.csv(scores_path, check.names = FALSE)
if (!all(as.character(score_table$cell_id) == data$cell_id)) {
  stop("PC1-PC20 cell ids are not in the shared HDF5 order.")
}
score_columns <- paste0("PC", seq_len(20))
if (!all(score_columns %in% names(score_table))) {
  stop("pc_scores_20.csv does not contain PC1 through PC20.")
}
scores_20 <- as.matrix(score_table[, score_columns])
storage.mode(scores_20) <- "double"

log_lines <- c(
  paste("princurve", as.character(utils::packageVersion("princurve"))),
  "input: g-PRISM PC1-PC20 scores, not scaled again",
  "plotted curve: PC1 and PC2 coordinates of the 20-dimensional curve",
  "start: package default (first principal component of the score matrix)",
  "thresh: 0.001 (default)",
  "smooth_spline maxit: 100 (thresh unchanged; 10 iterations did not converge in 20 dimensions)",
  "lowess maxit: 50 (thresh and stretch unchanged)",
  "stretch: 2 (default)",
  "smoothers: smooth_spline, lowess",
  "periodic_lowess: not used (closed curve)"
)

for (smoother in c("smooth_spline", "lowess")) {
  maxit <- if (identical(smoother, "lowess")) 50L else 100L
  trace_lines <- utils::capture.output(
    fit <- princurve::principal_curve(
      scores_20,
      smoother = smoother,
      thresh = 0.001,
      maxit = maxit,
      stretch = 2,
      trace = TRUE
    ),
    type = "output"
  )
  log_lines <- c(
    log_lines,
    paste(smoother, "maxit:", maxit),
    paste(smoother, "trace:", trace_lines),
    paste(smoother, "converged:", fit$converged),
    paste(smoother, "num_iterations:", fit$num_iterations)
  )
  if (!isTRUE(fit$converged)) {
    writeLines(log_lines, file.path(output_dir, "run_log.txt"))
    stop(
      smoother, " did not converge in ", fit$num_iterations,
      " iterations (maxit = ", maxit, ")."
    )
  }
  oriented <- orient_pseudotime(fit$lambda, tubb1, hmga1)
  pseudotime_path <- file.path(output_dir, paste0(smoother, "_pseudotime.csv"))
  utils::write.csv(
    data.frame(cell_id = data$cell_id, pseudotime = oriented$pseudotime),
    pseudotime_path,
    row.names = FALSE
  )
  order_along <- order(oriented$pseudotime)
  curve_path <- file.path(output_dir, paste0(smoother, "_curve.csv"))
  utils::write.csv(
    data.frame(
      PC1 = fit$s[order_along, 1],
      PC2 = fit$s[order_along, 2]
    ),
    curve_path,
    row.names = FALSE
  )
  coords_path <- file.path(output_dir, paste0(smoother, "_scores.csv"))
  utils::write.csv(
    data.frame(
      cell_id = data$cell_id,
      PC1 = scores_20[, 1],
      PC2 = scores_20[, 2],
      pseudotime = oriented$pseudotime
    ),
    coords_path,
    row.names = FALSE
  )
  log_lines <- c(
    log_lines,
    paste(smoother, "flipped:", oriented$flipped),
    paste(smoother, "correlation_with_TUBB1_minus_HMGA1:", oriented$correlation)
  )
  plot_script <- file.path(root, "plot_comparison.py")
  run_python(c(
    plot_script, "kinetics",
    "--pseudotime", pseudotime_path,
    "--output", file.path(output_dir, paste0(smoother, "_kinetics.png")),
    "--method-name", paste0("Principal curve pseudotime (", smoother, ", 20D)")
  ))
  embedding_args <- c(
    plot_script, "embedding",
    "--coords", coords_path,
    "--x-column", "PC1",
    "--y-column", "PC2",
    "--x-label", "PC 1",
    "--y-label", "PC 2",
    "--curve", curve_path,
    "--flip-y", "pc2-density"
  )
  run_python(c(
    embedding_args,
    "--output", file.path(output_dir, paste0(smoother, "_curve.png")),
    "--color", "day",
    "--title", "Sampling Day"
  ))
  run_python(c(
    embedding_args,
    "--output", file.path(output_dir, paste0(smoother, "_curve_pseudotime.png")),
    "--color", "pseudotime",
    "--title", paste0("Princurve (", smoother, ", 20D) pseudotime")
  ))
  message("Finished ", smoother)
}

writeLines(log_lines, file.path(output_dir, "run_log.txt"))
message("Wrote ", file.path(output_dir, "run_log.txt"))
