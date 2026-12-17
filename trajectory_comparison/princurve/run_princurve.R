# Fit open principal curves on the g-PRISM PC1-PC2 plane.
# Smoothers are the two open-curve choices in princurve. Parameters are the
# function defaults. The input scores are not scaled again.

source(file.path(dirname(dirname(normalizePath(
  sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
))), "read_h5.R"))

root <- comparison_dir()
data <- read_comparison_h5(file.path(root, "data", "imMKCL_comparison.h5"))
tubb1 <- gene_column(data, "TUBB1")
hmga1 <- gene_column(data, "HMGA1")
output_dir <- file.path(root, "output", "princurve")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

log_lines <- c(
  paste("princurve", as.character(utils::packageVersion("princurve"))),
  "input: g-PRISM PC1-PC2 scores, not scaled again",
  "start: package default (first principal component of the score matrix)",
  "thresh: 0.001 (default)",
  "smooth_spline maxit: 10 (default)",
  "lowess maxit: 50 (thresh and stretch unchanged)",
  "stretch: 2 (default)",
  "smoothers: smooth_spline, lowess",
  "periodic_lowess: not used (closed curve)"
)

for (smoother in c("smooth_spline", "lowess")) {
  maxit <- if (identical(smoother, "lowess")) 50L else 10L
  trace_lines <- utils::capture.output(
    fit <- princurve::principal_curve(
      data$pc_scores,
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
      PC1 = data$pc_scores[, 1],
      PC2 = data$pc_scores[, 2],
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
    "--method-name", paste0("Principal curve pseudotime (", smoother, ")")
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
    "--title", paste0("Princurve (", smoother, ") pseudotime")
  ))
  message("Finished ", smoother)
}

writeLines(log_lines, file.path(output_dir, "run_log.txt"))
message("Wrote ", file.path(output_dir, "run_log.txt"))
