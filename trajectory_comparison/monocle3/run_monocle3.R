# Monocle 3 on the shared log2 matrix.
# norm_method = "none" because the matrix is already size-factor scaled and
# log2(x+1)-transformed. scaling = TRUE, all genes, and num_dim = 50 are the
# preprocess_cds defaults. Day 0 cells are the roots only if they sit at one
# end of the Monocle UMAP.

source(file.path(dirname(dirname(normalizePath(
  sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
))), "read_h5.R"))

root <- comparison_dir()
data <- read_comparison_h5(file.path(root, "data", "imMKCL_comparison.h5"))
output_dir <- file.path(root, "output", "monocle3")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

expression <- t(data$expression)
rownames(expression) <- data$gene_symbol
colnames(expression) <- data$cell_id
cell_metadata <- data.frame(day = data$day, row.names = data$cell_id)
gene_metadata <- data.frame(
  gene_short_name = data$gene_symbol,
  row.names = data$gene_symbol
)
cds <- monocle3::new_cell_data_set(
  expression,
  cell_metadata = cell_metadata,
  gene_metadata = gene_metadata
)
# Size factors of 1 keep preprocess_cds from dividing the matrix again.
# norm_method = "none" skips the log step. Both are required together.
# Monocle 3 stores this vector in colData$Size_Factor.
SummarizedExperiment::colData(cds)$Size_Factor <- rep(1, ncol(cds))
cds <- monocle3::preprocess_cds(
  cds,
  method = "PCA",
  num_dim = 50,
  norm_method = "none",
  scaling = TRUE,
  verbose = TRUE
)
cds <- monocle3::reduce_dimension(cds, reduction_method = "UMAP")
umap <- SingleCellExperiment::reducedDims(cds)$UMAP
umap_path <- file.path(output_dir, "umap.csv")
utils::write.csv(
  data.frame(
    cell_id = data$cell_id,
    UMAP1 = umap[, 1],
    UMAP2 = umap[, 2],
    day = data$day
  ),
  umap_path,
  row.names = FALSE
)
plot_script <- file.path(root, "plot_comparison.py")
run_python(c(
  plot_script, "embedding",
  "--coords", umap_path,
  "--output", file.path(output_dir, "umap_day.png"),
  "--x-column", "UMAP1",
  "--y-column", "UMAP2",
  "--x-label", "UMAP 1",
  "--y-label", "UMAP 2",
  "--color", "day",
  "--title", "Sampling Day",
  "--flip-x", "immature-left"
))

day0 <- data$day == "Day0"
center0 <- colMeans(umap[day0, , drop = FALSE])
center1 <- colMeans(umap[!day0, , drop = FALSE])
axis <- center1 - center0
axis_length <- sqrt(sum(axis^2))
if (!is.finite(axis_length) || axis_length == 0) {
  stop("Day 0 is not separated from the other days on the Monocle 3 UMAP. See umap_day.png.")
}
projection <- as.numeric(umap %*% (axis / axis_length))
day0_upper <- stats::quantile(projection[day0], 0.9)
other_lower <- stats::quantile(projection[!day0], 0.1)
if (day0_upper >= other_lower) {
  stop(
    "Day 0 is not at one end of the Monocle 3 UMAP ",
    "(90th percentile of Day 0 = ", day0_upper,
    ", 10th percentile of other days = ", other_lower,
    "). See umap_day.png. Roots were not assigned."
  )
}

warning_log <- character()
withCallingHandlers(
  {
    cds <- monocle3::cluster_cells(cds)
    cds <- monocle3::learn_graph(cds)
    root_cells <- data$cell_id[day0]
    cds <- monocle3::order_cells(cds, root_cells = root_cells)
  },
  warning = function(condition) {
    warning_log <<- c(warning_log, conditionMessage(condition))
    invokeRestart("muffleWarning")
  }
)
pseudotime <- monocle3::pseudotime(cds)
oriented <- orient_pseudotime(
  as.numeric(pseudotime),
  gene_column(data, "TUBB1"),
  gene_column(data, "HMGA1")
)
pseudotime_path <- file.path(output_dir, "pseudotime.csv")
utils::write.csv(
  data.frame(cell_id = data$cell_id, pseudotime = oriented$pseudotime),
  pseudotime_path,
  row.names = FALSE
)
umap_pseudotime_path <- file.path(output_dir, "umap_pseudotime.csv")
utils::write.csv(
  data.frame(
    cell_id = data$cell_id,
    UMAP1 = umap[, 1],
    UMAP2 = umap[, 2],
    pseudotime = oriented$pseudotime
  ),
  umap_pseudotime_path,
  row.names = FALSE
)
run_python(c(
  plot_script, "embedding",
  "--coords", umap_pseudotime_path,
  "--output", file.path(output_dir, "umap_pseudotime.png"),
  "--x-column", "UMAP1",
  "--y-column", "UMAP2",
  "--x-label", "UMAP 1",
  "--y-label", "UMAP 2",
  "--color", "pseudotime",
  "--title", "Pseudotime",
  "--flip-x", "immature-left"
))
run_python(c(
  plot_script, "kinetics",
  "--pseudotime", pseudotime_path,
  "--output", file.path(output_dir, "kinetics.png"),
  "--method-name", "Monocle 3 pseudotime"
))

saveRDS(cds, file.path(output_dir, "cds.rds"))
clusters <- as.character(monocle3::clusters(cds))
partitions <- as.character(monocle3::partitions(cds))
raw_pseudotime <- as.numeric(pseudotime)
utils::write.csv(
  data.frame(
    cell_id = data$cell_id,
    day = data$day,
    cluster = clusters,
    partition = partitions,
    pseudotime_raw = raw_pseudotime,
    pseudotime_oriented = oriented$pseudotime,
    UMAP1 = umap[, 1],
    UMAP2 = umap[, 2]
  ),
  file.path(output_dir, "cell_annotations.csv"),
  row.names = FALSE
)

save_plot_cells <- function(color_by, group_by, label_groups, filename) {
  figure <- monocle3::plot_cells(
    cds,
    color_cells_by = color_by,
    group_cells_by = group_by,
    show_trajectory_graph = TRUE,
    label_cell_groups = label_groups
  )
  ggplot2::ggsave(
    file.path(output_dir, filename),
    figure,
    width = 7,
    height = 6,
    dpi = 300
  )
}
save_plot_cells("day", "cluster", FALSE, "plot_cells_day.png")
save_plot_cells("partition", "partition", TRUE, "plot_cells_partition.png")
save_plot_cells("pseudotime", "cluster", FALSE, "plot_cells_pseudotime.png")

graph_lines <- character()
graphs <- monocle3::principal_graph(cds)
for (graph_name in names(graphs)) {
  graph <- graphs[[graph_name]]
  girth_value <- igraph::girth(graph)
  if (is.list(girth_value)) {
    girth_value <- girth_value$girth
  }
  graph_lines <- c(
    graph_lines,
    paste0(
      "graph ", graph_name,
      " vertices=", igraph::vcount(graph),
      " edges=", igraph::ecount(graph),
      " has_cycle=", is.finite(girth_value)
    )
  )
}
partition_counts <- as.data.frame(table(partition = partitions, day = data$day))
partition_lines <- paste(
  "partition_count",
  partition_counts$partition,
  partition_counts$day,
  partition_counts$Freq
)
split_at <- (mean(umap[day0, 1]) + mean(umap[!day0, 1])) / 2
day0_on_high_umap1 <- mean(umap[day0, 1]) > mean(umap[!day0, 1])
other_side <- if (day0_on_high_umap1) umap[, 1] < split_at else umap[, 1] > split_at
low_pseudotime <- is.finite(raw_pseudotime) & raw_pseudotime < 0.5

log_lines <- c(
  paste("monocle3", as.character(utils::packageVersion("monocle3"))),
  paste("R", paste(R.version$major, R.version$minor, sep = ".")),
  "norm_method: none",
  "scaling: TRUE",
  "num_dim: 50",
  "use_genes: all",
  "size_factors: 1 (no second size-factor normalization)",
  "roots: Day0 cells",
  paste("n_root_cells:", sum(day0)),
  paste("n_finite_pseudotime:", sum(is.finite(oriented$pseudotime))),
  paste("flipped:", oriented$flipped),
  paste("correlation_with_TUBB1_minus_HMGA1:", oriented$correlation),
  paste("day0_projection_q90:", day0_upper),
  paste("other_projection_q10:", other_lower),
  "preprocess_cds internal set.seed: 2016",
  "reduce_dimension internal set.seed: 2016",
  "cluster_cells random_seed: 42 (function default)",
  "learn_graph use_partition: TRUE (function default)",
  "learn_graph close_loop: TRUE (function default)",
  "plot_cells norm_method: log (function default; no genes were colored)",
  paste("n_partitions:", length(unique(partitions))),
  paste("n_clusters:", length(unique(clusters))),
  paste("n_raw_na:", sum(is.na(raw_pseudotime))),
  paste("n_raw_infinite:", sum(is.infinite(raw_pseudotime))),
  paste("n_raw_zero:", sum(raw_pseudotime == 0, na.rm = TRUE)),
  paste("umap1_split:", split_at),
  paste("day0_on_high_umap1:", day0_on_high_umap1),
  paste("n_day0_on_other_side:", sum(day0 & other_side)),
  paste("n_nonday0_other_side_pseudotime_below_0.5:", sum(!day0 & other_side & low_pseudotime)),
  graph_lines,
  partition_lines,
  if (length(warning_log) == 0) "warnings: none" else paste("warning:", warning_log)
)
writeLines(log_lines, file.path(output_dir, "run_log.txt"))
message("Wrote ", file.path(output_dir, "run_log.txt"))
