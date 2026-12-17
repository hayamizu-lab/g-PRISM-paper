# Read the comparison HDF5 written by export_imMKCL_for_comparison.py.
# Expression stays log2(x+1). This file does not transform it.

script_path <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) != 1) {
    stop("Could not locate the running script. Run it with Rscript.")
  }
  normalizePath(sub("^--file=", "", file_arg))
}

# Method scripts live in a subdirectory of trajectory_comparison.
comparison_dir <- function() {
  dirname(dirname(script_path()))
}

read_comparison_h5 <- function(path) {
  if (!file.exists(path)) {
    stop("Comparison HDF5 not found: ", path)
  }
  if (!requireNamespace("rhdf5", quietly = TRUE)) {
    stop("Package rhdf5 is not installed.")
  }
  decode <- function(values) {
    if (is.character(values)) {
      return(values)
    }
    vapply(values, function(item) {
      if (is.raw(item)) rawToChar(item) else as.character(item)
    }, character(1))
  }
  expression <- rhdf5::h5read(path, "expression")
  attributes <- rhdf5::h5readAttributes(path, "/")
  n_cells <- as.integer(attributes[["n_cells"]])
  n_genes <- as.integer(attributes[["n_genes"]])
  # rhdf5 converts between HDF5 row-major layout and R column-major layout.
  # Keep cells in rows, whichever orientation comes back.
  if (nrow(expression) == n_genes && ncol(expression) == n_cells) {
    expression <- t(expression)
  }
  if (nrow(expression) != n_cells || ncol(expression) != n_genes) {
    stop(
      "Expression dimensions ", nrow(expression), " x ", ncol(expression),
      " do not match ", n_cells, " x ", n_genes, "."
    )
  }
  cell_id <- decode(rhdf5::h5read(path, "cell_id"))
  gene_symbol <- decode(rhdf5::h5read(path, "gene_symbol"))
  day <- decode(rhdf5::h5read(path, "day"))
  if (length(cell_id) != n_cells || length(day) != n_cells) {
    stop("cell_id or day length does not match n_cells.")
  }
  if (length(gene_symbol) != n_genes) {
    stop("gene_symbol length does not match n_genes.")
  }
  pc1 <- as.numeric(rhdf5::h5read(path, "pc1"))
  pc_scores <- rhdf5::h5read(path, "pc_scores")
  if (nrow(pc_scores) == 2 && ncol(pc_scores) == n_cells) {
    pc_scores <- t(pc_scores)
  }
  if (nrow(pc_scores) != n_cells || ncol(pc_scores) != 2) {
    stop("pc_scores must be n_cells x 2.")
  }
  colnames(pc_scores) <- c("PC1", "PC2")
  list(
    expression = expression,
    cell_id = cell_id,
    gene_symbol = gene_symbol,
    day = day,
    pc1 = pc1,
    pc_scores = pc_scores
  )
}

gene_column <- function(data, gene) {
  hit <- which(data$gene_symbol == gene)
  if (length(hit) != 1) {
    stop(gene, " matched ", length(hit), " columns; expected exactly one.")
  }
  as.numeric(data$expression[, hit])
}

# Same rule as gprism.core.tab1.pc1_direction.infer_pc1_flip:
# flip when correlation with (TUBB1 - HMGA1) is negative, so maturation
# increases along the positive axis.
orient_pseudotime <- function(pseudotime, tubb1, hmga1) {
  ok <- is.finite(pseudotime) & is.finite(tubb1) & is.finite(hmga1)
  if (sum(ok) < 3) {
    stop("Too few finite cells to orient pseudotime.")
  }
  correlation <- stats::cor(pseudotime[ok], tubb1[ok] - hmga1[ok])
  flipped <- is.finite(correlation) && correlation < 0
  if (flipped) {
    pseudotime <- -pseudotime
  }
  list(pseudotime = pseudotime, flipped = flipped, correlation = correlation)
}

python_executable <- function() {
  env_py <- Sys.getenv("GPRISM_PYTHON", unset = "")
  if (nzchar(env_py)) {
    return(env_py)
  }
  py3 <- Sys.which("python3")
  if (nzchar(py3)) {
    return(py3)
  }
  py <- Sys.which("python")
  if (nzchar(py)) {
    return(py)
  }
  stop("Python executable not found on PATH (activate your Python environment or set GPRISM_PYTHON).")
}

run_python <- function(args) {
  python <- python_executable()
  if (!file.exists(python)) {
    stop("Python not found: ", python)
  }
  # system2 passes arguments through a shell, so spaces must be quoted.
  status <- system2(python, shQuote(args))
  if (!identical(status, 0L)) {
    stop("Python plotting failed: ", paste(args, collapse = " "))
  }
}
