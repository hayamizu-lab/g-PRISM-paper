# Fit open principal curves in the g-PRISM PC1-PC100 score space.
# The plotted curve is the first two coordinates of that 100-dimensional curve.
# thresh, stretch, and the default start match the 20-dimensional run.
# Both smoothers use maxit 100. Each fit is stopped after 30 minutes of wall-clock time.
# The scores are not scaled again. periodic_lowess is not used.

n_components <- 100L
maxit <- 100L
time_limit_seconds <- 1800
thresh <- 0.001
stretch <- 2

source(file.path(dirname(dirname(normalizePath(
  sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
))), "read_h5.R"))

root <- comparison_dir()
output_dir <- file.path(root, "output", paste0("princurve", n_components, "d"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
h5_path <- file.path(root, "data", "imMKCL_comparison.h5")
scores_path <- file.path(output_dir, paste0("pc_scores_", n_components, ".csv"))
log_path <- file.path(output_dir, "run_log.txt")
score_columns <- paste0("PC", seq_len(n_components))

format_epoch <- function(epoch) {
  format(
    as.POSIXct(epoch, origin = "1970-01-01", tz = Sys.timezone()),
    "%Y-%m-%d %H:%M:%S %Z"
  )
}

process_is_running <- function(pid) {
  stat <- suppressWarnings(system2(
    "ps",
    c("-o", "stat=", "-p", as.character(pid)),
    stdout = TRUE,
    stderr = FALSE
  ))
  if (!length(stat) || !nzchar(trimws(stat[[1]]))) {
    return(FALSE)
  }
  !startsWith(trimws(stat[[1]]), "Z")
}

read_status_file <- function(path) {
  if (!file.exists(path)) {
    return(NULL)
  }
  lines <- readLines(path, warn = FALSE)
  values <- list()
  for (line in lines) {
    # strsplit drops a trailing empty field, so "error=" would lose its value.
    if (!grepl("=", line, fixed = TRUE)) {
      next
    }
    key <- sub("=.*", "", line)
    values[[key]] <- sub("^[^=]*=", "", line)
  }
  values
}

completed_iterations <- function(trace_lines) {
  hits <- grep("^Iteration [0-9]+", trace_lines, value = TRUE)
  if (!length(hits)) {
    if (any(startsWith(trace_lines, "Starting curve"))) {
      return("0")
    }
    return("unknown")
  }
  sub("^Iteration ([0-9]+).*", "\\1", hits[[length(hits)]])
}

write_curve_outputs <- function(fit, oriented, data, scores, smoother) {
  # Points are the input PC1-PC2 scores. The curve is the first two
  # coordinates of the high-dimensional curve, ordered along pseudotime.
  utils::write.csv(
    data.frame(cell_id = data$cell_id, pseudotime = oriented$pseudotime),
    file.path(output_dir, paste0(smoother, "_pseudotime.csv")),
    row.names = FALSE
  )
  order_along <- order(oriented$pseudotime)
  utils::write.csv(
    data.frame(
      PC1 = fit$s[order_along, 1],
      PC2 = fit$s[order_along, 2]
    ),
    file.path(output_dir, paste0(smoother, "_curve.csv")),
    row.names = FALSE
  )
  utils::write.csv(
    data.frame(
      cell_id = data$cell_id,
      PC1 = scores[, 1],
      PC2 = scores[, 2],
      pseudotime = oriented$pseudotime
    ),
    file.path(output_dir, paste0(smoother, "_scores.csv")),
    row.names = FALSE
  )
}

run_fit_child <- function(smoother) {
  if (!smoother %in% c("smooth_spline", "lowess")) {
    stop("Unknown smoother: ", smoother)
  }
  version <- as.character(utils::packageVersion("princurve"))
  if (!identical(version, "2.1.6")) {
    stop("princurve ", version, " is loaded; this run requires 2.1.6.")
  }
  pid_path <- file.path(output_dir, paste0(smoother, "_child.pid"))
  start_path <- file.path(output_dir, paste0(smoother, "_fit_started.txt"))
  result_path <- file.path(output_dir, paste0(smoother, "_fit_result.txt"))
  trace_path <- file.path(output_dir, paste0(smoother, "_trace.txt"))
  writeLines(as.character(Sys.getpid()), pid_path)

  data <- read_comparison_h5(h5_path)
  tubb1 <- gene_column(data, "TUBB1")
  hmga1 <- gene_column(data, "HMGA1")
  if (!file.exists(scores_path)) {
    stop("PC scores not found: ", scores_path)
  }
  score_table <- utils::read.csv(scores_path, check.names = FALSE)
  if (!all(as.character(score_table$cell_id) == data$cell_id)) {
    stop("PC score cell ids are not in the shared HDF5 order.")
  }
  if (!all(score_columns %in% names(score_table))) {
    stop("Score CSV does not contain PC1 through PC", n_components, ".")
  }
  scores <- as.matrix(score_table[, score_columns])
  storage.mode(scores) <- "double"

  trace_con <- file(trace_path, open = "wt")
  assign("trace_con", trace_con, envir = .GlobalEnv)
  sink(trace_con, type = "output", split = FALSE)
  on.exit({
    while (sink.number(type = "output") > 0) {
      sink(type = "output")
    }
    try(close(trace_con), silent = TRUE)
  }, add = TRUE)
  invisible(trace(
    "cat",
    where = baseenv(),
    print = FALSE,
    exit = quote(flush(get("trace_con", envir = .GlobalEnv)))
  ))

  # The parent starts the 30-minute clock from this timestamp.
  writeLines(sprintf("%.3f", as.numeric(Sys.time())), start_path)
  fit <- tryCatch(
    princurve::principal_curve(
      scores,
      smoother = smoother,
      thresh = thresh,
      maxit = maxit,
      stretch = stretch,
      trace = TRUE
    ),
    error = function(e) e
  )
  end_epoch <- as.numeric(Sys.time())

  correlation <- NA_real_
  flipped <- NA
  error_text <- ""
  converged <- FALSE
  n_iterations <- NA_integer_
  if (inherits(fit, "error")) {
    error_text <- conditionMessage(fit)
  } else {
    converged <- isTRUE(fit$converged)
    n_iterations <- as.integer(fit$num_iterations)
    oriented <- orient_pseudotime(fit$lambda, tubb1, hmga1)
    correlation <- oriented$correlation
    flipped <- oriented$flipped
    # GUARD: an unfinished curve is recorded, but its figures are not written.
    if (converged) {
      wrote <- tryCatch(
        {
          write_curve_outputs(fit, oriented, data, scores, smoother)
          TRUE
        },
        error = function(e) {
          error_text <<- conditionMessage(e)
          FALSE
        }
      )
      if (!wrote) {
        converged <- FALSE
      }
    }
  }
  result_tmp <- paste0(result_path, ".tmp")
  writeLines(
    c(
      paste0("end_epoch=", sprintf("%.3f", end_epoch)),
      paste0("converged=", converged),
      paste0("num_iterations=", n_iterations),
      paste0("correlation=", sprintf("%.15g", correlation)),
      paste0("flipped=", flipped),
      paste0("error=", error_text)
    ),
    result_tmp
  )
  if (!file.rename(result_tmp, result_path)) {
    stop("Could not write ", result_path)
  }
}

monitor_fit <- function(smoother) {
  pid_path <- file.path(output_dir, paste0(smoother, "_child.pid"))
  start_path <- file.path(output_dir, paste0(smoother, "_fit_started.txt"))
  result_path <- file.path(output_dir, paste0(smoother, "_fit_result.txt"))
  trace_path <- file.path(output_dir, paste0(smoother, "_trace.txt"))
  stdout_path <- file.path(output_dir, paste0(smoother, "_child_stdout.txt"))
  stderr_path <- file.path(output_dir, paste0(smoother, "_child_stderr.txt"))
  unlink(c(pid_path, start_path, result_path, trace_path, stdout_path, stderr_path))

  rscript <- file.path(R.home("bin"), "Rscript")
  system2(
    rscript,
    c(script_path(), "fit", smoother),
    stdout = stdout_path,
    stderr = stderr_path,
    wait = FALSE
  )

  pid <- NULL
  startup_deadline <- Sys.time() + 180
  repeat {
    raw_pid <- if (file.exists(pid_path)) readLines(pid_path, warn = FALSE) else character()
    if (length(raw_pid) == 1 && grepl("^[0-9]+$", raw_pid[[1]])) {
      pid <- as.integer(raw_pid[[1]])
      break
    }
    if (Sys.time() > startup_deadline) {
      # GUARD: the fitter never reported its process id -> do not start the clock.
      return(list(
        start_epoch = NA_real_,
        end_epoch = as.numeric(Sys.time()),
        timed_out = FALSE,
        failed_to_start = TRUE,
        result = NULL,
        trace_lines = character(),
        stderr_lines = if (file.exists(stderr_path)) {
          readLines(stderr_path, warn = FALSE)
        } else {
          character()
        }
      ))
    }
    Sys.sleep(0.2)
  }

  start_deadline <- Sys.time() + 600
  start_epoch <- NA_real_
  repeat {
    if (file.exists(start_path)) {
      start_epoch <- as.numeric(readLines(start_path, warn = FALSE)[[1]])
      break
    }
    if (!process_is_running(pid)) {
      break
    }
    if (Sys.time() > start_deadline) {
      # GUARD: scores never finished loading -> stop this fit and keep the log.
      tools::pskill(pid, tools::SIGKILL)
      return(list(
        start_epoch = NA_real_,
        end_epoch = as.numeric(Sys.time()),
        timed_out = FALSE,
        failed_to_start = TRUE,
        result = NULL,
        trace_lines = character(),
        stderr_lines = if (file.exists(stderr_path)) readLines(stderr_path, warn = FALSE) else character()
      ))
    }
    Sys.sleep(0.2)
  }

  timed_out <- FALSE
  if (is.finite(start_epoch)) {
    repeat {
      if (file.exists(result_path)) {
        break
      }
      if (!process_is_running(pid)) {
        break
      }
      elapsed <- as.numeric(Sys.time()) - start_epoch
      # GUARD: 30 minutes of wall-clock time -> kill this fit only.
      if (elapsed >= time_limit_seconds) {
        tools::pskill(pid, tools::SIGKILL)
        timed_out <- TRUE
        Sys.sleep(0.5)
        break
      }
      Sys.sleep(0.5)
    }
  }
  if (!timed_out && process_is_running(pid)) {
    grace_deadline <- Sys.time() + 600
    repeat {
      if (!process_is_running(pid) || Sys.time() > grace_deadline) {
        break
      }
      Sys.sleep(0.2)
    }
  }
  end_epoch <- as.numeric(Sys.time())
  result <- read_status_file(result_path)
  if (!is.null(result) && nzchar(result[["end_epoch"]])) {
    end_epoch <- as.numeric(result[["end_epoch"]])
  }
  trace_lines <- if (file.exists(trace_path)) readLines(trace_path, warn = FALSE) else character()
  stderr_lines <- if (file.exists(stderr_path)) readLines(stderr_path, warn = FALSE) else character()
  list(
    start_epoch = start_epoch,
    end_epoch = end_epoch,
    timed_out = timed_out,
    failed_to_start = FALSE,
    result = result,
    trace_lines = trace_lines,
    stderr_lines = stderr_lines
  )
}

remove_fit_scratch <- function(smoother) {
  unlink(file.path(output_dir, paste0(
    smoother,
    c(
      "_child.pid",
      "_fit_started.txt",
      "_fit_result.txt",
      "_fit_result.txt.tmp",
      "_trace.txt",
      "_child_stdout.txt",
      "_child_stderr.txt"
    )
  )))
}

cli <- commandArgs(trailingOnly = TRUE)
if (length(cli) >= 1 && identical(cli[[1]], "fit")) {
  if (length(cli) != 2) {
    stop("Usage: Rscript run_princurve_100d.R fit smooth_spline|lowess")
  }
  run_fit_child(cli[[2]])
  quit(save = "no", status = 0)
}

version <- as.character(utils::packageVersion("princurve"))
if (!identical(version, "2.1.6")) {
  stop("princurve ", version, " is loaded; this run requires 2.1.6.")
}
if (!file.exists(scores_path)) {
  stop("PC scores not found: ", scores_path)
}

log_lines <- c(
  paste("princurve", version),
  paste("dimensions:", n_components),
  paste("input: g-PRISM PC1-PC", n_components, " scores, not scaled again", sep = ""),
  paste(
    "plotted curve: PC1 and PC2 coordinates of the ",
    n_components,
    "-dimensional curve",
    sep = ""
  ),
  "start: package default (first principal component of the score matrix)",
  paste("thresh:", thresh),
  paste("stretch:", stretch),
  paste("maxit:", maxit),
  paste("time_limit_seconds:", time_limit_seconds),
  "time_limit: 30 minutes wall clock per curve fit",
  "smoothers: smooth_spline, lowess",
  "periodic_lowess: not used (closed curve)"
)
alignment_path <- file.path(output_dir, "pca_alignment.txt")
if (file.exists(alignment_path)) {
  log_lines <- c(log_lines, readLines(alignment_path, warn = FALSE))
}
writeLines(log_lines, log_path)

# A 30-minute timeout at 50 dimensions means the same smoother is not tried at 100.
# maxit without convergence at 50 dimensions does not skip the 100-dimensional fit.
fifty_d_log <- file.path(root, "output", "princurve50d", "run_log.txt")
timed_out_at_50d <- function(smoother) {
  if (!file.exists(fifty_d_log)) {
    stop("50-dimensional run log not found: ", fifty_d_log)
  }
  lines <- readLines(fifty_d_log, warn = FALSE)
  reason_lines <- grep(paste0("^", smoother, " stop_reason: "), lines, value = TRUE)
  if (!length(reason_lines)) {
    stop(
      "50-dimensional ", smoother,
      " has no stop_reason yet, so the 100-dimensional fit was not started."
    )
  }
  reason <- sub(paste0("^", smoother, " stop_reason: "), "", reason_lines[[length(reason_lines)]])
  identical(reason, "exceeded_30m_timeout")
}

# A parent crash after a converged fit must not recompute that curve.
reuse_finished_fit <- function(smoother) {
  result <- read_status_file(file.path(output_dir, paste0(smoother, "_fit_result.txt")))
  needed <- file.path(
    output_dir,
    paste0(
      smoother,
      c("_pseudotime.csv", "_curve.csv", "_scores.csv", "_trace.txt", "_fit_started.txt")
    )
  )
  if (is.null(result) || !identical(result[["converged"]], "TRUE") || !all(file.exists(needed))) {
    return(NULL)
  }
  list(
    start_epoch = as.numeric(readLines(needed[[5]], warn = FALSE)[[1]]),
    end_epoch = as.numeric(result[["end_epoch"]]),
    timed_out = FALSE,
    failed_to_start = FALSE,
    result = result,
    trace_lines = readLines(file.path(output_dir, paste0(smoother, "_trace.txt")), warn = FALSE),
    stderr_lines = character()
  )
}

for (smoother in c("smooth_spline", "lowess")) {
  if (timed_out_at_50d(smoother)) {
    message(
      "Skipping ", smoother,
      " in 100 dimensions because the 50-dimensional fit exceeded 30 minutes"
    )
    log_lines <- c(
      log_lines,
      paste(
        smoother,
        "skipped: 50-dimensional", smoother, "exceeded 30 minutes, so this fit was not run"
      ),
      paste(smoother, "start: not run"),
      paste(smoother, "end: not run"),
      paste(smoother, "elapsed_seconds: not run"),
      paste(smoother, "maxit:", maxit),
      paste(smoother, "converged: FALSE"),
      paste(smoother, "num_iterations: not run"),
      paste(smoother, "stop_reason: not run"),
      paste(smoother, "correlation_with_TUBB1_minus_HMGA1: not computed"),
      paste(smoother, "flipped: not computed")
    )
    writeLines(log_lines, log_path)
    next
  }
  outcome <- reuse_finished_fit(smoother)
  if (is.null(outcome)) {
    message("Starting ", smoother, " in ", n_components, " dimensions")
    outcome <- monitor_fit(smoother)
  } else {
    message("Keeping the finished ", smoother, " fit and not recomputing it")
  }
  trace_keep <- grep(
    "^(Starting curve|Iteration )",
    outcome$trace_lines,
    value = TRUE
  )
  result <- outcome$result
  converged <- FALSE
  n_iterations <- completed_iterations(trace_keep)
  correlation_text <- "not computed"
  flipped_text <- "not computed"
  stop_reason <- "fit process exited before principal_curve returned"
  if (isTRUE(outcome$failed_to_start)) {
    stop_reason <- "fit did not start"
  } else if (isTRUE(outcome$timed_out) && is.null(result)) {
    stop_reason <- "exceeded_30m_timeout"
  } else if (!is.null(result)) {
    converged <- identical(result[["converged"]], "TRUE")
    n_iterations <- result[["num_iterations"]]
    error_text <- result[["error"]]
    if (is.null(error_text)) {
      error_text <- ""
    }
    if (nzchar(error_text)) {
      stop_reason <- result[["error"]]
      converged <- FALSE
    } else if (converged) {
      stop_reason <- "converged"
    } else {
      stop_reason <- "maxit"
    }
    if (!identical(result[["correlation"]], "NA")) {
      correlation_text <- result[["correlation"]]
    }
    if (!identical(result[["flipped"]], "NA")) {
      flipped_text <- result[["flipped"]]
    }
  }
  # GUARD: a killed or unfinished fit is not recorded as converged.
  if (!identical(stop_reason, "converged")) {
    converged <- FALSE
  }
  elapsed_text <- "unknown"
  start_text <- "unknown"
  end_text <- "unknown"
  if (is.finite(outcome$start_epoch)) {
    start_text <- format_epoch(outcome$start_epoch)
  }
  if (is.finite(outcome$end_epoch)) {
    end_text <- format_epoch(outcome$end_epoch)
  }
  if (is.finite(outcome$start_epoch) && is.finite(outcome$end_epoch)) {
    elapsed_text <- sprintf("%.3f", outcome$end_epoch - outcome$start_epoch)
  }
  log_lines <- c(
    log_lines,
    paste(smoother, "start:", start_text),
    paste(smoother, "end:", end_text),
    paste(smoother, "elapsed_seconds:", elapsed_text),
    paste(smoother, "maxit:", maxit),
    paste(smoother, "trace:", trace_keep),
    paste(smoother, "converged:", converged),
    paste(smoother, "num_iterations:", n_iterations),
    paste(smoother, "stop_reason:", stop_reason),
    paste(smoother, "correlation_with_TUBB1_minus_HMGA1:", correlation_text),
    paste(smoother, "flipped:", flipped_text)
  )
  if (identical(stop_reason, "exceeded_30m_timeout")) {
    log_lines <- c(
      log_lines,
      paste(
        smoother,
        "num_iterations_note: last completed iteration printed before the fit was stopped"
      )
    )
  }
  if (!is.null(result) && !is.null(result[["error"]]) && nzchar(result[["error"]])) {
    log_lines <- c(log_lines, paste(smoother, "error:", result[["error"]]))
  }
  error_stderr <- grep("^Error", outcome$stderr_lines, value = TRUE)
  if (length(error_stderr)) {
    log_lines <- c(log_lines, paste(smoother, "stderr:", error_stderr))
  }
  writeLines(log_lines, log_path)

  if (converged) {
    pseudotime_path <- file.path(output_dir, paste0(smoother, "_pseudotime.csv"))
    if (!file.exists(pseudotime_path)) {
      log_lines <- c(
        log_lines,
        paste(smoother, "plot_error: pseudotime CSV is missing, so figures were not drawn")
      )
      writeLines(log_lines, log_path)
    } else {
      plot_script <- file.path(root, "plot_comparison.py")
      label <- paste0(n_components, "D")
      plot_error <- tryCatch(
        {
          run_python(c(
            plot_script, "kinetics",
            "--pseudotime", pseudotime_path,
            "--output", file.path(output_dir, paste0(smoother, "_kinetics.png")),
            "--method-name", paste0("Principal curve pseudotime (", smoother, ", ", label, ")")
          ))
          embedding_args <- c(
            plot_script, "embedding",
            "--coords", file.path(output_dir, paste0(smoother, "_scores.csv")),
            "--x-column", "PC1",
            "--y-column", "PC2",
            "--x-label", "PC 1",
            "--y-label", "PC 2",
            "--curve", file.path(output_dir, paste0(smoother, "_curve.csv")),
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
            "--title", paste0("Princurve (", smoother, ", ", label, ") pseudotime")
          ))
          ""
        },
        error = function(e) conditionMessage(e)
      )
      if (nzchar(plot_error)) {
        log_lines <- c(log_lines, paste(smoother, "plot_error:", plot_error))
        writeLines(log_lines, log_path)
      }
    }
  }
  remove_fit_scratch(smoother)
  message("Finished ", smoother, " (", stop_reason, ")")
}

writeLines(log_lines, log_path)
message("Wrote ", log_path)
