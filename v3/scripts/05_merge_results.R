# ==============================================================================
# v3/scripts/05_merge_results.R
# Merge per-scenario v3 bootstrap and mixed-benchmark CSV files cleanly.
# ==============================================================================

parse_args <- function(args) {
  out <- list(dir = "v3/results", reps = "500")
  i <- 1L
  while (i <= length(args)) {
    if (args[i] == "--dir" && i < length(args)) {
      out$dir <- args[i + 1L]
      i <- i + 2L
    } else if (args[i] == "--reps" && i < length(args)) {
      out$reps <- args[i + 1L]
      i <- i + 2L
    } else {
      i <- i + 1L
    }
  }
  out
}

cfg <- parse_args(commandArgs(trailingOnly = TRUE))

merge_pattern <- function(dir_path, pattern, out_name) {
  files <- sort(list.files(dir_path, pattern = pattern, full.names = TRUE))
  files <- files[!grepl("_all_", basename(files))]
  if (length(files) == 0L) {
    message("No files matching ", pattern, " in ", dir_path)
    return(invisible(NULL))
  }
  combined <- do.call(rbind, lapply(files, read.csv, stringsAsFactors = FALSE))
  out_path <- file.path(dir_path, out_name)
  write.csv(combined, out_path, row.names = FALSE)
  message(sprintf("Merged %d files (%d rows) -> %s", length(files), nrow(combined), out_path))
  invisible(out_path)
}

merge_pattern(cfg$dir, "^v3_bootstrap_s.*\\.csv$", sprintf("v3_bootstrap_all_mc%s.csv", cfg$reps))
merge_pattern(cfg$dir, "^v3_mixed_s.*\\.csv$", sprintf("v3_mixed_all_mc%s.csv", cfg$reps))
