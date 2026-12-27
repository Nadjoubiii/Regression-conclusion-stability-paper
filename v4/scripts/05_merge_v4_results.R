#!/usr/bin/env Rscript
# ==============================================================================
# v4/scripts/05_merge_v4_results.R
# Merge per-scenario v4 bootstrap, mixed, and convergence CSV files cleanly.
# ==============================================================================

parse_args <- function(args) {
  out <- list(dir = "v4/results", boot_reps = "2000", mixed_reps = "1000")
  i <- 1L
  while (i <= length(args)) {
    if (args[i] == "--dir" && i < length(args)) { out$dir <- args[i + 1L]; i <- i + 2L }
    else if (args[i] == "--boot-reps" && i < length(args)) { out$boot_reps <- args[i + 1L]; i <- i + 2L }
    else if (args[i] == "--mixed-reps" && i < length(args)) { out$mixed_reps <- args[i + 1L]; i <- i + 2L }
    else i <- i + 1L
  }
  out
}

cfg <- parse_args(commandArgs(trailingOnly = TRUE))

merge_pattern <- function(dir_path, pattern, out_name) {
  files <- sort(list.files(dir_path, pattern = pattern, full.names = TRUE, recursive = TRUE))
  files <- files[!grepl("_all_", basename(files))]
  if (length(files) == 0L) {
    message("No files matching ", pattern)
    return(invisible(NULL))
  }
  combined <- do.call(rbind, lapply(files, read.csv, stringsAsFactors = FALSE))
  out_path <- file.path(dir_path, out_name)
  write.csv(combined, out_path, row.names = FALSE)
  message(sprintf("Merged %d files (%d rows) -> %s", length(files), nrow(combined), out_path))
}

merge_pattern(cfg$dir, "^v4_boot_s[0-9]+.*_mc[0-9]+\\.csv$", sprintf("v4_boot_all_mc%s.csv", cfg$boot_reps))
merge_pattern(cfg$dir, "^v4_boot_conv_s[0-9]+.*_mc[0-9]+\\.csv$", sprintf("v4_boot_conv_all_mc%s.csv", cfg$boot_reps))
merge_pattern(cfg$dir, "^v4_mixed_s[0-9]+.*_mc[0-9]+\\.csv$", sprintf("v4_mixed_all_mc%s.csv", cfg$mixed_reps))
merge_pattern(cfg$dir, "^v4_mixed_conv_s[0-9]+.*_mc[0-9]+\\.csv$", sprintf("v4_mixed_conv_all_mc%s.csv", cfg$mixed_reps))
