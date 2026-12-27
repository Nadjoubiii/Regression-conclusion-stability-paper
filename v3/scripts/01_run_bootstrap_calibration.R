#!/usr/bin/env Rscript
# ==============================================================================
# v3/scripts/01_run_bootstrap_calibration.R
# 500-replication simulation evaluating the Two-Stage Audit and Simultaneous
# HC3 Rademacher Multiplier Bootstrap across all 8 scenarios (S1-S8).
#
# Usage:
#   Rscript v3/scripts/01_run_bootstrap_calibration.R --scenario S1 --reps 500 --cores 4
# ==============================================================================

suppressPackageStartupMessages(library(parallel))
source("v3/R/simulation_engine.R")

parse_args <- function(args) {
  opts <- list(scenario = "ALL", reps = 500L, n_boot = 400L, cores = 0L, out_dir = file.path("v3", "results"))
  i <- 1L
  while (i <= length(args)) {
    if (args[i] == "--scenario" && i < length(args)) { opts$scenario <- toupper(args[i + 1L]); i <- i + 2L }
    else if (args[i] == "--reps" && i < length(args)) { opts$reps <- as.integer(args[i + 1L]); i <- i + 2L }
    else if (args[i] == "--n-boot" && i < length(args)) { opts$n_boot <- as.integer(args[i + 1L]); i <- i + 2L }
    else if (args[i] == "--cores" && i < length(args)) { opts$cores <- as.integer(args[i + 1L]); i <- i + 2L }
    else if (args[i] == "--out-dir" && i < length(args)) { opts$out_dir <- args[i + 1L]; i <- i + 2L }
    else stop("Unknown argument: ", args[i])
  }
  opts
}

opts <- parse_args(commandArgs(trailingOnly = TRUE))
all_scenarios <- c("S1", "S2", "S3", "S4", "S5", "S6", "S7", "S8")
selected <- if (opts$scenario == "ALL") all_scenarios else opts$scenario
stopifnot(all(selected %in% all_scenarios))

dir.create(opts$out_dir, recursive = TRUE, showWarnings = FALSE)
base_seed <- 20270101L

grid_p2 <- expand.grid(
  p = 2L,
  rho = 0.2,
  G = c(2L, 3L, 5L, 15L),
  total_n = c(300L, 3000L, 30000L),
  pattern = c("balanced", "strong"),
  stringsAsFactors = FALSE
)

grid_p5 <- expand.grid(
  p = 5L,
  rho = c(0.2, 0.7),
  G = c(3L, 15L),
  total_n = c(300L, 3000L),
  pattern = c("balanced", "strong"),
  stringsAsFactors = FALSE
)

base_grid <- rbind(grid_p2, grid_p5)
base_grid$setting_id <- seq_len(nrow(base_grid))

run_grid <- do.call(rbind, lapply(selected, function(sc) {
  data.frame(scenario_id = sc, scenario_index = match(sc, all_scenarios),
             base_grid, stringsAsFactors = FALSE)
}))
run_grid <- run_grid[order(-run_grid$total_n, -run_grid$G, -run_grid$p), ]
rownames(run_grid) <- NULL

n_cores <- if (opts$cores <= 0L) max(1L, detectCores(logical = TRUE) - 1L) else opts$cores
n_cores <- max(1L, min(n_cores, nrow(run_grid)))

cat(sprintf("v3 Bootstrap Calibration: scenarios=%s | cells=%d | reps=%d | n_boot=%d | cores=%d\n",
            paste(selected, collapse = ","), nrow(run_grid), opts$reps, opts$n_boot, n_cores))
flush.console()

worker <- function(i) {
  r <- run_grid[i, ]
  run_v3_cell(
    scenario_id = r$scenario_id, G = r$G, total_n = r$total_n, pattern = r$pattern,
    p = r$p, rho = r$rho, reps = opts$reps,
    run_bootstrap = TRUE, n_boot = opts$n_boot, fit_mixed = FALSE,
    alloc_seed = base_seed + r$setting_id,
    rep_seed = base_seed + 10000L * r$scenario_index + r$setting_id
  )
}

t0 <- Sys.time()
if (n_cores == 1L) {
  rows <- lapply(seq_len(nrow(run_grid)), worker)
} else if (.Platform$OS.type == "unix") {
  rows <- mclapply(seq_len(nrow(run_grid)), worker, mc.cores = n_cores, mc.preschedule = FALSE)
} else {
  cl <- makeCluster(n_cores)
  on.exit(stopCluster(cl), add = TRUE)
  clusterExport(cl, varlist = c("run_grid", "opts", "base_seed"), envir = environment())
  invisible(clusterEvalQ(cl, source("v3/R/simulation_engine.R")))
  rows <- parLapplyLB(cl, seq_len(nrow(run_grid)), worker)
}

rows <- rows[!vapply(rows, is.null, logical(1))]
res <- do.call(rbind, rows)
res <- res[order(match(res$scenario_id, all_scenarios), res$p, res$rho, res$pattern, res$G, res$total_n), ]

for (sc in selected) {
  sub <- res[res$scenario_id == sc, ]
  out_file <- file.path(opts$out_dir, sprintf("v3_bootstrap_%s_mc%d.csv", tolower(sc), opts$reps))
  write.csv(sub, out_file, row.names = FALSE)
  cat(sprintf("Wrote %d rows -> %s\n", nrow(sub), out_file))
}
if (opts$scenario == "ALL") {
  write.csv(res, file.path(opts$out_dir, sprintf("v3_bootstrap_all_mc%d.csv", opts$reps)), row.names = FALSE)
}
cat(sprintf("Done in %.2f minutes.\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
