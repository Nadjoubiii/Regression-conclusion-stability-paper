#!/usr/bin/env Rscript
# Plan 1 main simulation grid (p = 2, rho = 0.2, 5 scenarios S1-S5, 140 settings/scenario).
# Supports scenario sharding for GitHub Actions and multi-core execution on Linux/Windows.
#
# Usage:
#   Rscript scripts/run_main_grid_v2.R --scenario S1 --reps 200 --cores 4
#   Rscript scripts/run_main_grid_v2.R --scenario ALL --reps 200 --cores 0

suppressPackageStartupMessages(library(parallel))
source("scripts/simulate_v2.R")

parse_cli <- function(args) {
  opts <- list(scenario = "ALL", reps = 200L, cores = 0L, out_dir = file.path("results", "v2"))
  i <- 1L
  while (i <= length(args)) {
    if (args[i] == "--scenario" && i < length(args)) {
      opts$scenario <- toupper(args[i + 1L]); i <- i + 2L
    } else if (args[i] == "--reps" && i < length(args)) {
      opts$reps <- as.integer(args[i + 1L]); i <- i + 2L
    } else if (args[i] == "--cores" && i < length(args)) {
      opts$cores <- as.integer(args[i + 1L]); i <- i + 2L
    } else if (args[i] == "--out-dir" && i < length(args)) {
      opts$out_dir <- args[i + 1L]; i <- i + 2L
    } else {
      stop("Unknown argument: ", args[i])
    }
  }
  opts
}

opts <- parse_cli(commandArgs(trailingOnly = TRUE))
all_scenarios <- c("S1", "S2", "S3", "S4", "S5")
selected_scenarios <- if (opts$scenario == "ALL") all_scenarios else opts$scenario
stopifnot(all(selected_scenarios %in% all_scenarios))

dir.create(opts$out_dir, recursive = TRUE, showWarnings = FALSE)

group_counts <- c(2L, 3L, 5L, 15L, 40L)
total_n_values <- c(100L, 300L, 1200L, 3000L, 6000L, 30000L, 200000L)
patterns <- c("balanced", "mild", "strong", "random")
base_seed <- 20261201L

base_grid <- expand.grid(
  G = group_counts,
  total_n = total_n_values,
  pattern = patterns,
  stringsAsFactors = FALSE
)
base_grid$setting_id <- seq_len(nrow(base_grid))

run_grid <- do.call(rbind, lapply(selected_scenarios, function(sc) {
  sc_idx <- match(sc, all_scenarios)
  data.frame(
    scenario_id = sc,
    scenario_index = sc_idx,
    base_grid,
    stringsAsFactors = FALSE
  )
}))

# Sort largest total_n first for optimal dynamic load balancing across workers.
run_grid <- run_grid[order(-run_grid$total_n, -run_grid$G, run_grid$scenario_index), ]
rownames(run_grid) <- NULL

n_cores <- if (opts$cores <= 0L) max(1L, detectCores(logical = TRUE) - 1L) else opts$cores
n_cores <- max(1L, min(n_cores, nrow(run_grid)))

cat(sprintf(
  "Main grid v2: scenarios=%s | cells=%d | reps=%d | cores=%d\n",
  paste(selected_scenarios, collapse = ","), nrow(run_grid), opts$reps, n_cores
))
flush.console()

worker_fn <- function(idx) {
  row <- run_grid[idx, ]
  run_setting_cell(
    scenario_id = row$scenario_id,
    G = row$G,
    total_n = row$total_n,
    pattern = row$pattern,
    p = 2L,
    rho = 0.2,
    reps = opts$reps,
    n_test_per_group = 250L,
    fit_mixed = FALSE,
    alloc_seed = base_seed + row$setting_id,
    rep_seed = base_seed + 10000L * row$scenario_index + row$setting_id
  )
}

t0 <- Sys.time()
if (n_cores == 1L) {
  rows <- lapply(seq_len(nrow(run_grid)), worker_fn)
} else if (.Platform$OS.type == "unix") {
  rows <- mclapply(seq_len(nrow(run_grid)), worker_fn, mc.cores = n_cores, mc.preschedule = FALSE)
} else {
  cl <- makeCluster(n_cores)
  on.exit(stopCluster(cl), add = TRUE)
  clusterExport(cl, varlist = c("run_grid", "opts", "base_seed"), envir = environment())
  clusterEvalQ(cl, source("scripts/simulate_v2.R"))
  rows <- parLapplyLB(cl, seq_len(nrow(run_grid)), worker_fn)
}

res <- do.call(rbind, rows)
res <- res[order(match(res$scenario_id, all_scenarios), res$G, res$total_n, res$pattern), ]

for (sc in selected_scenarios) {
  sub <- res[res$scenario_id == sc, ]
  out_file <- file.path(opts$out_dir, sprintf("main_grid_%s_mc%d.csv", tolower(sc), opts$reps))
  write.csv(sub, out_file, row.names = FALSE)
  cat(sprintf("Wrote %d rows -> %s\n", nrow(sub), out_file))
}

if (opts$scenario == "ALL") {
  all_file <- file.path(opts$out_dir, sprintf("main_grid_all_mc%d.csv", opts$reps))
  write.csv(res, all_file, row.names = FALSE)
  cat(sprintf("Wrote %d rows -> %s\n", nrow(res), all_file))
}

elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
cat(sprintf("Finished in %.2f minutes.\n", elapsed))
