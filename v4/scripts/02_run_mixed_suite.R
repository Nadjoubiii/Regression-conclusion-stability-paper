#!/usr/bin/env Rscript
# ==============================================================================
# v4/scripts/02_run_mixed_suite.R
# Intensive 1,000-replication disaggregated lme4 mixed-model benchmark across
# 8 scenarios (S1, S2, S3, S4, S5, S7, S8, S9), dimensions p in {2, 5, 10},
# collinearity rho in {0.2, 0.7}, G in {3, 15, 40}, balanced & true per-replicate
# Dirichlet random allocations, with exact MCSEs, paired M5 win-rates, and
# sequential convergence checkpoints (250, 500, 1000).
#
# Usage:
#   Rscript v4/scripts/02_run_mixed_suite.R --scenario S3 --reps 1000 --cores 4
# ==============================================================================

if (!requireNamespace("lme4", quietly = TRUE)) stop("Package 'lme4' is required.")
suppressPackageStartupMessages(library(parallel))
source("v4/R/simulation_engine.R")

parse_args <- function(args) {
  opts <- list(scenario = "ALL", reps = 1000L, cores = 0L, out_dir = file.path("v4", "results"))
  i <- 1L
  while (i <= length(args)) {
    if (args[i] == "--scenario" && i < length(args)) { opts$scenario <- toupper(args[i + 1L]); i <- i + 2L }
    else if (args[i] == "--reps" && i < length(args)) { opts$reps <- as.integer(args[i + 1L]); i <- i + 2L }
    else if (args[i] == "--cores" && i < length(args)) { opts$cores <- as.integer(args[i + 1L]); i <- i + 2L }
    else if (args[i] == "--out-dir" && i < length(args)) { opts$out_dir <- args[i + 1L]; i <- i + 2L }
    else stop("Unknown argument: ", args[i])
  }
  opts
}

opts <- parse_args(commandArgs(trailingOnly = TRUE))
all_scenarios <- c("S1", "S2", "S3", "S4", "S5", "S7", "S8", "S9")
selected <- if (opts$scenario == "ALL") all_scenarios else opts$scenario
stopifnot(all(selected %in% all_scenarios))

dir.create(opts$out_dir, recursive = TRUE, showWarnings = FALSE)
base_seed <- 20280201L

grid_p2 <- expand.grid(
  p = 2L, rho = 0.2, G = c(3L, 15L, 40L), total_n = c(300L, 3000L, 30000L),
  pattern = c("balanced", "random"), stringsAsFactors = FALSE
)
grid_p5 <- expand.grid(
  p = 5L, rho = c(0.2, 0.7), G = c(3L, 15L), total_n = c(300L, 3000L),
  pattern = c("balanced", "random"), stringsAsFactors = FALSE
)
grid_p10 <- expand.grid(
  p = 10L, rho = 0.2, G = c(3L, 15L), total_n = 3000L,
  pattern = "balanced", stringsAsFactors = FALSE
)

base_grid <- rbind(grid_p2, grid_p5, grid_p10)
base_grid$setting_id <- seq_len(nrow(base_grid))

run_grid <- do.call(rbind, lapply(selected, function(sc) {
  data.frame(scenario_id = sc, scenario_index = match(sc, all_scenarios),
             base_grid, stringsAsFactors = FALSE)
}))
run_grid <- run_grid[order(-run_grid$total_n, -run_grid$p, -run_grid$G), ]
rownames(run_grid) <- NULL

n_cores <- if (opts$cores <= 0L) max(1L, detectCores(logical = TRUE) - 1L) else opts$cores
n_cores <- max(1L, min(n_cores, nrow(run_grid)))

cat(sprintf("v4 Mixed Suite: scenarios=%s | cells=%d | reps=%d | cores=%d\n",
            paste(selected, collapse = ","), nrow(run_grid), opts$reps, n_cores))
flush.console()

worker <- function(i) {
  r <- run_grid[i, ]
  run_v4_cell(
    scenario_id = r$scenario_id, G = r$G, total_n = r$total_n, pattern = r$pattern,
    p = r$p, rho = r$rho, reps = opts$reps,
    run_bootstrap = FALSE, fit_mixed = TRUE,
    checkpoints = c(250L, 500L, opts$reps),
    alloc_seed = base_seed + r$setting_id,
    rep_seed = base_seed + 10000L * r$scenario_index + r$setting_id
  )
}

t0 <- Sys.time()
if (n_cores == 1L) {
  out_list <- lapply(seq_len(nrow(run_grid)), worker)
} else if (.Platform$OS.type == "unix") {
  out_list <- mclapply(seq_len(nrow(run_grid)), worker, mc.cores = n_cores, mc.preschedule = FALSE)
} else {
  cl <- makeCluster(n_cores)
  on.exit(stopCluster(cl), add = TRUE)
  clusterExport(cl, varlist = c("run_grid", "opts", "base_seed"), envir = environment())
  invisible(clusterEvalQ(cl, source("v4/R/simulation_engine.R")))
  out_list <- parLapplyLB(cl, seq_len(nrow(run_grid)), worker)
}

out_list <- out_list[!vapply(out_list, is.null, logical(1))]
res_sum <- do.call(rbind, lapply(out_list, `[[`, "summary"))
res_conv <- do.call(rbind, lapply(out_list, `[[`, "convergence"))

res_sum <- res_sum[order(match(res_sum$scenario_id, all_scenarios), res_sum$p, res_sum$rho, res_sum$G, res_sum$total_n, res_sum$pattern), ]
res_conv <- res_conv[order(match(res_conv$scenario_id, all_scenarios), res_conv$p, res_conv$rho, res_conv$G, res_conv$total_n, res_conv$pattern, res_conv$checkpoint_reps), ]

for (sc in selected) {
  sub_s <- res_sum[res_sum$scenario_id == sc, ]
  sub_c <- res_conv[res_conv$scenario_id == sc, ]
  f_s <- file.path(opts$out_dir, sprintf("v4_mixed_%s_mc%d.csv", tolower(sc), opts$reps))
  f_c <- file.path(opts$out_dir, sprintf("v4_mixed_conv_%s_mc%d.csv", tolower(sc), opts$reps))
  write.csv(sub_s, f_s, row.names = FALSE)
  write.csv(sub_c, f_c, row.names = FALSE)
  cat(sprintf("Wrote %d summary rows -> %s\n", nrow(sub_s), f_s))
}
cat(sprintf("Completed in %.2f minutes.\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
