#!/usr/bin/env Rscript
# ==============================================================================
# v4/scripts/01_run_bootstrap_suite.R
# Intensive 2,000-replication simulation suite (n_boot = 1,000) across all 10
# mechanisms (S1-S10) and p in {2, 5, 10}, comparing Classical F, HC3 Wald,
# Unrestricted HC3 Multiplier Bootstrap, and Restricted (M2) Wild HC3 Bootstrap,
# with exact MCSEs and sequential convergence checkpoints (500, 1000, 2000).
#
# Usage:
#   Rscript v4/scripts/01_run_bootstrap_suite.R --scenario S1 --part main --reps 2000 --n-boot 1000 --cores 4
# ==============================================================================

suppressPackageStartupMessages(library(parallel))
source("v4/R/simulation_engine.R")

parse_args <- function(args) {
  opts <- list(
    scenario = "ALL", part = "all", reps = 2000L, n_boot = 1000L,
    cores = 0L, out_dir = file.path("v4", "results")
  )
  i <- 1L
  while (i <= length(args)) {
    if (args[i] == "--scenario" && i < length(args)) { opts$scenario <- toupper(args[i + 1L]); i <- i + 2L }
    else if (args[i] == "--part" && i < length(args)) { opts$part <- tolower(args[i + 1L]); i <- i + 2L }
    else if (args[i] == "--reps" && i < length(args)) { opts$reps <- as.integer(args[i + 1L]); i <- i + 2L }
    else if (args[i] == "--n-boot" && i < length(args)) { opts$n_boot <- as.integer(args[i + 1L]); i <- i + 2L }
    else if (args[i] == "--cores" && i < length(args)) { opts$cores <- as.integer(args[i + 1L]); i <- i + 2L }
    else if (args[i] == "--out-dir" && i < length(args)) { opts$out_dir <- args[i + 1L]; i <- i + 2L }
    else stop("Unknown argument: ", args[i])
  }
  opts
}

opts <- parse_args(commandArgs(trailingOnly = TRUE))
all_scenarios <- paste0("S", 1:10)
selected <- if (opts$scenario == "ALL") all_scenarios else opts$scenario
stopifnot(all(selected %in% all_scenarios), opts$part %in% c("all", "main", "largen"))

dir.create(opts$out_dir, recursive = TRUE, showWarnings = FALSE)
base_seed <- 20280101L

grid_p2_main <- expand.grid(
  p = 2L, rho = 0.2, G = c(2L, 3L, 5L, 15L), total_n = c(300L, 3000L),
  pattern = c("balanced", "strong"), stringsAsFactors = FALSE
)
grid_p5 <- expand.grid(
  p = 5L, rho = c(0.2, 0.7), G = c(3L, 15L), total_n = c(300L, 3000L),
  pattern = c("balanced", "strong"), stringsAsFactors = FALSE
)
grid_p10 <- expand.grid(
  p = 10L, rho = c(0.2, 0.7), G = c(3L, 15L), total_n = 3000L,
  pattern = c("balanced", "strong"), stringsAsFactors = FALSE
)
grid_p2_large <- expand.grid(
  p = 2L, rho = 0.2, G = c(2L, 3L, 5L, 15L), total_n = 30000L,
  pattern = c("balanced", "strong"), stringsAsFactors = FALSE
)

full_base <- rbind(grid_p2_main, grid_p5, grid_p10, grid_p2_large)
full_base$setting_id <- seq_len(nrow(full_base))

base_grid <- if (opts$part == "main") {
  full_base[full_base$total_n <= 3000L, , drop = FALSE]
} else if (opts$part == "largen") {
  full_base[full_base$total_n > 3000L, , drop = FALSE]
} else {
  full_base
}

run_grid <- do.call(rbind, lapply(selected, function(sc) {
  data.frame(scenario_id = sc, scenario_index = match(sc, all_scenarios),
             base_grid, stringsAsFactors = FALSE)
}))
run_grid <- run_grid[order(-run_grid$total_n, -run_grid$p, -run_grid$G), ]
rownames(run_grid) <- NULL

n_cores <- if (opts$cores <= 0L) max(1L, detectCores(logical = TRUE) - 1L) else opts$cores
n_cores <- max(1L, min(n_cores, nrow(run_grid)))

cat(sprintf("v4 Bootstrap Suite (%s): scenarios=%s | cells=%d | reps=%d | n_boot=%d | cores=%d\n",
            opts$part, paste(selected, collapse = ","), nrow(run_grid), opts$reps, opts$n_boot, n_cores))
flush.console()

worker <- function(i) {
  r <- run_grid[i, ]
  run_v4_cell(
    scenario_id = r$scenario_id, G = r$G, total_n = r$total_n, pattern = r$pattern,
    p = r$p, rho = r$rho, reps = opts$reps,
    run_bootstrap = TRUE, n_boot = opts$n_boot, fit_mixed = FALSE,
    checkpoints = c(500L, 1000L, opts$reps),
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

res_sum <- res_sum[order(match(res_sum$scenario_id, all_scenarios), res_sum$p, res_sum$rho, res_sum$pattern, res_sum$G, res_sum$total_n), ]
res_conv <- res_conv[order(match(res_conv$scenario_id, all_scenarios), res_conv$p, res_conv$rho, res_conv$pattern, res_conv$G, res_conv$total_n, res_conv$checkpoint_reps), ]

part_tag <- if (opts$part == "all") "" else paste0("_", opts$part)
for (sc in selected) {
  sub_s <- res_sum[res_sum$scenario_id == sc, ]
  sub_c <- res_conv[res_conv$scenario_id == sc, ]
  f_s <- file.path(opts$out_dir, sprintf("v4_boot_%s%s_mc%d.csv", tolower(sc), part_tag, opts$reps))
  f_c <- file.path(opts$out_dir, sprintf("v4_boot_conv_%s%s_mc%d.csv", tolower(sc), part_tag, opts$reps))
  write.csv(sub_s, f_s, row.names = FALSE)
  write.csv(sub_c, f_c, row.names = FALSE)
  cat(sprintf("Wrote %d summary rows -> %s\n", nrow(sub_s), f_s))
}
cat(sprintf("Completed in %.2f minutes.\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
