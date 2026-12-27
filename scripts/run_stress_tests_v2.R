#!/usr/bin/env Rscript
# Beyond-Plan-1 Stress Tests (500 Monte Carlo replications):
#   S6: Tiny/negligible slope heterogeneity (10x smaller than S3: x1 in [-0.04, 0.04],
#       x2 in [0.02, -0.02]) across n in {300, 3000, 30000, 200000} -> demonstrates the
#       large-n F-test over-rejection quadrant (F rejects ~100%, practical drift & OOS TPG ~ 0).
#   S7: Heteroscedastic common slopes (no slope heterogeneity, but error SD sigma_g varies
#       from 0.5 in the largest group to 2.0 in the smallest group) -> compares classical
#       homoscedastic F-test and homoscedastic Z-drift against HC3 influence-function Z-drift.

suppressPackageStartupMessages(library(parallel))
source("scripts/simulate_v2.R")

reps <- 500L
out_dir <- file.path("results", "v2")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Fast evaluator with both homoscedastic and HC3 influence-function Z-drift.
evaluate_stress_rep <- function(mode, G, n_per_group, p = 2L, rho = 0.2, n_test_per_group = 250L, alpha = 0.05) {
  k <- p + 1L
  N <- sum(n_per_group)
  base_beta <- default_base_beta(p)
  chol_x <- chol(make_covariance(p, rho))

  # Group-specific parameters.
  beta_mat <- matrix(rep(base_beta, each = G), nrow = G, ncol = k)
  sigma_vec <- rep(1.0, G)

  if (mode == "S6_tiny_heterogeneity") {
    # 10x smaller slope heterogeneity than S3.
    beta_mat[, 2L] <- beta_mat[, 2L] + seq(-0.04, 0.04, length.out = G)
    beta_mat[, 3L] <- beta_mat[, 3L] + seq(0.02, -0.02, length.out = G)
  } else if (mode == "S7_heteroscedastic_null") {
    # Common slopes, but error SD varies 4-fold inversely with group size (worst-case for homoscedastic tests).
    ord_small_to_large <- order(n_per_group)
    sig_vals <- seq(2.0, 0.5, length.out = G)
    sigma_vec[ord_small_to_large] <- sig_vals
  }

  # Generate training data.
  X_tr <- matrix(rnorm(N * p), nrow = N, ncol = p) %*% chol_x
  g_idx <- rep.int(seq_len(G), times = n_per_group)
  starts <- cumsum(c(1L, head(n_per_group, -1L)))
  ends <- cumsum(n_per_group)
  eta_tr <- beta_mat[g_idx, 1L] + rowSums(X_tr * beta_mat[g_idx, -1L, drop = FALSE])
  y_tr <- eta_tr + rnorm(N, sd = sigma_vec[g_idx])

  # Generate independent test data.
  N_te <- G * n_test_per_group
  X_te <- matrix(rnorm(N_te * p), nrow = N_te, ncol = p) %*% chol_x
  g_te <- rep(seq_len(G), each = n_test_per_group)
  eta_te <- beta_mat[g_te, 1L] + rowSums(X_te * beta_mat[g_te, -1L, drop = FALSE])
  y_te <- eta_te + rnorm(N_te, sd = sigma_vec[g_te])

  # Full design matrix for pooled fit + optional HC3 leverage/influence vectors.
  # Compute exact HC3 whenever mode is S7 (heteroscedastic) or N <= 30000;
  # for homoscedastic S6 at N = 200000, HC3 coincides with homoscedastic Z-drift.
  compute_hc3 <- (mode == "S7_heteroscedastic_null") || (N <= 30000L)
  X_full <- cbind(1.0, X_tr)
  A_total <- crossprod(X_full)
  b_total <- as.vector(crossprod(X_full, y_tr))
  A_inv <- safe_inv(A_total)
  if (is.null(A_inv)) return(NULL)
  beta_pool <- as.vector(A_inv %*% b_total)

  if (compute_hc3) {
    e_pool <- y_tr - as.vector(X_full %*% beta_pool)
    XA_inv <- X_full %*% A_inv
    h_pool <- rowSums(XA_inv * X_full)
    psi_pool <- XA_inv * (e_pool / pmax(1.0 - h_pool, 1e-6))
    psi_pool_sq_total <- colSums(psi_pool[, -1L, drop = FALSE]^2)
  }

  # Group sufficient stats, FWL M2, subgroup M4, homoscedastic and HC3 Z-drift.
  Sxx_w <- matrix(0.0, p, p)
  Sxy_w <- numeric(p)
  Syy_w <- 0.0
  beta_g <- matrix(0.0, G, k)
  rss_g <- numeric(G)
  A_g_inv_diag <- matrix(0.0, G, k)
  z_hc3 <- matrix(NA_real_, G, p)

  for (g in seq_len(G)) {
    idx <- starts[g]:ends[g]
    ng <- n_per_group[g]
    Xg <- X_full[idx, , drop = FALSE]
    yg <- y_tr[idx]
    Ag <- crossprod(Xg)
    bg <- as.vector(crossprod(Xg, yg))
    Ag_inv <- safe_inv(Ag)
    if (is.null(Ag_inv)) return(NULL)

    bh <- as.vector(Ag_inv %*% bg)
    beta_g[g, ] <- bh
    A_g_inv_diag[g, ] <- diag(Ag_inv)
    yyg <- sum(yg * yg)
    rss_g[g] <- max(0.0, yyg - sum(bg * bh))

    # FWL accumulators.
    xbar_g <- Ag[1L, -1L] / ng
    ybar_g <- bg[1L] / ng
    Sxx_w <- Sxx_w + (Ag[-1L, -1L, drop = FALSE] - ng * tcrossprod(xbar_g))
    Sxy_w <- Sxy_w + (bg[-1L] - ng * xbar_g * ybar_g)
    Syy_w <- Syy_w + max(0.0, yyg - ng * ybar_g * ybar_g)

    if (compute_hc3) {
      eg <- yg - as.vector(Xg %*% bh)
      XgA_inv <- Xg %*% Ag_inv
      hg <- rowSums(XgA_inv * Xg)
      psi_g <- XgA_inv * (eg / pmax(1.0 - hg, 1e-6))

      in_diff <- psi_g[, -1L, drop = FALSE] - psi_pool[idx, -1L, drop = FALSE]
      out_sq <- pmax(0.0, psi_pool_sq_total - colSums(psi_pool[idx, -1L, drop = FALSE]^2))
      var_hc3 <- colSums(in_diff^2) + out_sq
      z_hc3[g, ] <- abs(bh[-1L] - beta_pool[-1L]) / sqrt(pmax(var_hc3, 1e-12))
    }
  }

  Sxx_inv <- safe_inv(Sxx_w)
  if (is.null(Sxx_inv)) return(NULL)
  beta_fe <- as.vector(Sxx_inv %*% Sxy_w)
  rss_m2 <- max(0.0, Syy_w - sum(Sxy_w * beta_fe))
  rss_m3 <- sum(rss_g)
  df_m3 <- N - G * k
  sigma2_full <- rss_m3 / df_m3

  num_df <- (G - 1L) * p
  f_stat <- max(0.0, (rss_m2 - rss_m3) / num_df) / max(sigma2_full, 1e-12)
  f_pval <- pf(f_stat, num_df, df_m3, lower.tail = FALSE)
  f_reject <- as.integer(f_pval < alpha)

  # Homoscedastic exact-SE Z-drift.
  slopes_g <- beta_g[, -1L, drop = FALSE]
  slopes_pool <- beta_pool[-1L]
  dev_mat <- abs(sweep(slopes_g, 2L, slopes_pool, "-"))
  diff_vf <- sweep(A_g_inv_diag[, -1L, drop = FALSE], 2L, diag(A_inv)[-1L], "-")
  se_hom <- sqrt(pmax(sigma2_full * pmax(diff_vf, 1e-12), 1e-12))
  z_hom <- dev_mat / se_hom

  z_hom_max <- max(z_hom)
  z_hom_mean <- mean(apply(z_hom, 2L, max))
  if (compute_hc3) {
    z_hc3_max <- max(z_hc3)
    z_hc3_mean <- mean(apply(z_hc3, 2L, max))
  } else {
    z_hc3_max <- z_hom_max
    z_hc3_mean <- z_hom_mean
  }

  # Practical drift.
  x_sd <- apply(X_tr, 2L, sd)
  y_sd <- sd(y_tr)
  prac_max <- max(apply(dev_mat, 2L, max) * x_sd / max(y_sd, 1e-12))
  prac_mean <- mean(apply(dev_mat, 2L, max) * x_sd / max(y_sd, 1e-12))

  # Out-of-sample TPG.
  rmse_m1_g <- numeric(G)
  rmse_m4_g <- numeric(G)
  for (g in seq_len(G)) {
    idx_te <- ((g - 1L) * n_test_per_group + 1L):(g * n_test_per_group)
    Xg_te <- X_te[idx_te, , drop = FALSE]
    yg_te <- y_te[idx_te]
    p1 <- beta_pool[1L] + as.vector(Xg_te %*% slopes_pool)
    p4 <- beta_g[g, 1L] + as.vector(Xg_te %*% slopes_g[g, ])
    rmse_m1_g[g] <- sqrt(mean((yg_te - p1)^2))
    rmse_m4_g[g] <- sqrt(mean((yg_te - p4)^2))
  }
  tpg_oos <- mean(rmse_m1_g - rmse_m4_g)

  # Null threshold: Bonferroni-adjusted two-sided 0.05 across G*p departures -> qnorm(1 - 0.05/(2*G*p))
  z_bonf <- qnorm(1.0 - alpha / (2.0 * G * p))

  c(
    f_reject = f_reject,
    z_hom_mean = z_hom_mean,
    z_hom_max = z_hom_max,
    z_hc3_mean = z_hc3_mean,
    z_hc3_max = z_hc3_max,
    hom_exceed_bonf = as.numeric(z_hom_max > z_bonf),
    hc3_exceed_bonf = as.numeric(z_hc3_max > z_bonf),
    hom_exceed_3 = as.numeric(z_hom_max > 3.0),
    hc3_exceed_3 = as.numeric(z_hc3_max > 3.0),
    prac_mean = prac_mean,
    prac_max = prac_max,
    tpg_oos = tpg_oos,
    disagree_f_only = as.numeric(f_reject == 1L && prac_max < 0.10 && tpg_oos <= 0.01)
  )
}

grid_s6 <- expand.grid(
  mode = "S6_tiny_heterogeneity",
  G = c(3L, 5L, 15L),
  total_n = c(300L, 3000L, 30000L, 200000L),
  pattern = c("balanced", "strong"),
  stringsAsFactors = FALSE
)

grid_s7 <- expand.grid(
  mode = "S7_heteroscedastic_null",
  G = c(3L, 5L, 15L),
  total_n = c(300L, 3000L, 30000L),
  pattern = c("balanced", "strong"),
  stringsAsFactors = FALSE
)

run_grid <- rbind(grid_s6, grid_s7)
run_grid$cell_id <- seq_len(nrow(run_grid))
run_grid <- run_grid[order(-run_grid$total_n, -run_grid$G), ]
rownames(run_grid) <- NULL

n_cores <- max(1L, min(detectCores(logical = TRUE) - 1L, nrow(run_grid)))
cat(sprintf("Running S6 & S7 stress tests: %d cells x %d reps on %d cores...\n",
            nrow(run_grid), reps, n_cores))
t0 <- Sys.time()

worker <- function(i) {
  row <- run_grid[i, ]
  set.seed(20261220L + row$cell_id)
  n_per_group <- make_group_sizes(row$total_n, row$G, row$pattern, min_per_group = 10L)
  set.seed(20261230L + 100L * row$cell_id)
  res_list <- replicate(reps, evaluate_stress_rep(row$mode, row$G, n_per_group), simplify = FALSE)
  res_list <- res_list[!vapply(res_list, is.null, logical(1))]
  mat <- do.call(rbind, res_list)
  data.frame(
    mode = row$mode,
    G = row$G,
    total_n = row$total_n,
    pattern = row$pattern,
    min_group_size = min(n_per_group),
    n_reps = nrow(mat),
    f_rej = mean(mat[, "f_reject"]),
    mean_z_hom = mean(mat[, "z_hom_mean"]),
    mean_z_hom_max = mean(mat[, "z_hom_max"]),
    mean_z_hc3 = mean(mat[, "z_hc3_mean"]),
    mean_z_hc3_max = mean(mat[, "z_hc3_max"]),
    hom_exceed_bonf = mean(mat[, "hom_exceed_bonf"]),
    hc3_exceed_bonf = mean(mat[, "hc3_exceed_bonf"]),
    hom_exceed_3 = mean(mat[, "hom_exceed_3"]),
    hc3_exceed_3 = mean(mat[, "hc3_exceed_3"]),
    mean_prac = mean(mat[, "prac_mean"]),
    mean_prac_max = mean(mat[, "prac_max"]),
    mean_tpg_oos = mean(mat[, "tpg_oos"]),
    disagree_f_only = mean(mat[, "disagree_f_only"]),
    stringsAsFactors = FALSE
  )
}

cl <- makeCluster(n_cores)
on.exit(stopCluster(cl), add = TRUE)
clusterExport(cl, varlist = c("run_grid", "reps", "evaluate_stress_rep"), envir = environment())
invisible(clusterEvalQ(cl, source("scripts/simulate_v2.R")))
out_rows <- parLapplyLB(cl, seq_len(nrow(run_grid)), worker)

stress_df <- do.call(rbind, out_rows)
stress_df <- stress_df[order(stress_df$mode, stress_df$pattern, stress_df$G, stress_df$total_n), ]
write.csv(stress_df, file.path(out_dir, "stress_tests_s6_s7_mc500.csv"), row.names = FALSE)

# Summaries.
s6_sum <- aggregate(
  cbind(f_rej, mean_z_hom, mean_prac_max, mean_tpg_oos, disagree_f_only) ~ total_n,
  data = stress_df[stress_df$mode == "S6_tiny_heterogeneity", ],
  FUN = mean
)
s7_sum <- aggregate(
  cbind(f_rej, mean_z_hom_max, mean_z_hc3_max, hom_exceed_bonf, hc3_exceed_bonf) ~ pattern + total_n,
  data = stress_df[stress_df$mode == "S7_heteroscedastic_null", ],
  FUN = mean
)
write.csv(s6_sum, file.path(out_dir, "table_s6_tiny_effect_summary.csv"), row.names = FALSE)
write.csv(s7_sum, file.path(out_dir, "table_s7_heteroscedastic_summary.csv"), row.names = FALSE)

cat(sprintf("Completed S6 & S7 in %.2f minutes.\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
cat("\n--- S6: Tiny Heterogeneity (Large-n F-test Over-Rejection) ---\n")
print(s6_sum, row.names = FALSE)
cat("\n--- S7: Heteroscedastic Common Slopes (Homoscedastic vs HC3) ---\n")
print(s7_sum, row.names = FALSE)
