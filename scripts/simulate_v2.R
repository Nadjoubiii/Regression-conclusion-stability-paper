# Plan 1 simulation engine: fast exact Gram-matrix OLS, exact-SE Z-drift,
# scale-free practical drift, out-of-sample TPG, F-test, pre-test strategy,
# optional lme4 random-slopes mixed model, general p, and Scenario 5
# (nonlinear misspecification with covariate shift).

`%||%` <- function(a, b) if (is.null(a)) b else a

# Covariance matrix with equicorrelation rho.
make_covariance <- function(p, rho = 0.2) {
  sigma <- matrix(rho, nrow = p, ncol = p)
  diag(sigma) <- 1
  sigma
}

# Baseline coefficient vector of length p + 1 (intercept + p slopes).
default_base_beta <- function(p = 2L) {
  if (p == 2L) {
    return(c(1.0, 0.8, -0.5))
  }
  extra <- rep(c(0.4, -0.3), length.out = p - 2L)
  c(1.0, 0.8, -0.5, extra)
}

# Default mean shift matrix (G x p): shifts every predictor linearly in [-0.5, 0.5].
default_mu_shift <- function(G, p = 2L, magnitude = 0.5) {
  grid_vals <- seq(-magnitude, magnitude, length.out = G)
  matrix(rep(grid_vals, times = p), nrow = G, ncol = p)
}

# Default slope shift matrix (G x (p + 1)): shifts x1 in [-0.4, 0.4] and x2 in [0.2, -0.2].
# Keeping heterogeneity concentrated on the first two predictors holds structural signal
# constant as p increases.
default_beta_shift <- function(G, p = 2L) {
  out <- matrix(0.0, nrow = G, ncol = p + 1L)
  out[, 2L] <- seq(-0.4, 0.4, length.out = G)
  if (p >= 2L) {
    out[, 3L] <- seq(0.2, -0.2, length.out = G)
  }
  out
}

# Build per-group DGP specification list.
build_scenario_spec <- function(
  scenario_id = c("S1", "S2", "S3", "S4", "S5"),
  G,
  p = 2L,
  rho = 0.2,
  sigma_y = 1.0,
  base_beta = NULL,
  gamma_nl = 0.45
) {
  scenario_id <- match.arg(scenario_id)
  base_beta <- base_beta %||% default_base_beta(p)
  stopifnot(length(base_beta) == p + 1L)

  mu_shift <- matrix(0.0, nrow = G, ncol = p)
  beta_shift <- matrix(0.0, nrow = G, ncol = p + 1L)
  nl_gamma <- 0.0

  if (scenario_id %in% c("S2", "S4", "S5")) {
    mu_shift <- default_mu_shift(G, p)
  }
  if (scenario_id %in% c("S3", "S4")) {
    beta_shift <- default_beta_shift(G, p)
  }
  if (scenario_id == "S5") {
    # True conditional mean is identical across groups:
    # y = beta0 + X * beta + gamma_nl * (x1^2 - 1) + eps.
    # Under shifted mu_g, the group linear projection slope for x1 shifts by 2 * gamma_nl * mu_g.
    nl_gamma <- gamma_nl
  }

  beta_mat <- sweep(beta_shift, 2L, base_beta, "+")
  sigma_x <- make_covariance(p, rho)
  chol_x <- chol(sigma_x)

  list(
    scenario_id = scenario_id,
    G = G,
    p = p,
    rho = rho,
    sigma_y = sigma_y,
    base_beta = base_beta,
    beta_mat = beta_mat,
    mu_mat = mu_shift,
    nl_gamma = nl_gamma,
    chol_x = chol_x
  )
}

# Generate training (or test) data as compact matrices plus group sizes.
generate_grouped_matrices <- function(spec, n_per_group) {
  G <- spec$G
  p <- spec$p
  N <- sum(n_per_group)

  X_raw <- matrix(rnorm(N * p), nrow = N, ncol = p) %*% spec$chol_x
  group_idx <- rep.int(seq_len(G), times = n_per_group)

  # Add group-specific mean shifts.
  if (any(spec$mu_mat != 0)) {
    X_raw <- X_raw + spec$mu_mat[group_idx, , drop = FALSE]
  }

  # Compute linear predictor efficiently.
  if (spec$scenario_id %in% c("S1", "S2", "S5")) {
    eta <- spec$base_beta[1L] + as.vector(X_raw %*% spec$base_beta[-1L])
  } else {
    b_int <- spec$beta_mat[group_idx, 1L]
    b_slp <- spec$beta_mat[group_idx, -1L, drop = FALSE]
    eta <- b_int + rowSums(X_raw * b_slp)
  }

  if (spec$nl_gamma != 0) {
    eta <- eta + spec$nl_gamma * (X_raw[, 1L]^2 - 1.0)
  }

  y <- eta + rnorm(N, sd = spec$sigma_y)
  colnames(X_raw) <- paste0("x", seq_len(p))

  list(
    X = X_raw,
    y = y,
    group_idx = group_idx,
    n_per_group = n_per_group,
    starts = cumsum(c(1L, head(n_per_group, -1L))),
    ends = cumsum(n_per_group)
  )
}

# Safe symmetric matrix inverse (falls back to generalized / solve if needed).
safe_inv <- function(M) {
  out <- tryCatch(chol2inv(chol(M)), error = function(e) NULL)
  if (is.null(out)) {
    out <- tryCatch(solve(M), error = function(e) NULL)
  }
  out
}

# Fast exact evaluation of one replicate:
# Fits M1 (pooled), M2 (group FE via FWL), M3/M4 (interaction / separate OLS),
# computes exact-SE Z-drift, legacy drift, practical drift, SSR, pooled sign
# agreement, CSS, pooling weights, interaction F-test, and strictly out-of-sample
# RMSE / TPG on an independent test draw.
evaluate_replicate_fast <- function(
  spec,
  n_per_group,
  n_test_per_group = 250L,
  alpha = 0.05,
  fit_mixed = FALSE,
  diag_random_slopes = NULL
) {
  G <- spec$G
  p <- spec$p
  k <- p + 1L
  N <- sum(n_per_group)

  tr <- generate_grouped_matrices(spec, n_per_group)
  te <- generate_grouped_matrices(spec, rep.int(as.integer(n_test_per_group), G))

  X_tr <- tr$X
  y_tr <- tr$y

  # Allocate per-group sufficient statistics.
  A_total <- matrix(0.0, nrow = k, ncol = k)
  b_total <- numeric(k)
  yy_total <- 0.0

  Sxx_within <- matrix(0.0, nrow = p, ncol = p)
  Sxy_within <- numeric(p)
  Syy_within <- 0.0

  group_means <- matrix(0.0, nrow = G, ncol = p)
  group_ybar <- numeric(G)
  beta_g <- matrix(NA_real_, nrow = G, ncol = k)
  A_g_list <- vector("list", G)
  A_g_inv_diag <- matrix(NA_real_, nrow = G, ncol = k)
  rss_g <- numeric(G)
  valid_g <- logical(G)

  for (g in seq_len(G)) {
    idx <- tr$starts[g]:tr$ends[g]
    ng <- n_per_group[g]
    Xg_raw <- X_tr[idx, , drop = FALSE]
    yg <- y_tr[idx]

    Xg <- cbind(1.0, Xg_raw)
    Ag <- crossprod(Xg)
    bg <- as.vector(crossprod(Xg, yg))
    yyg <- sum(yg * yg)

    A_total <- A_total + Ag
    b_total <- b_total + bg
    yy_total <- yy_total + yyg

    xbar_g <- Ag[1L, -1L] / ng
    ybar_g <- bg[1L] / ng
    group_means[g, ] <- xbar_g
    group_ybar[g] <- ybar_g

    Sxx_within <- Sxx_within + (Ag[-1L, -1L, drop = FALSE] - ng * tcrossprod(xbar_g))
    Sxy_within <- Sxy_within + (bg[-1L] - ng * xbar_g * ybar_g)
    Syy_within <- Syy_within + max(0.0, yyg - ng * ybar_g * ybar_g)

    A_g_list[[g]] <- Ag
    if (ng >= k + 1L) {
      Ag_inv <- safe_inv(Ag)
      if (!is.null(Ag_inv)) {
        bg_hat <- as.vector(Ag_inv %*% bg)
        beta_g[g, ] <- bg_hat
        A_g_inv_diag[g, ] <- diag(Ag_inv)
        rss_g[g] <- max(0.0, yyg - sum(bg * bg_hat))
        valid_g[g] <- TRUE
      }
    }
  }

  if (!all(valid_g)) {
    return(NULL)
  }

  A_inv <- safe_inv(A_total)
  Sxx_inv <- safe_inv(Sxx_within)
  if (is.null(A_inv) || is.null(Sxx_inv)) {
    return(NULL)
  }

  # M1: Pooled OLS.
  beta_pool <- as.vector(A_inv %*% b_total)
  rss_m1 <- max(0.0, yy_total - sum(b_total * beta_pool))
  df_m1 <- N - k
  sigma2_pool <- rss_m1 / max(df_m1, 1L)
  se_pool <- sqrt(pmax(sigma2_pool * diag(A_inv)[-1L], 1e-12))

  # M2: Group fixed-effects OLS (common slopes, separate intercepts).
  beta_fe_slopes <- as.vector(Sxx_inv %*% Sxy_within)
  alpha_fe <- group_ybar - as.vector(group_means %*% beta_fe_slopes)
  rss_m2 <- max(0.0, Syy_within - sum(Sxy_within * beta_fe_slopes))

  # M3 / M4: Full interaction / separate subgroup OLS.
  rss_m3 <- sum(rss_g)
  df_m3 <- N - G * k
  if (df_m3 <= 0L) {
    return(NULL)
  }
  sigma2_full <- rss_m3 / df_m3

  # Interaction F-test (M2 vs M3).
  num_df <- (G - 1L) * p
  f_stat <- max(0.0, (rss_m2 - rss_m3) / num_df) / max(sigma2_full, 1e-12)
  f_pval <- pf(f_stat, num_df, df_m3, lower.tail = FALSE)
  f_reject <- as.integer(f_pval < alpha)

  # Slope matrices (G x p).
  slopes_g <- beta_g[, -1L, drop = FALSE]
  slopes_pool <- beta_pool[-1L]

  # 1. Exact-SE Z-drift: Z_{j,g} = (beta_{j,g} - beta_{j,pool}) / SE(beta_{j,g} - beta_{j,pool}).
  # Under common slopes, Var(beta_g - beta_pool | X) = sigma^2 * [(X_g'X_g)^{-1} - (X'X)^{-1}].
  A_inv_diag_slp <- diag(A_inv)[-1L]
  diff_var_factor <- sweep(A_g_inv_diag[, -1L, drop = FALSE], 2L, A_inv_diag_slp, "-")
  se_diff <- sqrt(pmax(sigma2_full * pmax(diff_var_factor, 1e-12), 1e-12))
  dev_mat <- abs(sweep(slopes_g, 2L, slopes_pool, "-"))
  z_mat <- dev_mat / se_diff
  z_drift_j <- apply(z_mat, 2L, max)

  # Legacy drift (for internal comparison only): max_g |beta_{j,g} - beta_{j,pool}| / SE(beta_{j,pool}).
  legacy_drift_j <- apply(dev_mat, 2L, max) / se_pool

  # 2. Scale-free practical drift: max_g |beta_{j,g} - beta_{j,pool}| * SD(X_j) / SD(Y).
  x_sd <- apply(X_tr, 2L, sd)
  y_sd <- sd(y_tr)
  prac_drift_j <- apply(dev_mat, 2L, max) * x_sd / max(y_sd, 1e-12)

  # 3. Sign stability rate (pairwise across groups) and sign agreement with pooled.
  if (G == 2L) {
    ssr_j <- as.numeric(sign(slopes_g[1L, ]) == sign(slopes_g[2L, ]))
  } else {
    ssr_j <- apply(slopes_g, 2L, function(b) {
      n_pos <- sum(b > 0)
      n_neg <- sum(b < 0)
      n_zero <- sum(b == 0)
      agree_pairs <- choose(n_pos, 2) + choose(n_neg, 2) + choose(n_zero, 2)
      agree_pairs / choose(G, 2)
    })
  }
  pool_sign_agree_j <- colMeans(sweep(sign(slopes_g), 2L, sign(slopes_pool), "=="))

  # 4. Covariate shift summary (CSS): average pairwise standardized mean difference.
  # Computed cleanly from group_means without allocating pairwise strings.
  mean_spread_j <- numeric(p)
  for (j in seq_len(p)) {
    mj <- group_means[, j]
    pair_sum <- sum(as.vector(dist(mj, method = "manhattan")))
    mean_spread_j[j] <- (pair_sum / choose(G, 2)) / max(x_sd[j], 1e-12)
  }
  css <- mean(mean_spread_j)

  # 5. Effective OLS pooling weights: W_{j,g} = [(X'X)^{-1} (X_g'X_g)]_{j+1, j+1}.
  pool_weights <- matrix(0.0, nrow = G, ncol = p)
  for (g in seq_len(G)) {
    W_g <- A_inv %*% A_g_list[[g]]
    pool_weights[g, ] <- diag(W_g)[-1L]
  }
  max_pool_weight <- mean(apply(pool_weights, 2L, max))

  # 6. Strictly out-of-sample RMSE and TPG on independent test set.
  X_te <- te$X
  y_te <- te$y
  rmse_m1_g <- numeric(G)
  rmse_m2_g <- numeric(G)
  rmse_m4_g <- numeric(G)

  for (g in seq_len(G)) {
    idx <- te$starts[g]:te$ends[g]
    Xg_te <- X_te[idx, , drop = FALSE]
    yg_te <- y_te[idx]

    pred_m1 <- beta_pool[1L] + as.vector(Xg_te %*% slopes_pool)
    pred_m2 <- alpha_fe[g] + as.vector(Xg_te %*% beta_fe_slopes)
    pred_m4 <- beta_g[g, 1L] + as.vector(Xg_te %*% slopes_g[g, ])

    rmse_m1_g[g] <- sqrt(mean((yg_te - pred_m1)^2))
    rmse_m2_g[g] <- sqrt(mean((yg_te - pred_m2)^2))
    rmse_m4_g[g] <- sqrt(mean((yg_te - pred_m4)^2))
  }

  tpg_oos_m1 <- mean(rmse_m1_g - rmse_m4_g)
  tpg_oos_m2 <- mean(rmse_m2_g - rmse_m4_g)
  worst_tpg_oos_m1 <- max(rmse_m1_g - rmse_m4_g)

  # Pre-test strategy: use M3/M4 if F-test rejects, otherwise M2 (group FE).
  rmse_pretest_g <- if (f_reject == 1L) rmse_m4_g else rmse_m2_g

  # Optional M5: Random-slopes linear mixed model via lme4::lmer.
  rmse_m5_mean <- NA_real_
  tpg_oos_m5 <- NA_real_
  re_slope_sd_mean <- NA_real_
  re_slope_sd_x1 <- NA_real_
  lmer_converged <- NA_integer_

  if (isTRUE(fit_mixed)) {
    if (!requireNamespace("lme4", quietly = TRUE)) {
      stop("Package 'lme4' is required when fit_mixed = TRUE.")
    }
    df_tr <- data.frame(group = factor(paste0("g", tr$group_idx), levels = paste0("g", seq_len(G))),
                        y = y_tr, X_tr)
    pred_names <- colnames(X_tr)
    fixed_part <- paste(pred_names, collapse = " + ")
    use_diag <- if (is.null(diag_random_slopes)) (p > 2L) else isTRUE(diag_random_slopes)
    re_bar <- if (use_diag) "||" else "|"
    fm_str <- sprintf("y ~ %s + (1 + %s %s group)", fixed_part, fixed_part, re_bar)
    fm <- as.formula(fm_str)

    m5_fit <- suppressMessages(suppressWarnings(tryCatch(
      lme4::lmer(
        fm,
        data = df_tr,
        REML = TRUE,
        control = lme4::lmerControl(calc.derivs = FALSE)
      ),
      error = function(e) NULL
    )))

    if (!is.null(m5_fit)) {
      # Extract group-specific mixed-model coefficients (BLUPs + fixed effects).
      cf_m5 <- as.matrix(lme4::ranef(m5_fit)$group)
      fe_m5 <- lme4::fixef(m5_fit)
      # Align columns cleanly.
      coef_m5 <- sweep(cf_m5[, names(fe_m5), drop = FALSE], 2L, fe_m5, "+")
      coef_m5 <- coef_m5[paste0("g", seq_len(G)), , drop = FALSE]

      rmse_m5_g <- numeric(G)
      for (g in seq_len(G)) {
        idx <- te$starts[g]:te$ends[g]
        Xg_te <- X_te[idx, , drop = FALSE]
        yg_te <- y_te[idx]
        pred_m5 <- coef_m5[g, 1L] + as.vector(Xg_te %*% coef_m5[g, -1L])
        rmse_m5_g[g] <- sqrt(mean((yg_te - pred_m5)^2))
      }
      rmse_m5_mean <- mean(rmse_m5_g)
      tpg_oos_m5 <- mean(rmse_m1_g - rmse_m5_g)

      vc <- as.data.frame(lme4::VarCorr(m5_fit))
      slope_sds <- vc$sdcor[grepl("^group", vc$grp) & is.na(vc$var2) & vc$var1 %in% pred_names]
      if (length(slope_sds) > 0L) {
        re_slope_sd_mean <- mean(slope_sds)
        x1_idx <- which(grepl("^group", vc$grp) & is.na(vc$var2) & vc$var1 == "x1")
        if (length(x1_idx) >= 1L) re_slope_sd_x1 <- vc$sdcor[x1_idx[1L]]
      }
      conv_msgs <- m5_fit@optinfo$conv$lme4$messages
      lmer_converged <- as.integer(is.null(conv_msgs))
    }
  }

  # Null reference benchmark for max of G |N(0,1)| variables.
  z_ref_null <- sqrt(2.0 * log(max(G, 2L)))

  c(
    ssr = mean(ssr_j),
    ssr_min = min(ssr_j),
    pool_sign_agree = mean(pool_sign_agree_j),
    z_drift_mean = mean(z_drift_j),
    z_drift_max = max(z_drift_j),
    z_drift_x1 = unname(z_drift_j[1L]),
    z_exceeds_3 = as.numeric(max(z_drift_j) > 3.0),
    z_exceeds_ref = as.numeric(max(z_drift_j) > max(2.0, z_ref_null + 1.0)),
    legacy_drift = mean(legacy_drift_j),
    prac_drift_mean = mean(prac_drift_j),
    prac_drift_max = max(prac_drift_j),
    prac_drift_x1 = unname(prac_drift_j[1L]),
    css = css,
    max_pool_weight = max_pool_weight,
    tpg_oos_m1 = tpg_oos_m1,
    tpg_oos_m2 = tpg_oos_m2,
    worst_tpg_oos_m1 = worst_tpg_oos_m1,
    rmse_m1 = mean(rmse_m1_g),
    rmse_m2 = mean(rmse_m2_g),
    rmse_m4 = mean(rmse_m4_g),
    rmse_pretest = mean(rmse_pretest_g),
    f_reject = f_reject,
    f_pval = f_pval,
    rmse_m5 = rmse_m5_mean,
    tpg_oos_m5 = tpg_oos_m5,
    re_slope_sd_mean = re_slope_sd_mean,
    re_slope_sd_x1 = re_slope_sd_x1,
    lmer_converged = lmer_converged
  )
}

# Build group sizes for a grid setting (identical logic to v1, generalized floor).
make_group_sizes <- function(
  total_n,
  G,
  pattern = c("balanced", "mild", "strong", "random"),
  min_per_group = 5L
) {
  pattern <- match.arg(pattern)
  if (G * min_per_group > total_n) {
    min_per_group <- max(2L, floor(total_n / G))
  }
  if (pattern == "balanced") {
    w <- rep(1.0, G)
  } else if (pattern == "mild") {
    w <- seq(1.2, 0.8, length.out = G)
  } else if (pattern == "strong") {
    w <- seq(G, 1.0, length.out = G)
  } else {
    w <- rgamma(G, shape = 1.0, rate = 1.0)
  }

  n_raw <- pmax(as.integer(min_per_group), as.integer(floor(total_n * w / sum(w))))
  iter <- 0L
  while (sum(n_raw) > total_n) {
    iter <- iter + 1L
    if (iter > total_n) stop("make_group_sizes: could not allocate within total_n.")
    largest <- which.max(n_raw)
    n_raw[largest] <- n_raw[largest] - 1L
  }
  left <- total_n - sum(n_raw)
  if (left > 0L) {
    idx_sorted <- order(w, decreasing = TRUE)
    for (i in seq_len(min(left, G))) {
      n_raw[idx_sorted[i]] <- n_raw[idx_sorted[i]] + 1L
    }
    left <- total_n - sum(n_raw)
    if (left > 0L) {
      n_raw[idx_sorted[1L]] <- n_raw[idx_sorted[1L]] + left
    }
  }
  n_raw
}

# Summarize a matrix of replicate metrics into means, SDs, and disagreement rates.
summarize_replicates <- function(mat) {
  n_eff <- nrow(mat)
  safe_mean <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
  safe_sd <- function(x) if (sum(!is.na(x)) < 2L) NA_real_ else sd(x, na.rm = TRUE)
  safe_med <- function(x) if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)

  # Disagreement rates between F-test and practical criteria:
  # - F rejects but practical drift is small (< 0.10 SD) and OOS TPG <= 0.01
  # - F fails to reject but sign instability occurs (SSR < 1) or Z-drift > 3
  f_rej <- mat[, "f_reject"]
  prac_max <- mat[, "prac_drift_max"]
  tpg1 <- mat[, "tpg_oos_m1"]
  ssr_v <- mat[, "ssr"]
  z_max <- mat[, "z_drift_max"]

  disagree_f_only <- mean(f_rej == 1 & prac_max < 0.10 & tpg1 <= 0.01, na.rm = TRUE)
  disagree_diag_only <- mean(f_rej == 0 & (ssr_v < 1.0 | z_max > 3.0), na.rm = TRUE)

  data.frame(
    n_reps_used = n_eff,
    mean_ssr = safe_mean(ssr_v),
    sd_ssr = safe_sd(ssr_v),
    share_ssr_below_1 = mean(ssr_v < 1.0, na.rm = TRUE),
    mean_ssr_min = safe_mean(mat[, "ssr_min"]),
    mean_pool_sign_agree = safe_mean(mat[, "pool_sign_agree"]),
    mean_z_drift = safe_mean(mat[, "z_drift_mean"]),
    sd_z_drift = safe_sd(mat[, "z_drift_mean"]),
    mean_z_drift_max = safe_mean(z_max),
    mean_z_drift_x1 = safe_mean(mat[, "z_drift_x1"]),
    share_z_gt_3 = safe_mean(mat[, "z_exceeds_3"]),
    mean_legacy_drift = safe_mean(mat[, "legacy_drift"]),
    mean_prac_drift = safe_mean(mat[, "prac_drift_mean"]),
    sd_prac_drift = safe_sd(mat[, "prac_drift_mean"]),
    mean_prac_drift_max = safe_mean(prac_max),
    mean_prac_drift_x1 = safe_mean(mat[, "prac_drift_x1"]),
    mean_css = safe_mean(mat[, "css"]),
    mean_max_pool_weight = safe_mean(mat[, "max_pool_weight"]),
    mean_tpg_oos_m1 = safe_mean(tpg1),
    sd_tpg_oos_m1 = safe_sd(tpg1),
    mean_tpg_oos_m2 = safe_mean(mat[, "tpg_oos_m2"]),
    mean_worst_tpg_oos_m1 = safe_mean(mat[, "worst_tpg_oos_m1"]),
    mean_rmse_m1 = safe_mean(mat[, "rmse_m1"]),
    mean_rmse_m2 = safe_mean(mat[, "rmse_m2"]),
    mean_rmse_m4 = safe_mean(mat[, "rmse_m4"]),
    mean_rmse_pretest = safe_mean(mat[, "rmse_pretest"]),
    f_rejection_rate = safe_mean(f_rej),
    median_f_pval = safe_med(mat[, "f_pval"]),
    disagree_f_only = disagree_f_only,
    disagree_diag_only = disagree_diag_only,
    mean_rmse_m5 = safe_mean(mat[, "rmse_m5"]),
    mean_tpg_oos_m5 = safe_mean(mat[, "tpg_oos_m5"]),
    mean_re_slope_sd = safe_mean(mat[, "re_slope_sd_mean"]),
    mean_re_slope_sd_x1 = safe_mean(mat[, "re_slope_sd_x1"]),
    lmer_conv_rate = safe_mean(mat[, "lmer_converged"]),
    stringsAsFactors = FALSE
  )
}

# Helper to build a schema-consistent degenerate row.
make_degenerate_row <- function(scenario_id, G, total_n, pattern, p, rho, n_per_group, n_reps_used = 0L) {
  data.frame(
    scenario_id = scenario_id,
    G = G,
    total_n = total_n,
    pattern = pattern,
    p = p,
    rho = rho,
    n_per_group = paste(n_per_group, collapse = ","),
    avg_group_size = mean(n_per_group),
    min_group_size = min(n_per_group),
    degenerate = TRUE,
    n_reps_used = as.integer(n_reps_used),
    mean_ssr = NA_real_, sd_ssr = NA_real_, share_ssr_below_1 = NA_real_,
    mean_ssr_min = NA_real_, mean_pool_sign_agree = NA_real_,
    mean_z_drift = NA_real_, sd_z_drift = NA_real_, mean_z_drift_max = NA_real_,
    mean_z_drift_x1 = NA_real_, share_z_gt_3 = NA_real_, mean_legacy_drift = NA_real_,
    mean_prac_drift = NA_real_, sd_prac_drift = NA_real_, mean_prac_drift_max = NA_real_,
    mean_prac_drift_x1 = NA_real_, mean_css = NA_real_, mean_max_pool_weight = NA_real_,
    mean_tpg_oos_m1 = NA_real_, sd_tpg_oos_m1 = NA_real_, mean_tpg_oos_m2 = NA_real_,
    mean_worst_tpg_oos_m1 = NA_real_, mean_rmse_m1 = NA_real_, mean_rmse_m2 = NA_real_,
    mean_rmse_m4 = NA_real_, mean_rmse_pretest = NA_real_, f_rejection_rate = NA_real_,
    median_f_pval = NA_real_, disagree_f_only = NA_real_, disagree_diag_only = NA_real_,
    mean_rmse_m5 = NA_real_, mean_tpg_oos_m5 = NA_real_, mean_re_slope_sd = NA_real_,
    mean_re_slope_sd_x1 = NA_real_, lmer_conv_rate = NA_real_,
    stringsAsFactors = FALSE
  )
}

# Run all replications for a single setting cell.
run_setting_cell <- function(
  scenario_id,
  G,
  total_n,
  pattern,
  p = 2L,
  rho = 0.2,
  reps = 200L,
  n_test_per_group = 250L,
  fit_mixed = FALSE,
  diag_random_slopes = NULL,
  alloc_seed = 1L,
  rep_seed = 1L
) {
  set.seed(alloc_seed)
  min_floor <- max(5L, p + 3L)
  n_per_group <- make_group_sizes(total_n, G, pattern, min_per_group = min_floor)

  # Skip settings that cannot support full-rank subgroup OLS (min_n < p + 2).
  if (min(n_per_group) < p + 2L) {
    return(make_degenerate_row(scenario_id, G, total_n, pattern, p, rho, n_per_group, 0L))
  }

  spec <- build_scenario_spec(scenario_id = scenario_id, G = G, p = p, rho = rho)
  set.seed(rep_seed)

  rep_list <- vector("list", reps)
  for (r in seq_len(reps)) {
    rep_list[[r]] <- evaluate_replicate_fast(
      spec = spec,
      n_per_group = n_per_group,
      n_test_per_group = n_test_per_group,
      fit_mixed = fit_mixed,
      diag_random_slopes = diag_random_slopes
    )
  }

  valid <- !vapply(rep_list, is.null, logical(1))
  if (sum(valid) < 2L) {
    return(make_degenerate_row(scenario_id, G, total_n, pattern, p, rho, n_per_group, sum(valid)))
  }

  mat <- do.call(rbind, rep_list[valid])
  summary_df <- summarize_replicates(mat)

  cbind(
    data.frame(
      scenario_id = scenario_id,
      G = G,
      total_n = total_n,
      pattern = pattern,
      p = p,
      rho = rho,
      n_per_group = paste(n_per_group, collapse = ","),
      avg_group_size = mean(n_per_group),
      min_group_size = min(n_per_group),
      degenerate = FALSE,
      stringsAsFactors = FALSE
    ),
    summary_df
  )
}
