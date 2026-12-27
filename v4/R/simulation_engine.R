# ==============================================================================
# v4/R/simulation_engine.R
# Intensive 10-Scenario Monte Carlo Engine with Exact MCSEs, Sequential
# Convergence Tracking, Exact HC3 Wald Test, Restricted vs Unrestricted Wild
# Multiplier Bootstrap, Stage 1 HC3 Test, and Per-Replicate Dirichlet Allocation
#
# Scenarios (S1-S10):
#   S1 : Null (common means, intercepts, slopes; Gaussian homoscedastic)
#   S2 : Covariate shift only (shifted means, common linear slopes)
#   S3 : Dense slope heterogeneity (linear ramp on x1 and x2)
#   S4 : Combined mean shift + slope heterogeneity
#   S5 : Nonlinear misspecification (0.45 * (x1^2 - 1)) + covariate shift
#   S6 : Tiny slope heterogeneity (10x smaller than S3; large-N trap)
#   S7 : 4x heteroscedastic common slopes (smallest groups noisiest)
#   S8 : Pure Simpson's paradox (strong mean shift + opposing intercepts)
#   S9 : Sparse rogue subgroup (G - 1 identical groups; 1 group flips sign)
#   S10: Heavy-tailed skewed non-Gaussian errors (t_3 + chi^2_3 mix) + 4x het.
# ==============================================================================

make_equicorr_sigma <- function(p, rho = 0.2) {
  sigma <- matrix(rho, nrow = p, ncol = p)
  diag(sigma) <- 1.0
  sigma
}

make_base_beta <- function(p = 2L) {
  if (p == 2L) return(c(1.0, 0.8, -0.5))
  c(1.0, 0.8, -0.5, rep(c(0.4, -0.3), length.out = p - 2L))
}

allocate_group_sizes <- function(total_n, G, pattern = c("balanced", "mild", "strong", "random"),
                                 min_per_group = 5L) {
  pattern <- match.arg(pattern)
  if (G * min_per_group > total_n) min_per_group <- max(2L, floor(total_n / G))

  weights <- switch(
    pattern,
    balanced = rep(1.0, G),
    mild     = seq(1.2, 0.8, length.out = G),
    strong   = seq(G, 1.0, length.out = G),
    random   = rgamma(G, shape = 1.0, rate = 1.0)
  )

  sizes <- pmax(as.integer(min_per_group), as.integer(floor(total_n * weights / sum(weights))))
  while (sum(sizes) > total_n) {
    sizes[which.max(sizes)] <- sizes[which.max(sizes)] - 1L
  }
  rem <- total_n - sum(sizes)
  if (rem > 0L) {
    top_idx <- order(weights, decreasing = TRUE)
    for (i in seq_len(min(rem, G))) sizes[top_idx[i]] <- sizes[top_idx[i]] + 1L
    if (sum(sizes) < total_n) sizes[top_idx[1L]] <- sizes[top_idx[1L]] + (total_n - sum(sizes))
  }
  sizes
}

make_scenario_spec <- function(scenario_id, G, p = 2L, rho = 0.2, n_per_group = NULL) {
  base_beta <- make_base_beta(p)
  mu_mat <- matrix(0.0, nrow = G, ncol = p)
  beta_mat <- matrix(rep(base_beta, each = G), nrow = G, ncol = p + 1L)
  sigma_vec <- rep(1.0, G)
  nl_gamma <- 0.0
  error_dist <- "gaussian"

  if (scenario_id %in% c("S2", "S4", "S5")) {
    mu_mat <- matrix(rep(seq(-0.5, 0.5, length.out = G), times = p), nrow = G, ncol = p)
  }
  if (scenario_id %in% c("S3", "S4")) {
    beta_mat[, 2L] <- beta_mat[, 2L] + seq(-0.4, 0.4, length.out = G)
    if (p >= 2L) beta_mat[, 3L] <- beta_mat[, 3L] + seq(0.2, -0.2, length.out = G)
  }
  if (scenario_id == "S5") nl_gamma <- 0.45
  if (scenario_id == "S6") {
    beta_mat[, 2L] <- beta_mat[, 2L] + seq(-0.04, 0.04, length.out = G)
    if (p >= 2L) beta_mat[, 3L] <- beta_mat[, 3L] + seq(0.02, -0.02, length.out = G)
  }
  if (scenario_id %in% c("S7", "S10")) {
    ord <- if (!is.null(n_per_group)) order(n_per_group) else seq_len(G)
    sigma_vec[ord] <- seq(2.0, 0.5, length.out = G)
  }
  if (scenario_id == "S8") {
    mu_mat[, 1L] <- seq(-1.5, 1.5, length.out = G)
    beta_mat[, 1L] <- beta_mat[, 1L] + seq(2.5, -2.5, length.out = G)
  }
  if (scenario_id == "S9") {
    # Sparse rogue subgroup: median-sized stratum shifts x1 slope by -0.50 (G-1 groups unchanged).
    rogue_idx <- max(1L, ceiling(G / 2L))
    beta_mat[rogue_idx, 2L] <- beta_mat[rogue_idx, 2L] - 0.50
  }
  if (scenario_id == "S10") {
    # Heavy-tailed & skewed standardized non-Gaussian errors (0.5*t_3/sqrt(3) + 0.5*(chisq_3 - 3)/sqrt(6))
    # scaled to unit variance before multiplying by heteroscedastic sigma_vec.
    error_dist <- "skew_heavy"
  }

  list(
    scenario_id = scenario_id, G = G, p = p, rho = rho,
    base_beta = base_beta, mu_mat = mu_mat, beta_mat = beta_mat,
    sigma_vec = sigma_vec, nl_gamma = nl_gamma, error_dist = error_dist,
    chol_x = chol(make_equicorr_sigma(p, rho))
  )
}

draw_errors <- function(N, error_dist) {
  if (error_dist == "gaussian") return(rnorm(N))
  # Mixture of standardized t_3 (heavy symmetric tails) and standardized chi^2_3 (strong right skew).
  # Unit variance check: both components have mean 0 and variance 1, so any mixture has mean 0, var 1.
  is_t <- runif(N) < 0.5
  eps <- numeric(N)
  n_t <- sum(is_t)
  if (n_t > 0L) eps[is_t] <- rt(n_t, df = 3) / sqrt(3.0)
  if (n_t < N) eps[!is_t] <- (rchisq(N - n_t, df = 3) - 3.0) / sqrt(6.0)
  eps
}

simulate_grouped_data <- function(spec, n_per_group) {
  G <- spec$G
  p <- spec$p
  N <- sum(n_per_group)

  X <- matrix(rnorm(N * p), nrow = N, ncol = p) %*% spec$chol_x
  group_idx <- rep.int(seq_len(G), times = n_per_group)

  if (any(spec$mu_mat != 0)) {
    X <- X + spec$mu_mat[group_idx, , drop = FALSE]
  }

  eta <- spec$beta_mat[group_idx, 1L] +
    rowSums(X * spec$beta_mat[group_idx, -1L, drop = FALSE])
  if (spec$nl_gamma != 0) eta <- eta + spec$nl_gamma * (X[, 1L]^2 - 1.0)

  y <- eta + spec$sigma_vec[group_idx] * draw_errors(N, spec$error_dist)
  colnames(X) <- paste0("x", seq_len(p))

  list(
    X = X, y = y, group_idx = group_idx, n_per_group = n_per_group,
    starts = cumsum(c(1L, head(n_per_group, -1L))),
    ends = cumsum(n_per_group)
  )
}

invert_spd <- function(M) {
  inv <- tryCatch(chol2inv(chol(M)), error = function(e) NULL)
  if (is.null(inv)) inv <- tryCatch(solve(M), error = function(e) NULL)
  inv
}

fit_fast_ols_ladder <- function(train) {
  X <- train$X
  y <- train$y
  n_per_group <- train$n_per_group
  G <- length(n_per_group)
  p <- ncol(X)
  k <- p + 1L
  N <- length(y)

  A_pool <- matrix(0.0, k, k)
  b_pool <- numeric(k)
  yy_total <- 0.0

  Sxx_within <- matrix(0.0, p, p)
  Sxy_within <- numeric(p)
  Syy_within <- 0.0

  group_means <- matrix(0.0, G, p)
  group_ybar <- numeric(G)
  beta_g <- matrix(NA_real_, G, k)
  A_g_inv_list <- vector("list", G)
  rss_g <- numeric(G)

  for (g in seq_len(G)) {
    idx <- train$starts[g]:train$ends[g]
    ng <- n_per_group[g]
    Xg <- cbind(1.0, X[idx, , drop = FALSE])
    yg <- y[idx]

    Ag <- crossprod(Xg)
    bg <- as.vector(crossprod(Xg, yg))
    yyg <- sum(yg * yg)

    A_pool <- A_pool + Ag
    b_pool <- b_pool + bg
    yy_total <- yy_total + yyg

    xbar_g <- Ag[1L, -1L] / ng
    ybar_g <- bg[1L] / ng
    group_means[g, ] <- xbar_g
    group_ybar[g] <- ybar_g

    Sxx_within <- Sxx_within + (Ag[-1L, -1L, drop = FALSE] - ng * tcrossprod(xbar_g))
    Sxy_within <- Sxy_within + (bg[-1L] - ng * xbar_g * ybar_g)
    Syy_within <- Syy_within + max(0.0, yyg - ng * ybar_g * ybar_g)

    if (ng < k + 1L) return(NULL)
    Ag_inv <- invert_spd(Ag)
    if (is.null(Ag_inv)) return(NULL)

    bh <- as.vector(Ag_inv %*% bg)
    beta_g[g, ] <- bh
    A_g_inv_list[[g]] <- Ag_inv
    rss_g[g] <- max(0.0, yyg - sum(bg * bh))
  }

  A_pool_inv <- invert_spd(A_pool)
  Sxx_inv <- invert_spd(Sxx_within)
  df_m3 <- N - G * k
  if (is.null(A_pool_inv) || is.null(Sxx_inv) || df_m3 <= 0L) return(NULL)

  beta_pool <- as.vector(A_pool_inv %*% b_pool)
  beta_fe_slopes <- as.vector(Sxx_inv %*% Sxy_within)
  alpha_fe <- group_ybar - as.vector(group_means %*% beta_fe_slopes)

  rss_m2 <- max(0.0, Syy_within - sum(Sxy_within * beta_fe_slopes))
  rss_m3 <- sum(rss_g)
  sigma2_full <- rss_m3 / df_m3

  num_df <- (G - 1L) * p
  f_stat <- max(0.0, (rss_m2 - rss_m3) / num_df) / max(sigma2_full, 1e-12)
  f_pval <- pf(f_stat, num_df, df_m3, lower.tail = FALSE)

  list(
    beta_pool = beta_pool,
    beta_fe_slopes = beta_fe_slopes,
    alpha_fe = alpha_fe,
    beta_g = beta_g,
    A_pool_inv = A_pool_inv,
    A_g_inv_list = A_g_inv_list,
    Sxx_inv = Sxx_inv,
    group_means = group_means,
    sigma2_full = sigma2_full,
    f_stat = f_stat,
    f_pval = f_pval
  )
}

#' Compute Stage 1 HC3 Bootstrap, Exact HC3 Wald Test, and BOTH Restricted (M2)
#' and Unrestricted (M4) Stage 2 Simultaneous HC3 Rademacher Multiplier Bootstraps.
compute_fast_v4_inference <- function(train, fit, n_boot = 1000L, alpha = 0.05) {
  X <- train$X
  y <- train$y
  n_per_group <- train$n_per_group
  G <- length(n_per_group)
  p <- ncol(X)
  N <- length(y)

  # Build within-group centered X_tilde and M2 restricted residuals.
  X_tilde <- matrix(0.0, N, p)
  e_m2 <- numeric(N)
  for (g in seq_len(G)) {
    idx <- train$starts[g]:train$ends[g]
    Xg_raw <- X[idx, , drop = FALSE]
    X_tilde[idx, ] <- sweep(Xg_raw, 2L, fit$group_means[g, ], "-")
    e_m2[idx] <- y[idx] - (fit$alpha_fe[g] + as.vector(Xg_raw %*% fit$beta_fe_slopes))
  }
  X_tilde_Sinv <- X_tilde %*% fit$Sxx_inv
  h_m2_slp <- rowSums(X_tilde_Sinv * X_tilde)
  h_m2 <- numeric(N)
  for (g in seq_len(G)) {
    idx <- train$starts[g]:train$ends[g]
    h_m2[idx] <- (1.0 / n_per_group[g]) + h_m2_slp[idx]
  }
  e_m2_hc3 <- e_m2 / pmax(1.0 - h_m2, 1e-6)

  # Unconstrained M4 residuals, leverages, and subgroup influence matrices (both unres and res).
  e_m4_hc3 <- numeric(N)
  psi_sub_unres <- matrix(0.0, N, p)
  psi_sub_res <- matrix(0.0, N, p)

  # Accumulators for exact block-GLS HC3 Wald test.
  P_list <- vector("list", G)
  P_sum <- matrix(0.0, p, p)
  Pb_sum <- numeric(p)
  wald_ok <- TRUE
  slopes_g <- fit$beta_g[, -1L, drop = FALSE]

  for (g in seq_len(G)) {
    idx <- train$starts[g]:train$ends[g]
    Xg <- cbind(1.0, X[idx, , drop = FALSE])
    yg <- y[idx]
    bh <- fit$beta_g[g, ]
    Ag_inv <- fit$A_g_inv_list[[g]]

    eg <- yg - as.vector(Xg %*% bh)
    XgA <- Xg %*% Ag_inv
    hg <- rowSums(XgA * Xg)
    eg_hc3 <- eg / pmax(1.0 - hg, 1e-6)
    e_m4_hc3[idx] <- eg_hc3

    XgA_slp <- XgA[, -1L, drop = FALSE]
    psi_g_unres <- XgA_slp * eg_hc3
    psi_sub_unres[idx, ] <- psi_g_unres
    psi_sub_res[idx, ] <- XgA_slp * e_m2_hc3[idx]

    if (wald_ok) {
      Vg <- crossprod(psi_g_unres)
      Pg <- invert_spd(Vg)
      if (is.null(Pg)) {
        wald_ok <- FALSE
      } else {
        P_list[[g]] <- Pg
        P_sum <- P_sum + Pg
        Pb_sum <- Pb_sum + as.vector(Pg %*% slopes_g[g, ])
      }
    }
  }

  # Exact HC3 Wald statistic and chi^2_{(G-1)p} p-value.
  hc3_wald_pval <- NA_real_
  if (wald_ok) {
    P_sum_inv <- invert_spd(P_sum)
    if (!is.null(P_sum_inv)) {
      beta_gls <- as.vector(P_sum_inv %*% Pb_sum)
      w_stat <- 0.0
      for (g in seq_len(G)) {
        d <- slopes_g[g, ] - beta_gls
        w_stat <- w_stat + as.numeric(crossprod(d, P_list[[g]] %*% d))
      }
      hc3_wald_pval <- pchisq(max(0.0, w_stat), df = (G - 1L) * p, lower.tail = FALSE)
    }
  }

  # Stage 1 HC3 influence difference (beta_FE - beta_pool).
  X_full_Ainv_slp <- (cbind(1.0, X) %*% fit$A_pool_inv)[, -1L, drop = FALSE]
  psi_stage1 <- (X_tilde_Sinv - X_full_Ainv_slp) * e_m2_hc3
  se_s1_hc3 <- sqrt(pmax(colSums(psi_stage1^2), 1e-12))
  obs_s1_max_z <- max(abs(fit$beta_fe_slopes - fit$beta_pool[-1L]) / se_s1_hc3)

  # Stage 2 HC3 SEs under both unrestricted (M4) and restricted (M2) residuals.
  psi_fe_unres <- X_tilde_Sinv * e_m4_hc3
  psi_fe_unres_sq <- colSums(psi_fe_unres^2)

  psi_fe_res <- X_tilde_Sinv * e_m2_hc3
  psi_fe_res_sq <- colSums(psi_fe_res^2)

  se_unres <- matrix(0.0, G, p)
  se_res <- matrix(0.0, G, p)
  for (g in seq_len(G)) {
    idx <- train$starts[g]:train$ends[g]

    in_u <- psi_sub_unres[idx, , drop = FALSE] - psi_fe_unres[idx, , drop = FALSE]
    out_u <- pmax(0.0, psi_fe_unres_sq - colSums(psi_fe_unres[idx, , drop = FALSE]^2))
    se_unres[g, ] <- sqrt(pmax(colSums(in_u^2) + out_u, 1e-12))

    in_r <- psi_sub_res[idx, , drop = FALSE] - psi_fe_res[idx, , drop = FALSE]
    out_r <- pmax(0.0, psi_fe_res_sq - colSums(psi_fe_res[idx, , drop = FALSE]^2))
    se_res[g, ] <- sqrt(pmax(colSums(in_r^2) + out_r, 1e-12))
  }

  diff_stage2 <- abs(sweep(slopes_g, 2L, fit$beta_fe_slopes, "-"))
  obs_unres_max_z <- max(diff_stage2 / se_unres)
  obs_res_max_z <- max(diff_stage2 / se_res)

  # Batched Rademacher multiplier bootstrap (keeps peak memory small even at N=30,000, n_boot=1000).
  batch_size <- if (N >= 15000L) 250L else 500L
  n_batches <- ceiling(n_boot / batch_size)
  boot_s1 <- numeric(n_boot)
  boot_unres <- numeric(n_boot)
  boot_res <- numeric(n_boot)
  pos <- 1L

  for (b_i in seq_len(n_batches)) {
    cur_b <- min(batch_size, n_boot - pos + 1L)
    cols <- pos:(pos + cur_b - 1L)

    V <- matrix(2.0 * (runif(N * cur_b) < 0.5) - 1.0, nrow = N, ncol = cur_b)

    # Stage 1 simultaneous max Z (fast p-row vectorized loop).
    z_s1_b <- abs(crossprod(psi_stage1, V)) / se_s1_hc3
    s1_max <- z_s1_b[1L, ]
    if (p > 1L) for (j in 2L:p) s1_max <- pmax(s1_max, z_s1_b[j, ])
    boot_s1[cols] <- s1_max

    # Stage 2 unrestricted and restricted simultaneous max Z (fast p-row loop).
    sum_fe_u <- crossprod(psi_fe_unres, V)
    sum_fe_r <- crossprod(psi_fe_res, V)
    max_u <- numeric(cur_b)
    max_r <- numeric(cur_b)

    for (g in seq_len(G)) {
      idx <- train$starts[g]:train$ends[g]
      Vg <- V[idx, , drop = FALSE]
      z_u <- abs(crossprod(psi_sub_unres[idx, , drop = FALSE], Vg) - sum_fe_u) / se_unres[g, ]
      z_r <- abs(crossprod(psi_sub_res[idx, , drop = FALSE], Vg) - sum_fe_r) / se_res[g, ]
      for (j in seq_len(p)) {
        max_u <- pmax(max_u, z_u[j, ])
        max_r <- pmax(max_r, z_r[j, ])
      }
    }

    boot_unres[cols] <- max_u
    boot_res[cols] <- max_r
    pos <- pos + cur_b
  }

  p_s1 <- (1.0 + sum(boot_s1 >= obs_s1_max_z)) / (n_boot + 1.0)
  p_unres <- (1.0 + sum(boot_unres >= obs_unres_max_z)) / (n_boot + 1.0)
  p_res <- (1.0 + sum(boot_res >= obs_res_max_z)) / (n_boot + 1.0)

  list(
    hc3_wald_reject = as.numeric(is.finite(hc3_wald_pval) && hc3_wald_pval < alpha),
    s1_z_hc3_max = obs_s1_max_z,
    s1_boot_reject = as.numeric(p_s1 < alpha),
    z_unres_max = obs_unres_max_z,
    boot_unres_crit = as.numeric(quantile(boot_unres, probs = 1.0 - alpha, names = FALSE)),
    boot_unres_reject = as.numeric(p_unres < alpha),
    z_res_max = obs_res_max_z,
    boot_res_crit = as.numeric(quantile(boot_res, probs = 1.0 - alpha, names = FALSE)),
    boot_res_reject = as.numeric(p_res < alpha)
  )
}

fit_mixed_model_safely <- function(train, test, diag_random_slopes = NULL) {
  if (!requireNamespace("lme4", quietly = TRUE)) stop("Package 'lme4' is required.")
  G <- length(train$n_per_group)
  p <- ncol(train$X)
  pred_names <- colnames(train$X)
  df_tr <- data.frame(
    group = factor(paste0("g", train$group_idx), levels = paste0("g", seq_len(G))),
    y = train$y, train$X
  )

  use_diag <- if (is.null(diag_random_slopes)) (p > 2L) else isTRUE(diag_random_slopes)
  bar_op <- if (use_diag) "||" else "|"
  rhs <- paste(pred_names, collapse = " + ")
  fm <- as.formula(sprintf("y ~ %s + (1 + %s %s group)", rhs, rhs, bar_op))

  fit <- suppressMessages(suppressWarnings(tryCatch(
    lme4::lmer(fm, data = df_tr, REML = TRUE,
               control = lme4::lmerControl(calc.derivs = FALSE)),
    error = function(e) NULL
  )))
  if (is.null(fit)) {
    return(list(rmse_m5 = NA_real_, re_sd_x1 = NA_real_, is_singular = NA_real_))
  }

  re_mat <- as.matrix(lme4::ranef(fit)$group)
  fe_vec <- lme4::fixef(fit)
  coef_m5 <- sweep(re_mat[, names(fe_vec), drop = FALSE], 2L, fe_vec, "+")
  coef_m5 <- coef_m5[paste0("g", seq_len(G)), , drop = FALSE]

  rmse_g <- numeric(G)
  for (g in seq_len(G)) {
    idx <- test$starts[g]:test$ends[g]
    pred <- coef_m5[g, 1L] + as.vector(test$X[idx, , drop = FALSE] %*% coef_m5[g, -1L])
    rmse_g[g] <- sqrt(mean((test$y[idx] - pred)^2))
  }

  vc <- as.data.frame(lme4::VarCorr(fit))
  x1_hit <- which(grepl("^group", vc$grp) & is.na(vc$var2) & vc$var1 == "x1")
  re_sd_x1 <- if (length(x1_hit) >= 1L) vc$sdcor[x1_hit[1L]] else NA_real_

  list(
    rmse_m5 = mean(rmse_g),
    re_sd_x1 = re_sd_x1,
    is_singular = as.numeric(lme4::isSingular(fit, tol = 1e-4))
  )
}

evaluate_single_replicate_v4 <- function(
  scenario_id, G, total_n, pattern, p, rho,
  n_per_group_fixed = NULL, spec_fixed = NULL,
  n_test_per_group = 250L, alpha = 0.05,
  run_bootstrap = FALSE, n_boot = 1000L, fit_mixed = FALSE
) {
  # Fix v3 bug: under pattern == "random", draw fresh Dirichlet sizes on EVERY replicate!
  if (pattern == "random" || is.null(n_per_group_fixed)) {
    n_per_group <- allocate_group_sizes(total_n, G, pattern, min_per_group = max(5L, p + 3L))
    spec <- make_scenario_spec(scenario_id, G = G, p = p, rho = rho, n_per_group = n_per_group)
  } else {
    n_per_group <- n_per_group_fixed
    spec <- spec_fixed
  }

  train <- simulate_grouped_data(spec, n_per_group)
  test <- simulate_grouped_data(spec, rep.int(as.integer(n_test_per_group), G))

  fit <- fit_fast_ols_ladder(train)
  if (is.null(fit)) return(NULL)

  slopes_g <- fit$beta_g[, -1L, drop = FALSE]
  slopes_pool <- fit$beta_pool[-1L]
  slopes_fe <- fit$beta_fe_slopes

  x_sd <- apply(train$X, 2L, sd)
  y_sd <- sd(train$y)
  stage1_prac <- max(abs(slopes_fe - slopes_pool) * x_sd / max(y_sd, 1e-12))
  stage1_sign_flip <- as.numeric(any(sign(slopes_fe) != sign(slopes_pool)))

  diff_stage2 <- abs(sweep(slopes_g, 2L, slopes_fe, "-"))
  stage2_prac_max <- max(apply(diff_stage2, 2L, max) * x_sd / max(y_sd, 1e-12))

  # Homoscedastic exact-SE Stage 2 Z-drift.
  se_s2_hom <- matrix(0.0, G, p)
  sxx_inv_diag <- diag(fit$Sxx_inv)
  for (g in seq_len(G)) {
    ag_diag <- diag(fit$A_g_inv_list[[g]])[-1L]
    se_s2_hom[g, ] <- sqrt(pmax(fit$sigma2_full * pmax(ag_diag - sxx_inv_diag, 1e-12), 1e-12))
  }
  z_s2_hom_max <- max(diff_stage2 / se_s2_hom)
  z_bonf <- qnorm(1.0 - alpha / (2.0 * G * p))

  # Pairwise sign stability.
  ssr_j <- apply(slopes_g, 2L, function(b) {
    (choose(sum(b > 0), 2) + choose(sum(b < 0), 2) + choose(sum(b == 0), 2)) / choose(G, 2)
  })
  ssr_below_1 <- as.numeric(min(ssr_j) < 1.0)

  # Out-of-sample RMSE across M1, M2, M4, and F-Pre-Test.
  rmse_m1_g <- numeric(G); rmse_m2_g <- numeric(G); rmse_m4_g <- numeric(G)
  for (g in seq_len(G)) {
    idx <- test$starts[g]:test$ends[g]
    Xg_te <- test$X[idx, , drop = FALSE]
    yg_te <- test$y[idx]
    rmse_m1_g[g] <- sqrt(mean((yg_te - (fit$beta_pool[1L] + as.vector(Xg_te %*% slopes_pool)))^2))
    rmse_m2_g[g] <- sqrt(mean((yg_te - (fit$alpha_fe[g] + as.vector(Xg_te %*% slopes_fe)))^2))
    rmse_m4_g[g] <- sqrt(mean((yg_te - (fit$beta_g[g, 1L] + as.vector(Xg_te %*% slopes_g[g, ])))^2))
  }

  f_reject <- as.numeric(fit$f_pval < alpha)
  rmse_m1 <- mean(rmse_m1_g)
  rmse_m2 <- mean(rmse_m2_g)
  rmse_m4 <- mean(rmse_m4_g)
  rmse_pretest <- if (f_reject == 1.0) rmse_m4 else rmse_m2

  inf_out <- list(
    hc3_wald_reject = NA_real_, s1_z_hc3_max = NA_real_, s1_boot_reject = NA_real_,
    z_unres_max = NA_real_, boot_unres_crit = NA_real_, boot_unres_reject = NA_real_,
    z_res_max = NA_real_, boot_res_crit = NA_real_, boot_res_reject = NA_real_
  )
  if (isTRUE(run_bootstrap)) {
    inf_out <- compute_fast_v4_inference(train, fit, n_boot = n_boot, alpha = alpha)
  }

  # Stage 2 practical-decision flags under delta in {0.05, 0.10, 0.15, 0.20} using restricted boot.
  s2_stat <- if (is.finite(inf_out$boot_res_reject)) inf_out$boot_res_reject else 0.0
  flag_d05 <- as.numeric(s2_stat == 1.0 && (stage2_prac_max >= 0.05 || ssr_below_1 == 1.0))
  flag_d10 <- as.numeric(s2_stat == 1.0 && (stage2_prac_max >= 0.10 || ssr_below_1 == 1.0))
  flag_d15 <- as.numeric(s2_stat == 1.0 && (stage2_prac_max >= 0.15 || ssr_below_1 == 1.0))
  flag_d20 <- as.numeric(s2_stat == 1.0 && (stage2_prac_max >= 0.20 || ssr_below_1 == 1.0))

  m5_out <- list(rmse_m5 = NA_real_, re_sd_x1 = NA_real_, is_singular = NA_real_)
  if (isTRUE(fit_mixed)) {
    m5_out <- fit_mixed_model_safely(train, test, diag_random_slopes = (p > 2L))
  }

  c(
    min_ng = min(n_per_group),
    stage1_prac = stage1_prac,
    stage1_sign_flip = stage1_sign_flip,
    s1_boot_reject = inf_out$s1_boot_reject,
    hom_bonf_reject = as.numeric(z_s2_hom_max > z_bonf),
    f_reject = f_reject,
    hc3_wald_reject = inf_out$hc3_wald_reject,
    z_unres_max = inf_out$z_unres_max,
    boot_unres_crit = inf_out$boot_unres_crit,
    boot_unres_reject = inf_out$boot_unres_reject,
    z_res_max = inf_out$z_res_max,
    boot_res_crit = inf_out$boot_res_crit,
    boot_res_reject = inf_out$boot_res_reject,
    stage2_prac_max = stage2_prac_max,
    ssr_below_1 = ssr_below_1,
    s2_flag_d05 = flag_d05,
    s2_flag_d10 = flag_d10,
    s2_flag_d15 = flag_d15,
    s2_flag_d20 = flag_d20,
    rmse_m1 = rmse_m1,
    rmse_m2 = rmse_m2,
    rmse_m4 = rmse_m4,
    rmse_pretest = rmse_pretest,
    tpg_m1 = rmse_m1 - rmse_m4,
    tpg_m2 = rmse_m2 - rmse_m4,
    rmse_m5 = m5_out$rmse_m5,
    re_sd_x1 = m5_out$re_sd_x1,
    m5_singular = m5_out$is_singular,
    m5_beats_m4 = if (is.finite(m5_out$rmse_m5)) as.numeric(m5_out$rmse_m5 < rmse_m4) else NA_real_,
    m5_beats_m2 = if (is.finite(m5_out$rmse_m5)) as.numeric(m5_out$rmse_m5 < rmse_m2) else NA_real_,
    m5_beats_pretest = if (is.finite(m5_out$rmse_m5)) as.numeric(m5_out$rmse_m5 < rmse_pretest) else NA_real_
  )
}

#' Summarize a matrix of replicate rows with exact means and MCSEs.
summarize_rep_matrix <- function(mat, meta) {
  safe_mean <- function(col) {
    v <- mat[, col]; v <- v[is.finite(v)]
    if (length(v) == 0L) NA_real_ else mean(v)
  }
  safe_mcse <- function(col) {
    v <- mat[, col]; v <- v[is.finite(v)]
    if (length(v) < 2L) NA_real_ else sd(v) / sqrt(length(v))
  }

  data.frame(
    scenario_id = meta$scenario_id,
    G = meta$G,
    total_n = meta$total_n,
    pattern = meta$pattern,
    p = meta$p,
    rho = meta$rho,
    min_group_size = safe_mean("min_ng"),
    n_reps = nrow(mat),
    mean_stage1_prac = safe_mean("stage1_prac"),
    stage1_flip_rate = safe_mean("stage1_sign_flip"),
    s1_boot_rate = safe_mean("s1_boot_reject"),
    mcse_s1_boot = safe_mcse("s1_boot_reject"),
    f_reject_rate = safe_mean("f_reject"),
    mcse_f_reject = safe_mcse("f_reject"),
    hom_bonf_rate = safe_mean("hom_bonf_reject"),
    hc3_wald_rate = safe_mean("hc3_wald_reject"),
    mcse_hc3_wald = safe_mcse("hc3_wald_reject"),
    mean_z_unres_max = safe_mean("z_unres_max"),
    mean_boot_unres_crit = safe_mean("boot_unres_crit"),
    boot_unres_rate = safe_mean("boot_unres_reject"),
    mcse_boot_unres = safe_mcse("boot_unres_reject"),
    mean_z_res_max = safe_mean("z_res_max"),
    mean_boot_res_crit = safe_mean("boot_res_crit"),
    boot_res_rate = safe_mean("boot_res_reject"),
    mcse_boot_res = safe_mcse("boot_res_reject"),
    mean_stage2_prac_max = safe_mean("stage2_prac_max"),
    mcse_stage2_prac = safe_mcse("stage2_prac_max"),
    share_ssr_below_1 = safe_mean("ssr_below_1"),
    s2_flag_d05 = safe_mean("s2_flag_d05"),
    s2_flag_d10 = safe_mean("s2_flag_d10"),
    s2_flag_d15 = safe_mean("s2_flag_d15"),
    s2_flag_d20 = safe_mean("s2_flag_d20"),
    mean_rmse_m1 = safe_mean("rmse_m1"),
    mcse_rmse_m1 = safe_mcse("rmse_m1"),
    mean_rmse_m2 = safe_mean("rmse_m2"),
    mcse_rmse_m2 = safe_mcse("rmse_m2"),
    mean_rmse_m4 = safe_mean("rmse_m4"),
    mcse_rmse_m4 = safe_mcse("rmse_m4"),
    mean_rmse_pretest = safe_mean("rmse_pretest"),
    mcse_rmse_pretest = safe_mcse("rmse_pretest"),
    mean_tpg_m1 = safe_mean("tpg_m1"),
    mean_tpg_m2 = safe_mean("tpg_m2"),
    mean_rmse_m5 = safe_mean("rmse_m5"),
    mcse_rmse_m5 = safe_mcse("rmse_m5"),
    mean_re_sd_x1 = safe_mean("re_sd_x1"),
    mcse_re_sd_x1 = safe_mcse("re_sd_x1"),
    m5_singular_rate = safe_mean("m5_singular"),
    m5_beats_m4_rate = safe_mean("m5_beats_m4"),
    m5_beats_m2_rate = safe_mean("m5_beats_m2"),
    m5_beats_pretest_rate = safe_mean("m5_beats_pretest"),
    stringsAsFactors = FALSE
  )
}

#' Run a v4 Monte Carlo cell, returning both the final summary and sequential
#' convergence checkpoints (e.g., at 500, 1000, 2000 reps).
run_v4_cell <- function(
  scenario_id, G, total_n, pattern, p = 2L, rho = 0.2, reps = 2000L,
  run_bootstrap = FALSE, n_boot = 1000L, fit_mixed = FALSE,
  checkpoints = c(500L, 1000L, 2000L),
  alloc_seed = 1L, rep_seed = 1L
) {
  n_per_group_fixed <- NULL
  spec_fixed <- NULL
  if (pattern != "random") {
    set.seed(alloc_seed)
    n_per_group_fixed <- allocate_group_sizes(total_n, G, pattern, min_per_group = max(5L, p + 3L))
    if (min(n_per_group_fixed) < p + 2L) return(NULL)
    spec_fixed <- make_scenario_spec(scenario_id, G = G, p = p, rho = rho,
                                     n_per_group = n_per_group_fixed)
  } else {
    if (floor(total_n / G) < p + 2L) return(NULL)
  }

  set.seed(rep_seed)
  rep_list <- vector("list", reps)
  for (r in seq_len(reps)) {
    rep_list[[r]] <- evaluate_single_replicate_v4(
      scenario_id = scenario_id, G = G, total_n = total_n, pattern = pattern,
      p = p, rho = rho,
      n_per_group_fixed = n_per_group_fixed, spec_fixed = spec_fixed,
      run_bootstrap = run_bootstrap, n_boot = n_boot, fit_mixed = fit_mixed
    )
  }
  valid <- !vapply(rep_list, is.null, logical(1))
  if (sum(valid) < 2L) return(NULL)

  mat <- do.call(rbind, rep_list[valid])
  meta <- list(scenario_id = scenario_id, G = G, total_n = total_n,
               pattern = pattern, p = p, rho = rho)

  final_row <- summarize_rep_matrix(mat, meta)

  ckpts <- sort(unique(checkpoints[checkpoints <= nrow(mat)]))
  if (length(ckpts) == 0L || tail(ckpts, 1L) != nrow(mat)) ckpts <- c(ckpts, nrow(mat))
  conv_rows <- do.call(rbind, lapply(ckpts, function(k) {
    sub_row <- summarize_rep_matrix(mat[seq_len(k), , drop = FALSE], meta)
    sub_row$checkpoint_reps <- k
    sub_row
  }))

  list(summary = final_row, convergence = conv_rows)
}
