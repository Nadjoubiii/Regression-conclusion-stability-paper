# ==============================================================================
# v3/R/simulation_engine.R
# Readable, Modular Monte Carlo Simulation Engine for the Two-Stage Audit
#
# Scenarios supported:
#   S1_null              : Common means, intercepts, and slopes
#   S2_covshift          : Shifted predictor means, common linear slopes
#   S3_slope_het         : Common means, heterogeneous slopes (x1, x2)
#   S4_combined          : Shifted means + heterogeneous slopes
#   S5_nonlinear         : Identical nonlinear mean y ~ x1^2 + shifted means
#   S6_tiny_het          : 10x smaller slope heterogeneity (large-n F-test trap)
#   S7_heteroscedastic   : Common slopes + 4x subgroup error-SD variation
#   S8_simpson_intercept : Pure intercept confounding + shifted means (Stage 1
#                          flips pooled sign; Stage 2 slopes are identical!)
# ==============================================================================

#' Create equicorrelation covariance matrix of dimension p.
make_equicorr_sigma <- function(p, rho = 0.2) {
  sigma <- matrix(rho, nrow = p, ncol = p)
  diag(sigma) <- 1.0
  sigma
}

#' Default baseline parameter vector (intercept + p slopes).
make_base_beta <- function(p = 2L) {
  if (p == 2L) return(c(1.0, 0.8, -0.5))
  c(1.0, 0.8, -0.5, rep(c(0.4, -0.3), length.out = p - 2L))
}

#' Allocate integer subgroup sizes under balanced, mild, strong, or Dirichlet-random patterns.
allocate_group_sizes <- function(total_n, G, pattern = c("balanced", "mild", "strong", "random"),
                                 min_per_group = 5L) {
  pattern <- match.arg(pattern)
  if (G * min_per_group > total_n) {
    min_per_group <- max(2L, floor(total_n / G))
  }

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
  remainder <- total_n - sum(sizes)
  if (remainder > 0L) {
    top_idx <- order(weights, decreasing = TRUE)
    for (i in seq_len(min(remainder, G))) {
      sizes[top_idx[i]] <- sizes[top_idx[i]] + 1L
    }
    if (sum(sizes) < total_n) {
      sizes[top_idx[1L]] <- sizes[top_idx[1L]] + (total_n - sum(sizes))
    }
  }
  sizes
}

#' Build a self-documenting data-generating specification for any scenario S1-S8.
make_scenario_spec <- function(scenario_id, G, p = 2L, rho = 0.2, n_per_group = NULL) {
  base_beta <- make_base_beta(p)
  mu_mat <- matrix(0.0, nrow = G, ncol = p)
  beta_mat <- matrix(rep(base_beta, each = G), nrow = G, ncol = p + 1L)
  sigma_vec <- rep(1.0, G)
  nl_gamma <- 0.0

  if (scenario_id %in% c("S2", "S4", "S5")) {
    mu_mat <- matrix(rep(seq(-0.5, 0.5, length.out = G), times = p), nrow = G, ncol = p)
  }
  if (scenario_id %in% c("S3", "S4")) {
    beta_mat[, 2L] <- beta_mat[, 2L] + seq(-0.4, 0.4, length.out = G)
    if (p >= 2L) beta_mat[, 3L] <- beta_mat[, 3L] + seq(0.2, -0.2, length.out = G)
  }
  if (scenario_id == "S5") {
    nl_gamma <- 0.45
  }
  if (scenario_id == "S6") {
    beta_mat[, 2L] <- beta_mat[, 2L] + seq(-0.04, 0.04, length.out = G)
    if (p >= 2L) beta_mat[, 3L] <- beta_mat[, 3L] + seq(0.02, -0.02, length.out = G)
  }
  if (scenario_id == "S7") {
    # 4x error-SD ratio: smallest groups carry largest noise (worst case for homoscedastic tests).
    ord <- if (!is.null(n_per_group)) order(n_per_group) else seq_len(G)
    sigma_vec[ord] <- seq(2.0, 0.5, length.out = G)
  }
  if (scenario_id == "S8") {
    # Pure Simpson's paradox: strong mean shift + opposing group intercepts, identical slopes.
    mu_mat[, 1L] <- seq(-1.5, 1.5, length.out = G)
    beta_mat[, 1L] <- beta_mat[, 1L] + seq(2.5, -2.5, length.out = G)
  }

  list(
    scenario_id = scenario_id,
    G = G,
    p = p,
    rho = rho,
    base_beta = base_beta,
    mu_mat = mu_mat,
    beta_mat = beta_mat,
    sigma_vec = sigma_vec,
    nl_gamma = nl_gamma,
    chol_x = chol(make_equicorr_sigma(p, rho))
  )
}

#' Simulate grouped predictors and response from a scenario spec.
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
  if (spec$nl_gamma != 0) {
    eta <- eta + spec$nl_gamma * (X[, 1L]^2 - 1.0)
  }

  y <- eta + rnorm(N, sd = spec$sigma_vec[group_idx])
  colnames(X) <- paste0("x", seq_len(p))

  list(
    X = X,
    y = y,
    group_idx = group_idx,
    n_per_group = n_per_group,
    starts = cumsum(c(1L, head(n_per_group, -1L))),
    ends = cumsum(n_per_group)
  )
}

#' Invert a symmetric positive-definite matrix safely.
invert_spd <- function(M) {
  inv <- tryCatch(chol2inv(chol(M)), error = function(e) NULL)
  if (is.null(inv)) inv <- tryCatch(solve(M), error = function(e) NULL)
  inv
}

#' Fit M1 (pooled), M2 (group FE via FWL), and M3/M4 (separate OLS) using exact Gram algebra.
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

#' Compute Stage 2 HC3 Z-drift and simultaneous Rademacher multiplier bootstrap p-value.
compute_fast_hc3_bootstrap <- function(train, fit, n_boot = 500L, alpha = 0.05) {
  X <- train$X
  y <- train$y
  n_per_group <- train$n_per_group
  G <- length(n_per_group)
  p <- ncol(X)
  N <- length(y)

  # Build within-group centered X_tilde and unconstrained subgroup HC3 influence matrix.
  X_tilde <- matrix(0.0, N, p)
  psi_sub <- matrix(0.0, N, p)
  e_sub <- numeric(N)
  h_sub <- numeric(N)

  for (g in seq_len(G)) {
    idx <- train$starts[g]:train$ends[g]
    Xg_raw <- X[idx, , drop = FALSE]
    Xg <- cbind(1.0, Xg_raw)
    yg <- y[idx]
    bh <- fit$beta_g[g, ]
    Ag_inv <- fit$A_g_inv_list[[g]]

    eg <- yg - as.vector(Xg %*% bh)
    XgA <- Xg %*% Ag_inv
    hg <- rowSums(XgA * Xg)

    e_sub[idx] <- eg
    h_sub[idx] <- hg
    psi_sub[idx, ] <- XgA[, -1L, drop = FALSE] * (eg / pmax(1.0 - hg, 1e-6))
    X_tilde[idx, ] <- sweep(Xg_raw, 2L, fit$group_means[g, ], "-")
  }

  psi_fe <- (X_tilde %*% fit$Sxx_inv) * (e_sub / pmax(1.0 - h_sub, 1e-6))
  psi_fe_sq <- colSums(psi_fe^2)

  se_hc3 <- matrix(0.0, G, p)
  for (g in seq_len(G)) {
    idx <- train$starts[g]:train$ends[g]
    in_diff <- psi_sub[idx, , drop = FALSE] - psi_fe[idx, , drop = FALSE]
    out_sq <- pmax(0.0, psi_fe_sq - colSums(psi_fe[idx, , drop = FALSE]^2))
    se_hc3[g, ] <- sqrt(pmax(colSums(in_diff^2) + out_sq, 1e-12))
  }

  diff_stage2 <- abs(sweep(fit$beta_g[, -1L, drop = FALSE], 2L, fit$beta_fe_slopes, "-"))
  z_hc3_mat <- diff_stage2 / se_hc3
  obs_max_z <- max(z_hc3_mat)

  # Vectorized Rademacher multiplier bootstrap.
  V <- matrix(sample(c(-1.0, 1.0), N * n_boot, replace = TRUE), nrow = N, ncol = n_boot)
  sum_fe <- crossprod(psi_fe, V) # p x n_boot
  boot_max <- numeric(n_boot)

  for (g in seq_len(G)) {
    idx <- train$starts[g]:train$ends[g]
    sum_g <- crossprod(psi_sub[idx, , drop = FALSE], V[idx, , drop = FALSE])
    z_g <- abs(sum_g - sum_fe) / se_hc3[g, ]
    boot_max <- pmax(boot_max, apply(z_g, 2L, max))
  }

  crit_val <- as.numeric(quantile(boot_max, probs = 1.0 - alpha, names = FALSE))
  boot_pval <- (1.0 + sum(boot_max >= obs_max_z)) / (n_boot + 1.0)

  list(
    z_hc3_max = obs_max_z,
    z_hc3_mean = mean(apply(z_hc3_mat, 2L, max)),
    boot_crit = crit_val,
    boot_pval = boot_pval,
    boot_reject = as.numeric(boot_pval < alpha)
  )
}

#' Fit M5 random-slopes mixed model safely and extract out-of-sample RMSE,
#' x1 random-slope SD (fixed for both | and ||), and singularity indicator.
fit_mixed_model_safely <- function(train, test, diag_random_slopes = NULL) {
  if (!requireNamespace("lme4", quietly = TRUE)) {
    stop("Package 'lme4' is required when fit_mixed = TRUE.")
  }
  G <- length(train$n_per_group)
  p <- ncol(train$X)
  pred_names <- colnames(train$X)
  df_tr <- data.frame(
    group = factor(paste0("g", train$group_idx), levels = paste0("g", seq_len(G))),
    y = train$y,
    train$X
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

#' Evaluate a single Monte Carlo replicate cleanly.
evaluate_single_replicate <- function(
  spec,
  n_per_group,
  n_test_per_group = 250L,
  alpha = 0.05,
  run_bootstrap = FALSE,
  n_boot = 500L,
  fit_mixed = FALSE
) {
  G <- spec$G
  p <- spec$p
  train <- simulate_grouped_data(spec, n_per_group)
  test <- simulate_grouped_data(spec, rep.int(as.integer(n_test_per_group), G))

  fit <- fit_fast_ols_ladder(train)
  if (is.null(fit)) return(NULL)

  slopes_g <- fit$beta_g[, -1L, drop = FALSE]
  slopes_pool <- fit$beta_pool[-1L]
  slopes_fe <- fit$beta_fe_slopes

  # Stage 1 (intercept confounding) and Stage 2 (pure slope divergence).
  x_sd <- apply(train$X, 2L, sd)
  y_sd <- sd(train$y)
  stage1_prac <- max(abs(slopes_fe - slopes_pool) * x_sd / max(y_sd, 1e-12))
  stage1_sign_flip <- as.numeric(any(sign(slopes_fe) != sign(slopes_pool)))

  diff_stage2 <- abs(sweep(slopes_g, 2L, slopes_fe, "-"))
  stage2_prac_mean <- mean(apply(diff_stage2, 2L, max) * x_sd / max(y_sd, 1e-12))
  stage2_prac_max <- max(apply(diff_stage2, 2L, max) * x_sd / max(y_sd, 1e-12))

  # Homoscedastic exact-SE Stage 2 Z-drift.
  se_s2_hom <- matrix(0.0, G, p)
  sxx_inv_diag <- diag(fit$Sxx_inv)
  for (g in seq_len(G)) {
    ag_diag <- diag(fit$A_g_inv_list[[g]])[-1L]
    se_s2_hom[g, ] <- sqrt(pmax(fit$sigma2_full * pmax(ag_diag - sxx_inv_diag, 1e-12), 1e-12))
  }
  z_s2_hom_mat <- diff_stage2 / se_s2_hom
  z_s2_hom_max <- max(z_s2_hom_mat)
  z_s2_hom_mean <- mean(apply(z_s2_hom_mat, 2L, max))
  z_bonf <- qnorm(1.0 - alpha / (2.0 * G * p))

  # Pairwise sign stability and CSS.
  ssr_j <- apply(slopes_g, 2L, function(b) {
    (choose(sum(b > 0), 2) + choose(sum(b < 0), 2) + choose(sum(b == 0), 2)) / choose(G, 2)
  })
  css <- mean(vapply(seq_len(p), function(j) {
    (sum(as.vector(dist(fit$group_means[, j], method = "manhattan"))) / choose(G, 2)) / max(x_sd[j], 1e-12)
  }, numeric(1)))

  # Strictly out-of-sample RMSE across M1, M2, M4, and F-Pre-Test.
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
  rmse_pretest <- if (f_reject == 1.0) mean(rmse_m4_g) else mean(rmse_m2_g)

  # Optional simultaneous HC3 multiplier bootstrap.
  boot_out <- list(z_hc3_max = NA_real_, z_hc3_mean = NA_real_,
                   boot_crit = NA_real_, boot_pval = NA_real_, boot_reject = NA_real_)
  if (isTRUE(run_bootstrap)) {
    boot_out <- compute_fast_hc3_bootstrap(train, fit, n_boot = n_boot, alpha = alpha)
  }

  # Optional M5 random-slopes mixed model.
  m5_out <- list(rmse_m5 = NA_real_, re_sd_x1 = NA_real_, is_singular = NA_real_)
  if (isTRUE(fit_mixed)) {
    m5_out <- fit_mixed_model_safely(train, test, diag_random_slopes = (p > 2L))
  }

  c(
    stage1_prac = stage1_prac,
    stage1_sign_flip = stage1_sign_flip,
    z_s2_hom_mean = z_s2_hom_mean,
    z_s2_hom_max = z_s2_hom_max,
    hom_bonf_reject = as.numeric(z_s2_hom_max > z_bonf),
    z_s2_hc3_mean = boot_out$z_hc3_mean,
    z_s2_hc3_max = boot_out$z_hc3_max,
    boot_crit = boot_out$boot_crit,
    boot_reject = boot_out$boot_reject,
    stage2_prac_mean = stage2_prac_mean,
    stage2_prac_max = stage2_prac_max,
    ssr_mean = mean(ssr_j),
    ssr_below_1 = as.numeric(mean(ssr_j) < 1.0),
    css = css,
    f_reject = f_reject,
    rmse_m1 = mean(rmse_m1_g),
    rmse_m2 = mean(rmse_m2_g),
    rmse_m4 = mean(rmse_m4_g),
    rmse_pretest = rmse_pretest,
    tpg_m1 = mean(rmse_m1_g - rmse_m4_g),
    tpg_m2 = mean(rmse_m2_g - rmse_m4_g),
    rmse_m5 = m5_out$rmse_m5,
    re_sd_x1 = m5_out$re_sd_x1,
    m5_singular = m5_out$is_singular
  )
}

#' Run a full Monte Carlo grid cell and return a tidy one-row summary data frame.
run_v3_cell <- function(
  scenario_id, G, total_n, pattern, p = 2L, rho = 0.2, reps = 500L,
  run_bootstrap = FALSE, n_boot = 500L, fit_mixed = FALSE,
  alloc_seed = 1L, rep_seed = 1L
) {
  set.seed(alloc_seed)
  n_per_group <- allocate_group_sizes(total_n, G, pattern, min_per_group = max(5L, p + 3L))
  if (min(n_per_group) < p + 2L) return(NULL)

  spec <- make_scenario_spec(scenario_id, G = G, p = p, rho = rho, n_per_group = n_per_group)
  set.seed(rep_seed)

  rep_list <- vector("list", reps)
  for (r in seq_len(reps)) {
    rep_list[[r]] <- evaluate_single_replicate(
      spec = spec,
      n_per_group = n_per_group,
      run_bootstrap = run_bootstrap,
      n_boot = n_boot,
      fit_mixed = fit_mixed
    )
  }
  valid <- !vapply(rep_list, is.null, logical(1))
  if (sum(valid) < 2L) return(NULL)

  mat <- do.call(rbind, rep_list[valid])
  safe_mean <- function(col) if (all(is.na(mat[, col]))) NA_real_ else mean(mat[, col], na.rm = TRUE)

  data.frame(
    scenario_id = scenario_id, G = G, total_n = total_n, pattern = pattern,
    p = p, rho = rho, min_group_size = min(n_per_group), n_reps = sum(valid),
    mean_stage1_prac = safe_mean("stage1_prac"),
    stage1_flip_rate = safe_mean("stage1_sign_flip"),
    mean_z_s2_hom = safe_mean("z_s2_hom_mean"),
    mean_z_s2_hom_max = safe_mean("z_s2_hom_max"),
    hom_bonf_rate = safe_mean("hom_bonf_reject"),
    mean_z_s2_hc3 = safe_mean("z_s2_hc3_mean"),
    mean_z_s2_hc3_max = safe_mean("z_s2_hc3_max"),
    mean_boot_crit = safe_mean("boot_crit"),
    boot_reject_rate = safe_mean("boot_reject"),
    mean_stage2_prac = safe_mean("stage2_prac_mean"),
    mean_stage2_prac_max = safe_mean("stage2_prac_max"),
    mean_ssr = safe_mean("ssr_mean"),
    share_ssr_below_1 = safe_mean("ssr_below_1"),
    mean_css = safe_mean("css"),
    f_reject_rate = safe_mean("f_reject"),
    mean_rmse_m1 = safe_mean("rmse_m1"),
    mean_rmse_m2 = safe_mean("rmse_m2"),
    mean_rmse_m4 = safe_mean("rmse_m4"),
    mean_rmse_pretest = safe_mean("rmse_pretest"),
    mean_tpg_m1 = safe_mean("tpg_m1"),
    mean_tpg_m2 = safe_mean("tpg_m2"),
    mean_rmse_m5 = safe_mean("rmse_m5"),
    mean_re_sd_x1 = safe_mean("re_sd_x1"),
    m5_singular_rate = safe_mean("m5_singular"),
    stringsAsFactors = FALSE
  )
}
