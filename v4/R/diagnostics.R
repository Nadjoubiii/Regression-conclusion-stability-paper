# ==============================================================================
# v4/R/diagnostics.R
# Two-Stage Pooling Audit Workflow for Linear Regression Across Subpopulations
#
# Main entry point:
#   audit <- pooling_audit(formula, data, group, delta = 0.10)
#   print(audit)
#   plot(audit, term = "BPSysAve")
#   audit_delta_sensitivity(audit)
#
# Modular helpers:
#   1. prepare_audit_data()       - Complete-case frame & factor alignment
#   2. fit_model_ladder()         - M1 Pooled, M2 Group FE, M3 Interaction,
#                                   M4 Separate OLS, optional M5 lme4 Mixed
#   3. compute_hc3_wald_test()    - Exact block-GLS HC3 robust Wald test
#   4. compute_two_stage_audit()  - Symmetric Stage 1 & Stage 2 HC3 simultaneous
#                                   Rademacher multiplier bootstrap (supporting
#                                   restricted M2 and unrestricted M4 residuals)
#   5. compute_pooling_weights()  - Exact FWL within-group weights (M2),
#                                   pooled OLS weights (M1), and spillover norm
#   6. compute_stratified_cv()    - Repeated stratified K-fold CV across M1-M5
#   7. classify_audit_outcome()   - Principled two-stage decision classification
#   8. audit_delta_sensitivity()  - Sensitivity grid across domain margins delta
#   9. pooling_audit()            - Top-level orchestrator + print/plot methods
# ==============================================================================

#' Prepare a complete-case modeling data frame for a pooling audit.
prepare_audit_data <- function(formula, data, group) {
  stopifnot(
    inherits(formula, "formula"),
    is.data.frame(data),
    is.character(group),
    length(group) == 1L
  )
  if (!group %in% names(data)) {
    stop(sprintf("Group column '%s' not found in data.", group))
  }

  model_vars <- all.vars(formula)
  required_cols <- unique(c(model_vars, group))
  missing_cols <- setdiff(required_cols, names(data))
  if (length(missing_cols) > 0L) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  clean <- data[, required_cols, drop = FALSE]
  clean <- clean[complete.cases(clean), , drop = FALSE]
  clean[[group]] <- droplevels(as.factor(clean[[group]]))

  for (col_name in model_vars) {
    if (is.character(clean[[col_name]]) || is.factor(clean[[col_name]])) {
      clean[[col_name]] <- droplevels(as.factor(clean[[col_name]]))
    }
  }

  groups <- levels(clean[[group]])
  if (length(groups) < 2L) {
    stop("At least two non-empty subgroups are required.")
  }

  design_matrix <- model.matrix(formula, data = clean)
  response <- as.numeric(model.response(model.frame(formula, data = clean)))
  slope_idx <- which(colnames(design_matrix) != "(Intercept)")

  list(
    data = clean,
    groups = groups,
    group_var = group,
    group_indices = split(seq_len(nrow(clean)), clean[[group]]),
    design_matrix = design_matrix,
    response = response,
    slope_idx = slope_idx,
    slope_names = colnames(design_matrix)[slope_idx]
  )
}

#' Fit the five-model comparison ladder (M1 through M5).
fit_model_ladder <- function(formula, prepared, fit_mixed = TRUE, diag_random_slopes = NULL) {
  dat <- prepared$data
  group <- prepared$group_var
  groups <- prepared$groups
  slope_names <- prepared$slope_names
  p <- length(slope_names)

  lhs <- paste(deparse(formula[[2L]], width.cutoff = 500L), collapse = " ")
  rhs <- paste(deparse(formula[[3L]], width.cutoff = 500L), collapse = " ")

  m1_pooled <- lm(formula, data = dat)
  m2_fe <- lm(as.formula(sprintf("%s ~ (%s) + %s", lhs, rhs, group)), data = dat)
  m3_interaction <- lm(as.formula(sprintf("%s ~ (%s) * %s", lhs, rhs, group)), data = dat)

  m4_subgroup <- lapply(groups, function(g) {
    lm(formula, data = dat[prepared$group_indices[[g]], , drop = FALSE])
  })
  names(m4_subgroup) <- groups

  f_anova <- anova(m2_fe, m3_interaction)
  f_test <- list(
    statistic = f_anova$F[2L],
    df_num = f_anova$Df[2L],
    df_den = f_anova$Res.Df[2L],
    p_value = f_anova[["Pr(>F)"]][2L]
  )

  # Optional M5: Random-slopes mixed model on numeric design columns.
  m5_mixed <- NULL
  mixed_slope_sd <- setNames(rep(NA_real_, p), slope_names)
  mixed_group_slopes <- NULL

  if (isTRUE(fit_mixed) && length(groups) >= 3L && requireNamespace("lme4", quietly = TRUE)) {
    safe_cols <- paste0("X", seq_len(p))
    mm_df <- as.data.frame(prepared$design_matrix[, prepared$slope_idx, drop = FALSE])
    colnames(mm_df) <- safe_cols
    mm_df$.y <- prepared$response
    mm_df$.group <- dat[[group]]

    use_diag <- if (is.null(diag_random_slopes)) (p > 2L) else isTRUE(diag_random_slopes)
    bar_op <- if (use_diag) "||" else "|"
    rhs_mm <- paste(safe_cols, collapse = " + ")
    fm_mm <- as.formula(sprintf(".y ~ %s + (1 + %s %s .group)", rhs_mm, rhs_mm, bar_op))

    m5_mixed <- suppressMessages(suppressWarnings(tryCatch(
      lme4::lmer(fm_mm, data = mm_df, REML = TRUE,
                 control = lme4::lmerControl(calc.derivs = FALSE)),
      error = function(e) NULL
    )))

    if (!is.null(m5_mixed)) {
      vc <- as.data.frame(lme4::VarCorr(m5_mixed))
      for (j in seq_len(p)) {
        hit <- which(grepl("^\\.group", vc$grp) & is.na(vc$var2) & vc$var1 == safe_cols[j])
        if (length(hit) >= 1L) mixed_slope_sd[j] <- vc$sdcor[hit[1L]]
      }
      re_mat <- as.matrix(lme4::ranef(m5_mixed)$.group)
      fe_vec <- lme4::fixef(m5_mixed)
      blups <- sweep(re_mat[, safe_cols, drop = FALSE], 2L, fe_vec[safe_cols], "+")
      mixed_group_slopes <- blups[groups, , drop = FALSE]
      colnames(mixed_group_slopes) <- slope_names
    }
  }

  list(
    pooled = m1_pooled,
    fe = m2_fe,
    interaction = m3_interaction,
    subgroup = m4_subgroup,
    mixed = m5_mixed,
    mixed_slope_sd = mixed_slope_sd,
    mixed_group_slopes = mixed_group_slopes,
    f_test = f_test
  )
}

#' Compute the exact heteroscedasticity-robust HC3 Wald test for H0: beta_1 = ... = beta_G.
#'
#' Exploits block-independence across subgroups: the exact Wald quadratic form
#' equals sum_g (beta_g - beta_GLS)^T V_g^{-1} (beta_g - beta_GLS) with (G-1)*p df,
#' matching (C beta)^T (C V C^T)^{-1} (C beta) identically in O(G p^3) time.
compute_hc3_wald_test <- function(coef_g, psi_subgroup, group_indices, N_total = NULL) {
  G <- nrow(coef_g)
  p <- ncol(coef_g)
  df <- (G - 1L) * p
  df_den <- if (!is.null(N_total)) max(1L, as.integer(N_total) - G * (p + 1L)) else NA_integer_

  P_list <- vector("list", G)
  P_sum <- matrix(0.0, p, p)
  Pb_sum <- numeric(p)

  for (gi in seq_len(G)) {
    idx <- group_indices[[gi]]
    psi_g <- psi_subgroup[idx, , drop = FALSE]
    Vg <- crossprod(psi_g)
    Pg <- tryCatch(solve(Vg), error = function(e) NULL)
    if (is.null(Pg)) {
      return(list(statistic = NA_real_, df = df, df_den = df_den, p_value = NA_real_, p_value_f = NA_real_))
    }
    P_list[[gi]] <- Pg
    P_sum <- P_sum + Pg
    Pb_sum <- Pb_sum + as.vector(Pg %*% coef_g[gi, ])
  }

  beta_gls <- tryCatch(as.vector(solve(P_sum, Pb_sum)), error = function(e) NULL)
  if (is.null(beta_gls)) {
    return(list(statistic = NA_real_, df = df, df_den = df_den, p_value = NA_real_, p_value_f = NA_real_))
  }

  stat <- 0.0
  for (gi in seq_len(G)) {
    d <- coef_g[gi, ] - beta_gls
    stat <- stat + as.numeric(crossprod(d, P_list[[gi]] %*% d))
  }
  stat <- max(0.0, stat)
  p_f <- if (is.finite(df_den)) pf(stat / df, df1 = df, df2 = df_den, lower.tail = FALSE) else NA_real_
  list(
    statistic = stat,
    df = df,
    df_den = df_den,
    p_value = pchisq(stat, df = df, lower.tail = FALSE),
    p_value_f = p_f
  )
}

#' Compute Symmetric Two-Stage Audit Diagnostics and HC3 Simultaneous Multiplier Bootstrap.
#'
#' Evaluates both:
#'   Stage 1 (Intercept confounding / Simpson's paradox): H0: beta_FE - beta_pool = 0
#'   Stage 2 (Pure within-group slope heterogeneity):     H0: beta_1  = ... = beta_G
#'
#' Both stages use exact observation-level HC3 influence vectors and a Rademacher
#' multiplier bootstrap (Chernozhukov, Chetverikov, & Kato 2013). Stage 2 also
#' reports the exact HC3 robust Wald test (White 1980; Long & Ervin 2000) and
#' supports both restricted (M2 null-imposed) and unrestricted (M4) residuals.
compute_two_stage_audit <- function(
  models,
  prepared,
  n_boot = 2000L,
  alpha = 0.05,
  residual_type = c("restricted", "unrestricted"),
  seed = 2026L
) {
  residual_type <- match.arg(residual_type)
  X_full <- prepared$design_matrix
  y <- prepared$response
  slope_idx <- prepared$slope_idx
  slope_names <- prepared$slope_names
  groups <- prepared$groups
  group_indices <- prepared$group_indices
  N <- nrow(X_full)
  G <- length(groups)
  p <- length(slope_names)

  beta_pool <- coef(models$pooled)[slope_names]
  beta_fe <- coef(models$fe)[slope_names]

  # Within-group centered design matrix X_tilde for exact FWL representation of M2.
  X_slopes <- X_full[, slope_idx, drop = FALSE]
  X_tilde <- matrix(0.0, nrow = N, ncol = p, dimnames = list(NULL, slope_names))
  group_means <- matrix(0.0, nrow = G, ncol = p, dimnames = list(groups, slope_names))

  for (gi in seq_len(G)) {
    idx <- group_indices[[gi]]
    means_g <- colMeans(X_slopes[idx, , drop = FALSE])
    group_means[gi, ] <- means_g
    X_tilde[idx, ] <- sweep(X_slopes[idx, , drop = FALSE], 2L, means_g, "-")
  }

  Sxx_within <- crossprod(X_tilde)
  Sxx_within_inv <- solve(Sxx_within)
  A_pool_inv <- solve(crossprod(X_full))

  # Unconstrained residual variance from M3.
  sigma2_full <- sum(resid(models$interaction)^2) / max(df.residual(models$interaction), 1L)

  # Restricted (M2) residuals and exact M2 leverages h_{ii}^{M2} = 1/n_g + x_tilde_i' Sxx^{-1} x_tilde_i.
  e_m2 <- resid(models$fe)
  X_tilde_Sinv <- X_tilde %*% Sxx_within_inv
  h_m2_slope <- rowSums(X_tilde_Sinv * X_tilde)
  h_m2 <- numeric(N)
  for (gi in seq_len(G)) {
    idx <- group_indices[[gi]]
    h_m2[idx] <- (1.0 / length(idx)) + h_m2_slope[idx]
  }
  e_m2_hc3 <- e_m2 / pmax(1.0 - h_m2, 1e-6)

  # Unconstrained subgroup (M4) residuals, leverages, and influence vectors.
  e_m4_hc3 <- numeric(N)
  psi_sub_unres <- matrix(0.0, nrow = N, ncol = p)
  psi_sub_res <- matrix(0.0, nrow = N, ncol = p)

  coef_g <- matrix(NA_real_, nrow = G, ncol = p, dimnames = list(groups, slope_names))
  se_g <- matrix(NA_real_, nrow = G, ncol = p, dimnames = list(groups, slope_names))
  se_diff_fe_hom <- matrix(NA_real_, nrow = G, ncol = p, dimnames = list(groups, slope_names))

  for (gi in seq_len(G)) {
    idx <- group_indices[[gi]]
    Xg <- X_full[idx, , drop = FALSE]
    mg <- models$subgroup[[gi]]
    Ag_inv <- tryCatch(solve(crossprod(Xg)), error = function(e) NULL)
    if (is.null(Ag_inv)) next

    coef_g[gi, ] <- coef(mg)[slope_names]
    se_g[gi, ] <- summary(mg)$coefficients[slope_names, "Std. Error"]

    eg <- resid(mg)
    hg <- hatvalues(mg)
    eg_hc3 <- eg / pmax(1.0 - hg, 1e-6)
    e_m4_hc3[idx] <- eg_hc3

    XgA_slp <- (Xg %*% Ag_inv)[, slope_idx, drop = FALSE]
    psi_sub_unres[idx, ] <- XgA_slp * eg_hc3
    psi_sub_res[idx, ] <- XgA_slp * e_m2_hc3[idx]

    Sxx_g_inv_diag <- diag(Ag_inv)[slope_idx]
    se_diff_fe_hom[gi, ] <- sqrt(pmax(sigma2_full * pmax(Sxx_g_inv_diag - diag(Sxx_within_inv), 1e-12), 1e-12))
  }

  # Exact HC3 Wald test (using unconstrained M4 HC3 covariance blocks).
  hc3_wald <- compute_hc3_wald_test(coef_g, psi_sub_unres, group_indices, N_total = N)

  # Select Stage 2 residual basis (restricted M2 vs unrestricted M4) for multiplier bootstrap.
  e_s2_hc3 <- if (residual_type == "restricted") e_m2_hc3 else e_m4_hc3
  psi_sub <- if (residual_type == "restricted") psi_sub_res else psi_sub_unres
  psi_fe <- X_tilde_Sinv * e_s2_hc3
  psi_fe_sq_total <- colSums(psi_fe^2)

  # Stage 2 HC3 SE and Z-scores (also keep unrestricted M4 SE for direct reference).
  se_diff_fe_hc3 <- matrix(NA_real_, nrow = G, ncol = p, dimnames = list(groups, slope_names))
  for (gi in seq_len(G)) {
    idx <- group_indices[[gi]]
    in_diff <- psi_sub[idx, , drop = FALSE] - psi_fe[idx, , drop = FALSE]
    out_sq <- pmax(0.0, psi_fe_sq_total - colSums(psi_fe[idx, , drop = FALSE]^2))
    se_diff_fe_hc3[gi, ] <- sqrt(pmax(colSums(in_diff^2) + out_sq, 1e-12))
  }

  # Stage 1 HC3 influence vectors for (beta_FE - beta_pool) using M2 HC3 residuals
  # (consistent under H0^(1): common intercepts, and well-behaved under H1^(1)).
  psi_pool_s1 <- (X_full %*% A_pool_inv)[, slope_idx, drop = FALSE] * e_m2_hc3
  psi_fe_s1 <- X_tilde_Sinv * e_m2_hc3
  psi_stage1 <- psi_fe_s1 - psi_pool_s1
  se_stage1_hc3 <- sqrt(pmax(colSums(psi_stage1^2), 1e-12))

  stage1_shift_raw <- beta_fe - beta_pool
  z_stage1_hc3 <- stage1_shift_raw / se_stage1_hc3

  diff_stage2 <- sweep(coef_g, 2L, beta_fe, "-")
  diff_total <- sweep(coef_g, 2L, beta_pool, "-")
  z_stage2_hom <- diff_stage2 / se_diff_fe_hom
  z_stage2_hc3 <- diff_stage2 / se_diff_fe_hc3

  # Simultaneous Rademacher multiplier bootstrap for BOTH Stage 1 and Stage 2.
  set.seed(seed)
  boot_s1_global <- numeric(n_boot)
  boot_s1_by_pred <- matrix(0.0, nrow = p, ncol = n_boot, dimnames = list(slope_names, NULL))
  boot_s2_global <- numeric(n_boot)
  boot_s2_by_pred <- matrix(0.0, nrow = p, ncol = n_boot, dimnames = list(slope_names, NULL))

  batch_size <- min(500L, n_boot)
  n_batches <- ceiling(n_boot / batch_size)
  col_start <- 1L

  for (b_idx in seq_len(n_batches)) {
    cur_b <- min(batch_size, n_boot - col_start + 1L)
    cols <- col_start:(col_start + cur_b - 1L)

    V <- matrix(2.0 * (runif(N * cur_b) < 0.5) - 1.0, nrow = N, ncol = cur_b)

    # Stage 1 bootstrap draws (fast p-row loop).
    z_s1_b <- abs(crossprod(psi_stage1, V)) / se_stage1_hc3
    boot_s1_by_pred[, cols] <- z_s1_b
    s1_max <- z_s1_b[1L, ]
    if (p > 1L) for (j in 2L:p) s1_max <- pmax(s1_max, z_s1_b[j, ])
    boot_s1_global[cols] <- s1_max

    # Stage 2 bootstrap draws (fast p-row loop).
    sum_fe_boot <- crossprod(psi_fe, V)
    batch_max_pred <- matrix(0.0, nrow = p, ncol = cur_b)
    for (gi in seq_len(G)) {
      idx <- group_indices[[gi]]
      sum_g_boot <- crossprod(psi_sub[idx, , drop = FALSE], V[idx, , drop = FALSE])
      z_boot_g <- abs(sum_g_boot - sum_fe_boot) / se_diff_fe_hc3[gi, ]
      batch_max_pred <- pmax(batch_max_pred, z_boot_g)
    }

    boot_s2_by_pred[, cols] <- batch_max_pred
    s2_max <- batch_max_pred[1L, ]
    if (p > 1L) for (j in 2L:p) s2_max <- pmax(s2_max, batch_max_pred[j, ])
    boot_s2_global[cols] <- s2_max
    col_start <- col_start + cur_b
  }

  obs_s1_by_pred <- abs(z_stage1_hc3)
  obs_s1_global <- max(obs_s1_by_pred, na.rm = TRUE)
  crit_s1_global <- as.numeric(quantile(boot_s1_global, probs = 1.0 - alpha, names = FALSE))
  pval_s1_global <- (1.0 + sum(boot_s1_global >= obs_s1_global)) / (n_boot + 1.0)
  pval_s1_by_pred <- vapply(seq_len(p), function(j) {
    (1.0 + sum(boot_s1_by_pred[j, ] >= obs_s1_by_pred[j])) / (n_boot + 1.0)
  }, numeric(1))
  names(pval_s1_by_pred) <- slope_names

  obs_s2_by_pred <- apply(abs(z_stage2_hc3), 2L, max, na.rm = TRUE)
  obs_s2_global <- max(obs_s2_by_pred, na.rm = TRUE)
  crit_s2_global <- as.numeric(quantile(boot_s2_global, probs = 1.0 - alpha, names = FALSE))
  pval_s2_global <- (1.0 + sum(boot_s2_global >= obs_s2_global)) / (n_boot + 1.0)
  crit_s2_by_pred <- apply(boot_s2_by_pred, 1L, quantile, probs = 1.0 - alpha, names = FALSE)
  pval_s2_by_pred <- vapply(seq_len(p), function(j) {
    (1.0 + sum(boot_s2_by_pred[j, ] >= obs_s2_by_pred[j])) / (n_boot + 1.0)
  }, numeric(1))
  names(pval_s2_by_pred) <- slope_names

  # Scale-free practical shifts.
  x_sd <- apply(X_slopes, 2L, sd)
  y_sd <- sd(y)
  stage1_prac <- abs(stage1_shift_raw) * x_sd / max(y_sd, 1e-12)
  stage1_sign_flip <- as.integer(sign(beta_fe) != sign(beta_pool))
  stage2_prac <- apply(abs(diff_stage2), 2L, max, na.rm = TRUE) * x_sd / max(y_sd, 1e-12)
  total_prac <- apply(abs(diff_total), 2L, max, na.rm = TRUE) * x_sd / max(y_sd, 1e-12)

  # Pairwise sign stability (SSR) and covariate mean spread.
  ssr_j <- numeric(p)
  mean_spread_j <- numeric(p)
  for (j in seq_len(p)) {
    bj <- coef_g[, j]
    bj_ok <- bj[is.finite(bj)]
    n_pos <- sum(bj_ok > 0); n_neg <- sum(bj_ok < 0); n_z <- sum(bj_ok == 0)
    ssr_j[j] <- (choose(n_pos, 2) + choose(n_neg, 2) + choose(n_z, 2)) / choose(length(bj_ok), 2)
    pair_sum <- sum(as.vector(dist(group_means[, j], method = "manhattan")))
    mean_spread_j[j] <- (pair_sum / choose(G, 2)) / max(x_sd[j], 1e-12)
  }

  predictors_df <- data.frame(
    term = slope_names,
    pooled_est = as.numeric(beta_pool),
    fe_est = as.numeric(beta_fe),
    stage1_shift = as.numeric(stage1_shift_raw),
    stage1_z_hc3 = as.numeric(obs_s1_by_pred),
    stage1_pval = as.numeric(pval_s1_by_pred),
    stage1_prac = as.numeric(stage1_prac),
    stage1_sign_flip = stage1_sign_flip,
    min_group_est = apply(coef_g, 2L, min, na.rm = TRUE),
    max_group_est = apply(coef_g, 2L, max, na.rm = TRUE),
    ssr = ssr_j,
    z_stage2_hom = apply(abs(z_stage2_hom), 2L, max, na.rm = TRUE),
    z_stage2_hc3 = as.numeric(obs_s2_by_pred),
    boot_crit = as.numeric(crit_s2_by_pred),
    boot_pval = as.numeric(pval_s2_by_pred),
    stage2_prac = as.numeric(stage2_prac),
    total_prac = as.numeric(total_prac),
    mean_spread = mean_spread_j,
    mixed_slope_sd = as.numeric(models$mixed_slope_sd[slope_names]),
    row.names = NULL,
    stringsAsFactors = FALSE
  )

  subgroup_coefs <- do.call(rbind, lapply(seq_len(G), function(gi) {
    data.frame(
      group = groups[gi],
      term = slope_names,
      estimate = as.numeric(coef_g[gi, ]),
      std_error = as.numeric(se_g[gi, ]),
      ci_low = as.numeric(coef_g[gi, ] - 1.96 * se_g[gi, ]),
      ci_high = as.numeric(coef_g[gi, ] + 1.96 * se_g[gi, ]),
      z_stage2_hc3 = as.numeric(z_stage2_hc3[gi, ]),
      mixed_est = if (!is.null(models$mixed_group_slopes)) as.numeric(models$mixed_group_slopes[gi, ]) else NA_real_,
      stringsAsFactors = FALSE
    )
  }))

  list(
    predictors = predictors_df,
    subgroup_coefs = subgroup_coefs,
    css = mean(mean_spread_j, na.rm = TRUE),
    hc3_wald = hc3_wald,
    stage1_bootstrap = list(
      n_boot = n_boot,
      alpha = alpha,
      observed_max_z = obs_s1_global,
      critical_value = crit_s1_global,
      p_value = pval_s1_global
    ),
    bootstrap = list(
      residual_type = residual_type,
      n_boot = n_boot,
      alpha = alpha,
      observed_max_z = obs_s2_global,
      critical_value = crit_s2_global,
      p_value = pval_s2_global
    )
  )
}

#' Compute exact FWL within-group weights (M2) and pooled OLS weights (M1).
compute_pooling_weights <- function(prepared) {
  X_full <- prepared$design_matrix
  slope_idx <- prepared$slope_idx
  X_slopes <- X_full[, slope_idx, drop = FALSE]
  groups <- prepared$groups
  group_indices <- prepared$group_indices
  N <- nrow(X_full)
  G <- length(groups)
  p <- length(slope_idx)

  A_pool_inv <- solve(crossprod(X_full))
  Sxx_list <- lapply(seq_len(G), function(gi) {
    Xg <- X_slopes[group_indices[[gi]], , drop = FALSE]
    Xg_c <- sweep(Xg, 2L, colMeans(Xg), "-")
    crossprod(Xg_c)
  })
  Sxx_total <- Reduce("+", Sxx_list)
  Sxx_inv <- solve(Sxx_total)

  rows <- lapply(seq_len(G), function(gi) {
    idx <- group_indices[[gi]]
    Ag <- crossprod(X_full[idx, , drop = FALSE])
    W_pool <- A_pool_inv %*% Ag
    W_fe <- Sxx_inv %*% Sxx_list[[gi]]
    off_diag <- W_fe - diag(diag(W_fe), nrow = p, ncol = p)
    data.frame(
      group = groups[gi],
      n_g = length(idx),
      sample_share = length(idx) / N,
      fwl_weight = mean(diag(W_fe)),
      pooled_weight = mean(diag(W_pool)[slope_idx]),
      fwl_spillover_norm = sqrt(sum(off_diag^2)),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

#' Run repeated stratified K-fold cross-validation across M1, M2, M4, and optional M5.
compute_stratified_cv <- function(formula, prepared, folds = 5L, repeats = 20L,
                                  fit_mixed = TRUE, seed = 2026L) {
  dat <- prepared$data
  group <- prepared$group_var
  groups <- prepared$groups
  G <- length(groups)
  N <- nrow(dat)
  n_g <- vapply(prepared$group_indices, length, integer(1))

  if (repeats < 1L || folds < 2L || min(n_g) < folds * 2L) return(NULL)

  lhs <- paste(deparse(formula[[2L]], width.cutoff = 500L), collapse = " ")
  rhs <- paste(deparse(formula[[3L]], width.cutoff = 500L), collapse = " ")
  f_m2 <- as.formula(sprintf("%s ~ (%s) + %s", lhs, rhs, group))

  rmse <- function(obs, pred) sqrt(mean((obs - pred)^2))
  do_mixed <- isTRUE(fit_mixed) && G >= 3L && requireNamespace("lme4", quietly = TRUE)

  set.seed(seed)
  cv_rows <- vector("list", repeats * folds * G)
  row_i <- 0L

  for (rep_i in seq_len(repeats)) {
    fold_id <- integer(N)
    for (g in groups) {
      ix <- prepared$group_indices[[g]]
      fold_id[ix] <- sample(rep(seq_len(folds), length.out = length(ix)))
    }

    for (fl in seq_len(folds)) {
      tr <- dat[fold_id != fl, , drop = FALSE]
      te <- dat[fold_id == fl, , drop = FALSE]

      fit_m1 <- lm(formula, data = tr)
      fit_m2 <- lm(f_m2, data = tr)

      fit_m5 <- NULL
      if (do_mixed) {
        tr_X <- model.matrix(formula, data = tr)
        slp_idx <- which(colnames(tr_X) != "(Intercept)")
        p_cv <- length(slp_idx)
        safe_cols <- paste0("X", seq_len(p_cv))

        mm_tr <- as.data.frame(tr_X[, slp_idx, drop = FALSE])
        colnames(mm_tr) <- safe_cols
        mm_tr$.y <- as.numeric(model.response(model.frame(formula, data = tr)))
        mm_tr$.group <- tr[[group]]

        bar_op <- if (p_cv > 2L) "||" else "|"
        rhs_mm <- paste(safe_cols, collapse = " + ")
        fm_mm <- as.formula(sprintf(".y ~ %s + (1 + %s %s .group)", rhs_mm, rhs_mm, bar_op))
        fit_m5 <- suppressMessages(suppressWarnings(tryCatch(
          lme4::lmer(fm_mm, data = mm_tr, REML = TRUE,
                     control = lme4::lmerControl(calc.derivs = FALSE)),
          error = function(e) NULL
        )))
      }

      for (g in groups) {
        tr_g <- tr[tr[[group]] == g, , drop = FALSE]
        te_g <- te[te[[group]] == g, , drop = FALSE]
        fit_m4 <- lm(formula, data = tr_g)
        y_te <- as.numeric(model.response(model.frame(formula, data = te_g)))

        r_m1 <- rmse(y_te, predict(fit_m1, newdata = te_g))
        r_m2 <- rmse(y_te, predict(fit_m2, newdata = te_g))
        r_m4 <- rmse(y_te, predict(fit_m4, newdata = te_g))

        r_m5 <- NA_real_
        if (!is.null(fit_m5)) {
          te_g_X <- model.matrix(formula, data = te_g)
          slp_idx <- which(colnames(te_g_X) != "(Intercept)")
          mm_te <- as.data.frame(te_g_X[, slp_idx, drop = FALSE])
          colnames(mm_te) <- paste0("X", seq_len(length(slp_idx)))
          mm_te$.group <- te_g[[group]]
          r_m5 <- rmse(y_te, predict(fit_m5, newdata = mm_te))
        }

        row_i <- row_i + 1L
        cv_rows[[row_i]] <- data.frame(
          repeat_id = rep_i, fold = fl, group = g,
          rmse_m1 = r_m1, rmse_m2 = r_m2, rmse_m4 = r_m4, rmse_m5 = r_m5,
          tpg_m1 = r_m1 - r_m4, tpg_m2 = r_m2 - r_m4,
          stringsAsFactors = FALSE
        )
      }
    }
  }

  all_folds <- do.call(rbind, cv_rows[seq_len(row_i)])
  by_group <- do.call(rbind, lapply(groups, function(g) {
    d <- all_folds[all_folds$group == g, ]
    data.frame(
      group = g,
      cv_rmse_m1 = mean(d$rmse_m1),
      cv_rmse_m2 = mean(d$rmse_m2),
      cv_rmse_m4 = mean(d$rmse_m4),
      cv_rmse_m5 = if (all(is.na(d$rmse_m5))) NA_real_ else mean(d$rmse_m5, na.rm = TRUE),
      cv_tpg_m1 = mean(d$tpg_m1),
      cv_tpg_m2 = mean(d$tpg_m2),
      stringsAsFactors = FALSE
    )
  }))

  overall <- data.frame(
    cv_rmse_m1 = mean(all_folds$rmse_m1),
    cv_rmse_m2 = mean(all_folds$rmse_m2),
    cv_rmse_m4 = mean(all_folds$rmse_m4),
    cv_rmse_m5 = if (all(is.na(all_folds$rmse_m5))) NA_real_ else mean(all_folds$rmse_m5, na.rm = TRUE),
    mean_tpg_m1 = mean(by_group$cv_tpg_m1),
    mean_tpg_m2 = mean(by_group$cv_tpg_m2)
  )

  list(by_group = by_group, overall = overall)
}

#' Classify the symmetric two-stage audit outcome using both Stage 1 and Stage 2
#' simultaneous HC3 bootstrap critical values intersected per predictor with the
#' analyst's practical equivalence margin `delta`.
classify_audit_outcome <- function(two_stage, cv_res = NULL, delta = 0.10, alpha = 0.05) {
  preds <- two_stage$predictors
  b1 <- two_stage$stage1_bootstrap
  b2 <- two_stage$bootstrap

  # Per-predictor simultaneous significance (prevents insignificant noise predictors
  # from triggering practical drift or sign-flip flags).
  s1_sig_j <- is.finite(b1$p_value) && (b1$p_value < alpha) &
    (preds$stage1_z_hc3 >= b1$critical_value)
  stage1_flag <- any(s1_sig_j & (preds$stage1_prac >= delta | preds$stage1_sign_flip == 1L), na.rm = TRUE)

  stage2_stat <- is.finite(b2$p_value) && (b2$p_value < alpha)
  s2_sig_j <- stage2_stat & (preds$z_stage2_hc3 >= b2$critical_value)
  stage2_flag <- any(s2_sig_j & (preds$stage2_prac >= delta | preds$ssr < 1.0), na.rm = TRUE)

  if (!stage1_flag && !stage2_flag) {
    if (stage2_stat) {
      return("Regime 1b (Statistically nonzero, practically negligible within delta)")
    }
    return("Regime 1 (Pooling well-supported): M1 pooled OLS adequate")
  }
  if (stage1_flag && !stage2_flag) {
    return("Regime 2 (Pure Simpson's paradox): M2 group fixed effects sufficient")
  }
  if (!stage1_flag && stage2_flag) {
    return("Regime 3 (Pure slope heterogeneity): Prefer M5 random slopes or targeted interactions")
  }
  "Regime 4 (Combined confounding + slope drift): Check nonlinearity, then fit M5 or interactions"
}

#' Evaluate verdict stability across a grid of analyst-specified margins `delta`.
audit_delta_sensitivity <- function(audit, deltas = c(0.05, 0.10, 0.15, 0.20)) {
  ts_proxy <- list(
    predictors = audit$predictors,
    stage1_bootstrap = list(
      p_value = audit$summary$stage1_boot_pval,
      critical_value = audit$summary$stage1_boot_crit
    ),
    bootstrap = list(
      p_value = audit$summary$boot_pval,
      critical_value = audit$summary$boot_crit
    )
  )
  do.call(rbind, lapply(deltas, function(d) {
    verdict <- classify_audit_outcome(ts_proxy, delta = d, alpha = audit$summary$alpha)
    regime <- sub(" \\(.*", "", verdict)
    data.frame(delta = d, regime = regime, verdict = verdict, stringsAsFactors = FALSE)
  }))
}

#' Top-level symmetric Two-Stage Pooling Audit entry point.
pooling_audit <- function(
  formula,
  data,
  group,
  delta = 0.10,
  alpha = 0.05,
  n_boot = 2000L,
  residual_type = c("restricted", "unrestricted"),
  cv_folds = 5L,
  cv_repeats = 20L,
  fit_mixed = TRUE,
  seed = 2026L
) {
  residual_type <- match.arg(residual_type)
  prepared <- prepare_audit_data(formula, data, group)
  models <- fit_model_ladder(formula, prepared, fit_mixed = fit_mixed)
  two_stage <- compute_two_stage_audit(
    models, prepared, n_boot = n_boot, alpha = alpha,
    residual_type = residual_type, seed = seed
  )
  weights_df <- compute_pooling_weights(prepared)
  cv_res <- compute_stratified_cv(
    formula, prepared, folds = cv_folds, repeats = cv_repeats,
    fit_mixed = fit_mixed, seed = seed
  )

  groups_df <- weights_df
  if (!is.null(cv_res)) {
    groups_df <- merge(groups_df, cv_res$by_group, by = "group", sort = FALSE)
  }

  diagnosis <- classify_audit_outcome(two_stage, cv_res, delta = delta, alpha = alpha)

  summary_info <- list(
    G = length(prepared$groups),
    N = nrow(prepared$data),
    p = length(prepared$slope_names),
    min_n_g = min(weights_df$n_g),
    delta = delta,
    alpha = alpha,
    residual_type = residual_type,
    css = two_stage$css,
    max_stage1_z_hc3 = two_stage$stage1_bootstrap$observed_max_z,
    stage1_boot_crit = two_stage$stage1_bootstrap$critical_value,
    stage1_boot_pval = two_stage$stage1_bootstrap$p_value,
    max_stage1_prac = max(two_stage$predictors$stage1_prac, na.rm = TRUE),
    any_stage1_sign_flip = any(two_stage$predictors$stage1_sign_flip == 1L),
    max_z_stage2_hc3 = two_stage$bootstrap$observed_max_z,
    boot_crit = two_stage$bootstrap$critical_value,
    boot_pval = two_stage$bootstrap$p_value,
    max_stage2_prac = max(two_stage$predictors$stage2_prac, na.rm = TRUE),
    min_ssr = min(two_stage$predictors$ssr, na.rm = TRUE),
    f_stat = models$f_test$statistic,
    f_pval = models$f_test$p_value,
    hc3_wald_stat = two_stage$hc3_wald$statistic,
    hc3_wald_df = two_stage$hc3_wald$df,
    hc3_wald_pval = two_stage$hc3_wald$p_value,
    cv_overall = if (!is.null(cv_res)) cv_res$overall else NULL,
    diagnosis = diagnosis
  )

  structure(
    list(
      formula = formula,
      group = group,
      summary = summary_info,
      predictors = two_stage$predictors,
      groups = groups_df,
      subgroup_coefs = two_stage$subgroup_coefs,
      models = models
    ),
    class = "pooling_audit"
  )
}

print.pooling_audit <- function(x, digits = 3L, ...) {
  s <- x$summary
  cat("======================================================================\n")
  cat("Symmetric Two-Stage Pooling Stability Audit (v4)\n")
  cat("======================================================================\n")
  cat(sprintf("Formula: %s | Group: %s (G = %d, N = %d, min n_g = %d)\n",
              paste(deparse(x$formula, width.cutoff = 500L), collapse = " "),
              x$group, s$G, s$N, s$min_n_g))
  cat(sprintf("Stage 1 (Intercept Confounding): max HC3 Z = %.2f vs c = %.2f (p = %.4f) | prac = %.3f SD | flip = %s\n",
              s$max_stage1_z_hc3, s$stage1_boot_crit, s$stage1_boot_pval,
              s$max_stage1_prac, ifelse(s$any_stage1_sign_flip, "YES", "no")))
  cat(sprintf("Stage 2 (Pure Slope Drift, %s): max HC3 Z = %.2f vs c = %.2f (p = %.4f)\n",
              s$residual_type, s$max_z_stage2_hc3, s$boot_crit, s$boot_pval))
  cat(sprintf("  Practical drift = %.3f SD (delta = %.2f) | min SSR = %.3f | CSS = %.3f\n",
              s$max_stage2_prac, s$delta, s$min_ssr, s$css))
  cat(sprintf("  Omnibus benchmarks: Classical F = %.2f (p = %.3g) | HC3 Wald = %.2f (df = %d, p = %.3g)\n",
              s$f_stat, s$f_pval, s$hc3_wald_stat, s$hc3_wald_df, s$hc3_wald_pval))
  if (!is.null(s$cv_overall)) {
    cv <- s$cv_overall
    cat(sprintf("Stratified CV RMSE: M1 = %.3f | M2 = %.3f | M4 = %.3f | M5 = %s\n",
                cv$cv_rmse_m1, cv$cv_rmse_m2, cv$cv_rmse_m4,
                if (is.finite(cv$cv_rmse_m5)) sprintf("%.3f", cv$cv_rmse_m5) else "n/a"))
  }
  cat(sprintf("Verdict: %s\n\n", s$diagnosis))

  p_tab <- x$predictors
  num_cols <- vapply(p_tab, is.numeric, logical(1))
  p_tab[num_cols] <- lapply(p_tab[num_cols], round, digits = digits)
  print(p_tab[, c("term", "pooled_est", "fe_est", "stage1_z_hc3", "stage1_prac",
                  "ssr", "z_stage2_hc3", "boot_crit", "boot_pval", "stage2_prac", "mixed_slope_sd")],
        row.names = FALSE)
  invisible(x)
}

plot.pooling_audit <- function(x, term = NULL, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plot.pooling_audit().")
  }
  if (is.null(term)) term <- x$predictors$term[which.max(x$predictors$z_stage2_hc3)]
  sub <- x$subgroup_coefs[x$subgroup_coefs$term == term, , drop = FALSE]
  if (nrow(sub) == 0L) stop("Predictor term not found: ", term)
  sub$group <- factor(sub$group, levels = x$groups$group)
  prow <- x$predictors[x$predictors$term == term, , drop = FALSE]

  p <- ggplot2::ggplot(sub, ggplot2::aes(x = group, y = estimate)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dotted", colour = "grey45") +
    ggplot2::geom_hline(yintercept = prow$pooled_est[1L], linetype = "dashed", colour = "grey30") +
    ggplot2::geom_hline(yintercept = prow$fe_est[1L], linetype = "solid", colour = "#D95F02", linewidth = 0.65) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = ci_low, ymax = ci_high), width = 0.15, colour = "#A50F15") +
    ggplot2::geom_point(size = 2.4, colour = "#A50F15") +
    ggplot2::geom_line(group = 1, colour = "#A50F15", linewidth = 0.75) +
    ggplot2::labs(
      title = sprintf("Two-Stage Audit: %s across %s", term, x$group),
      subtitle = sprintf("Stage 1 Z = %.2f (%.3f SD) | Stage 2 HC3 Z = %.2f (boot p = %.3f)",
                         prow$stage1_z_hc3[1L], prow$stage1_prac[1L],
                         prow$z_stage2_hc3[1L], prow$boot_pval[1L]),
      x = x$group, y = "Estimated slope"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 1))

  if (any(is.finite(sub$mixed_est))) {
    p <- p +
      ggplot2::geom_point(ggplot2::aes(y = mixed_est), shape = 17, size = 2.6, colour = "#1F78B4") +
      ggplot2::geom_line(ggplot2::aes(y = mixed_est, group = 1), linetype = "dotdash",
                         colour = "#1F78B4", linewidth = 0.7)
  }
  p
}
