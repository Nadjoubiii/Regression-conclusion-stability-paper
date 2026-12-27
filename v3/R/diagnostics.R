# ==============================================================================
# v3/R/diagnostics.R
# Two-Stage Pooling Audit Workflow for Linear Regression Across Subpopulations
#
# Main entry point:
#   audit <- pooling_audit(formula, data, group, delta = 0.10)
#   print(audit)
#   plot(audit, term = "BPSysAve")
#
# Modular components (each designed to be short, readable, and self-contained):
#   1. prepare_audit_data()       - Complete-case frame & factor cleanup
#   2. fit_model_ladder()         - M1 Pooled, M2 Group FE, M3 Interaction,
#                                   M4 Separate OLS, optional M5 lme4 Mixed
#   3. compute_two_stage_audit()  - Stage 1 intercept confounding (M2 - M1),
#                                   Stage 2 pure slope divergence (M4 - M2),
#                                   exact-SE & HC3 Z-drift, and simultaneous
#                                   Rademacher multiplier bootstrap
#   4. compute_pooling_weights()  - Exact FWL within-group slope weights (M2),
#                                   pooled OLS weights (M1), and spillover index
#   5. compute_stratified_cv()    - Repeated stratified K-fold CV across models
#   6. classify_audit_outcome()   - Principled two-stage decision classification
#   7. pooling_audit()            - Top-level orchestrator + print/plot methods
# ==============================================================================

#' Prepare a complete-case modeling data frame for a pooling audit.
#'
#' @param formula Linear regression formula (e.g., y ~ x1 + x2).
#' @param data Data frame containing response, predictors, and group variable.
#' @param group Character string naming the subgroup column in `data`.
#' @return A list with cleaned `data`, `groups`, `design_matrix`, `response`,
#'   and `slope_names`.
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
#'
#' @param formula Base regression formula.
#' @param prepared Output list from `prepare_audit_data()`.
#' @param fit_mixed Logical; if TRUE and `lme4` is installed, fits M5.
#' @param diag_random_slopes Logical or NULL (defaults to TRUE when p > 2).
#' @return A list containing M1, M2, M3, M4, optional M5, and the M2-vs-M3 F-test.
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

#' Compute Two-Stage Audit Diagnostics and HC3 Simultaneous Multiplier Bootstrap.
#'
#' Decomposes total pooled departure into:
#'   Stage 1 (Intercept confounding / Simpson's paradox): beta_FE - beta_pool
#'   Stage 2 (Pure within-group slope heterogeneity):     beta_g  - beta_FE
#'
#' Simultaneous inference uses a Rademacher multiplier bootstrap on exact
#' observation-level HC3 influence vectors (Chernozhukov, Chetverikov, & Kato 2013),
#' accounting for cross-group correlation, cross-predictor collinearity, and
#' arbitrary subgroup heteroscedasticity.
#'
#' @param models Output from `fit_model_ladder()`.
#' @param prepared Output from `prepare_audit_data()`.
#' @param n_boot Number of Rademacher multiplier bootstrap draws.
#' @param alpha Nominal family-wise significance level for simultaneous inference.
#' @param seed Random seed for reproducible multiplier draws.
#' @return A list with predictor summaries, subgroup coefficients, and bootstrap stats.
compute_two_stage_audit <- function(models, prepared, n_boot = 2000L, alpha = 0.05, seed = 2026L) {
  X_full <- prepared$design_matrix
  y <- prepared$response
  slope_idx <- prepared$slope_idx
  slope_names <- prepared$slope_names
  groups <- prepared$groups
  group_indices <- prepared$group_indices
  N <- nrow(X_full)
  G <- length(groups)
  p <- length(slope_names)

  # Pooled (M1) and Fixed-Effects (M2) slope vectors.
  beta_pool <- coef(models$pooled)[slope_names]
  se_pool <- summary(models$pooled)$coefficients[slope_names, "Std. Error"]
  beta_fe <- coef(models$fe)[slope_names]
  se_fe <- summary(models$fe)$coefficients[slope_names, "Std. Error"]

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

  # Unconstrained residual variance from M3 (unbiased under both H0 and H1).
  sigma2_full <- sum(resid(models$interaction)^2) / max(df.residual(models$interaction), 1L)

  # Observation-level HC3 influence matrices using unconstrained subgroup residuals
  # so variance estimates remain valid and powerful under both H0 and H1.
  e_unconstrained <- numeric(N)
  h_subgroup <- numeric(N)
  psi_subgroup <- matrix(0.0, nrow = N, ncol = p)

  coef_g <- matrix(NA_real_, nrow = G, ncol = p, dimnames = list(groups, slope_names))
  se_g <- matrix(NA_real_, nrow = G, ncol = p, dimnames = list(groups, slope_names))
  se_diff_fe_hom <- matrix(NA_real_, nrow = G, ncol = p, dimnames = list(groups, slope_names))
  se_diff_pool_hom <- matrix(NA_real_, nrow = G, ncol = p, dimnames = list(groups, slope_names))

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
    e_unconstrained[idx] <- eg
    h_subgroup[idx] <- hg

    # Subgroup OLS HC3 influence vectors (slopes only).
    psi_g_full <- (Xg %*% Ag_inv) * (eg / pmax(1.0 - hg, 1e-6))
    psi_subgroup[idx, ] <- psi_g_full[, slope_idx, drop = FALSE]

    # Exact homoscedastic SE for Stage 2 (beta_g - beta_FE) and Total (beta_g - beta_pool).
    # Under FWL: Var(beta_g - beta_FE | X) = sigma^2 * (S_{xx,g}^{-1} - S_{xx}^{-1}).
    Sxx_g_inv_diag <- diag(Ag_inv)[slope_idx]
    se_diff_fe_hom[gi, ] <- sqrt(pmax(sigma2_full * pmax(Sxx_g_inv_diag - diag(Sxx_within_inv), 1e-12), 1e-12))
    se_diff_pool_hom[gi, ] <- sqrt(pmax(sigma2_full * pmax(Sxx_g_inv_diag - diag(A_pool_inv)[slope_idx], 1e-12), 1e-12))
  }

  # M2 (FE) HC3 influence vectors using unconstrained subgroup residuals.
  psi_fe <- (X_tilde %*% Sxx_within_inv) * (e_unconstrained / pmax(1.0 - h_subgroup, 1e-6))
  psi_fe_sq_total <- colSums(psi_fe^2)

  # Stage 2 HC3 SE and Z-scores for (beta_g - beta_FE).
  se_diff_fe_hc3 <- matrix(NA_real_, nrow = G, ncol = p, dimnames = list(groups, slope_names))
  for (gi in seq_len(G)) {
    idx <- group_indices[[gi]]
    in_diff <- psi_subgroup[idx, , drop = FALSE] - psi_fe[idx, , drop = FALSE]
    out_sq <- pmax(0.0, psi_fe_sq_total - colSums(psi_fe[idx, , drop = FALSE]^2))
    se_diff_fe_hc3[gi, ] <- sqrt(pmax(colSums(in_diff^2) + out_sq, 1e-12))
  }

  diff_stage2 <- sweep(coef_g, 2L, beta_fe, "-")
  diff_total <- sweep(coef_g, 2L, beta_pool, "-")
  z_stage2_hom <- diff_stage2 / se_diff_fe_hom
  z_stage2_hc3 <- diff_stage2 / se_diff_fe_hc3
  z_total_hom <- diff_total / se_diff_pool_hom

  # Simultaneous Rademacher multiplier bootstrap for max_{j,g} |Z_{j,g}^{HC3}|
  # (Stage 2 pure slope heterogeneity: H0: beta_1 = ... = beta_G).
  set.seed(seed)
  boot_max_global <- numeric(n_boot)
  boot_max_by_pred <- matrix(0.0, nrow = p, ncol = n_boot, dimnames = list(slope_names, NULL))

  # Process in clean batches of 500 draws to keep memory tiny even for large N.
  batch_size <- min(500L, n_boot)
  n_batches <- ceiling(n_boot / batch_size)
  col_start <- 1L

  for (b_idx in seq_len(n_batches)) {
    cur_b <- min(batch_size, n_boot - col_start + 1L)
    cols <- col_start:(col_start + cur_b - 1L)

    # N x cur_b matrix of Rademacher signs in {-1, +1}.
    V <- matrix(sample(c(-1.0, 1.0), N * cur_b, replace = TRUE), nrow = N, ncol = cur_b)
    sum_fe_boot <- crossprod(psi_fe, V) # p x cur_b

    batch_max_pred <- matrix(0.0, nrow = p, ncol = cur_b)
    for (gi in seq_len(G)) {
      idx <- group_indices[[gi]]
      sum_g_boot <- crossprod(psi_subgroup[idx, , drop = FALSE], V[idx, , drop = FALSE])
      z_boot_g <- abs(sum_g_boot - sum_fe_boot) / se_diff_fe_hc3[gi, ]
      batch_max_pred <- pmax(batch_max_pred, z_boot_g)
    }

    boot_max_by_pred[, cols] <- batch_max_pred
    boot_max_global[cols] <- apply(batch_max_pred, 2L, max)
    col_start <- col_start + cur_b
  }

  obs_z_stage2_hc3_by_pred <- apply(abs(z_stage2_hc3), 2L, max, na.rm = TRUE)
  obs_z_stage2_hc3_global <- max(obs_z_stage2_hc3_by_pred, na.rm = TRUE)

  crit_global <- as.numeric(quantile(boot_max_global, probs = 1.0 - alpha, names = FALSE))
  pval_global <- (1.0 + sum(boot_max_global >= obs_z_stage2_hc3_global)) / (n_boot + 1.0)
  crit_by_pred <- apply(boot_max_by_pred, 1L, quantile, probs = 1.0 - alpha, names = FALSE)
  pval_by_pred <- vapply(seq_len(p), function(j) {
    (1.0 + sum(boot_max_by_pred[j, ] >= obs_z_stage2_hc3_by_pred[j])) / (n_boot + 1.0)
  }, numeric(1))
  names(pval_by_pred) <- slope_names

  # Scale-free practical shifts (Stage 1 intercept shift and Stage 2 slope drift).
  x_sd <- apply(X_slopes, 2L, sd)
  y_sd <- sd(y)
  stage1_shift_raw <- beta_fe - beta_pool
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
    stage1_prac = as.numeric(stage1_prac),
    stage1_sign_flip = stage1_sign_flip,
    min_group_est = apply(coef_g, 2L, min, na.rm = TRUE),
    max_group_est = apply(coef_g, 2L, max, na.rm = TRUE),
    ssr = ssr_j,
    z_stage2_hom = apply(abs(z_stage2_hom), 2L, max, na.rm = TRUE),
    z_stage2_hc3 = as.numeric(obs_z_stage2_hc3_by_pred),
    boot_crit = as.numeric(crit_by_pred),
    boot_pval = as.numeric(pval_by_pred),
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
    bootstrap = list(
      n_boot = n_boot,
      alpha = alpha,
      observed_max_z = obs_z_stage2_hc3_global,
      critical_value = crit_global,
      p_value = pval_global
    )
  )
}

#' Compute exact FWL within-group weights (M2) and pooled OLS weights (M1).
#'
#' By Frisch-Waugh-Lovell (Gibbons, Suarez Serrato, & Urbancic 2019),
#' beta_FE = sum_g W_g^{FE} beta_g with W_g^{FE} = S_{xx}^{-1} S_{xx,g}
#' and zero intercept spillover.
#'
#' @param prepared Output from `prepare_audit_data()`.
#' @return A data frame of per-group sample shares, FWL weights, pooled weights,
#'   and off-diagonal spillover norm.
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

  # Within-group centered cross-products S_{xx,g}.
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
#'
#' @param formula Base regression formula.
#' @param prepared Output from `prepare_audit_data()`.
#' @param folds Number of CV folds per repetition.
#' @param repeats Number of stratified CV repetitions.
#' @param fit_mixed Logical; if TRUE and `lme4` is installed, evaluates M5 too.
#' @param seed Random seed.
#' @return A list with group-level and overall CV RMSE tables.
compute_stratified_cv <- function(formula, prepared, folds = 5L, repeats = 10L,
                                  fit_mixed = TRUE, seed = 2026L) {
  dat <- prepared$data
  group <- prepared$group_var
  groups <- prepared$groups
  G <- length(groups)
  N <- nrow(dat)
  n_g <- vapply(prepared$group_indices, length, integer(1))

  if (repeats < 1L || folds < 2L || min(n_g) < folds * 2L) {
    return(NULL)
  }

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
        te_X <- model.matrix(formula, data = te)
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

#' Classify the two-stage audit outcome using simultaneous bootstrap inference
#' and the analyst's practical equivalence margin `delta`.
classify_audit_outcome <- function(two_stage, cv_res, delta = 0.10, alpha = 0.05) {
  preds <- two_stage$predictors
  boot <- two_stage$bootstrap

  stage1_flag <- any(preds$stage1_prac >= delta | preds$stage1_sign_flip == 1L, na.rm = TRUE)
  stage2_stat <- is.finite(boot$p_value) && (boot$p_value < alpha)
  stage2_prac <- any(preds$stage2_prac >= delta | preds$ssr < 1.0, na.rm = TRUE)
  stage2_flag <- stage2_stat && stage2_prac

  if (!stage1_flag && !stage2_flag) {
    if (stage2_stat && !stage2_prac) {
      return("Regime 1b (Statistically nonzero but practically negligible): M1/M2 adequate within margin delta")
    }
    return("Regime 1 (Pooling well-supported): M1 pooled OLS adequate across subgroups")
  }
  if (stage1_flag && !stage2_flag) {
    return("Regime 2 (Stage 1 intercept confounding / Simpson's paradox): M2 group fixed effects sufficient")
  }
  if (!stage1_flag && stage2_flag) {
    return("Regime 3 (Stage 2 pure slope heterogeneity): Use M5 random-slopes mixed model or targeted interactions")
  }
  "Regime 4 (Combined intercept confounding + slope heterogeneity): Check nonlinearity, then fit M5 or interactions"
}

#' Two-Stage Pooling Audit for Linear Regression Across Observed Subpopulations.
#'
#' @param formula Base regression formula.
#' @param data Data frame.
#' @param group Character name of the observed subgroup column.
#' @param delta Analyst-chosen practical equivalence margin in SD units (default 0.10).
#' @param alpha Family-wise significance level for simultaneous HC3 bootstrap (default 0.05).
#' @param n_boot Number of Rademacher multiplier bootstrap replications (default 2000).
#' @param cv_folds Stratified cross-validation folds (default 5).
#' @param cv_repeats Stratified cross-validation repetitions (default 10).
#' @param fit_mixed Logical; fit M5 random-slopes mixed model when `lme4` is available.
#' @param seed Random seed for reproducibility.
#' @return An object of class `"pooling_audit"`.
pooling_audit <- function(
  formula,
  data,
  group,
  delta = 0.10,
  alpha = 0.05,
  n_boot = 2000L,
  cv_folds = 5L,
  cv_repeats = 10L,
  fit_mixed = TRUE,
  seed = 2026L
) {
  prepared <- prepare_audit_data(formula, data, group)
  models <- fit_model_ladder(formula, prepared, fit_mixed = fit_mixed)
  two_stage <- compute_two_stage_audit(models, prepared, n_boot = n_boot, alpha = alpha, seed = seed)
  weights_df <- compute_pooling_weights(prepared)
  cv_res <- compute_stratified_cv(formula, prepared, folds = cv_folds, repeats = cv_repeats,
                                  fit_mixed = fit_mixed, seed = seed)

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
    css = two_stage$css,
    max_stage1_prac = max(two_stage$predictors$stage1_prac, na.rm = TRUE),
    any_stage1_sign_flip = any(two_stage$predictors$stage1_sign_flip == 1L),
    max_z_stage2_hc3 = two_stage$bootstrap$observed_max_z,
    boot_crit = two_stage$bootstrap$critical_value,
    boot_pval = two_stage$bootstrap$p_value,
    max_stage2_prac = max(two_stage$predictors$stage2_prac, na.rm = TRUE),
    min_ssr = min(two_stage$predictors$ssr, na.rm = TRUE),
    f_stat = models$f_test$statistic,
    f_pval = models$f_test$p_value,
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
  cat("====================================================================\n")
  cat("Two-Stage Pooling Stability Audit\n")
  cat("====================================================================\n")
  cat(sprintf("Formula: %s | Group: %s (G = %d, N = %d, min n_g = %d)\n",
              paste(deparse(x$formula, width.cutoff = 500L), collapse = " "),
              x$group, s$G, s$N, s$min_n_g))
  cat(sprintf("Stage 1 (Intercept Confounding): max practical shift = %.3f SD | sign flip = %s\n",
              s$max_stage1_prac, ifelse(s$any_stage1_sign_flip, "YES", "no")))
  cat(sprintf("Stage 2 (Pure Slope Drift):      max HC3 Z = %.2f vs boot crit c_%.2f = %.2f (p = %.4f)\n",
              s$max_z_stage2_hc3, s$alpha, s$boot_crit, s$boot_pval))
  cat(sprintf("  Practical Stage 2 drift = %.3f SD (margin delta = %.2f) | min SSR = %.3f | CSS = %.3f\n",
              s$max_stage2_prac, s$delta, s$min_ssr, s$css))
  cat(sprintf("  Classical M2 vs M3 F-test: F = %.2f, p = %.3g\n", s$f_stat, s$f_pval))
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
  cat("Predictor-Level Two-Stage Summary:\n")
  print(p_tab[, c("term", "pooled_est", "fe_est", "stage1_prac", "ssr",
                  "z_stage2_hc3", "boot_crit", "boot_pval", "stage2_prac", "mixed_slope_sd")],
        row.names = FALSE)

  g_tab <- x$groups
  num_cols_g <- vapply(g_tab, is.numeric, logical(1))
  g_tab[num_cols_g] <- lapply(g_tab[num_cols_g], round, digits = digits)
  cat("\nSubgroup FWL Weights & Cross-Validation Summary:\n")
  print(g_tab, row.names = FALSE)
  invisible(x)
}

plot.pooling_audit <- function(x, term = NULL, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plot.pooling_audit().")
  }
  if (is.null(term)) {
    term <- x$predictors$term[which.max(x$predictors$z_stage2_hc3)]
  }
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
      subtitle = sprintf("Stage 1 shift = %.3f SD | Stage 2 HC3 Z = %.2f (boot p = %.3f) | Dashed: M1, Orange: M2 FE",
                         prow$stage1_prac[1L], prow$z_stage2_hc3[1L], prow$boot_pval[1L]),
      x = x$group,
      y = "Estimated slope"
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
