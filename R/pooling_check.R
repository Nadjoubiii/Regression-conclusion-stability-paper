# pooling_check(): Practical diagnostic workflow for auditing pooled linear
# regression conclusions across observed subpopulations.
#
# Usage:
#   source("R/pooling_check.R")
#   chk <- pooling_check(BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve,
#                        data = df, group = "AgeDecade")
#   print(chk)
#   plot(chk, term = "BPSysAve")

pooling_check <- function(
  formula,
  data,
  group,
  cv_folds = 5L,
  cv_repeats = 10L,
  fit_mixed = TRUE,
  diag_random_slopes = NULL,
  alpha = 0.05,
  css_threshold = 0.25,
  prac_threshold = 0.10,
  seed = 2026L
) {
  stopifnot(inherits(formula, "formula"), is.data.frame(data), is.character(group), length(group) == 1L)
  if (!group %in% names(data)) {
    stop(sprintf("Group column '%s' not found in data.", group))
  }

  # Build complete-case modeling frame preserving group column.
  mf_vars <- all.vars(formula)
  keep_cols <- unique(c(mf_vars, group))
  missing_cols <- setdiff(keep_cols, names(data))
  if (length(missing_cols) > 0L) {
    stop("Missing columns in data: ", paste(missing_cols, collapse = ", "))
  }

  dat <- data[, keep_cols, drop = FALSE]
  dat <- dat[complete.cases(dat), , drop = FALSE]
  dat[[group]] <- droplevels(as.factor(dat[[group]]))
  for (nm in mf_vars) {
    if (is.character(dat[[nm]]) || is.factor(dat[[nm]])) {
      dat[[nm]] <- droplevels(as.factor(dat[[nm]]))
    }
  }

  groups <- levels(dat[[group]])
  G <- length(groups)
  if (G < 2L) stop("Need at least two observed subgroups.")
  N <- nrow(dat)

  # Design matrix and response.
  X_full <- model.matrix(formula, data = dat)
  y <- model.response(model.frame(formula, data = dat))
  term_names <- colnames(X_full)
  slope_idx <- which(term_names != "(Intercept)")
  slope_names <- term_names[slope_idx]
  p <- length(slope_names)
  k <- ncol(X_full)

  # Fit M1 (pooled), M2 (group fixed effects), M3 (full interaction), M4 (subgroup OLS).
  m1 <- lm(formula, data = dat)
  rhs_str <- paste(deparse(formula[[3L]], width.cutoff = 500L), collapse = " ")
  lhs_str <- paste(deparse(formula[[2L]], width.cutoff = 500L), collapse = " ")
  f_m2 <- as.formula(sprintf("%s ~ (%s) + %s", lhs_str, rhs_str, group))
  f_m3 <- as.formula(sprintf("%s ~ (%s) * %s", lhs_str, rhs_str, group))
  m2 <- lm(f_m2, data = dat)
  m3 <- lm(f_m3, data = dat)
  an <- anova(m2, m3)
  f_stat <- an$F[2L]
  f_pval <- an[["Pr(>F)"]][2L]

  split_idx <- split(seq_len(N), dat[[group]])
  m4 <- lapply(groups, function(g) lm(formula, data = dat[split_idx[[g]], , drop = FALSE]))
  names(m4) <- groups

  # Exact-SE and HC3 influence-function variance for (beta_g - beta_pool).
  A_inv <- solve(crossprod(X_full))
  b_pool <- coef(m1)
  e_pool <- resid(m1)
  h_pool <- hatvalues(m1)
  # HC3 influence vectors psi_i,pool = (X'X)^{-1} x_i e_i / (1 - h_i).
  psi_pool <- (X_full %*% A_inv) * (e_pool / pmax(1.0 - h_pool, 1e-6))

  sigma2_full <- sum(resid(m3)^2) / max(df.residual(m3), 1L)

  coef_g <- matrix(NA_real_, nrow = G, ncol = p, dimnames = list(groups, slope_names))
  se_g <- matrix(NA_real_, nrow = G, ncol = p, dimnames = list(groups, slope_names))
  z_hom <- matrix(NA_real_, nrow = G, ncol = p, dimnames = list(groups, slope_names))
  z_hc3 <- matrix(NA_real_, nrow = G, ncol = p, dimnames = list(groups, slope_names))
  pool_wt <- matrix(NA_real_, nrow = G, ncol = p, dimnames = list(groups, slope_names))
  n_g <- integer(G)
  names(n_g) <- groups

  for (gi in seq_len(G)) {
    g <- groups[gi]
    idx <- split_idx[[g]]
    n_g[gi] <- length(idx)
    Xg <- X_full[idx, , drop = FALSE]
    mg <- m4[[g]]
    Ag <- crossprod(Xg)
    Ag_inv <- tryCatch(solve(Ag), error = function(e) NULL)
    if (is.null(Ag_inv)) next

    bg <- coef(mg)
    tab_g <- summary(mg)$coefficients
    coef_g[gi, ] <- bg[slope_names]
    se_g[gi, ] <- tab_g[slope_names, "Std. Error"]

    # Effective OLS pooling weight: diagonal of (X'X)^{-1} (X_g' X_g).
    Wg <- A_inv %*% Ag
    pool_wt[gi, ] <- diag(Wg)[slope_idx]

    # Homoscedastic exact-SE Z-departure.
    var_hom <- sigma2_full * pmax(diag(Ag_inv)[slope_idx] - diag(A_inv)[slope_idx], 1e-12)
    diff_g <- bg[slope_names] - b_pool[slope_names]
    z_hom[gi, ] <- diff_g / sqrt(var_hom)

    # HC3 heteroscedasticity-robust variance of (beta_g - beta_pool):
    # beta_g - beta_pool = sum_{i in g} (psi_{i,g} - psi_{i,pool}) - sum_{i not in g} psi_{i,pool}.
    eg <- resid(mg)
    hg <- hatvalues(mg)
    psi_g <- (Xg %*% Ag_inv) * (eg / pmax(1.0 - hg, 1e-6))
    in_g_diff <- psi_g[, slope_idx, drop = FALSE] - psi_pool[idx, slope_idx, drop = FALSE]
    out_g_part <- psi_pool[-idx, slope_idx, drop = FALSE]
    var_hc3 <- colSums(in_g_diff^2) + colSums(out_g_part^2)
    z_hc3[gi, ] <- diff_g / sqrt(pmax(var_hc3, 1e-12))
  }

  # Predictor-level summaries: SSR, pooled sign agreement, Z-drift, practical drift, mean spread.
  x_sd <- apply(X_full[, slope_idx, drop = FALSE], 2L, sd)
  y_sd <- sd(y)
  pooled_slopes <- b_pool[slope_names]
  pooled_se <- summary(m1)$coefficients[slope_names, "Std. Error"]

  ssr_j <- numeric(p)
  pool_agree_j <- numeric(p)
  mean_spread_j <- numeric(p)
  for (j in seq_len(p)) {
    bj <- coef_g[, j]
    bj_ok <- bj[is.finite(bj)]
    if (length(bj_ok) >= 2L) {
      n_pos <- sum(bj_ok > 0); n_neg <- sum(bj_ok < 0); n_z <- sum(bj_ok == 0)
      ssr_j[j] <- (choose(n_pos, 2) + choose(n_neg, 2) + choose(n_z, 2)) / choose(length(bj_ok), 2)
      pool_agree_j[j] <- mean(sign(bj_ok) == sign(pooled_slopes[j]))
    } else {
      ssr_j[j] <- NA_real_
      pool_agree_j[j] <- NA_real_
    }
    xj <- X_full[, slope_idx[j]]
    gmeans <- vapply(split_idx, function(ix) mean(xj[ix]), numeric(1))
    mean_spread_j[j] <- (sum(as.vector(dist(gmeans, method = "manhattan"))) / choose(G, 2)) / max(x_sd[j], 1e-12)
  }

  z_drift_hom <- apply(abs(z_hom), 2L, max, na.rm = TRUE)
  z_drift_hc3 <- apply(abs(z_hc3), 2L, max, na.rm = TRUE)
  prac_drift <- apply(abs(sweep(coef_g, 2L, pooled_slopes, "-")), 2L, max, na.rm = TRUE) * x_sd / max(y_sd, 1e-12)
  css <- mean(mean_spread_j, na.rm = TRUE)

  # Optional M5: Random-slopes linear mixed model via lme4.
  m5 <- NULL
  mixed_coef_g <- NULL
  mixed_slope_sd <- rep(NA_real_, p)
  names(mixed_slope_sd) <- slope_names

  if (isTRUE(fit_mixed) && requireNamespace("lme4", quietly = TRUE)) {
    # Fit on numeric design columns so factor predictors work seamlessly in lmer.
    df_mm <- as.data.frame(X_full[, slope_idx, drop = FALSE])
    safe_names <- paste0("V", seq_len(p))
    colnames(df_mm) <- safe_names
    df_mm$.y <- y
    df_mm$.group <- dat[[group]]
    rhs_mm <- paste(safe_names, collapse = " + ")
    use_diag <- if (is.null(diag_random_slopes)) (p > 2L) else isTRUE(diag_random_slopes)
    bar_op <- if (use_diag) "||" else "|"
    fm_mm <- as.formula(sprintf(".y ~ %s + (1 + %s %s .group)", rhs_mm, rhs_mm, bar_op))
    m5 <- suppressMessages(suppressWarnings(tryCatch(
      lme4::lmer(fm_mm, data = df_mm, REML = TRUE, control = lme4::lmerControl(calc.derivs = FALSE)),
      error = function(e) NULL
    )))
    if (!is.null(m5)) {
      vc <- as.data.frame(lme4::VarCorr(m5))
      for (j in seq_len(p)) {
        hit <- which(grepl("^\\.group", vc$grp) & is.na(vc$var2) & vc$var1 == safe_names[j])
        if (length(hit) >= 1L) mixed_slope_sd[j] <- vc$sdcor[hit[1L]]
      }
      re_mat <- as.matrix(lme4::ranef(m5)$.group)
      fe_vec <- lme4::fixef(m5)
      tot_mat <- sweep(re_mat[, safe_names, drop = FALSE], 2L, fe_vec[safe_names], "+")
      mixed_coef_g <- tot_mat[groups, , drop = FALSE]
      colnames(mixed_coef_g) <- slope_names
    }
  }

  # Repeated stratified K-fold CV for out-of-sample RMSE and TPG.
  cv_group_df <- NULL
  mean_cv_tpg_pool <- NA_real_
  mean_cv_tpg_fe <- NA_real_

  if (cv_repeats >= 1L && cv_folds >= 2L && min(n_g) >= cv_folds * 2L) {
    set.seed(seed)
    rmse_fn <- function(obs, pred) sqrt(mean((obs - pred)^2))
    cv_rows <- vector("list", cv_repeats * cv_folds * G)
    ri <- 0L
    for (rep_i in seq_len(cv_repeats)) {
      fold_id <- integer(N)
      for (g in groups) {
        ix <- split_idx[[g]]
        fold_id[ix] <- sample(rep(seq_len(cv_folds), length.out = length(ix)))
      }
      for (fl in seq_len(cv_folds)) {
        tr_mask <- fold_id != fl
        te_mask <- !tr_mask
        tr_dat <- dat[tr_mask, , drop = FALSE]
        te_dat <- dat[te_mask, , drop = FALSE]

        fit_p <- lm(formula, data = tr_dat)
        fit_fe <- lm(f_m2, data = tr_dat)

        for (g in groups) {
          tr_g <- tr_dat[tr_dat[[group]] == g, , drop = FALSE]
          te_g <- te_dat[te_dat[[group]] == g, , drop = FALSE]
          fit_g <- lm(formula, data = tr_g)
          y_te <- model.response(model.frame(formula, data = te_g))

          r_p <- rmse_fn(y_te, predict(fit_p, newdata = te_g))
          r_fe <- rmse_fn(y_te, predict(fit_fe, newdata = te_g))
          r_g <- rmse_fn(y_te, predict(fit_g, newdata = te_g))

          ri <- ri + 1L
          cv_rows[[ri]] <- data.frame(
            repeat_id = rep_i, fold = fl, group = g,
            rmse_pooled = r_p, rmse_fe = r_fe, rmse_group = r_g,
            tpg_pooled = r_p - r_g, tpg_fe = r_fe - r_g,
            stringsAsFactors = FALSE
          )
        }
      }
    }
    cv_all <- do.call(rbind, cv_rows[seq_len(ri)])
    cv_group_df <- do.call(rbind, lapply(groups, function(g) {
      sub <- cv_all[cv_all$group == g, ]
      data.frame(
        group = g,
        cv_rmse_pooled = mean(sub$rmse_pooled),
        cv_rmse_fe = mean(sub$rmse_fe),
        cv_rmse_group = mean(sub$rmse_group),
        cv_tpg_pooled = mean(sub$tpg_pooled),
        cv_tpg_fe = mean(sub$tpg_fe),
        stringsAsFactors = FALSE
      )
    }))
    mean_cv_tpg_pool <- mean(cv_group_df$cv_tpg_pooled)
    mean_cv_tpg_fe <- mean(cv_group_df$cv_tpg_fe)
  }

  predictors_df <- data.frame(
    term = slope_names,
    pooled_est = as.numeric(pooled_slopes),
    pooled_se = as.numeric(pooled_se),
    min_group_est = apply(coef_g, 2L, min, na.rm = TRUE),
    max_group_est = apply(coef_g, 2L, max, na.rm = TRUE),
    ssr = ssr_j,
    pool_sign_agree = pool_agree_j,
    z_drift = as.numeric(z_drift_hom),
    z_drift_hc3 = as.numeric(z_drift_hc3),
    prac_drift = as.numeric(prac_drift),
    mean_spread = mean_spread_j,
    mixed_slope_sd = as.numeric(mixed_slope_sd),
    row.names = NULL,
    stringsAsFactors = FALSE
  )

  groups_df <- data.frame(
    group = groups,
    n_g = as.integer(n_g),
    sample_share = as.numeric(n_g) / N,
    avg_pool_weight = rowMeans(pool_wt, na.rm = TRUE),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
  if (!is.null(cv_group_df)) {
    groups_df <- merge(groups_df, cv_group_df, by = "group", sort = FALSE)
  }

  # 2x2 Quadrant diagnosis.
  z_ref_null <- sqrt(2.0 * log(max(G, 2L)))
  z_cutoff <- max(3.0, z_ref_null + 1.0)
  high_shift <- is.finite(css) && css >= css_threshold
  high_drift <- (max(z_drift_hc3, na.rm = TRUE) >= z_cutoff) &&
    (max(prac_drift, na.rm = TRUE) >= prac_threshold || min(ssr_j, na.rm = TRUE) < 1.0)

  quadrant <- if (!high_shift && !high_drift) {
    "Low shift / Low drift: Pooled summary well-supported"
  } else if (high_shift && !high_drift) {
    "High shift / Low drift: Covariate separation with stable slopes"
  } else if (!high_shift && high_drift) {
    "Low shift / High drift: Structural slope heterogeneity (use interaction or mixed model)"
  } else {
    "High shift / High drift: Combined covariate shift and slope divergence (check nonlinearity/interactions)"
  }

  summary_list <- list(
    G = G,
    N = N,
    p = p,
    min_n_g = min(n_g),
    css = css,
    z_ref_null = z_ref_null,
    z_cutoff = z_cutoff,
    max_z_drift = max(z_drift_hom, na.rm = TRUE),
    max_z_drift_hc3 = max(z_drift_hc3, na.rm = TRUE),
    max_prac_drift = max(prac_drift, na.rm = TRUE),
    min_ssr = min(ssr_j, na.rm = TRUE),
    interaction_f_stat = f_stat,
    interaction_f_pval = f_pval,
    mean_cv_tpg_pooled = mean_cv_tpg_pool,
    mean_cv_tpg_fe = mean_cv_tpg_fe,
    quadrant = quadrant
  )

  # Build tidy subgroup coefficient table for plotting.
  coef_long <- do.call(rbind, lapply(seq_len(G), function(gi) {
    data.frame(
      group = groups[gi],
      term = slope_names,
      estimate = as.numeric(coef_g[gi, ]),
      std_error = as.numeric(se_g[gi, ]),
      ci_low = as.numeric(coef_g[gi, ] - 1.96 * se_g[gi, ]),
      ci_high = as.numeric(coef_g[gi, ] + 1.96 * se_g[gi, ]),
      z_hom = as.numeric(z_hom[gi, ]),
      z_hc3 = as.numeric(z_hc3[gi, ]),
      mixed_est = if (!is.null(mixed_coef_g)) as.numeric(mixed_coef_g[gi, ]) else NA_real_,
      stringsAsFactors = FALSE
    )
  }))

  structure(
    list(
      call = match.call(),
      formula = formula,
      group = group,
      summary = summary_list,
      predictors = predictors_df,
      groups = groups_df,
      subgroup_coefs = coef_long,
      models = list(pooled = m1, fe = m2, interaction = m3, subgroup = m4, mixed = m5)
    ),
    class = "pooling_check"
  )
}

print.pooling_check <- function(x, digits = 3L, ...) {
  s <- x$summary
  cat("==============================================================\n")
  cat("Pooling Stability Check\n")
  cat("==============================================================\n")
  cat(sprintf("Formula: %s | Group: %s (G = %d, N = %d, min n_g = %d)\n",
              paste(deparse(x$formula, width.cutoff = 500L), collapse = " "), x$group, s$G, s$N, s$min_n_g))
  cat(sprintf("Covariate shift (CSS): %.3f | Null Z benchmark sqrt(2 log G): %.2f\n",
              s$css, s$z_ref_null))
  cat(sprintf("Max Z-drift (hom / HC3): %.2f / %.2f | Max practical drift: %.3f | Min SSR: %.3f\n",
              s$max_z_drift, s$max_z_drift_hc3, s$max_prac_drift, s$min_ssr))
  cat(sprintf("Interaction F-test (M2 vs M3): F = %.2f, p = %.3g\n",
              s$interaction_f_stat, s$interaction_f_pval))
  if (is.finite(s$mean_cv_tpg_pooled)) {
    cat(sprintf("Mean CV prediction gap: vs Pooled = %+.4f | vs Group FE = %+.4f\n",
                s$mean_cv_tpg_pooled, s$mean_cv_tpg_fe))
  }
  cat(sprintf("Diagnosis: %s\n\n", s$quadrant))

  cat("Predictor Diagnostics:\n")
  p_tab <- x$predictors
  num_cols <- vapply(p_tab, is.numeric, logical(1))
  p_tab[num_cols] <- lapply(p_tab[num_cols], round, digits = digits)
  print(p_tab, row.names = FALSE)

  cat("\nSubgroup Pooling Weights & Out-of-Sample CV Summary:\n")
  g_tab <- x$groups
  num_cols_g <- vapply(g_tab, is.numeric, logical(1))
  g_tab[num_cols_g] <- lapply(g_tab[num_cols_g], round, digits = digits)
  print(g_tab, row.names = FALSE)
  invisible(x)
}

plot.pooling_check <- function(x, term = NULL, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required to plot pooling_check objects.")
  }
  if (is.null(term)) {
    # Default to the predictor with largest HC3 Z-drift.
    term <- x$predictors$term[which.max(x$predictors$z_drift_hc3)]
  }
  sub <- x$subgroup_coefs[x$subgroup_coefs$term == term, , drop = FALSE]
  if (nrow(sub) == 0L) stop("Term not found: ", term)
  sub$group <- factor(sub$group, levels = x$groups$group)
  pool_row <- x$predictors[x$predictors$term == term, , drop = FALSE]
  p_est <- pool_row$pooled_est[1L]
  p_se <- pool_row$pooled_se[1L]

  p <- ggplot2::ggplot(sub, ggplot2::aes(x = group, y = estimate)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dotted", colour = "grey45") +
    ggplot2::annotate(
      "rect", xmin = -Inf, xmax = Inf,
      ymin = p_est - 1.96 * p_se, ymax = p_est + 1.96 * p_se,
      fill = "grey82", alpha = 0.5
    ) +
    ggplot2::geom_hline(yintercept = p_est, linetype = "dashed", colour = "black") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = ci_low, ymax = ci_high), width = 0.16, colour = "#A50F15") +
    ggplot2::geom_point(size = 2.4, colour = "#A50F15") +
    ggplot2::geom_line(group = 1, colour = "#A50F15", linewidth = 0.75) +
    ggplot2::labs(
      title = sprintf("Subgroup Stability Audit: %s across %s", term, x$group),
      subtitle = sprintf("Z-drift (HC3) = %.2f | Practical drift = %.3f | SSR = %.2f | Dashed: pooled (95%% CI)",
                         pool_row$z_drift_hc3[1L], pool_row$prac_drift[1L], pool_row$ssr[1L]),
      x = x$group,
      y = "Estimated slope"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))

  if (any(is.finite(sub$mixed_est))) {
    p <- p +
      ggplot2::geom_point(ggplot2::aes(y = mixed_est), shape = 17, size = 2.6, colour = "#2171B5") +
      ggplot2::geom_line(ggplot2::aes(y = mixed_est, group = 1), linetype = "dotdash",
                         colour = "#2171B5", linewidth = 0.7)
  }
  p
}
