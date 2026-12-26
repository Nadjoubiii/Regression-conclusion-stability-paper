#!/usr/bin/env Rscript
# Unit test: verify exact equivalence between simulate_v2.R Gram-matrix math
# and base R lm() / anova(m2, m3).

source("scripts/simulate_v2.R")

set.seed(42L)
spec <- build_scenario_spec("S4", G = 5L, p = 3L, rho = 0.5)
n_g <- c(120L, 80L, 60L, 40L, 30L)
tr <- generate_grouped_matrices(spec, n_g)
df <- data.frame(group = factor(paste0("g", tr$group_idx)), y = tr$y, tr$X)

m1 <- lm(y ~ x1 + x2 + x3, data = df)
m2 <- lm(y ~ x1 + x2 + x3 + group, data = df)
m3 <- lm(y ~ (x1 + x2 + x3) * group, data = df)
an <- anova(m2, m3)

# Re-run fast evaluator with the identical training RNG state.
set.seed(42L)
res <- evaluate_replicate_fast(spec, n_g, n_test_per_group = 100L)

sigma2_full <- sum(resid(m3)^2) / df.residual(m3)
X_all <- model.matrix(m1)
A_inv <- solve(crossprod(X_all))
b_pool <- coef(m1)[-1L]

z_lm <- numeric(3L)
for (j in 1:3) {
  zs <- sapply(levels(df$group), function(g) {
    dg <- df[df$group == g, ]
    mg <- lm(y ~ x1 + x2 + x3, data = dg)
    Xg <- model.matrix(mg)
    Ag_inv <- solve(crossprod(Xg))
    se <- sqrt(sigma2_full * (Ag_inv[j + 1L, j + 1L] - A_inv[j + 1L, j + 1L]))
    abs(coef(mg)[j + 1L] - b_pool[j]) / se
  })
  z_lm[j] <- max(zs)
}

cat(sprintf("F p-value diff:    %.3e\n", abs(res["f_pval"] - an[["Pr(>F)"]][2L])))
cat(sprintf("Z-drift mean diff: %.3e\n", abs(res["z_drift_mean"] - mean(z_lm))))
cat(sprintf("Z-drift max diff:  %.3e\n", abs(res["z_drift_max"] - max(z_lm))))
stopifnot(abs(res["f_pval"] - an[["Pr(>F)"]][2L]) < 1e-12)
stopifnot(abs(res["z_drift_mean"] - mean(z_lm)) < 1e-12)
stopifnot(abs(res["z_drift_max"] - max(z_lm)) < 1e-12)

# Also check Scenario 5 (nonlinear misspecification + covariate shift) and degenerate cell schema.
s5_row <- run_setting_cell("S5", G = 5L, total_n = 3000L, pattern = "balanced", p = 2L, reps = 10L)
deg_row <- run_setting_cell("S1", G = 40L, total_n = 100L, pattern = "balanced", p = 2L, reps = 10L)
stopifnot(identical(names(s5_row), names(deg_row)))
cat(sprintf("S5 smoke: Z-drift=%.2f, Prac-drift=%.3f, CSS=%.3f, TPG_oos=%.4f, F_rej=%.2f\n",
            s5_row$mean_z_drift, s5_row$mean_prac_drift, s5_row$mean_css,
            s5_row$mean_tpg_oos_m1, s5_row$f_rejection_rate))
cat("ALL UNIT CHECKS PASSED.\n")
