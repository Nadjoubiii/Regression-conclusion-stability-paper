#!/usr/bin/env Rscript
# Unit tests for v3/R/diagnostics.R and v3/R/simulation_engine.R.

source("v3/R/diagnostics.R")
source("v3/R/simulation_engine.R")

# 1. Verify exact equivalence between fit_fast_ols_ladder() and lm() / anova().
set.seed(123L)
n_g <- c(100L, 70L, 50L, 40L)
spec <- make_scenario_spec("S4", G = 4L, p = 3L, rho = 0.5)
tr <- simulate_grouped_data(spec, n_g)
df <- data.frame(group = factor(paste0("g", tr$group_idx)), y = tr$y, tr$X)

fast <- fit_fast_ols_ladder(tr)
m1 <- lm(y ~ x1 + x2 + x3, data = df)
m2 <- lm(y ~ x1 + x2 + x3 + group, data = df)
m3 <- lm(y ~ (x1 + x2 + x3) * group, data = df)
an <- anova(m2, m3)

stopifnot(max(abs(fast$beta_pool - coef(m1))) < 1e-12)
stopifnot(max(abs(fast$beta_fe_slopes - coef(m2)[c("x1", "x2", "x3")])) < 1e-12)
stopifnot(abs(fast$f_pval - an[["Pr(>F)"]][2L]) < 1e-12)
cat("1. Exact lm()/anova() equivalence PASSED (< 1e-12).\n")

# 2. Verify FWL weighting identity: sum_g W_g^{FE} beta_g == beta_FE exactly.
prep <- prepare_audit_data(y ~ x1 + x2 + x3, df, "group")
X_slp <- prep$design_matrix[, prep$slope_idx, drop = FALSE]
Sxx_list <- lapply(prep$group_indices, function(ix) {
  Xg <- X_slp[ix, , drop = FALSE]
  crossprod(sweep(Xg, 2L, colMeans(Xg), "-"))
})
Sxx_inv <- solve(Reduce("+", Sxx_list))
beta_weighted <- rep(0, 3)
for (gi in seq_along(prep$groups)) {
  W_g <- Sxx_inv %*% Sxx_list[[gi]]
  beta_weighted <- beta_weighted + as.vector(W_g %*% fast$beta_g[gi, -1L])
}
stopifnot(max(abs(beta_weighted - fast$beta_fe_slopes)) < 1e-12)
cat("2. Exact FWL slope-weighting identity PASSED (< 1e-12).\n")

# 3. Verify Scenario S8 (Pure Simpson's paradox: Stage 1 sign flip, Stage 2 null!).
s8_cell <- run_v3_cell("S8", G = 5L, total_n = 3000L, pattern = "balanced",
                       p = 2L, reps = 30L, run_bootstrap = TRUE, n_boot = 300L)
cat(sprintf("3. S8 Simpson smoke: Stage1 flip=%.2f, Stage1 prac=%.3f, Stage2 boot rej=%.2f, F rej=%.2f, TPG_m1=%+.3f, TPG_m2=%+.4f\n",
            s8_cell$stage1_flip_rate, s8_cell$mean_stage1_prac, s8_cell$boot_reject_rate,
            s8_cell$f_reject_rate, s8_cell$mean_tpg_m1, s8_cell$mean_tpg_m2))
stopifnot(s8_cell$stage1_flip_rate == 1.0)
stopifnot(s8_cell$mean_tpg_m1 > 0.5)
stopifnot(s8_cell$mean_tpg_m2 < 0.0)

# 4. Smoke test pooling_audit() on built-in Palmer Penguins (R 4.5+ datasets::penguins)!
peng <- datasets::penguins
audit_peng <- pooling_audit(bill_dep ~ bill_len, data = peng, group = "species",
                            cv_folds = 5L, cv_repeats = 10L, n_boot = 1000L,
                            fit_mixed = FALSE, seed = 2026L)
print(audit_peng)
cat("ALL v3 UNIT TESTS PASSED.\n")
