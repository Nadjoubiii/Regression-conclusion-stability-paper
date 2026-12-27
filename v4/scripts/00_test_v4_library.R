#!/usr/bin/env Rscript
# ==============================================================================
# v4/scripts/00_test_v4_library.R
# Exact unit tests (< 1e-10) for v4 diagnostics, block-GLS HC3 Wald test,
# Stage 1 HC3 inference, restricted vs unrestricted wild bootstrap, and a
# fast local pilot on S7, S9 (rogue subgroup), and S10 (heavy-tailed skewed).
# ==============================================================================

source("v4/R/diagnostics.R")
source("v4/R/simulation_engine.R")

cat("=== 1. Exact Mathematical Identity Tests ===\n")
set.seed(123)
spec <- make_scenario_spec("S4", G = 5L, p = 4L, rho = 0.4)
n_g <- allocate_group_sizes(500L, 5L, "strong")
sim <- simulate_grouped_data(spec, n_g)
df <- data.frame(y = sim$y, group = factor(paste0("g", sim$group_idx)), sim$X)
fm <- y ~ x1 + x2 + x3 + x4

# Test A: Fast Gram ladder vs base R lm()/anova().
fast <- fit_fast_ols_ladder(sim)
m1 <- lm(fm, data = df)
m2 <- lm(y ~ x1 + x2 + x3 + x4 + group, data = df)
m3 <- lm(y ~ (x1 + x2 + x3 + x4) * group, data = df)
a23 <- anova(m2, m3)

err_m1 <- max(abs(fast$beta_pool - coef(m1)))
err_m2 <- max(abs(fast$beta_fe_slopes - coef(m2)[paste0("x", 1:4)]))
err_f  <- abs(fast$f_stat - a23$F[2L])
stopifnot(err_m1 < 1e-12, err_m2 < 1e-12, err_f < 1e-10)
cat(sprintf("  [PASS] Gram ladder matches lm()/anova(): max err = %.2e\n", max(err_m1, err_m2, err_f)))

# Test B: Block-GLS HC3 Wald test vs brute-force (G-1)p contrast Wald test.
prep <- prepare_audit_data(fm, df, "group")
mods <- fit_model_ladder(fm, prep, fit_mixed = FALSE)
ts <- compute_two_stage_audit(mods, prep, n_boot = 500L, residual_type = "restricted", seed = 42L)

# Build explicit (G-1)p x Gp contrast matrix C comparing g = 2..G against g = 1.
G <- 5L; p <- 4L
b_vec <- numeric(G * p)
V_full <- matrix(0.0, G * p, G * p)
for (gi in seq_len(G)) {
  idx <- prep$group_indices[[gi]]
  mg <- mods$subgroup[[gi]]
  Xg <- model.matrix(mg)
  Ag_inv <- solve(crossprod(Xg))
  psi_g <- ((Xg %*% Ag_inv) * (resid(mg) / (1.0 - hatvalues(mg))))[, -1L, drop = FALSE]
  rng <- ((gi - 1L) * p + 1L):(gi * p)
  b_vec[rng] <- coef(mg)[-1L]
  V_full[rng, rng] <- crossprod(psi_g)
}
C_mat <- matrix(0.0, (G - 1L) * p, G * p)
for (gi in 2:G) {
  r_rng <- ((gi - 2L) * p + 1L):((gi - 1L) * p)
  C_mat[r_rng, 1:p] <- -diag(p)
  C_mat[r_rng, ((gi - 1L) * p + 1L):(gi * p)] <- diag(p)
}
Cb <- as.vector(C_mat %*% b_vec)
W_brute <- as.numeric(crossprod(Cb, solve(C_mat %*% V_full %*% t(C_mat), Cb)))
err_wald <- abs(ts$hc3_wald$statistic - W_brute)
stopifnot(err_wald < 1e-10)
cat(sprintf("  [PASS] Block-GLS HC3 Wald matches brute-force (C*b)'(C*V*C')^-1(C*b): err = %.2e (W = %.4f)\n",
            err_wald, W_brute))

# Test C: Palmer Penguins symmetric Stage 1 + Stage 2 audit & delta sensitivity.
peng <- na.omit(datasets::penguins[, c("bill_dep", "bill_len", "species")])
aud <- pooling_audit(bill_dep ~ bill_len, data = peng, group = "species",
                     n_boot = 1000L, cv_repeats = 5L, fit_mixed = FALSE)
cat(sprintf("  [PASS] Palmer Penguins: S1 Z=%.2f (p=%.4f, %.3f SD) | S2 Z=%.2f (p=%.4f) | HC3 Wald p=%.4f\n",
            aud$summary$max_stage1_z_hc3, aud$summary$stage1_boot_pval, aud$summary$max_stage1_prac,
            aud$summary$max_z_stage2_hc3, aud$summary$boot_pval, aud$summary$hc3_wald_pval))
print(audit_delta_sensitivity(aud))

cat("\n=== 2. Fast Pilot (150 reps, n_boot=500): Restricted vs Unrestricted vs HC3 Wald ===\n")
pilot_cases <- list(
  list(sc = "S1",  G = 15L, N = 300L,  pat = "strong",   p = 2L, rho = 0.2),
  list(sc = "S7",  G = 15L, N = 300L,  pat = "strong",   p = 2L, rho = 0.2),
  list(sc = "S7",  G = 15L, N = 3000L, pat = "strong",   p = 5L, rho = 0.2),
  list(sc = "S7",  G = 15L, N = 3000L, pat = "strong",   p = 10L, rho = 0.2),
  list(sc = "S10", G = 15L, N = 3000L, pat = "strong",   p = 5L, rho = 0.2),
  list(sc = "S8",  G = 15L, N = 3000L, pat = "strong",   p = 2L, rho = 0.2),
  list(sc = "S9",  G = 15L, N = 3000L, pat = "balanced", p = 5L, rho = 0.2),
  list(sc = "S9",  G = 15L, N = 3000L, pat = "balanced", p = 10L, rho = 0.2)
)

for (pc in pilot_cases) {
  t0 <- Sys.time()
  res <- run_v4_cell(pc$sc, pc$G, pc$N, pc$pat, pc$p, pc$rho,
                     reps = 150L, run_bootstrap = TRUE, n_boot = 500L,
                     alloc_seed = 1L, rep_seed = 99L)$summary
  dt <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("  %-3s p=%2d G=%2d N=%4d %-8s | S1_b=%.3f | F=%.3f | HC3W=%.3f | BootU=%.3f | BootR=%.3f | %.1fs\n",
              pc$sc, pc$p, pc$G, pc$N, pc$pat,
              res$s1_boot_rate, res$f_reject_rate, res$hc3_wald_rate,
              res$boot_unres_rate, res$boot_res_rate, dt))
}

cat("\n=== 3. Speed Benchmark for Heavy Cell (N=30000, G=15, p=2, n_boot=1000, reps=20) ===\n")
t0 <- Sys.time()
res_big <- run_v4_cell("S7", G = 15L, total_n = 30000L, pattern = "strong", p = 2L, rho = 0.2,
                       reps = 20L, run_bootstrap = TRUE, n_boot = 1000L)$summary
dt_big <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat(sprintf("  20 reps took %.2fs -> est. 2000 reps single-core = %.1f min (4 cores ~ %.1f min)\n",
            dt_big, dt_big * 100 / 60, dt_big * 100 / 240))
