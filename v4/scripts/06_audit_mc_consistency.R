#!/usr/bin/env Rscript
# ==============================================================================
# v4/scripts/06_audit_mc_consistency.R
# Verifies Monte Carlo consistency across:
#   1. Sequential checkpoints within v4 (R = 500 vs 1,000 vs 2,000 for Suite 1;
#      R = 250 vs 500 vs 1,000 for Suite 2)
#   2. Cross-run replication consistency between independent v3 (mc = 500) and
#      v4 (mc = 2,000 / 1,000) runs on all shared cells
#   3. Exact Monte Carlo Standard Error (MCSE) summary across every table cell
# ==============================================================================

v4_dir <- file.path("v4", "results")
out_txt <- file.path(v4_dir, "mc_consistency_audit.txt")

sink(out_txt, split = TRUE)
cat("========================================================================\n")
cat("v4 MONTE CARLO CONSISTENCY & CONVERGENCE AUDIT\n")
cat("========================================================================\n\n")

boot_all <- read.csv(file.path(v4_dir, "v4_boot_all_mc2000.csv"), stringsAsFactors = FALSE)
boot_conv <- read.csv(file.path(v4_dir, "v4_boot_conv_all_mc2000.csv"), stringsAsFactors = FALSE)
mixed_all <- read.csv(file.path(v4_dir, "v4_mixed_all_mc1000.csv"), stringsAsFactors = FALSE)
mixed_conv <- read.csv(file.path(v4_dir, "v4_mixed_conv_all_mc1000.csv"), stringsAsFactors = FALSE)

cat(sprintf("Suite 1 (Bootstrap & Competitors): %d cells x %d reps = %s total datasets\n",
            nrow(boot_all), round(mean(boot_all$n_reps)),
            format(sum(boot_all$n_reps), big.mark = ",")))
cat(sprintf("Suite 2 (lme4 Mixed Benchmark):    %d cells x %d reps = %s total datasets\n",
            nrow(mixed_all), round(mean(mixed_all$n_reps)),
            format(sum(mixed_all$n_reps), big.mark = ",")))

cat("\n--- 1. Suite 1 Precision (MCSEs at R = 2,000) ---\n")
cat(sprintf("  Median MCSE(BootR reject rate):  %.4f | Max MCSE: %.4f\n",
            median(boot_all$mcse_boot_res, na.rm = TRUE), max(boot_all$mcse_boot_res, na.rm = TRUE)))
cat(sprintf("  Median MCSE(BootU reject rate):  %.4f | Max MCSE: %.4f\n",
            median(boot_all$mcse_boot_unres, na.rm = TRUE), max(boot_all$mcse_boot_unres, na.rm = TRUE)))
cat(sprintf("  Median MCSE(HC3 Wald rate):      %.4f | Max MCSE: %.4f\n",
            median(boot_all$mcse_hc3_wald, na.rm = TRUE), max(boot_all$mcse_hc3_wald, na.rm = TRUE)))
cat(sprintf("  Median MCSE(Stage 2 prac max):   %.5f | Max MCSE: %.5f\n",
            median(boot_all$mcse_stage2_prac, na.rm = TRUE), max(boot_all$mcse_stage2_prac, na.rm = TRUE)))

cat("\n--- 2. Suite 1 Sequential Convergence (|Est(R=1000) - Est(R=2000)| & |Est(R=500) - Est(R=2000)|) ---\n")
key_cols <- c("scenario_id", "p", "rho", "pattern", "G", "total_n")
c500  <- boot_conv[boot_conv$checkpoint_reps == 500L, ]
c1000 <- boot_conv[boot_conv$checkpoint_reps == 1000L, ]
c2000 <- boot_conv[boot_conv$checkpoint_reps == 2000L, ]
m500  <- merge(c500, c2000, by = key_cols, suffixes = c("_500", "_2000"))
m1000 <- merge(c1000, c2000, by = key_cols, suffixes = c("_1000", "_2000"))

for (metric in c("boot_res_rate", "boot_unres_rate", "hc3_wald_rate", "f_reject_rate", "mean_stage2_prac_max")) {
  d500 <- abs(m500[[paste0(metric, "_500")]] - m500[[paste0(metric, "_2000")]])
  d1000 <- abs(m1000[[paste0(metric, "_1000")]] - m1000[[paste0(metric, "_2000")]])
  cat(sprintf("  %-22s | R=500 vs 2000: med=%.4f, q95=%.4f | R=1000 vs 2000: med=%.4f, q95=%.4f\n",
              metric, median(d500, na.rm = TRUE), quantile(d500, 0.95, na.rm = TRUE),
              median(d1000, na.rm = TRUE), quantile(d1000, 0.95, na.rm = TRUE)))
}

cat("\n--- 3. Suite 2 Mixed Benchmark Precision & Convergence (R = 500 vs 1,000) ---\n")
cat(sprintf("  Median MCSE(RMSE M5):  %.5f | Max MCSE: %.5f\n",
            median(mixed_all$mcse_rmse_m5, na.rm = TRUE), max(mixed_all$mcse_rmse_m5, na.rm = TRUE)))
cat(sprintf("  Median MCSE(re_sd_x1): %.5f | Max MCSE: %.5f\n",
            median(mixed_all$mcse_re_sd_x1, na.rm = TRUE), max(mixed_all$mcse_re_sd_x1, na.rm = TRUE)))
mc500  <- mixed_conv[mixed_conv$checkpoint_reps == 500L, ]
mc1000 <- mixed_conv[mixed_conv$checkpoint_reps == 1000L, ]
mm <- merge(mc500, mc1000, by = key_cols, suffixes = c("_500", "_1000"))
for (metric in c("mean_rmse_m1", "mean_rmse_m2", "mean_rmse_m4", "mean_rmse_m5", "mean_re_sd_x1")) {
  d <- abs(mm[[paste0(metric, "_500")]] - mm[[paste0(metric, "_1000")]])
  cat(sprintf("  %-18s | R=500 vs 1000: med=%.5f, q95=%.5f, max=%.5f\n",
              metric, median(d, na.rm = TRUE), quantile(d, 0.95, na.rm = TRUE), max(d, na.rm = TRUE)))
}

cat("\n--- 4. Cross-Run Independent Replication Check: v3 (mc=500) vs v4 (mc=2000) ---\n")
v3_boot_path <- file.path("v3", "results", "v3_bootstrap_all_mc500.csv")
if (file.exists(v3_boot_path)) {
  v3b <- read.csv(v3_boot_path, stringsAsFactors = FALSE)
  j_b <- merge(v3b, boot_all, by = key_cols, suffixes = c("_v3", "_v4"))
  cat(sprintf("  Matched %d shared Bootstrap cells (independent seeds: v3 20270101 vs v4 20280101):\n", nrow(j_b)))
  diff_f <- abs(j_b$f_reject_rate_v3 - j_b$f_reject_rate_v4)
  diff_u <- abs(j_b$boot_reject_rate - j_b$boot_unres_rate)
  diff_s1 <- abs(j_b$mean_stage1_prac_v3 - j_b$mean_stage1_prac_v4)
  diff_s2 <- abs(j_b$mean_stage2_prac_max_v3 - j_b$mean_stage2_prac_max_v4)
  cat(sprintf("    Classical F rate:      med |diff|=%.4f, r=%.5f\n", median(diff_f), cor(j_b$f_reject_rate_v3, j_b$f_reject_rate_v4)))
  cat(sprintf("    Unrestricted HC3 boot: med |diff|=%.4f, r=%.5f\n", median(diff_u), cor(j_b$boot_reject_rate, j_b$boot_unres_rate)))
  cat(sprintf("    Stage 1 prac shift:    med |diff|=%.5f, r=%.5f\n", median(diff_s1), cor(j_b$mean_stage1_prac_v3, j_b$mean_stage1_prac_v4)))
  cat(sprintf("    Stage 2 prac shift:    med |diff|=%.5f, r=%.5f\n", median(diff_s2), cor(j_b$mean_stage2_prac_max_v3, j_b$mean_stage2_prac_max_v4)))
}

v3_mix_path <- file.path("v3", "results", "v3_mixed_all_mc500.csv")
if (file.exists(v3_mix_path)) {
  v3m <- read.csv(v3_mix_path, stringsAsFactors = FALSE)
  v3m_bal <- v3m[v3m$pattern == "balanced", ]
  v4m_bal <- mixed_all[mixed_all$pattern == "balanced", ]
  j_m <- merge(v3m_bal, v4m_bal, by = key_cols, suffixes = c("_v3", "_v4"))
  cat(sprintf("  Matched %d shared Balanced Mixed cells (independent seeds):\n", nrow(j_m)))
  cat(sprintf("    M5 RMSE:    med |diff|=%.5f, max=%.5f, r=%.6f\n",
              median(abs(j_m$mean_rmse_m5_v3 - j_m$mean_rmse_m5_v4)),
              max(abs(j_m$mean_rmse_m5_v3 - j_m$mean_rmse_m5_v4)),
              cor(j_m$mean_rmse_m5_v3, j_m$mean_rmse_m5_v4)))
  cat(sprintf("    re_sd_x1:   med |diff|=%.5f, max=%.5f, r=%.6f\n",
              median(abs(j_m$mean_re_sd_x1_v3 - j_m$mean_re_sd_x1_v4)),
              max(abs(j_m$mean_re_sd_x1_v3 - j_m$mean_re_sd_x1_v4)),
              cor(j_m$mean_re_sd_x1_v3, j_m$mean_re_sd_x1_v4)))
}

cat("\n--- 5. Key Headline Tables Preview (Suite 1 & Suite 2) ---\n")
cat("\n[A] Stage 2 Calibration & Power at p=2, N=3000, Strong Imbalance (avg across G={2,3,5,15}):\n")
sub_p2 <- boot_all[boot_all$p == 2 & boot_all$total_n == 3000 & boot_all$pattern == "strong", ]
agg_p2 <- aggregate(cbind(mean_stage1_prac, stage1_flip_rate, s1_boot_rate, f_reject_rate,
                          hc3_wald_rate, boot_unres_rate, boot_res_rate, mean_stage2_prac_max,
                          mean_tpg_m1, mean_tpg_m2, s2_flag_d10) ~ scenario_id, data = sub_p2, FUN = mean)
agg_p2 <- agg_p2[order(match(agg_p2$scenario_id, paste0("S", 1:10))), ]
print(agg_p2, digits = 4, row.names = FALSE)

cat("\n[B] High-Dimension & Heteroscedasticity/Sparse-Rogue Stress Test (G=15, N=3000):\n")
sub_hi <- boot_all[boot_all$G == 15 & boot_all$total_n == 3000 & boot_all$scenario_id %in% c("S1", "S7", "S10", "S9", "S3", "S5"), ]
sub_hi <- sub_hi[order(sub_hi$scenario_id, sub_hi$p, sub_hi$rho, sub_hi$pattern), ]
print(sub_hi[, c("scenario_id", "p", "rho", "pattern", "f_reject_rate", "hc3_wald_rate",
                 "boot_unres_rate", "boot_res_rate", "mcse_boot_res", "s2_flag_d10")],
      digits = 4, row.names = FALSE)

cat("\n[C] Mixed Benchmark Disaggregated by G & p (averaged across N and balance):\n")
agg_m <- aggregate(cbind(mean_rmse_m1, mean_rmse_m2, mean_rmse_m4, mean_rmse_pretest,
                         mean_rmse_m5, mean_re_sd_x1, m5_singular_rate, m5_beats_m4_rate,
                         m5_beats_m2_rate) ~ scenario_id + p + rho + G, data = mixed_all, FUN = mean)
agg_m <- agg_m[order(match(agg_m$scenario_id, c("S1","S2","S3","S4","S5","S7","S8","S9")), agg_m$p, agg_m$rho, agg_m$G), ]
print(agg_m, digits = 4, row.names = FALSE)

sink()
cat("\nSaved audit log -> ", out_txt, "\n")
