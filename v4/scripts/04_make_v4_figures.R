#!/usr/bin/env Rscript
# ==============================================================================
# v4/scripts/04_make_v4_figures.R
# Generates all publication-grade v4 figures from 2,000-rep bootstrap outputs,
# 1,000-rep disaggregated lme4 outputs, and 5,000-boot / 50x5 CV case studies.
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
})

res_dir <- file.path("v4", "results")
cs_dir  <- file.path(res_dir, "case_studies")
fig_dir <- file.path(res_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

boot_all  <- read.csv(file.path(res_dir, "v4_boot_all_mc2000.csv"), stringsAsFactors = FALSE)
boot_conv <- read.csv(file.path(res_dir, "v4_boot_conv_all_mc2000.csv"), stringsAsFactors = FALSE)
mixed_all <- read.csv(file.path(res_dir, "v4_mixed_all_mc1000.csv"), stringsAsFactors = FALSE)

pub_theme <- theme_minimal(base_size = 10.5) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    plot.title = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(size = 9.2, colour = "grey30"),
    strip.text = element_text(face = "bold", size = 9.5),
    legend.position = "bottom",
    legend.title = element_blank()
  )

# ==============================================================================
# MAIN FIGURE 2: 4-Way Stage 2 Inference Comparison (S1-S10, p=2 & high-p stress)
# ==============================================================================
sc_order <- paste0("S", 1:10)
sc_short <- c(
  S1 = "S1\nNull", S2 = "S2\nCovShift", S8 = "S8\nSimpson",
  S7 = "S7\nHeterosc", S10 = "S10\nSkew/t3", S6 = "S6\nTinyHet",
  S3 = "S3\nSlopeHet", S4 = "S4\nCombined", S5 = "S5\nNonlinear", S9 = "S9\nRogue"
)
disp_order <- c("S1", "S2", "S8", "S7", "S10", "S6", "S3", "S4", "S5", "S9")

sub_hi <- boot_all[boot_all$G == 15 & boot_all$total_n == 3000 & boot_all$rho == 0.2 &
                     boot_all$pattern == "strong" & boot_all$p == 10 &
                     boot_all$scenario_id %in% c("S1", "S7", "S10", "S8", "S9", "S3"), ]
# Also check balanced S9 so sparse rogue power is cleanly shown at p=10.
sub_p2 <- boot_all[boot_all$p == 2 & boot_all$total_n == 3000 & boot_all$pattern == "strong", ]
agg_p2 <- aggregate(cbind(f_reject_rate, hc3_wald_rate, boot_unres_rate, boot_res_rate,
                          mean_stage1_prac, mean_stage2_prac_max) ~ scenario_id,
                    data = sub_p2, FUN = mean)

bars_df <- rbind(
  data.frame(scenario_id = agg_p2$scenario_id, method = "Classical F-test", rate = agg_p2$f_reject_rate),
  data.frame(scenario_id = agg_p2$scenario_id, method = "HC3 Robust Wald", rate = agg_p2$hc3_wald_rate),
  data.frame(scenario_id = agg_p2$scenario_id, method = "Unres. HC3 Boot (M4)", rate = agg_p2$boot_unres_rate),
  data.frame(scenario_id = agg_p2$scenario_id, method = "Res. Wild HC3 Boot (M2)", rate = agg_p2$boot_res_rate)
)
bars_df$sc_lab <- factor(sc_short[bars_df$scenario_id], levels = sc_short[disp_order])
bars_df$method <- factor(bars_df$method, levels = c("Classical F-test", "HC3 Robust Wald",
                                                     "Unres. HC3 Boot (M4)", "Res. Wild HC3 Boot (M2)"))

p2a <- ggplot(bars_df, aes(x = sc_lab, y = rate, fill = method)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72, show.legend = FALSE) +
  geom_hline(yintercept = 0.05, linetype = "dashed", colour = "grey30", linewidth = 0.5) +
  scale_fill_manual(values = c("#A50F15", "#E66101", "#5E3C99", "#1B7837")) +
  scale_y_continuous(limits = c(0, 1.05), breaks = seq(0, 1, 0.25)) +
  labs(
    title = "(A) Stage 2 Rejection Across S1-S10 (p = 2, N = 3,000, Strong Imbalance, 2,000 Reps)",
    subtitle = "S1/S2/S8/S7/S10 are common-slope nulls (dashed = 0.05); S6 tiny; S3-S5 & S9 true drift",
    x = NULL, y = "Rejection rate"
  ) +
  pub_theme +
  theme(axis.text.x = element_text(size = 8.2))

# Panel B: High-dimension stress test (G = 15, N = 3,000, p in {2, 5, 10}) on S7, S10, and S9 (balanced)
stress_null <- boot_all[boot_all$G == 15 & boot_all$total_n == 3000 & boot_all$rho == 0.2 &
                          ((boot_all$scenario_id %in% c("S7", "S10") & boot_all$pattern == "strong") |
                             (boot_all$scenario_id == "S9" & boot_all$pattern == "balanced")), ]
stress_long <- rbind(
  data.frame(scenario_id = stress_null$scenario_id, p = stress_null$p, method = "Classical F-test", rate = stress_null$f_reject_rate),
  data.frame(scenario_id = stress_null$scenario_id, p = stress_null$p, method = "HC3 Robust Wald", rate = stress_null$hc3_wald_rate),
  data.frame(scenario_id = stress_null$scenario_id, p = stress_null$p, method = "Unres. HC3 Boot (M4)", rate = stress_null$boot_unres_rate),
  data.frame(scenario_id = stress_null$scenario_id, p = stress_null$p, method = "Res. Wild HC3 Boot (M2)", rate = stress_null$boot_res_rate)
)
stress_long$sc_facet <- factor(
  c(S7 = "S7: 4x Heterosc. Null (Strong)",
    S10 = "S10: Skew/t3 + 4x Het. Null",
    S9 = "S9: Sparse Rogue Power (1 of 15)")[stress_long$scenario_id],
  levels = c("S7: 4x Heterosc. Null (Strong)", "S10: Skew/t3 + 4x Het. Null", "S9: Sparse Rogue Power (1 of 15)")
)
stress_long$method <- factor(stress_long$method, levels = c("Classical F-test", "HC3 Robust Wald",
                                                             "Unres. HC3 Boot (M4)", "Res. Wild HC3 Boot (M2)"))

p2b <- ggplot(stress_long, aes(x = factor(p), y = rate, colour = method, group = method)) +
  geom_hline(yintercept = 0.05, linetype = "dashed", colour = "grey40", linewidth = 0.45) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.4) +
  facet_wrap(~ sc_facet, nrow = 1) +
  scale_colour_manual(values = c("#A50F15", "#E66101", "#5E3C99", "#1B7837")) +
  scale_y_continuous(limits = c(0, 1.05), breaks = seq(0, 1, 0.25)) +
  labs(
    title = "(B) Scaling With Dimension p in {2, 5, 10} at G = 15 (N = 3,000, 2,000 Reps)",
    subtitle = "As (G-1)p grows to 140, both F and HC3 Wald inflate under S7/S10 while Res. Wild Boot holds 0.05 and beats F on S9",
    x = "Number of predictors (p)", y = "Rejection rate"
  ) +
  pub_theme

fig2 <- (p2a / p2b) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(fig_dir, "v4_fig2_inference_comparison.png"), fig2, width = 10.5, height = 6.5, dpi = 320, bg = "white")

# ==============================================================================
# MAIN FIGURE 3: Disaggregated Mixed-Model Benchmark by G, p, rho & Paired Win Rates
# ==============================================================================
m_p2 <- mixed_all[mixed_all$p == 2 & mixed_all$scenario_id %in% c("S1", "S8", "S3", "S7", "S9"), ]
m_p2_agg <- aggregate(cbind(mean_rmse_m1, mean_rmse_m2, mean_rmse_m4, mean_rmse_pretest, mean_rmse_m5) ~
                        scenario_id + G, data = m_p2, FUN = mean)
m_long <- rbind(
  data.frame(scenario_id = m_p2_agg$scenario_id, G = m_p2_agg$G, model = "Pooled (M1)", rmse = m_p2_agg$mean_rmse_m1),
  data.frame(scenario_id = m_p2_agg$scenario_id, G = m_p2_agg$G, model = "Group FE (M2)", rmse = m_p2_agg$mean_rmse_m2),
  data.frame(scenario_id = m_p2_agg$scenario_id, G = m_p2_agg$G, model = "Separate (M4)", rmse = m_p2_agg$mean_rmse_m4),
  data.frame(scenario_id = m_p2_agg$scenario_id, G = m_p2_agg$G, model = "F-Pre-Test", rmse = m_p2_agg$mean_rmse_pretest),
  data.frame(scenario_id = m_p2_agg$scenario_id, G = m_p2_agg$G, model = "Mixed (M5)", rmse = m_p2_agg$mean_rmse_m5)
)
m_long$sc_lab <- factor(
  c(S1 = "S1: Null", S8 = "S8: Simpson", S3 = "S3: Slope Het.", S7 = "S7: Heterosc.", S9 = "S9: Rogue")[m_long$scenario_id],
  levels = c("S1: Null", "S8: Simpson", "S3: Slope Het.", "S7: Heterosc.", "S9: Rogue")
)
m_long$model <- factor(m_long$model, levels = c("Pooled (M1)", "Group FE (M2)", "Separate (M4)", "F-Pre-Test", "Mixed (M5)"))

p3a <- ggplot(m_long, aes(x = factor(G), y = rmse, colour = model, group = model)) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.0) +
  facet_wrap(~ sc_lab, scales = "free_y", nrow = 1) +
  scale_colour_manual(values = c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#1F78B4")) +
  labs(
    title = "(A) Out-of-Sample RMSE by Group Count G (p = 2, 1,000 Reps, True Per-Replicate Random Allocations)",
    x = "Number of groups (G)", y = "Mean OOS RMSE"
  ) +
  pub_theme

# Panel B: % OOS RMSE reduction of M5 over M4 (G=15, N=3,000, balanced; all win rates >= 99%)
win_sub <- mixed_all[mixed_all$G == 15 & mixed_all$total_n == 3000 & mixed_all$pattern == "balanced" &
                       mixed_all$scenario_id %in% c("S1", "S3", "S5", "S7", "S8", "S9"), ]
win_sub$rmse_gain_pct <- 100.0 * (win_sub$mean_rmse_m4 - win_sub$mean_rmse_m5) / win_sub$mean_rmse_m4
win_sub$dim_lab <- factor(
  ifelse(win_sub$p == 2, "p = 2 (rho=0.2)",
         ifelse(win_sub$p == 5 & win_sub$rho == 0.2, "p = 5 (rho=0.2)",
                ifelse(win_sub$p == 5 & win_sub$rho == 0.7, "p = 5 (rho=0.7)", "p = 10 (rho=0.2)"))),
  levels = c("p = 2 (rho=0.2)", "p = 5 (rho=0.2)", "p = 5 (rho=0.7)", "p = 10 (rho=0.2)")
)
win_sub$sc_lab <- factor(win_sub$scenario_id, levels = c("S1", "S8", "S7", "S3", "S5", "S9"))

p3b <- ggplot(win_sub, aes(x = sc_lab, y = rmse_gain_pct, fill = dim_lab)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72) +
  scale_fill_manual(values = c("#1F78B4", "#33A02C", "#FF7F00", "#6A3D9A")) +
  scale_y_continuous(limits = c(0, max(win_sub$rmse_gain_pct) * 1.15)) +
  labs(
    title = "(B) OOS RMSE Reduction: M5 vs. M4 (G = 15, N = 3,000)",
    subtitle = "Matched N = 3,000 balanced; M5 paired win rate >= 99.1% in every bar",
    x = "Scenario", y = "RMSE reduction (%)"
  ) +
  pub_theme

# Panel C: Random-slope SD recovery on x1 for S3 across p in {2, 5, 10}
sd_sub <- mixed_all[mixed_all$scenario_id == "S3" & mixed_all$total_n == 3000 & mixed_all$pattern == "balanced", ]
true_sd_fn <- function(G) sd(seq(-0.4, 0.4, length.out = G))
sd_sub$true_sd <- vapply(sd_sub$G, true_sd_fn, numeric(1))
sd_sub$dim_lab <- factor(
  ifelse(sd_sub$p == 2, "p = 2 (rho=0.2)",
         ifelse(sd_sub$p == 5 & sd_sub$rho == 0.2, "p = 5 (rho=0.2)",
                ifelse(sd_sub$p == 5 & sd_sub$rho == 0.7, "p = 5 (rho=0.7)", "p = 10 (rho=0.2)"))),
  levels = c("p = 2 (rho=0.2)", "p = 5 (rho=0.2)", "p = 5 (rho=0.7)", "p = 10 (rho=0.2)")
)

p3c <- ggplot(sd_sub, aes(x = factor(G), y = mean_re_sd_x1, colour = dim_lab, group = dim_lab)) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.3) +
  geom_point(aes(y = true_sd), colour = "black", shape = 4, size = 3.2, stroke = 1.1) +
  scale_colour_manual(values = c("#1F78B4", "#33A02C", "#FF7F00", "#6A3D9A")) +
  labs(
    title = "(C) S3 Random-Slope SD Recovery on x1 (Black X = True SD)",
    x = "Number of groups (G)", y = "Estimated SD(u_1g)"
  ) +
  pub_theme

fig3 <- (p3a / (p3b + p3c + plot_layout(widths = c(1.25, 1.0)))) +
  plot_layout(heights = c(1.02, 1.0))
ggsave(file.path(fig_dir, "v4_fig3_mixed_by_G_and_p.png"), fig3, width = 11.2, height = 6.5, dpi = 320, bg = "white")

# ==============================================================================
# MAIN FIGURE 4: Palmer Penguins (Case 2) + NHANES Adults 20+ (Case 3)
# ==============================================================================
peng <- na.omit(datasets::penguins[, c("species", "bill_len", "bill_dep")])
m1_p <- lm(bill_dep ~ bill_len, data = peng)
m2_p <- lm(bill_dep ~ bill_len + species, data = peng)
peng$pred_m1 <- predict(m1_p)
peng$pred_m2 <- predict(m2_p)
ov_cs <- read.csv(file.path(cs_dir, "v4_case_studies_overview.csv"), stringsAsFactors = FALSE)
p2_row <- ov_cs[grepl("Penguins", ov_cs$case_study), ]
p3_row <- ov_cs[grepl("Adults 20", ov_cs$case_study), ]

p4a <- ggplot(peng, aes(x = bill_len, y = bill_dep, colour = species)) +
  geom_point(alpha = 0.60, size = 1.7) +
  geom_line(aes(y = pred_m2), linewidth = 1.05) +
  geom_line(aes(y = pred_m1), colour = "black", linetype = "dashed", linewidth = 0.9) +
  scale_colour_manual(values = c("#1B9E77", "#D95F02", "#7570B3")) +
  labs(
    title = "(A) Case 2: Palmer Penguins (Regime 2: Pure Simpson's Paradox)",
    subtitle = sprintf("Stage 1 Z = %.1f (p < 0.001, 0.788 SD); Stage 2 p = %.2f; M2 wins 50x5 CV",
                       p2_row$stage1_z_hc3, p2_row$stage2_pval_res),
    x = "Bill length (mm)", y = "Bill depth (mm)"
  ) +
  pub_theme

nh_sub <- read.csv(file.path(cs_dir, "case3_nhanes_adults_subgroup_coefs.csv"), stringsAsFactors = FALSE)
nh_pred <- read.csv(file.path(cs_dir, "case3_nhanes_adults_predictors.csv"), stringsAsFactors = FALSE)
nh_bp <- nh_sub[nh_sub$term == "BPSysAve", ]
nh_bp$group <- factor(nh_bp$group, levels = c("20-29", "30-39", "40-49", "50-59", "60-69", "70+"))
bp_row <- nh_pred[nh_pred$term == "BPSysAve", ]

p4b <- ggplot(nh_bp, aes(x = group, y = estimate)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey45") +
  geom_hline(yintercept = bp_row$pooled_est, linetype = "dashed", colour = "grey30", linewidth = 0.65) +
  geom_hline(yintercept = bp_row$fe_est, linetype = "solid", colour = "#D95F02", linewidth = 0.7) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.16, colour = "#A50F15") +
  geom_line(aes(group = 1), colour = "#A50F15", linewidth = 0.85) +
  geom_point(aes(shape = "Subgroup OLS (95% CI)"), colour = "#A50F15", size = 2.6) +
  geom_line(aes(y = mixed_est, group = 1), colour = "#1F78B4", linetype = "dotdash", linewidth = 0.8) +
  geom_point(aes(y = mixed_est, shape = "Mixed BLUP (M5)"), colour = "#1F78B4", size = 2.8) +
  scale_shape_manual(values = c("Subgroup OLS (95% CI)" = 16, "Mixed BLUP (M5)" = 17)) +
  labs(
    title = "(B) Case 3: NHANES Adults 20+ (Regime 3: Pure Slope Drift)",
    subtitle = sprintf("BPSysAve Stage 2 HC3 Z = %.2f (boot p < 0.001); M5 wins 50x5 CV (%.3f vs %.3f)",
                       bp_row$z_stage2_hc3, p3_row$cv_m5, p3_row$cv_m4),
    x = "Age decade", y = "BPSysAve slope (BMI / mmHg)"
  ) +
  pub_theme

fig4 <- p4a + p4b + plot_layout(widths = c(1.0, 1.05))
ggsave(file.path(fig_dir, "v4_fig4_penguins_and_nhanes.png"), fig4, width = 11.0, height = 4.6, dpi = 320, bg = "white")

# ==============================================================================
# MAIN FIGURE 5: NHANES SurveyYr (Case 1) + Diabetes p=9 (Case 4)
# ==============================================================================
sv_pred <- read.csv(file.path(cs_dir, "case1_nhanes_surveyyr_predictors.csv"), stringsAsFactors = FALSE)
sv_main <- sv_pred[!grepl("^ns\\(", sv_pred$term), ]
sv_main$term <- factor(sv_main$term, levels = rev(sv_main$term))
p1_row <- ov_cs[grepl("SurveyYr", ov_cs$case_study), ]
p4_row <- ov_cs[grepl("Diabetes", ov_cs$case_study), ]

p5a <- ggplot(sv_main, aes(x = z_stage2_hc3, y = term)) +
  geom_segment(aes(x = 0, xend = z_stage2_hc3, yend = term), colour = "#1B9E77", linewidth = 0.9) +
  geom_point(colour = "#1B9E77", size = 2.8) +
  geom_vline(xintercept = p1_row$stage2_crit_res, linetype = "dashed", colour = "#A50F15", linewidth = 0.7) +
  annotate("text", x = p1_row$stage2_crit_res + 0.08, y = 1.4,
           label = sprintf("Simult. boot\nc = %.2f", p1_row$stage2_crit_res),
           hjust = 0, size = 3.0, colour = "#A50F15") +
  scale_x_continuous(limits = c(0, p1_row$stage2_crit_res + 0.85)) +
  labs(
    title = "(A) Case 1: NHANES SurveyYr (Regime 1: Safe to Pool)",
    subtitle = sprintf("Max Stage 2 Z = %.2f < c = %.2f (p = %.2f); M1 wins 50x5 CV",
                       p1_row$stage2_z_res, p1_row$stage2_crit_res, p1_row$stage2_pval_res),
    x = "Stage 2 HC3 Z-drift (restricted M2 residuals)", y = NULL
  ) +
  pub_theme

db_pred <- read.csv(file.path(cs_dir, "case4_diabetes_predictors.csv"), stringsAsFactors = FALSE)
db_pred$flagged <- ifelse(db_pred$z_stage2_hc3 >= p4_row$stage2_crit_res,
                          "Exceeds boot crit (SSR = 0)", "Within boot null")
db_pred$vjust_lab <- ifelse(db_pred$term == "hdl", 1.55,
                            ifelse(db_pred$term == "tch", 1.55,
                                   ifelse(db_pred$term == "map", 1.55, -0.75)))
db_pred$hjust_lab <- ifelse(db_pred$term == "tch", -0.15, 0.5)

p5b <- ggplot(db_pred, aes(x = stage2_prac, y = z_stage2_hc3, colour = flagged)) +
  geom_hline(yintercept = p4_row$stage2_crit_res, linetype = "dashed", colour = "#A50F15", linewidth = 0.65) +
  geom_point(size = 2.8) +
  geom_text(aes(label = term, vjust = vjust_lab, hjust = hjust_lab), size = 3.0, show.legend = FALSE) +
  annotate("text", x = max(db_pred$stage2_prac) * 0.98, y = p4_row$stage2_crit_res + 0.14,
           label = sprintf("Simult. boot c = %.2f", p4_row$stage2_crit_res),
           hjust = 1, size = 2.9, colour = "#A50F15") +
  scale_colour_manual(values = c("Exceeds boot crit (SSR = 0)" = "#A50F15", "Within boot null" = "#1F78B4")) +
  scale_x_continuous(limits = c(0, max(db_pred$stage2_prac) * 1.15)) +
  scale_y_continuous(limits = c(0.4, max(db_pred$z_stage2_hc3, p4_row$stage2_crit_res) + 0.7)) +
  labs(
    title = "(B) Case 4: Diabetes (p = 9, N = 442) by Sex",
    subtitle = "age crosses simultaneous threshold; collinear tc/ldl stay inside null",
    x = "Stage 2 practical drift (SD units)", y = "Stage 2 HC3 Z-drift"
  ) +
  pub_theme

fig5 <- p5a + p5b + plot_layout(widths = c(1.0, 1.1))
ggsave(file.path(fig_dir, "v4_fig5_surveyyr_and_diabetes.png"), fig5, width = 10.8, height = 4.6, dpi = 320, bg = "white")

# ==============================================================================
# SUPPLEMENTARY FIGURE S1: Exact FWL Weights vs Naive Pooled Weights
# ==============================================================================
pg_g <- read.csv(file.path(cs_dir, "case2_penguins_groups.csv"), stringsAsFactors = FALSE)
nh_g <- read.csv(file.path(cs_dir, "case3_nhanes_adults_groups.csv"), stringsAsFactors = FALSE)
nh_g$group <- factor(nh_g$group, levels = c("20-29", "30-39", "40-49", "50-59", "60-69", "70+"))

make_wt_long <- function(df) {
  rbind(
    data.frame(group = df$group, type = "Sample share", weight = df$sample_share),
    data.frame(group = df$group, type = "Exact FWL weight (M2)", weight = df$fwl_weight),
    data.frame(group = df$group, type = "Naive pooled weight (M1)", weight = df$pooled_weight)
  )
}
w_pg <- make_wt_long(pg_g)
w_nh <- make_wt_long(nh_g)

ps1a <- ggplot(w_pg, aes(x = group, y = weight, fill = type)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.70) +
  geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.45) +
  scale_fill_manual(values = c("#1F78B4", "#A50F15", "grey65")) +
  labs(title = "(A) Palmer Penguins: Naive Pooled Weight Turns Negative (-2.85)", x = NULL, y = "Weight") +
  pub_theme

ps1b <- ggplot(w_nh, aes(x = group, y = weight, fill = type)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.70) +
  scale_fill_manual(values = c("#1F78B4", "#A50F15", "grey65")) +
  labs(title = "(B) NHANES Adults: FWL Restores 20-29 Weight (4.3% -> 16.5%)", x = "Age decade", y = "Weight") +
  pub_theme

figs1 <- (ps1a + ps1b) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(fig_dir, "v4_supp_fig1_fwl_weights.png"), figs1, width = 10.6, height = 4.5, dpi = 320, bg = "white")

# ==============================================================================
# SUPPLEMENTARY FIGURE S2: Monte Carlo Convergence (R = 500 -> 1000 -> 2000) &
# Cross-Run Replication Consistency (Independent v3 mc=500 vs v4 mc=2000)
# ==============================================================================
key_cols <- c("scenario_id", "p", "rho", "pattern", "G", "total_n")
c500  <- boot_conv[boot_conv$checkpoint_reps == 500L, ]
c1000 <- boot_conv[boot_conv$checkpoint_reps == 1000L, ]
c2000 <- boot_conv[boot_conv$checkpoint_reps == 2000L, ]
m500  <- merge(c500, c2000, by = key_cols, suffixes = c("_500", "_2000"))
m1000 <- merge(c1000, c2000, by = key_cols, suffixes = c("_1000", "_2000"))

conv_df <- rbind(
  data.frame(step = "R = 500 vs 2,000", metric = "Res. Wild Boot", diff = abs(m500$boot_res_rate_500 - m500$boot_res_rate_2000)),
  data.frame(step = "R = 1,000 vs 2,000", metric = "Res. Wild Boot", diff = abs(m1000$boot_res_rate_1000 - m1000$boot_res_rate_2000)),
  data.frame(step = "R = 500 vs 2,000", metric = "HC3 Robust Wald", diff = abs(m500$hc3_wald_rate_500 - m500$hc3_wald_rate_2000)),
  data.frame(step = "R = 1,000 vs 2,000", metric = "HC3 Robust Wald", diff = abs(m1000$hc3_wald_rate_1000 - m1000$hc3_wald_rate_2000)),
  data.frame(step = "R = 500 vs 2,000", metric = "Classical F-test", diff = abs(m500$f_reject_rate_500 - m500$f_reject_rate_2000)),
  data.frame(step = "R = 1,000 vs 2,000", metric = "Classical F-test", diff = abs(m1000$f_reject_rate_1000 - m1000$f_reject_rate_2000))
)
conv_df$step <- factor(conv_df$step, levels = c("R = 500 vs 2,000", "R = 1,000 vs 2,000"))

ps2a <- ggplot(conv_df, aes(x = metric, y = diff, fill = step)) +
  geom_boxplot(outlier.alpha = 0.35, width = 0.65, position = position_dodge(width = 0.72)) +
  scale_fill_manual(values = c("#FC8D62", "#1F78B4")) +
  labs(
    title = "(A) Sequential MC Convergence Across All 480 Cells",
    subtitle = "Absolute change shrinks tightly toward 0 as R increases 500 -> 1,000 -> 2,000",
    x = NULL, y = "|Rate(R) - Rate(2,000)|"
  ) +
  pub_theme

v3_boot <- read.csv(file.path("v3", "results", "v3_bootstrap_all_mc500.csv"), stringsAsFactors = FALSE)
j_v3v4 <- merge(v3_boot, boot_all, by = key_cols, suffixes = c("_v3", "_v4"))
r_val <- cor(j_v3v4$boot_reject_rate, j_v3v4$boot_unres_rate)

ps2b <- ggplot(j_v3v4, aes(x = boot_reject_rate, y = boot_unres_rate)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40") +
  geom_point(alpha = 0.65, colour = "#1B7837", size = 1.8) +
  labs(
    title = "(B) Independent Cross-Run Consistency (500 vs. 2,000 Reps)",
    subtitle = sprintf("Matched %d shared cells with independent RNG seeds (r = %.5f)", nrow(j_v3v4), r_val),
    x = "Independent 500-Rep Pilot Rate (seed 2027)",
    y = "Primary 2,000-Rep Study Rate (seed 2028)"
  ) +
  pub_theme

figs2 <- ps2a + ps2b + plot_layout(widths = c(1.0, 1.05))
ggsave(file.path(fig_dir, "v4_supp_fig2_mc_convergence.png"), figs2, width = 10.6, height = 4.6, dpi = 320, bg = "white")

cat("Saved all v4 publication figures to ", fig_dir, "\n")
