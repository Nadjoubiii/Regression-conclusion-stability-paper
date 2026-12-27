#!/usr/bin/env Rscript
# ==============================================================================
# v3/scripts/04_make_v3_figures.R
# Clean, readable, publication-grade figures for paper_v3 and supplement_v3.
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

res_dir <- file.path("v3", "results")
cs_dir  <- file.path("v3", "results", "case_studies")
fig_dir <- file.path("v3", "results", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

boot_df <- read.csv(file.path(res_dir, "v3_bootstrap_all_mc500.csv"), stringsAsFactors = FALSE)
mix_df  <- read.csv(file.path(res_dir, "v3_mixed_all_mc500.csv"), stringsAsFactors = FALSE)

theme_v3 <- theme_minimal(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.title = element_blank(),
    plot.title = element_text(face = "bold", size = 10.2),
    plot.subtitle = element_text(size = 8.6, colour = "grey30"),
    strip.text = element_text(face = "bold", size = 9.2)
  )

# ------------------------------------------------------------------------------
# FIG 2: (A) Bootstrap vs Classical F-Test Calibration & Power (S1-S8)
#        (B) Stage 1 vs Stage 2 Separation Across All 8 Mechanisms
# ------------------------------------------------------------------------------
sub_cal <- boot_df[boot_df$p == 2L & boot_df$pattern == "strong" & boot_df$total_n == 3000L, ]
cal_agg <- aggregate(
  cbind(f_reject_rate, hom_bonf_rate, boot_reject_rate) ~ scenario_id,
  data = sub_cal, FUN = mean
)
sc_order <- c("S1", "S2", "S8", "S7", "S6", "S3", "S4", "S5")
sc_short <- c(
  S1 = "S1\nNull", S2 = "S2\nCovShift", S8 = "S8\nSimpson",
  S7 = "S7\nHeterosc.", S6 = "S6\nTiny", S3 = "S3\nSlopeHet",
  S4 = "S4\nCombined", S5 = "S5\nNonlinear"
)
cal_agg$scenario_id <- factor(cal_agg$scenario_id, levels = sc_order)

cal_long <- rbind(
  data.frame(scenario_id = cal_agg$scenario_id, method = "Classical F-test", rate = cal_agg$f_reject_rate),
  data.frame(scenario_id = cal_agg$scenario_id, method = "Homosc. Bonf. Z", rate = cal_agg$hom_bonf_rate),
  data.frame(scenario_id = cal_agg$scenario_id, method = "HC3 Mult. Bootstrap", rate = cal_agg$boot_reject_rate)
)
cal_long$method <- factor(cal_long$method, levels = c("Classical F-test", "Homosc. Bonf. Z", "HC3 Mult. Bootstrap"))

p2a <- ggplot(cal_long, aes(x = scenario_id, y = rate, fill = method)) +
  geom_hline(yintercept = 0.05, linetype = "dashed", colour = "grey35") +
  geom_col(position = position_dodge(width = 0.78), width = 0.70) +
  scale_x_discrete(labels = sc_short) +
  scale_fill_manual(values = c("Classical F-test" = "#A50F15", "Homosc. Bonf. Z" = "#D95F02", "HC3 Mult. Bootstrap" = "#1F78B4")) +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(
    title = "(A) Stage 2 Rejection Rates (p = 2, N = 3,000, Strong Imbalance)",
    subtitle = "S1/S2/S8/S7 are common-slope nulls (dashed = 0.05); HC3 bootstrap controls S7 cleanly",
    x = NULL, y = "Rejection rate"
  ) +
  theme_v3 +
  theme(axis.text.x = element_text(size = 8.2))

sub_sep <- boot_df[boot_df$p == 2L & boot_df$total_n == 3000L, ]
sep_agg <- aggregate(cbind(mean_stage1_prac, mean_stage2_prac) ~ scenario_id, data = sub_sep, FUN = mean)
sep_agg$scenario_id <- factor(sep_agg$scenario_id, levels = sc_order)
sep_pal <- c(
  S1 = "#1B9E77", S2 = "#7570B3", S8 = "#66A61E", S7 = "#A6761D",
  S6 = "#377EB8", S3 = "#D95F02", S4 = "#E7298A", S5 = "#E6AB02"
)

sep_agg$dx <- 0.0; sep_agg$dy <- 0.022
sep_agg$dx[sep_agg$scenario_id == "S3"] <- 0.065; sep_agg$dy[sep_agg$scenario_id == "S3"] <- -0.005
sep_agg$dx[sep_agg$scenario_id == "S4"] <- 0.000; sep_agg$dy[sep_agg$scenario_id == "S4"] <-  0.026
sep_agg$dx[sep_agg$scenario_id == "S5"] <- 0.065; sep_agg$dy[sep_agg$scenario_id == "S5"] <-  0.005
sep_agg$dx[sep_agg$scenario_id == "S7"] <- 0.075; sep_agg$dy[sep_agg$scenario_id == "S7"] <-  0.022
sep_agg$dx[sep_agg$scenario_id == "S6"] <- 0.145; sep_agg$dy[sep_agg$scenario_id == "S6"] <-  0.002
sep_agg$dx[sep_agg$scenario_id == "S2"] <- 0.080; sep_agg$dy[sep_agg$scenario_id == "S2"] <- -0.018
sep_agg$dx[sep_agg$scenario_id == "S1"] <- 0.145; sep_agg$dy[sep_agg$scenario_id == "S1"] <- -0.028

p2b <- ggplot(sep_agg, aes(x = mean_stage1_prac, y = mean_stage2_prac, colour = scenario_id)) +
  geom_vline(xintercept = 0.10, linetype = "dashed", colour = "grey45") +
  geom_hline(yintercept = 0.10, linetype = "dashed", colour = "grey45") +
  geom_point(size = 3.0) +
  geom_text(aes(x = mean_stage1_prac + dx, y = mean_stage2_prac + dy, label = scenario_id),
            size = 3.0, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = sep_pal) +
  coord_cartesian(xlim = c(-0.02, 0.95), ylim = c(0.0, 0.36)) +
  annotate("text", x = 0.78, y = 0.025, label = "Regime 2:\nSimpson's paradox\n(M2 suffices)", size = 2.8, colour = "grey30") +
  annotate("text", x = 0.45, y = 0.33, label = "Regimes 3-4: Slope drift (M5 / interactions)", size = 2.8, colour = "grey30") +
  labs(
    title = "(B) Stage 1 vs. Stage 2 Practical Separation (N = 3,000)",
    subtitle = "Dashed lines mark domain equivalence margin delta = 0.10 SD",
    x = "Stage 1 intercept confounding (SD units)",
    y = "Stage 2 pure slope drift (SD units)"
  ) +
  theme_v3 +
  theme(legend.position = "none")

fig2 <- (p2a | p2b) + plot_layout(widths = c(1.22, 1.0))
ggsave(file.path(fig_dir, "v3_fig2_bootstrap_and_simpson.png"), fig2, width = 10.6, height = 4.5, dpi = 300)

# ------------------------------------------------------------------------------
# FIG 3: (A) Out-of-Sample RMSE by Group Count G (S1, S3, S5, S8; p = 2)
#        (B) Mixed-Model Random-Slope SD Recovery & Singularity by G
# ------------------------------------------------------------------------------
mix_p2 <- mix_df[mix_df$p == 2L & mix_df$scenario_id %in% c("S1", "S3", "S5", "S8"), ]
mix_long <- rbind(
  data.frame(scenario_id = mix_p2$scenario_id, G = mix_p2$G, strategy = "Pooled (M1)", rmse = mix_p2$mean_rmse_m1),
  data.frame(scenario_id = mix_p2$scenario_id, G = mix_p2$G, strategy = "Group FE (M2)", rmse = mix_p2$mean_rmse_m2),
  data.frame(scenario_id = mix_p2$scenario_id, G = mix_p2$G, strategy = "Separate (M4)", rmse = mix_p2$mean_rmse_m4),
  data.frame(scenario_id = mix_p2$scenario_id, G = mix_p2$G, strategy = "F-Pre-Test", rmse = mix_p2$mean_rmse_pretest),
  data.frame(scenario_id = mix_p2$scenario_id, G = mix_p2$G, strategy = "Mixed (M5)", rmse = mix_p2$mean_rmse_m5)
)
mix_agg <- aggregate(rmse ~ scenario_id + G + strategy, data = mix_long, FUN = mean, na.rm = TRUE)
mix_agg$scenario_id <- factor(mix_agg$scenario_id, levels = c("S1", "S8", "S3", "S5"),
                              labels = c("S1: Null", "S8: Simpson", "S3: Slope Het.", "S5: Nonlinear"))
strat_pal <- c(
  "Pooled (M1)" = "#1B9E77", "Group FE (M2)" = "#A6761D",
  "F-Pre-Test" = "#E7298A", "Separate (M4)" = "#7570B3", "Mixed (M5)" = "#1F78B4"
)

p3a <- ggplot(mix_agg, aes(x = factor(G), y = rmse, colour = strategy, group = strategy)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.0) +
  facet_wrap(~ scenario_id, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = strat_pal) +
  labs(
    title = "(A) Out-of-Sample RMSE by Group Count G (p = 2, averaged across N and balance)",
    x = "Number of groups (G)", y = "Mean OOS RMSE"
  ) +
  theme_v3 +
  guides(colour = guide_legend(nrow = 1))

# Panel B: lme4 random-slope SD recovery on x1 for S3 (p=2 & p=5) vs true SD, plus singularity rate.
s3_mix <- mix_df[mix_df$scenario_id == "S3", ]
sd_agg <- aggregate(cbind(mean_re_sd_x1, m5_singular_rate) ~ p + G, data = s3_mix, FUN = mean, na.rm = TRUE)
sd_agg$true_sd <- vapply(sd_agg$G, function(g) sd(seq(-0.4, 0.4, length.out = g)), numeric(1))
sd_agg$p_lab <- paste0("p = ", sd_agg$p)

p3b <- ggplot(sd_agg, aes(x = factor(G), y = mean_re_sd_x1, colour = p_lab, group = p_lab)) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.3) +
  geom_point(aes(y = true_sd, shape = "True slope SD"), colour = "black", size = 2.8) +
  scale_colour_manual(values = c("p = 2" = "#1F78B4", "p = 5" = "#D95F02")) +
  scale_shape_manual(values = c("True slope SD" = 4)) +
  scale_y_continuous(limits = c(0.15, 0.45)) +
  labs(
    title = "(B) lme4 Random-Slope SD Recovery on x1 (S3)",
    subtitle = "Crosses show true SD; p = 5 uses diagonal (||) random slopes",
    x = "Number of groups (G)", y = "Estimated SD(u_1g)"
  ) +
  theme_v3

s1_sing <- aggregate(m5_singular_rate ~ G + scenario_id,
                     data = mix_df[mix_df$p == 2L & mix_df$scenario_id %in% c("S1", "S3", "S8"), ],
                     FUN = mean, na.rm = TRUE)
p3c <- ggplot(s1_sing, aes(x = factor(G), y = 100 * m5_singular_rate, colour = scenario_id, group = scenario_id)) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.2) +
  scale_colour_manual(values = c(S1 = "#1B9E77", S8 = "#66A61E", S3 = "#D95F02"),
                      labels = c(S1 = "S1: Null", S8 = "S8: Simpson", S3 = "S3: Slope Het.")) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(
    title = "(C) lme4 Boundary Singularity Rate (p = 2)",
    subtitle = "Small G = 3 triggers frequent singularity even under S3",
    x = "Number of groups (G)", y = "Singular fit rate (%)"
  ) +
  theme_v3

fig3 <- p3a / (p3b | p3c) + plot_layout(heights = c(1.05, 1.0))
ggsave(file.path(fig_dir, "v3_fig3_mixed_by_G.png"), fig3, width = 9.8, height = 7.0, dpi = 300)

# ------------------------------------------------------------------------------
# FIG 4: Case 2 (Palmer Penguins Simpson's Paradox) & Case 3 (NHANES Adults 20+)
# ------------------------------------------------------------------------------
peng <- datasets::penguins
peng_df <- na.omit(data.frame(bill_depth = peng$bill_dep, bill_length = peng$bill_len, species = peng$species))
m1_p <- lm(bill_depth ~ bill_length, data = peng_df)
m2_p <- lm(bill_depth ~ bill_length + species, data = peng_df)
peng_df$pred_m2 <- predict(m2_p, newdata = peng_df)

p4a <- ggplot(peng_df, aes(x = bill_length, y = bill_depth, colour = species)) +
  geom_point(alpha = 0.65, size = 1.6) +
  geom_line(aes(y = pred_m2), linewidth = 0.95) +
  geom_abline(intercept = coef(m1_p)[1L], slope = coef(m1_p)[2L],
              linetype = "dashed", colour = "black", linewidth = 0.9) +
  scale_colour_manual(values = c(Adelie = "#1B9E77", Chinstrap = "#D95F02", Gentoo = "#7570B3")) +
  labs(
    title = "(A) Case 2: Palmer Penguins (Regime 2: Simpson's Paradox)",
    subtitle = "M1 dashed (-0.085) flips sign; M2 solid (+0.200) wins CV (p_boot = 0.76)",
    x = "Bill length (mm)", y = "Bill depth (mm)"
  ) +
  theme_v3

ad_coefs <- read.csv(file.path(cs_dir, "case3_nhanes_adults_subgroup_coefs.csv"), stringsAsFactors = FALSE)
ad_preds <- read.csv(file.path(cs_dir, "case3_nhanes_adults_predictors.csv"), stringsAsFactors = FALSE)
bp_sub <- ad_coefs[ad_coefs$term == "BPSysAve", ]
bp_sub$group <- factor(bp_sub$group, levels = c("20-29", "30-39", "40-49", "50-59", "60-69", "70+"))
bp_row <- ad_preds[ad_preds$term == "BPSysAve", ]

p4b <- ggplot(bp_sub, aes(x = group, y = estimate)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey45") +
  geom_hline(yintercept = bp_row$pooled_est, linetype = "dashed", colour = "grey30") +
  geom_hline(yintercept = bp_row$fe_est, linetype = "solid", colour = "#D95F02", linewidth = 0.6) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.16, colour = "#A50F15") +
  geom_line(aes(group = 1, colour = "Subgroup OLS (95% CI)"), linewidth = 0.75) +
  geom_point(aes(colour = "Subgroup OLS (95% CI)"), size = 2.2) +
  geom_line(aes(y = mixed_est, group = 1, colour = "Mixed BLUP (M5)"), linetype = "dotdash", linewidth = 0.75) +
  geom_point(aes(y = mixed_est, colour = "Mixed BLUP (M5)"), shape = 17, size = 2.4) +
  scale_colour_manual(values = c("Subgroup OLS (95% CI)" = "#A50F15", "Mixed BLUP (M5)" = "#1F78B4")) +
  labs(
    title = "(B) Case 3: NHANES Adults 20+ (Regime 3/4: Slope Drift)",
    subtitle = sprintf("Stage 2 HC3 Z = %.2f (boot crit = %.2f, p < 0.001); M5 wins CV",
                       bp_row$z_stage2_hc3, bp_row$boot_crit),
    x = "Age decade", y = "BPSysAve slope (BMI / mmHg)"
  ) +
  theme_v3

fig4 <- (p4a | p4b) + plot_layout(widths = c(1.05, 1.1))
ggsave(file.path(fig_dir, "v3_fig4_penguins_and_nhanes.png"), fig4, width = 10.4, height = 4.4, dpi = 300)

# ------------------------------------------------------------------------------
# FIG 5: Case 1 (SurveyYr Negative Control) & Case 4 (Diabetes p = 9)
# ------------------------------------------------------------------------------
sy_preds <- read.csv(file.path(cs_dir, "case1_nhanes_surveyyr_predictors.csv"), stringsAsFactors = FALSE)
sy_main <- sy_preds[!grepl("^ns\\(", sy_preds$term), ]
sy_main$term <- factor(sy_main$term, levels = rev(sy_main$term))
sy_crit <- read.csv(file.path(cs_dir, "all_four_case_studies_overview.csv"), stringsAsFactors = FALSE)
crit_sy <- sy_crit$boot_crit[1L]
crit_db <- sy_crit$boot_crit[4L]

p5a <- ggplot(sy_main, aes(x = z_stage2_hc3, y = term)) +
  geom_vline(xintercept = crit_sy, linetype = "dashed", colour = "#A50F15") +
  geom_segment(aes(x = 0, xend = z_stage2_hc3, y = term, yend = term), colour = "#1B9E77", linewidth = 0.9) +
  geom_point(size = 2.5, colour = "#1B9E77") +
  coord_cartesian(xlim = c(0, max(3.4, crit_sy + 0.6))) +
  annotate("text", x = crit_sy + 0.08, y = 1.25, label = sprintf("Boot crit\nc = %.2f", crit_sy),
           hjust = 0, size = 2.7, colour = "#A50F15") +
  labs(
    title = "(A) Case 1: NHANES SurveyYr (Regime 1: Safe to Pool)",
    subtitle = sprintf("Max HC3 Z = %.2f < c_0.05 = %.2f (p_boot = %.2f); M1 wins CV",
                       sy_crit$stage2_z_hc3[1L], crit_sy, sy_crit$boot_pval[1L]),
    x = "Stage 2 HC3 Z-drift", y = NULL
  ) +
  theme_v3

db_preds <- read.csv(file.path(cs_dir, "case4_diabetes_predictors.csv"), stringsAsFactors = FALSE)
db_preds$flag <- ifelse(db_preds$boot_pval < 0.05, "Exceeds boot crit (SSR = 0)", "Within boot null")
db_preds$dx <- 0.0; db_preds$dy <- 0.18
db_preds$dx[db_preds$term == "glu"] <-  0.000; db_preds$dy[db_preds$term == "glu"] <-  0.22
db_preds$dx[db_preds$term == "map"] <-  0.000; db_preds$dy[db_preds$term == "map"] <- -0.22
db_preds$dx[db_preds$term == "tch"] <-  0.032; db_preds$dy[db_preds$term == "tch"] <- -0.14
db_preds$dx[db_preds$term == "hdl"] <-  0.000; db_preds$dy[db_preds$term == "hdl"] <- -0.22
db_preds$dx[db_preds$term == "ltg"] <-  0.015; db_preds$dy[db_preds$term == "ltg"] <-  0.22

p5b <- ggplot(db_preds, aes(x = stage2_prac, y = z_stage2_hc3, colour = flag)) +
  geom_hline(yintercept = crit_db, linetype = "dashed", colour = "#A50F15") +
  geom_vline(xintercept = 0.10, linetype = "dotted", colour = "grey45") +
  geom_point(size = 2.7) +
  geom_text(aes(x = stage2_prac + dx, y = z_stage2_hc3 + dy, label = term), size = 2.8, show.legend = FALSE) +
  scale_colour_manual(values = c("Exceeds boot crit (SSR = 0)" = "#A50F15", "Within boot null" = "#1F78B4")) +
  coord_cartesian(xlim = c(0, 0.56), ylim = c(0.6, max(4.1, crit_db + 0.9))) +
  annotate("text", x = 0.54, y = crit_db + 0.16, label = sprintf("Simult. boot crit c = %.2f", crit_db),
           hjust = 1, size = 2.7, colour = "#A50F15") +
  labs(
    title = "(B) Case 4: Diabetes (p = 9, n = 442) by Sex",
    subtitle = "age crosses simultaneous bootstrap threshold; collinear tc/ldl stay inside null",
    x = "Stage 2 practical drift (SD units)", y = "Stage 2 HC3 Z-drift"
  ) +
  theme_v3

fig5 <- (p5a | p5b) + plot_layout(widths = c(1.0, 1.12))
ggsave(file.path(fig_dir, "v3_fig5_surveyyr_and_diabetes.png"), fig5, width = 10.2, height = 4.3, dpi = 300)

# ------------------------------------------------------------------------------
# SUPP FIG S1: Exact FWL Weights vs Naive Pooled OLS Weights (Penguins & NHANES)
# ------------------------------------------------------------------------------
pg_grps <- read.csv(file.path(cs_dir, "case2_penguins_groups.csv"), stringsAsFactors = FALSE)
pg_wt <- rbind(
  data.frame(group = pg_grps$group, metric = "Sample share", val = pg_grps$sample_share),
  data.frame(group = pg_grps$group, metric = "Exact FWL weight (M2)", val = pg_grps$fwl_weight),
  data.frame(group = pg_grps$group, metric = "Naive pooled weight (M1)", val = pg_grps$pooled_weight)
)
ps1a <- ggplot(pg_wt, aes(x = group, y = val, fill = metric)) +
  geom_hline(yintercept = 0, colour = "grey30") +
  geom_col(position = position_dodge(width = 0.75), width = 0.68) +
  scale_fill_manual(values = c("Sample share" = "#969696", "Exact FWL weight (M2)" = "#1F78B4", "Naive pooled weight (M1)" = "#A50F15")) +
  labs(title = "(A) Palmer Penguins: Naive Pooled Weight Turns Negative (-2.85)",
       x = "Species", y = "Weight / Share") +
  theme_v3

ad_grps <- read.csv(file.path(cs_dir, "case3_nhanes_adults_groups.csv"), stringsAsFactors = FALSE)
ad_grps$group <- factor(ad_grps$group, levels = c("20-29", "30-39", "40-49", "50-59", "60-69", "70+"))
ad_wt <- rbind(
  data.frame(group = ad_grps$group, metric = "Sample share", val = ad_grps$sample_share),
  data.frame(group = ad_grps$group, metric = "Exact FWL weight (M2)", val = ad_grps$fwl_weight),
  data.frame(group = ad_grps$group, metric = "Naive pooled weight (M1)", val = ad_grps$pooled_weight)
)
ps1b <- ggplot(ad_wt, aes(x = group, y = val, fill = metric)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68) +
  scale_fill_manual(values = c("Sample share" = "#969696", "Exact FWL weight (M2)" = "#1F78B4", "Naive pooled weight (M1)" = "#A50F15")) +
  labs(title = "(B) Adult NHANES: Older Strata Receive Double Their Sample Share",
       x = "Age decade", y = "Weight / Share") +
  theme_v3

supp1 <- (ps1a | ps1b) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(fig_dir, "v3_supp_fig1_fwl_weights.png"), supp1, width = 10.2, height = 4.3, dpi = 300)

# ------------------------------------------------------------------------------
# SUPP FIG S2: Calibration across p=5, rho in {0.2, 0.7} (Collinearity Stress)
# ------------------------------------------------------------------------------
p5_sub <- boot_df[boot_df$p == 5L & boot_df$total_n == 3000L & boot_df$scenario_id %in% c("S1", "S2", "S7", "S8", "S3", "S5"), ]
p5_agg <- aggregate(cbind(f_reject_rate, hom_bonf_rate, boot_reject_rate) ~ scenario_id + rho + pattern,
                    data = p5_sub, FUN = mean)
p5_long <- rbind(
  data.frame(scenario_id = p5_agg$scenario_id, rho = p5_agg$rho, pattern = p5_agg$pattern, method = "Classical F-test", rate = p5_agg$f_reject_rate),
  data.frame(scenario_id = p5_agg$scenario_id, rho = p5_agg$rho, pattern = p5_agg$pattern, method = "Homosc. Bonf. Z", rate = p5_agg$hom_bonf_rate),
  data.frame(scenario_id = p5_agg$scenario_id, rho = p5_agg$rho, pattern = p5_agg$pattern, method = "HC3 Mult. Bootstrap", rate = p5_agg$boot_reject_rate)
)
p5_long$scenario_id <- factor(p5_long$scenario_id, levels = c("S1", "S2", "S8", "S7", "S3", "S5"))
p5_long$facet_lab <- paste0("rho = ", p5_long$rho, " | ", p5_long$pattern)

ps2 <- ggplot(p5_long, aes(x = scenario_id, y = rate, fill = method)) +
  geom_hline(yintercept = 0.05, linetype = "dashed", colour = "grey35") +
  geom_col(position = position_dodge(width = 0.78), width = 0.68) +
  facet_wrap(~ facet_lab, nrow = 2) +
  scale_fill_manual(values = c("Classical F-test" = "#A50F15", "Homosc. Bonf. Z" = "#D95F02", "HC3 Mult. Bootstrap" = "#1F78B4")) +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(
    title = "Simultaneous HC3 Bootstrap Calibration & Power at p = 5 Under Collinearity (N = 3,000)",
    x = "Scenario", y = "Rejection rate"
  ) +
  theme_v3

ggsave(file.path(fig_dir, "v3_supp_fig2_p5_bootstrap.png"), ps2, width = 9.2, height = 5.6, dpi = 300)
cat("Generated all v3 publication figures in", fig_dir, "\n")
