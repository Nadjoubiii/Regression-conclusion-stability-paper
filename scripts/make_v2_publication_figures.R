#!/usr/bin/env Rscript
# Generate all publication-grade figures for the Plan 1 manuscript (main Figs 1-4)
# and Supplementary Material (Supp Figs S1-S4).

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
})

v2_dir <- file.path("results", "v2")
emp_dir <- file.path("results", "v2_empirical")
fig_dir <- file.path(v2_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

main_df <- read.csv(file.path(v2_dir, "main_grid_all_mc500.csv"), stringsAsFactors = FALSE)
pext_df <- read.csv(file.path(v2_dir, "p_extension_all_mc500.csv"), stringsAsFactors = FALSE)
mix_df  <- read.csv(file.path(v2_dir, "mixed_benchmark_all_mc500.csv"), stringsAsFactors = FALSE)
stress_path <- file.path(v2_dir, "stress_tests_s6_s7_mc500.csv")
stress_df <- if (file.exists(stress_path)) read.csv(stress_path, stringsAsFactors = FALSE) else NULL

all_scenarios <- c("S1", "S2", "S3", "S4", "S5")
sc_labels <- c(
  S1 = "S1: No heterogeneity",
  S2 = "S2: Covariate shift only",
  S3 = "S3: Slope heterogeneity only",
  S4 = "S4: Combined heterogeneity",
  S5 = "S5: Nonlinear + cov. shift"
)
sc_pal <- c(
  S1 = "#1B9E77",
  S2 = "#7570B3",
  S3 = "#D95F02",
  S4 = "#E7298A",
  S5 = "#E6AB02"
)

theme_tas <- theme_minimal(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.title = element_blank(),
    plot.title = element_text(face = "bold", size = 10.5),
    plot.subtitle = element_text(size = 8.8, colour = "grey30"),
    strip.text = element_text(face = "bold", size = 9.5)
  )

ret <- main_df[!main_df$degenerate, ]
ret$scenario_id <- factor(ret$scenario_id, levels = all_scenarios)

# ------------------------------------------------------------------
# MAIN FIG 1: (A) 2x2 Diagnostic Map | (B) Practical Drift vs Sample Size
# ------------------------------------------------------------------
p1a <- ggplot(ret, aes(x = mean_css, y = mean_z_drift, colour = scenario_id)) +
  geom_hline(yintercept = 3.0, linetype = "dashed", colour = "grey40", linewidth = 0.5) +
  geom_vline(xintercept = 0.25, linetype = "dashed", colour = "grey40", linewidth = 0.5) +
  geom_point(alpha = 0.62, size = 1.5) +
  annotate("text", x = 0.02, y = 0.72, label = "Q1: Stable", hjust = 0, size = 2.9, fontface = "bold", colour = "grey25") +
  annotate("text", x = 0.98, y = 0.72, label = "Q2: Shift only", hjust = 1, size = 2.9, fontface = "bold", colour = "grey25") +
  annotate("text", x = 0.02, y = 135, label = "Q3: Slope drift", hjust = 0, size = 2.9, fontface = "bold", colour = "grey25") +
  annotate("text", x = 0.98, y = 135, label = "Q4: Shift + drift", hjust = 1, size = 2.9, fontface = "bold", colour = "grey25") +
  scale_y_log10(breaks = c(1, 3, 10, 30, 100)) +
  coord_cartesian(ylim = c(0.65, 165), xlim = c(0, 1.0)) +
  scale_colour_manual(values = sc_pal, labels = sc_labels) +
  labs(
    title = "(A) 2x2 Diagnostic Separation (136 settings/scenario)",
    x = "Covariate shift summary (CSS)",
    y = "Exact-SE Z-drift (log scale)"
  ) +
  theme_tas +
  theme(legend.text = element_text(size = 8.2)) +
  guides(colour = guide_legend(nrow = 3, byrow = TRUE))

# Panel B: Practical drift across n (G = 5, balanced), including S6 tiny heterogeneity if available.
sub_b <- ret[ret$scenario_id %in% c("S1", "S3", "S5") & ret$G == 5L & ret$pattern == "balanced",
             c("scenario_id", "total_n", "mean_prac_drift")]
sub_b$series <- as.character(sub_b$scenario_id)

pal_b <- c(S1 = "#1B9E77", S3 = "#D95F02", S5 = "#E6AB02", S6 = "#377EB8")
lab_b <- c(
  S1 = "S1: No heterogeneity",
  S3 = "S3: Slope heterogeneity",
  S5 = "S5: Nonlinear + cov. shift",
  S6 = "S6: Tiny slope shift (10x smaller)"
)

if (!is.null(stress_df)) {
  s6_b <- stress_df[stress_df$mode == "S6_tiny_heterogeneity" & stress_df$G == 5L & stress_df$pattern == "balanced",
                    c("total_n", "mean_prac")]
  if (nrow(s6_b) > 0L) {
    s6_b$scenario_id <- "S6"
    s6_b$series <- "S6"
    names(s6_b)[names(s6_b) == "mean_prac"] <- "mean_prac_drift"
    sub_b <- rbind(sub_b, s6_b[, c("scenario_id", "total_n", "mean_prac_drift", "series")])
  }
}

sub_b$series <- factor(sub_b$series, levels = intersect(c("S1", "S6", "S5", "S3"), unique(sub_b$series)))
sub_b$n_fac <- factor(sub_b$total_n, levels = c(100, 300, 1200, 3000, 6000, 30000, 200000),
                      labels = c("100", "300", "1.2k", "3k", "6k", "30k", "200k"))

p1b <- ggplot(sub_b, aes(x = n_fac, y = mean_prac_drift, colour = series, group = series)) +
  geom_hline(yintercept = 0.10, linetype = "dotted", colour = "grey45") +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.0) +
  scale_colour_manual(values = pal_b, labels = lab_b) +
  labs(
    title = "(B) Practical Drift Converges as n Grows (G = 5, balanced)",
    x = "Total sample size (n)",
    y = "Scale-free practical drift (SD units)"
  ) +
  theme_tas +
  theme(legend.text = element_text(size = 8.2)) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE))

fig1 <- (p1a | p1b) +
  plot_layout(widths = c(1.08, 1.0)) &
  theme(legend.position = "bottom")
ggsave(file.path(fig_dir, "fig1_diagnostic_map_and_scale.png"), fig1, width = 10.6, height = 5.1, dpi = 300)

# ------------------------------------------------------------------
# MAIN FIG 2: (A) Out-of-Sample TPG | (B) 5-Strategy Out-of-Sample RMSE
# ------------------------------------------------------------------
tpg_agg <- aggregate(mean_tpg_oos_m1 ~ scenario_id + total_n, data = ret, FUN = median)
tpg_agg$n_fac <- factor(tpg_agg$total_n, levels = c(100, 300, 1200, 3000, 6000, 30000, 200000),
                        labels = c("100", "300", "1.2k", "3k", "6k", "30k", "200k"))

p2a <- ggplot(tpg_agg, aes(x = n_fac, y = mean_tpg_oos_m1, colour = scenario_id, group = scenario_id)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0, fill = "#F7F7F7", alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey35", linewidth = 0.55) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.0) +
  annotate("text", x = 6.9, y = -0.055, label = "Separate OLS overfits\n(pooling wins)", hjust = 1, size = 2.7, colour = "grey35") +
  annotate("text", x = 6.9, y = 0.024, label = "Pooling bias dominates\n(separate fits win)", hjust = 1, size = 2.7, colour = "grey35") +
  scale_colour_manual(values = sc_pal, labels = sc_labels) +
  labs(
    title = "(A) Out-of-Sample Prediction Gap (TPG)",
    x = "Total sample size (n)",
    y = "Median OOS TPG (Pooled - Subgroup RMSE)"
  ) +
  theme_tas +
  guides(colour = guide_legend(nrow = 2))

ret_m <- mix_df[!mix_df$degenerate & mix_df$p == 2L, ]
long_m <- rbind(
  data.frame(scenario_id = ret_m$scenario_id, total_n = ret_m$total_n, strategy = "Pooled (M1)", rmse = ret_m$mean_rmse_m1),
  data.frame(scenario_id = ret_m$scenario_id, total_n = ret_m$total_n, strategy = "Group FE (M2)", rmse = ret_m$mean_rmse_m2),
  data.frame(scenario_id = ret_m$scenario_id, total_n = ret_m$total_n, strategy = "Separate OLS (M4)", rmse = ret_m$mean_rmse_m4),
  data.frame(scenario_id = ret_m$scenario_id, total_n = ret_m$total_n, strategy = "F-Pre-Test", rmse = ret_m$mean_rmse_pretest),
  data.frame(scenario_id = ret_m$scenario_id, total_n = ret_m$total_n, strategy = "Mixed Model (M5)", rmse = ret_m$mean_rmse_m5)
)
agg_m <- aggregate(rmse ~ scenario_id + total_n + strategy, data = long_m, FUN = mean, na.rm = TRUE)
agg_m$scenario_id <- factor(agg_m$scenario_id, levels = all_scenarios)
agg_m$n_fac <- factor(agg_m$total_n, levels = c(300, 3000, 30000), labels = c("300", "3k", "30k"))
strat_pal <- c(
  "Pooled (M1)" = "#1B9E77",
  "Group FE (M2)" = "#A6761D",
  "F-Pre-Test" = "#E7298A",
  "Separate OLS (M4)" = "#7570B3",
  "Mixed Model (M5)" = "#1F78B4"
)

p2b <- ggplot(agg_m, aes(x = n_fac, y = rmse, colour = strategy, group = strategy)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.8) +
  facet_wrap(~ scenario_id, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = strat_pal) +
  labs(
    title = "(B) Out-of-Sample RMSE Across Five Modeling Strategies (p = 2)",
    x = "Total sample size (n)",
    y = "Mean OOS RMSE"
  ) +
  theme_tas +
  theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
  guides(colour = guide_legend(nrow = 2))

fig2 <- (p2a / p2b) + plot_layout(heights = c(1.05, 1.0))
ggsave(file.path(fig_dir, "fig2_oos_tpg_and_strategies.png"), fig2, width = 9.0, height = 7.4, dpi = 300)

# ------------------------------------------------------------------
# MAIN FIG 3: NHANES Adults 20+ (A) BPSysAve Audit | (B) Sample Share vs Pooling Weight
# ------------------------------------------------------------------
ad_coefs <- read.csv(file.path(emp_dir, "nhanes_adults_subgroup_coefs.csv"), stringsAsFactors = FALSE)
ad_preds <- read.csv(file.path(emp_dir, "nhanes_adults_predictors.csv"), stringsAsFactors = FALSE)
ad_grps  <- read.csv(file.path(emp_dir, "nhanes_adults_groups.csv"), stringsAsFactors = FALSE)

dec_levels <- c("20-29", "30-39", "40-49", "50-59", "60-69", "70+")
bp_sub <- ad_coefs[ad_coefs$term == "BPSysAve", ]
bp_sub$group <- factor(bp_sub$group, levels = dec_levels)
bp_pool <- ad_preds[ad_preds$term == "BPSysAve", ]

p3a <- ggplot(bp_sub, aes(x = group, y = estimate)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey45") +
  annotate("rect", xmin = -Inf, xmax = Inf,
           ymin = bp_pool$pooled_est - 1.96 * bp_pool$pooled_se,
           ymax = bp_pool$pooled_est + 1.96 * bp_pool$pooled_se,
           fill = "grey82", alpha = 0.55) +
  geom_hline(yintercept = bp_pool$pooled_est, linetype = "dashed", colour = "black", linewidth = 0.65) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.16, colour = "#A50F15", linewidth = 0.55) +
  geom_line(aes(group = 1, colour = "Subgroup OLS (95% CI)"), linewidth = 0.75) +
  geom_point(aes(colour = "Subgroup OLS (95% CI)"), size = 2.3) +
  geom_line(aes(y = mixed_est, group = 1, colour = "Mixed-model BLUP (M5)"), linetype = "dotdash", linewidth = 0.75) +
  geom_point(aes(y = mixed_est, colour = "Mixed-model BLUP (M5)"), shape = 17, size = 2.5) +
  scale_colour_manual(values = c("Subgroup OLS (95% CI)" = "#A50F15", "Mixed-model BLUP (M5)" = "#1F78B4")) +
  labs(
    title = "(A) BPSysAve Slope by Adult Age Decade",
    subtitle = "Z-drift (HC3) = 6.35 | Prac. drift = 0.237 | SSR = 0.47",
    x = "Age decade",
    y = "Estimated BMI slope per mmHg"
  ) +
  theme_tas

ad_grps$group <- factor(ad_grps$group, levels = dec_levels)
wt_long <- rbind(
  data.frame(group = ad_grps$group, metric = "Sample share (n_g / N)", value = 100 * ad_grps$sample_share),
  data.frame(group = ad_grps$group, metric = "Effective OLS pooling weight", value = 100 * ad_grps$avg_pool_weight)
)

p3b <- ggplot(wt_long, aes(x = group, y = value, fill = metric)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.66) +
  scale_fill_manual(values = c("Sample share (n_g / N)" = "#969696", "Effective OLS pooling weight" = "#D95F02")) +
  labs(
    title = "(B) Sample Share vs. Effective Pooling Weight",
    subtitle = "Ages 20-29 hold 19.2% of data but only 4.3% of OLS weight",
    x = "Age decade",
    y = "Percentage (%)"
  ) +
  theme_tas

fig3 <- (p3a | p3b) + plot_layout(widths = c(1.15, 1.0))
ggsave(file.path(fig_dir, "fig3_nhanes_adults_audit.png"), fig3, width = 10.0, height = 4.3, dpi = 300)

# ------------------------------------------------------------------
# MAIN FIG 4: Empirical Contrasts (A) NHANES SurveyYr | (B) Diabetes (p = 9)
# ------------------------------------------------------------------
sy_preds <- read.csv(file.path(emp_dir, "nhanes_surveyyr_predictors.csv"), stringsAsFactors = FALSE)
sy_main <- sy_preds[!grepl("^ns\\(", sy_preds$term), ]
sy_main$term <- factor(sy_main$term, levels = rev(sy_main$term))

p4a <- ggplot(sy_main, aes(x = z_drift_hc3, y = term)) +
  geom_vline(xintercept = sqrt(2 * log(2)), linetype = "dotted", colour = "grey45") +
  geom_vline(xintercept = 3.0, linetype = "dashed", colour = "#A50F15") +
  geom_segment(aes(x = 0, xend = z_drift_hc3, y = term, yend = term), colour = "#1B9E77", linewidth = 0.9) +
  geom_point(size = 2.6, colour = "#1B9E77") +
  coord_cartesian(xlim = c(0, 3.6)) +
  annotate("text", x = 3.05, y = 1.2, label = "Z = 3\nflag", hjust = 0, size = 2.7, colour = "#A50F15") +
  labs(
    title = "(A) Negative Control: NHANES by SurveyYr",
    subtitle = "CSS = 0.033 | F = 1.19 (p = 0.297) | CV TPG = -0.006",
    x = "HC3 Z-drift (2009-10 vs. 2011-12)",
    y = NULL
  ) +
  theme_tas

diab_preds <- read.csv(file.path(emp_dir, "diabetes_sex_predictors.csv"), stringsAsFactors = FALSE)
diab_preds$sign_flag <- ifelse(diab_preds$ssr < 1, "Sign reversal (SSR = 0)", "Consistent sign (SSR = 1)")
diab_preds$dx <- 0.0
diab_preds$dy <- 0.17
diab_preds$dx[diab_preds$term == "tch"] <- -0.025
diab_preds$dy[diab_preds$term == "tch"] <- -0.18
diab_preds$dx[diab_preds$term == "hdl"] <- 0.028
diab_preds$dy[diab_preds$term == "hdl"] <- 0.16

p4b <- ggplot(diab_preds, aes(x = prac_drift, y = z_drift_hc3, colour = sign_flag)) +
  geom_hline(yintercept = 3.0, linetype = "dashed", colour = "grey45") +
  geom_vline(xintercept = 0.10, linetype = "dotted", colour = "grey45") +
  geom_point(size = 2.7) +
  geom_text(aes(x = prac_drift + dx, y = z_drift_hc3 + dy, label = term), size = 2.9, show.legend = FALSE) +
  scale_colour_manual(values = c("Sign reversal (SSR = 0)" = "#A50F15", "Consistent sign (SSR = 1)" = "#2171B5")) +
  coord_cartesian(xlim = c(0, 0.54), ylim = c(0.6, 3.9)) +
  labs(
    title = "(B) Diabetes (p = 9, n = 442) by Sex",
    subtitle = "age flips sign (Z = 3.37); collinear tc/ldl show high noise",
    x = "Scale-free practical drift (SD units)",
    y = "HC3 Z-drift"
  ) +
  theme_tas

fig4 <- (p4a | p4b) + plot_layout(widths = c(1.0, 1.1))
ggsave(file.path(fig_dir, "fig4_empirical_contrasts.png"), fig4, width = 9.8, height = 4.2, dpi = 300)

# ------------------------------------------------------------------
# SUPP FIG S1: S1 Baseline Exact-SE Z-Drift & Sign-Flip Risk by G & Pattern
# ------------------------------------------------------------------
s1 <- ret[ret$scenario_id == "S1", ]
s1$G_fac <- factor(s1$G, levels = c(2, 3, 5, 15, 40))
s1$pattern <- factor(s1$pattern, levels = c("balanced", "mild", "strong", "random"))
pat_pal <- c(balanced = "#1B9E77", mild = "#D95F02", strong = "#7570B3", random = "#E7298A")

s1_z <- aggregate(mean_z_drift ~ G_fac + pattern, data = s1,
                  FUN = function(x) c(med = median(x), q1 = quantile(x, 0.25), q3 = quantile(x, 0.75)))
s1_z_df <- data.frame(G_fac = s1_z$G_fac, pattern = s1_z$pattern,
                      med = s1_z$mean_z_drift[, 1], q1 = s1_z$mean_z_drift[, 2], q3 = s1_z$mean_z_drift[, 3])
null_ref <- data.frame(G_fac = factor(c(2, 3, 5, 15, 40)), z_ref = sqrt(2 * log(c(2, 3, 5, 15, 40))))

ps1a <- ggplot(s1_z_df, aes(x = G_fac, y = med, colour = pattern, group = pattern)) +
  geom_errorbar(aes(ymin = q1, ymax = q3), width = 0.12, linewidth = 0.45) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 2.0) +
  geom_line(data = null_ref, aes(x = G_fac, y = z_ref, group = 1),
            inherit.aes = FALSE, linetype = "dashed", colour = "black", linewidth = 0.65) +
  scale_colour_manual(values = pat_pal) +
  labs(
    title = "(A) Exact-SE Z-Drift Under Common Slopes (S1)",
    subtitle = "Dashed line: Gaussian max benchmark sqrt(2 log G)",
    x = "Number of groups (G)",
    y = "Median Z-drift (with IQR)"
  ) +
  theme_tas

s1_ssr <- aggregate(share_ssr_below_1 ~ G_fac + pattern, data = s1, FUN = mean)
ps1b <- ggplot(s1_ssr, aes(x = G_fac, y = share_ssr_below_1, colour = pattern, group = pattern)) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 2.0) +
  scale_colour_manual(values = pat_pal) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    title = "(B) Probability of Sign Disagreement Under S1",
    subtitle = "Mean replicate probability that SSR < 1 across sample sizes",
    x = "Number of groups (G)",
    y = "Pr(SSR < 1)"
  ) +
  theme_tas

supp1 <- (ps1a | (ps1b + theme(legend.position = "none"))) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(fig_dir, "supp_fig1_s1_baseline.png"), supp1, width = 9.4, height = 4.2, dpi = 300)

# ------------------------------------------------------------------
# SUPP FIG S2: Higher-Dimension & Collinearity Extension (p in {2,5,10}, rho in {0.2,0.7})
# ------------------------------------------------------------------
rp <- pext_df[!pext_df$degenerate, ]
rp$scenario_id <- factor(rp$scenario_id, levels = all_scenarios)
rp$rho_lab <- factor(paste0("rho = ", rp$rho), levels = c("rho = 0.2", "rho = 0.7"))

p_agg <- aggregate(cbind(mean_z_drift_x1, mean_tpg_oos_m1) ~ scenario_id + p + rho_lab, data = rp, FUN = median)

ps2a <- ggplot(p_agg, aes(x = factor(p), y = mean_z_drift_x1, colour = scenario_id, group = scenario_id)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.0) +
  facet_wrap(~ rho_lab) +
  scale_colour_manual(values = sc_pal, labels = sc_labels) +
  labs(
    title = "(A) Median Exact-SE Z-Drift on x1",
    x = "Number of predictors (p)",
    y = "Median Z-drift (x1)"
  ) +
  theme_tas

ps2b <- ggplot(p_agg, aes(x = factor(p), y = mean_tpg_oos_m1, colour = scenario_id, group = scenario_id)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.0) +
  facet_wrap(~ rho_lab) +
  scale_colour_manual(values = sc_pal, labels = sc_labels) +
  labs(
    title = "(B) Median Out-of-Sample TPG (Negative = Separate OLS Overfits)",
    x = "Number of predictors (p)",
    y = "Median OOS TPG"
  ) +
  theme_tas

supp2 <- (ps2a / ps2b) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(fig_dir, "supp_fig2_p_extension.png"), supp2, width = 8.4, height = 6.6, dpi = 300)

# ------------------------------------------------------------------
# SUPP FIG S3: Stress Tests S6 (Tiny Effect) & S7 (Heteroscedastic Null)
# ------------------------------------------------------------------
if (!is.null(stress_df)) {
  s6 <- stress_df[stress_df$mode == "S6_tiny_heterogeneity", ]
  s6_agg <- aggregate(cbind(f_rej, disagree_f_only, mean_prac_max) ~ total_n, data = s6, FUN = mean)
  s6_agg$n_fac <- factor(s6_agg$total_n, levels = c(300, 3000, 30000, 200000), labels = c("300", "3k", "30k", "200k"))
  s6_long <- rbind(
    data.frame(n_fac = s6_agg$n_fac, metric = "F-test rejection rate", val = s6_agg$f_rej),
    data.frame(n_fac = s6_agg$n_fac, metric = "F-only disagreement (F rejects, prac < 0.10 & TPG <= 0.01)", val = s6_agg$disagree_f_only),
    data.frame(n_fac = s6_agg$n_fac, metric = "Max practical drift (SD units)", val = s6_agg$mean_prac_max)
  )

  ps3a <- ggplot(s6_long, aes(x = n_fac, y = val, colour = metric, group = metric)) +
    geom_line(linewidth = 0.85) +
    geom_point(size = 2.1) +
    scale_colour_manual(values = c(
      "F-test rejection rate" = "#D95F02",
      "F-only disagreement (F rejects, prac < 0.10 & TPG <= 0.01)" = "#E7298A",
      "Max practical drift (SD units)" = "#1B9E77"
    )) +
    scale_y_continuous(limits = c(0, 1.05)) +
    labs(
      title = "(A) S6: Tiny Slope Shift (10x Smaller than S3)",
      subtitle = "Large n drives F-test rejection to 100% despite negligible practical impact",
      x = "Total sample size (n)",
      y = "Rate / SD units"
    ) +
    theme_tas +
    guides(colour = guide_legend(nrow = 3))

  s7 <- stress_df[stress_df$mode == "S7_heteroscedastic_null", ]
  s7_agg <- aggregate(cbind(f_rej, hom_exceed_bonf, hc3_exceed_bonf) ~ pattern + total_n, data = s7, FUN = mean)
  s7_agg$n_fac <- factor(s7_agg$total_n, levels = c(300, 3000, 30000), labels = c("300", "3k", "30k"))
  s7_long <- rbind(
    data.frame(pattern = s7_agg$pattern, n_fac = s7_agg$n_fac, method = "Classical F-test (alpha = 0.05)", val = s7_agg$f_rej),
    data.frame(pattern = s7_agg$pattern, n_fac = s7_agg$n_fac, method = "Homoscedastic Z-drift (Bonf.)", val = s7_agg$hom_exceed_bonf),
    data.frame(pattern = s7_agg$pattern, n_fac = s7_agg$n_fac, method = "HC3 Z-drift (Bonf.)", val = s7_agg$hc3_exceed_bonf)
  )

  ps3b <- ggplot(s7_long, aes(x = n_fac, y = val, colour = method, group = method)) +
    geom_hline(yintercept = 0.05, linetype = "dashed", colour = "grey40") +
    geom_line(linewidth = 0.85) +
    geom_point(size = 2.1) +
    facet_wrap(~ pattern) +
    scale_colour_manual(values = c(
      "Classical F-test (alpha = 0.05)" = "#A50F15",
      "Homoscedastic Z-drift (Bonf.)" = "#D95F02",
      "HC3 Z-drift (Bonf.)" = "#1F78B4"
    )) +
    scale_y_continuous(limits = c(0, 1.0)) +
    labs(
      title = "(B) S7: Heteroscedastic Common Slopes (4x SD Ratio)",
      subtitle = "Classical F-test & homoscedastic Z inflate under strong imbalance; HC3 stays <= 0.05",
      x = "Total sample size (n)",
      y = "False-positive rate"
    ) +
    theme_tas +
    guides(colour = guide_legend(nrow = 3))

  supp3 <- (ps3a | ps3b) + plot_layout(widths = c(1.0, 1.15))
  ggsave(file.path(fig_dir, "supp_fig3_stress_s6_s7.png"), supp3, width = 10.4, height = 4.8, dpi = 300)
}

# ------------------------------------------------------------------
# SUPP FIG S4: NHANES All Ages Sensitivity (0-9 through 70+)
# ------------------------------------------------------------------
all_grps <- read.csv(file.path(emp_dir, "nhanes_all_ages_groups.csv"), stringsAsFactors = FALSE)
all_grps$group <- factor(all_grps$group, levels = c("0-9", "10-19", "20-29", "30-39", "40-49", "50-59", "60-69", "70+"))
all_long <- rbind(
  data.frame(group = all_grps$group, model = "M1: Naive Pooled (no age)", rmse = all_grps$cv_rmse_pooled),
  data.frame(group = all_grps$group, model = "M2: Group Fixed Effects (+ AgeDecade)", rmse = all_grps$cv_rmse_fe),
  data.frame(group = all_grps$group, model = "M4: Separate Subgroup OLS", rmse = all_grps$cv_rmse_group)
)

ps4 <- ggplot(all_long, aes(x = group, y = rmse, colour = model, group = model)) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.2) +
  scale_colour_manual(values = c(
    "M1: Naive Pooled (no age)" = "#A50F15",
    "M2: Group Fixed Effects (+ AgeDecade)" = "#D95F02",
    "M4: Separate Subgroup OLS" = "#1F78B4"
  )) +
  labs(
    title = "NHANES All-Ages Sensitivity Check (N = 7,116): Repeated 20x5 CV RMSE",
    subtitle = "Ages 0-9 show huge naive pooled error (7.78 -> 3.44) mostly from omitted pediatric intercept shifts",
    x = "Age decade",
    y = "Mean held-out RMSE (BMI units)"
  ) +
  theme_tas

ggsave(file.path(fig_dir, "supp_fig4_nhanes_all_ages.png"), ps4, width = 8.4, height = 4.4, dpi = 300)
cat("Generated all main and supplementary publication figures in", fig_dir, "\n")
