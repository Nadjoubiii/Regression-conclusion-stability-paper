#!/usr/bin/env Rscript
# Plan 1 Empirical Re-Analysis:
#   1. Primary: NHANES Adults 20+ by AgeDecade (M1 naive, M2a + AgeDecade FE,
#      M2b + continuous Age spline, M3 interaction + F-test, M4 separate, M5 lmer)
#      with 20x5 repeated stratified CV (strictly out-of-sample).
#   2. Negative control: NHANES Adults 20+ by SurveyYr (2009_10 vs 2011_12).
#   3. Supplement: NHANES All Ages (including 0-9 and 10-19).
#   4. Secondary small-sample / moderate-p example: Classic Diabetes dataset (p = 9, n = 442).

source("R/pooling_check.R")
suppressPackageStartupMessages({
  library(splines)
})

has_ggplot <- requireNamespace("ggplot2", quietly = TRUE)
has_lme4 <- requireNamespace("lme4", quietly = TRUE)
if (has_ggplot) suppressPackageStartupMessages(library(ggplot2))

out_dir <- file.path("results", "v2_empirical")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Load NHANES raw data.
raw_rds <- file.path("data", "raw", "nhanes_raw.rds")
raw_csv <- file.path("data", "raw", "nhanes_raw.csv")
nhanes <- if (file.exists(raw_rds)) readRDS(raw_rds) else read.csv(raw_csv, stringsAsFactors = FALSE)

vars <- c("Age", "AgeDecade", "SurveyYr", "BMI", "Gender", "Poverty", "DirectChol", "Pulse", "BPSysAve")
nh <- nhanes[, vars, drop = FALSE]
nh <- nh[complete.cases(nh) & nh$AgeDecade != "", , drop = FALSE]
nh$AgeDecade <- trimws(as.character(nh$AgeDecade))
decade_order <- c("0-9", "10-19", "20-29", "30-39", "40-49", "50-59", "60-69", "70+")
nh$AgeDecade <- factor(nh$AgeDecade, levels = intersect(decade_order, unique(nh$AgeDecade)))
nh$Gender <- droplevels(factor(nh$Gender))
nh$SurveyYr <- droplevels(factor(nh$SurveyYr))

adults <- nh[nh$Age >= 20, , drop = FALSE]
adults$AgeDecade <- droplevels(adults$AgeDecade)

cat(sprintf("NHANES complete cases: all ages N = %d | adults 20+ N = %d\n", nrow(nh), nrow(adults)))

base_formula <- BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve

# ------------------------------------------------------------------
# 1. Primary Analysis: NHANES Adults 20+ by AgeDecade
# ------------------------------------------------------------------
chk_adults <- pooling_check(
  formula = base_formula,
  data = adults,
  group = "AgeDecade",
  cv_folds = 5L,
  cv_repeats = 20L,
  fit_mixed = has_lme4,
  seed = 20261201L
)

capture.output(print(chk_adults), file = file.path(out_dir, "nhanes_adults_pooling_check.txt"))
write.csv(chk_adults$predictors, file.path(out_dir, "nhanes_adults_predictors.csv"), row.names = FALSE)
write.csv(chk_adults$groups, file.path(out_dir, "nhanes_adults_groups.csv"), row.names = FALSE)
write.csv(chk_adults$subgroup_coefs, file.path(out_dir, "nhanes_adults_subgroup_coefs.csv"), row.names = FALSE)

# Full model ladder on NHANES Adults 20+:
# M1 (naive pooled), M2a (+ AgeDecade FE), M2b (+ natural spline in Age),
# M3 (+ BPSysAve x AgeDecade and full interaction), M4 (separate), M5 (lmer).
m1_ad <- lm(BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve, data = adults)
m2a_ad <- lm(BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve + AgeDecade, data = adults)
m2b_ad <- lm(BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve + ns(Age, df = 4), data = adults)
m3_bpsys_ad <- lm(BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve * AgeDecade, data = adults)
m3_full_ad <- lm(BMI ~ (Gender + Poverty + DirectChol + Pulse + BPSysAve) * AgeDecade, data = adults)

an_bpsys_vs_fe <- anova(m2a_ad, m3_bpsys_ad)
an_full_vs_fe <- anova(m2a_ad, m3_full_ad)
an_bpsys_vs_sp <- anova(m2b_ad, update(m2b_ad, . ~ . + BPSysAve:AgeDecade))

ladder_tests <- data.frame(
  comparison = c(
    "M2a (AgeDecade FE) vs M3_bpsys (+ BPSysAve x AgeDecade)",
    "M2a (AgeDecade FE) vs M3_full (All slopes x AgeDecade)",
    "M2b (Age spline df=4) vs + BPSysAve x AgeDecade"
  ),
  df_num = c(an_bpsys_vs_fe$Df[2L], an_full_vs_fe$Df[2L], an_bpsys_vs_sp$Df[2L]),
  f_stat = c(an_bpsys_vs_fe$F[2L], an_full_vs_fe$F[2L], an_bpsys_vs_sp$F[2L]),
  p_value = c(an_bpsys_vs_fe[["Pr(>F)"]][2L], an_full_vs_fe[["Pr(>F)"]][2L], an_bpsys_vs_sp[["Pr(>F)"]][2L]),
  stringsAsFactors = FALSE
)
write.csv(ladder_tests, file.path(out_dir, "nhanes_adults_model_tests.csv"), row.names = FALSE)

# Repeated 20x5 stratified CV across M1, M2a (AgeDecade FE), M2b (Age spline),
# M3_bpsys (single interaction), M4 (separate subgroup OLS), and M5 (lmer if available).
set.seed(20261201L)
repeats <- 20L
folds <- 5L
groups_ad <- levels(adults$AgeDecade)
split_ad <- split(seq_len(nrow(adults)), adults$AgeDecade)
rmse_fn <- function(obs, pred) sqrt(mean((obs - pred)^2))

cv_rows <- vector("list", repeats * folds * length(groups_ad))
ri <- 0L
for (rep_i in seq_len(repeats)) {
  fold_id <- integer(nrow(adults))
  for (g in groups_ad) {
    ix <- split_ad[[g]]
    fold_id[ix] <- sample(rep(seq_len(folds), length.out = length(ix)))
  }
  for (fl in seq_len(folds)) {
    tr <- adults[fold_id != fl, , drop = FALSE]
    te <- adults[fold_id == fl, , drop = FALSE]

    fit_m1 <- lm(BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve, data = tr)
    fit_m2a <- lm(BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve + AgeDecade, data = tr)
    fit_m2b <- lm(BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve + ns(Age, df = 4), data = tr)
    fit_m3b <- lm(BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve * AgeDecade, data = tr)
    fit_m5 <- NULL
    if (has_lme4) {
      # Center/scale continuous predictors internally for numerical stability in lmer.
      fit_m5 <- suppressMessages(suppressWarnings(tryCatch(
        lme4::lmer(
          BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve +
            (1 + BPSysAve + DirectChol + Pulse || AgeDecade),
          data = tr, REML = TRUE, control = lme4::lmerControl(calc.derivs = FALSE)
        ),
        error = function(e) NULL
      )))
    }

    for (g in groups_ad) {
      tr_g <- tr[tr$AgeDecade == g, , drop = FALSE]
      te_g <- te[te$AgeDecade == g, , drop = FALSE]
      fit_m4 <- lm(BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve, data = tr_g)

      r_m1 <- rmse_fn(te_g$BMI, predict(fit_m1, newdata = te_g))
      r_m2a <- rmse_fn(te_g$BMI, predict(fit_m2a, newdata = te_g))
      r_m2b <- rmse_fn(te_g$BMI, predict(fit_m2b, newdata = te_g))
      r_m3b <- rmse_fn(te_g$BMI, predict(fit_m3b, newdata = te_g))
      r_m4 <- rmse_fn(te_g$BMI, predict(fit_m4, newdata = te_g))
      r_m5 <- if (!is.null(fit_m5)) rmse_fn(te_g$BMI, predict(fit_m5, newdata = te_g)) else NA_real_

      ri <- ri + 1L
      cv_rows[[ri]] <- data.frame(
        repeat_id = rep_i, fold = fl, AgeDecade = g, n_test = nrow(te_g),
        rmse_m1 = r_m1, rmse_m2a_fe = r_m2a, rmse_m2b_spline = r_m2b,
        rmse_m3_bpsys_int = r_m3b, rmse_m4_separate = r_m4, rmse_m5_mixed = r_m5,
        stringsAsFactors = FALSE
      )
    }
  }
}

cv_ad_all <- do.call(rbind, cv_rows[seq_len(ri)])
cv_ad_by_g <- do.call(rbind, lapply(groups_ad, function(g) {
  d <- cv_ad_all[cv_ad_all$AgeDecade == g, ]
  data.frame(
    AgeDecade = g,
    rmse_m1_pooled = mean(d$rmse_m1),
    rmse_m2a_fe = mean(d$rmse_m2a_fe),
    rmse_m2b_spline = mean(d$rmse_m2b_spline),
    rmse_m3_bpsys_int = mean(d$rmse_m3_bpsys_int),
    rmse_m4_separate = mean(d$rmse_m4_separate),
    rmse_m5_mixed = if (all(is.na(d$rmse_m5_mixed))) NA_real_ else mean(d$rmse_m5_mixed, na.rm = TRUE),
    tpg_m1_vs_m4 = mean(d$rmse_m1 - d$rmse_m4_separate),
    tpg_m2b_vs_m4 = mean(d$rmse_m2b_spline - d$rmse_m4_separate),
    stringsAsFactors = FALSE
  )
}))
write.csv(cv_ad_by_g, file.path(out_dir, "nhanes_adults_cv_ladder_by_decade.csv"), row.names = FALSE)

cv_ad_overall <- data.frame(
  model = c("M1 Pooled (no age)", "M2a + AgeDecade FE", "M2b + Age spline (df=4)",
            "M3 + BPSysAve x AgeDecade", "M4 Separate subgroup OLS", "M5 Random-slopes mixed"),
  mean_cv_rmse = c(
    mean(cv_ad_all$rmse_m1),
    mean(cv_ad_all$rmse_m2a_fe),
    mean(cv_ad_all$rmse_m2b_spline),
    mean(cv_ad_all$rmse_m3_bpsys_int),
    mean(cv_ad_all$rmse_m4_separate),
    if (all(is.na(cv_ad_all$rmse_m5_mixed))) NA_real_ else mean(cv_ad_all$rmse_m5_mixed, na.rm = TRUE)
  ),
  stringsAsFactors = FALSE
)
write.csv(cv_ad_overall, file.path(out_dir, "nhanes_adults_cv_ladder_overall.csv"), row.names = FALSE)

# ------------------------------------------------------------------
# 2. Negative Control: NHANES Adults 20+ stratified by SurveyYr
# ------------------------------------------------------------------
chk_survey <- pooling_check(
  formula = BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve + ns(Age, df = 4),
  data = adults,
  group = "SurveyYr",
  cv_folds = 5L,
  cv_repeats = 20L,
  fit_mixed = FALSE, # Only G = 2 groups; random slopes not identifiable for G = 2.
  seed = 20261202L
)
capture.output(print(chk_survey), file = file.path(out_dir, "nhanes_surveyyr_negative_control.txt"))
write.csv(chk_survey$predictors, file.path(out_dir, "nhanes_surveyyr_predictors.csv"), row.names = FALSE)
write.csv(chk_survey$groups, file.path(out_dir, "nhanes_surveyyr_groups.csv"), row.names = FALSE)

# ------------------------------------------------------------------
# 3. Supplement: NHANES All Ages (including 0-9 and 10-19)
# ------------------------------------------------------------------
chk_all <- pooling_check(
  formula = base_formula,
  data = nh,
  group = "AgeDecade",
  cv_folds = 5L,
  cv_repeats = 20L,
  fit_mixed = has_lme4,
  seed = 20261203L
)
capture.output(print(chk_all), file = file.path(out_dir, "nhanes_all_ages_supplement.txt"))
write.csv(chk_all$predictors, file.path(out_dir, "nhanes_all_ages_predictors.csv"), row.names = FALSE)
write.csv(chk_all$groups, file.path(out_dir, "nhanes_all_ages_groups.csv"), row.names = FALSE)

# ------------------------------------------------------------------
# 4. Secondary Small-Sample / Moderate-p Example: Diabetes (p = 9, n = 442)
# ------------------------------------------------------------------
diab_path <- file.path("data", "raw", "diabetes_raw.rds")
if (file.exists(diab_path)) {
  diab_raw <- readRDS(diab_path)
  X_diab <- as.data.frame(unclass(diab_raw$x))
  diab_df <- data.frame(
    y = as.numeric(diab_raw$y),
    sex = factor(ifelse(X_diab$sex > 0, "Male", "Female")),
    age = X_diab$age,
    bmi = X_diab$bmi,
    map = X_diab$map,
    tc  = X_diab$tc,
    ldl = X_diab$ldl,
    hdl = X_diab$hdl,
    tch = X_diab$tch,
    ltg = X_diab$ltg,
    glu = X_diab$glu
  )
  chk_diab <- pooling_check(
    formula = y ~ age + bmi + map + tc + ldl + hdl + tch + ltg + glu,
    data = diab_df,
    group = "sex",
    cv_folds = 5L,
    cv_repeats = 20L,
    fit_mixed = FALSE,
    seed = 20261204L
  )
  capture.output(print(chk_diab), file = file.path(out_dir, "diabetes_sex_pooling_check.txt"))
  write.csv(chk_diab$predictors, file.path(out_dir, "diabetes_sex_predictors.csv"), row.names = FALSE)
  write.csv(chk_diab$groups, file.path(out_dir, "diabetes_sex_groups.csv"), row.names = FALSE)
}

# Save empirical figures if ggplot2 is available.
if (has_ggplot) {
  p_bpsys_ad <- plot(chk_adults, term = "BPSysAve")
  ggsave(file.path(out_dir, "nhanes_adults_bpsys_audit.png"), p_bpsys_ad, width = 8.0, height = 4.6, dpi = 300)

  p_survey_bpsys <- plot(chk_survey, term = "BPSysAve")
  ggsave(file.path(out_dir, "nhanes_surveyyr_bpsys_audit.png"), p_survey_bpsys, width = 6.5, height = 4.2, dpi = 300)
}

cat("\n=== EMPIRICAL SUMMARY ===\n")
cat("1) NHANES Adults 20+ by AgeDecade:\n")
print(chk_adults)
cat("\nModel ladder tests (NHANES Adults 20+):\n")
print(ladder_tests, row.names = FALSE)
cat("\nRepeated 20x5 CV RMSE ladder (NHANES Adults 20+):\n")
print(cv_ad_overall, row.names = FALSE)
cat("\n2) NHANES Adults 20+ by SurveyYr (Negative Control):\n")
print(chk_survey)
cat("Saved all empirical outputs to", out_dir, "\n")
