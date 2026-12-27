#!/usr/bin/env Rscript
# ==============================================================================
# v3/scripts/03_run_case_studies.R
# Runs all four contrasting empirical case studies using the Two-Stage Audit:
#   Case 1 (Regime 1 - M1 Pooled Safe):      NHANES Adults 20+ by SurveyYr
#   Case 2 (Regime 2 - Simpson's Paradox):   Palmer Penguins by species (M2 wins)
#   Case 3 (Regime 3/4 - Slope Drift):       NHANES Adults 20+ by AgeDecade (M5 wins)
#   Case 4 (Collinear Small-n Concealed):    Classic Diabetes (p=9, n=442) by sex
# Plus All-Ages NHANES sensitivity check.
# ==============================================================================

source("v3/R/diagnostics.R")
suppressPackageStartupMessages(library(splines))

out_dir <- file.path("v3", "results", "case_studies")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
has_lme4 <- requireNamespace("lme4", quietly = TRUE)

save_audit <- function(audit, prefix) {
  capture.output(print(audit), file = file.path(out_dir, paste0(prefix, "_summary.txt")))
  write.csv(audit$predictors, file.path(out_dir, paste0(prefix, "_predictors.csv")), row.names = FALSE)
  write.csv(audit$groups, file.path(out_dir, paste0(prefix, "_groups.csv")), row.names = FALSE)
  write.csv(audit$subgroup_coefs, file.path(out_dir, paste0(prefix, "_subgroup_coefs.csv")), row.names = FALSE)
}

# --- Load NHANES ---
nh_rds <- file.path("data", "raw", "nhanes_raw.rds")
nhanes_raw <- if (file.exists(nh_rds)) readRDS(nh_rds) else NHANES::NHANES
nh_vars <- c("Age", "AgeDecade", "SurveyYr", "BMI", "Gender", "Poverty", "DirectChol", "Pulse", "BPSysAve")
nh <- nhanes_raw[, nh_vars, drop = FALSE]
nh <- nh[complete.cases(nh) & nh$AgeDecade != "", , drop = FALSE]
nh$AgeDecade <- trimws(as.character(nh$AgeDecade))
nh$AgeDecade <- factor(nh$AgeDecade, levels = intersect(
  c("0-9", "10-19", "20-29", "30-39", "40-49", "50-59", "60-69", "70+"), unique(nh$AgeDecade)
))
nh$Gender <- droplevels(factor(nh$Gender))
nh$SurveyYr <- droplevels(factor(nh$SurveyYr))

adults <- nh[nh$Age >= 20, , drop = FALSE]
adults$AgeDecade <- droplevels(adults$AgeDecade)

# --- Case 1: NHANES Adults 20+ by SurveyYr (Regime 1: Safe to Pool) ---
cat("Running Case 1: NHANES Adults 20+ by SurveyYr...\n")
audit_survey <- pooling_audit(
  formula = BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve + ns(Age, df = 4),
  data = adults, group = "SurveyYr",
  delta = 0.10, n_boot = 2000L, cv_folds = 5L, cv_repeats = 20L,
  fit_mixed = FALSE, seed = 202701L
)
save_audit(audit_survey, "case1_nhanes_surveyyr")

# --- Case 2: Palmer Penguins (Regime 2: Pure Simpson's Paradox, M2 Wins!) ---
cat("Running Case 2: Palmer Penguins (Simpson's Paradox)...\n")
if (exists("penguins", where = asNamespace("datasets"))) {
  peng <- datasets::penguins
  peng_df <- data.frame(
    bill_depth = peng$bill_dep,
    bill_length = peng$bill_len,
    species = peng$species
  )
} else if (requireNamespace("palmerpenguins", quietly = TRUE)) {
  peng <- palmerpenguins::penguins
  peng_df <- data.frame(
    bill_depth = peng$bill_depth_mm,
    bill_length = peng$bill_length_mm,
    species = peng$species
  )
} else {
  stop("Neither datasets::penguins (R >= 4.5) nor palmerpenguins package is available.")
}

audit_penguins <- pooling_audit(
  formula = bill_depth ~ bill_length,
  data = peng_df, group = "species",
  delta = 0.10, n_boot = 2000L, cv_folds = 5L, cv_repeats = 20L,
  fit_mixed = has_lme4, seed = 202702L
)
save_audit(audit_penguins, "case2_penguins")

# --- Case 3: NHANES Adults 20+ by AgeDecade (Regime 3/4: Slope Heterogeneity, M5 Wins!) ---
cat("Running Case 3: NHANES Adults 20+ by AgeDecade...\n")
audit_adults <- pooling_audit(
  formula = BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve,
  data = adults, group = "AgeDecade",
  delta = 0.10, n_boot = 2000L, cv_folds = 5L, cv_repeats = 20L,
  fit_mixed = has_lme4, seed = 202703L
)
save_audit(audit_adults, "case3_nhanes_adults")

# Also evaluate continuous age-spline adjustment test for BPSysAve x AgeDecade.
m2_sp <- lm(BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve + ns(Age, df = 4), data = adults)
m3_sp <- lm(BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve + ns(Age, df = 4) + BPSysAve:AgeDecade, data = adults)
an_sp <- anova(m2_sp, m3_sp)
write.csv(
  data.frame(f_stat = an_sp$F[2L], df_num = an_sp$Df[2L], df_den = an_sp$Res.Df[2L], p_val = an_sp[["Pr(>F)"]][2L]),
  file.path(out_dir, "case3_age_spline_interaction_test.csv"), row.names = FALSE
)

# --- Case 4: Classic Diabetes (p = 9, N = 442) by Sex ---
cat("Running Case 4: Classic Diabetes by Sex...\n")
diab_rds <- file.path("data", "raw", "diabetes_raw.rds")
if (file.exists(diab_rds)) {
  diab_raw <- readRDS(diab_rds)
} else {
  data("diabetes", package = "lars")
  diab_raw <- get("diabetes")
}
X_diab <- as.data.frame(unclass(diab_raw$x))
diab_df <- data.frame(
  y = as.numeric(diab_raw$y),
  sex = factor(ifelse(X_diab$sex > 0, "Male", "Female")),
  age = X_diab$age, bmi = X_diab$bmi, map = X_diab$map,
  tc = X_diab$tc, ldl = X_diab$ldl, hdl = X_diab$hdl,
  tch = X_diab$tch, ltg = X_diab$ltg, glu = X_diab$glu
)

audit_diab <- pooling_audit(
  formula = y ~ age + bmi + map + tc + ldl + hdl + tch + ltg + glu,
  data = diab_df, group = "sex",
  delta = 0.10, n_boot = 2000L, cv_folds = 5L, cv_repeats = 20L,
  fit_mixed = FALSE, seed = 202704L
)
save_audit(audit_diab, "case4_diabetes")

# --- Supplement Check: NHANES All Ages ---
cat("Running Supplement: NHANES All Ages...\n")
audit_allages <- pooling_audit(
  formula = BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve,
  data = nh, group = "AgeDecade",
  delta = 0.10, n_boot = 2000L, cv_folds = 5L, cv_repeats = 20L,
  fit_mixed = has_lme4, seed = 202705L
)
save_audit(audit_allages, "supp_nhanes_allages")

# Combined overview table of all 4 primary case studies.
extract_row <- function(name, a) {
  s <- a$summary
  cv <- s$cv_overall
  data.frame(
    case_study = name,
    G = s$G, N = s$N, p = s$p, min_n = s$min_n_g,
    stage1_prac = s$max_stage1_prac,
    stage1_flip = s$any_stage1_sign_flip,
    stage2_z_hc3 = s$max_z_stage2_hc3,
    boot_crit = s$boot_crit,
    boot_pval = s$boot_pval,
    stage2_prac = s$max_stage2_prac,
    f_pval = s$f_pval,
    cv_m1 = if (!is.null(cv)) cv$cv_rmse_m1 else NA_real_,
    cv_m2 = if (!is.null(cv)) cv$cv_rmse_m2 else NA_real_,
    cv_m4 = if (!is.null(cv)) cv$cv_rmse_m4 else NA_real_,
    cv_m5 = if (!is.null(cv)) cv$cv_rmse_m5 else NA_real_,
    verdict = s$diagnosis,
    stringsAsFactors = FALSE
  )
}

overview <- rbind(
  extract_row("1. NHANES Adults by SurveyYr", audit_survey),
  extract_row("2. Palmer Penguins by Species", audit_penguins),
  extract_row("3. NHANES Adults by AgeDecade", audit_adults),
  extract_row("4. Diabetes (p=9) by Sex", audit_diab)
)
write.csv(overview, file.path(out_dir, "all_four_case_studies_overview.csv"), row.names = FALSE)
cat("\n=== FOUR-CASE-STUDY OVERVIEW ===\n")
print(overview[, c("case_study", "stage1_prac", "stage1_flip", "stage2_z_hc3",
                   "boot_crit", "boot_pval", "cv_m1", "cv_m2", "cv_m4", "cv_m5")],
      row.names = FALSE)
