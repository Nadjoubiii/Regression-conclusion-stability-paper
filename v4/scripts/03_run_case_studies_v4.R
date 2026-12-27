#!/usr/bin/env Rscript
# ==============================================================================
# v4/scripts/03_run_case_studies_v4.R
# High-precision (n_boot = 5,000, 50x5 repeated stratified CV) execution of all
# four empirical case studies + All-Ages NHANES Regime 4 supplement, reporting
# Stage 1 HC3 bootstrap, BOTH Restricted (M2) and Unrestricted (M4) Stage 2
# simultaneous HC3 bootstraps, exact HC3 Wald test, lme4 M5, FWL weights, and
# full delta sensitivity across delta in {0.05, 0.10, 0.15, 0.20}.
# ==============================================================================

suppressPackageStartupMessages({
  library(splines)
  if (!requireNamespace("NHANES", quietly = TRUE)) stop("Package 'NHANES' required.")
  if (!requireNamespace("lars", quietly = TRUE)) stop("Package 'lars' required.")
})

source("v4/R/diagnostics.R")

out_dir <- file.path("v4", "results", "case_studies")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

data("NHANES", package = "NHANES")
nhanes_raw <- as.data.frame(NHANES)

data("diabetes", package = "lars")
diab_df <- cbind(
  data.frame(y = as.numeric(diabetes$y), stringsAsFactors = FALSE),
  as.data.frame(unclass(diabetes$x))
)
diab_df$sex_grp <- factor(ifelse(diab_df$sex > 0, "Male", "Female"))

peng_df <- if (exists("penguins", where = asNamespace("datasets"), inherits = FALSE)) {
  d <- datasets::penguins
  data.frame(species = d$species, bill_len = d$bill_len, bill_dep = d$bill_dep)
} else if (requireNamespace("palmerpenguins", quietly = TRUE)) {
  d <- as.data.frame(palmerpenguins::penguins)
  data.frame(species = d$species, bill_len = d$bill_length_mm, bill_dep = d$bill_depth_mm)
} else {
  stop("Neither datasets::penguins nor palmerpenguins is available.")
}
peng_df <- na.omit(peng_df)

adults_df <- nhanes_raw[
  !is.na(nhanes_raw$Age) & nhanes_raw$Age >= 20 &
    !is.na(nhanes_raw$AgeDecade) &
    !(trimws(as.character(nhanes_raw$AgeDecade)) %in% c("0-9", "10-19")),
  , drop = FALSE
]
adults_df$AgeDecade <- droplevels(factor(trimws(as.character(adults_df$AgeDecade))))
adults_df$SurveyYr <- droplevels(as.factor(adults_df$SurveyYr))

allages_df <- nhanes_raw[!is.na(nhanes_raw$AgeDecade), , drop = FALSE]
allages_df$AgeDecade <- droplevels(factor(trimws(as.character(allages_df$AgeDecade))))

run_and_save_case <- function(label, prefix, formula, data, group, fit_mixed = TRUE) {
  cat(sprintf("\n=== Running %s (n_boot=5000, 50x5 CV) ===\n", label))
  aud_res <- pooling_audit(
    formula = formula, data = data, group = group,
    delta = 0.10, alpha = 0.05, n_boot = 5000L, residual_type = "restricted",
    cv_folds = 5L, cv_repeats = 50L, fit_mixed = fit_mixed, seed = 2028L
  )
  # Also compute unrestricted M4 bootstrap (without re-running CV) for direct comparison.
  prep <- prepare_audit_data(formula, data, group)
  ts_unres <- compute_two_stage_audit(
    aud_res$models, prep, n_boot = 5000L, alpha = 0.05,
    residual_type = "unrestricted", seed = 2028L
  )

  sens <- audit_delta_sensitivity(aud_res, deltas = c(0.05, 0.10, 0.15, 0.20))
  sens$case_study <- label

  write.csv(aud_res$predictors, file.path(out_dir, paste0(prefix, "_predictors.csv")), row.names = FALSE)
  write.csv(ts_unres$predictors, file.path(out_dir, paste0(prefix, "_predictors_unres.csv")), row.names = FALSE)
  write.csv(aud_res$groups, file.path(out_dir, paste0(prefix, "_groups.csv")), row.names = FALSE)
  write.csv(aud_res$subgroup_coefs, file.path(out_dir, paste0(prefix, "_subgroup_coefs.csv")), row.names = FALSE)
  write.csv(sens, file.path(out_dir, paste0(prefix, "_delta_sensitivity.csv")), row.names = FALSE)

  capture.output(print(aud_res), file = file.path(out_dir, paste0(prefix, "_summary.txt")))

  s <- aud_res$summary
  cv <- s$cv_overall
  data.frame(
    case_study = label,
    G = s$G, N = s$N, p = s$p, min_n_g = s$min_n_g,
    stage1_z_hc3 = s$max_stage1_z_hc3,
    stage1_boot_crit = s$stage1_boot_crit,
    stage1_boot_pval = s$stage1_boot_pval,
    stage1_prac = s$max_stage1_prac,
    stage1_flip = s$any_stage1_sign_flip,
    stage2_z_res = s$max_z_stage2_hc3,
    stage2_crit_res = s$boot_crit,
    stage2_pval_res = s$boot_pval,
    stage2_z_unres = ts_unres$bootstrap$observed_max_z,
    stage2_crit_unres = ts_unres$bootstrap$critical_value,
    stage2_pval_unres = ts_unres$bootstrap$p_value,
    stage2_prac = s$max_stage2_prac,
    min_ssr = s$min_ssr,
    css = s$css,
    f_stat = s$f_stat,
    f_pval = s$f_pval,
    hc3_wald_stat = s$hc3_wald_stat,
    hc3_wald_df = s$hc3_wald_df,
    hc3_wald_pval = s$hc3_wald_pval,
    cv_m1 = if (!is.null(cv)) cv$cv_rmse_m1 else NA_real_,
    cv_m2 = if (!is.null(cv)) cv$cv_rmse_m2 else NA_real_,
    cv_m4 = if (!is.null(cv)) cv$cv_rmse_m4 else NA_real_,
    cv_m5 = if (!is.null(cv)) cv$cv_rmse_m5 else NA_real_,
    regime_d05 = sens$regime[sens$delta == 0.05],
    regime_d10 = sens$regime[sens$delta == 0.10],
    regime_d15 = sens$regime[sens$delta == 0.15],
    regime_d20 = sens$regime[sens$delta == 0.20],
    diagnosis = s$diagnosis,
    stringsAsFactors = FALSE
  )
}

ov1 <- run_and_save_case(
  "Case 1: NHANES Adults by SurveyYr", "case1_nhanes_surveyyr",
  BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve + ns(Age, df = 4),
  adults_df, "SurveyYr", fit_mixed = FALSE
)
ov2 <- run_and_save_case(
  "Case 2: Palmer Penguins by Species", "case2_penguins",
  bill_dep ~ bill_len, peng_df, "species", fit_mixed = TRUE
)
ov3 <- run_and_save_case(
  "Case 3: NHANES Adults 20+ by AgeDecade", "case3_nhanes_adults",
  BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve,
  adults_df, "AgeDecade", fit_mixed = TRUE
)
ov4 <- run_and_save_case(
  "Case 4: Diabetes (p=9) by Sex", "case4_diabetes",
  y ~ age + bmi + map + tc + ldl + hdl + tch + ltg + glu,
  diab_df, "sex_grp", fit_mixed = FALSE
)
ov5 <- run_and_save_case(
  "Supplement: NHANES All-Ages by AgeDecade", "supp_nhanes_allages",
  BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve,
  allages_df, "AgeDecade", fit_mixed = TRUE
)

overview <- rbind(ov1, ov2, ov3, ov4, ov5)
write.csv(overview, file.path(out_dir, "v4_case_studies_overview.csv"), row.names = FALSE)
print(overview[, c("case_study", "stage1_boot_pval", "stage2_pval_res", "stage2_pval_unres",
                   "hc3_wald_pval", "cv_m1", "cv_m2", "cv_m4", "cv_m5",
                   "regime_d05", "regime_d10", "regime_d15", "regime_d20")])
cat("\nDone saving all v4 high-precision empirical case studies.\n")
