# Does One Regression Fit All Subgroups? A Diagnostic Workflow for Auditing Pooled Coefficients

This repository contains the R code, companion practitioner tool (`R/pooling_check.R`), 500-replication Monte Carlo simulation outputs, empirical analyses, publication figures, and LaTeX source for the manuscript *Does One Regression Fit All Subgroups? A Diagnostic Workflow for Auditing Pooled Coefficients*.

## Quick Start: Practitioner Audit Function

```r
source("R/pooling_check.R")
chk <- pooling_check(
  BMI ~ Gender + Poverty + DirectChol + Pulse + BPSysAve,
  data = adults_df,
  group = "AgeDecade",
  cv_folds = 5,
  cv_repeats = 20
)
print(chk)
plot(chk, term = "BPSysAve")
```

`pooling_check()` computes exact-SE and HC3 heteroscedasticity-robust $Z$-drift, scale-free practical drift, pairwise sign stability (SSR), covariate shift (CSS), effective OLS pooling weights $w_{j,g}$, nested interaction $F$-tests, repeated stratified cross-validation prediction gaps, optional `lme4` random-slopes partial pooling, and a 2x2 diagnostic classification.

## Software Requirements

- R 4.4 or later
- R packages: `ggplot2`, `patchwork`, `scales`, `splines`, `lme4` (for mixed models), `NHANES` and `lars` (for importing public datasets)
- LaTeX distribution with `pdflatex` and `bibtex`

## Reproducing All Results

Run commands from the repository root:

```powershell
# 1. Unit test verifying exact equivalence of fast Gram-matrix math to lm() / anova()
Rscript scripts/test_simulate_v2.R

# 2. 500-replication simulation suites (can also be run in parallel via GitHub Actions:
#    .github/workflows/run_simulations_v2.yml)
Rscript scripts/run_main_grid_v2.R --scenario ALL --reps 500 --cores 0
Rscript scripts/run_p_extension_v2.R --scenario ALL --reps 500 --cores 0
Rscript scripts/run_mixed_benchmark_v2.R --scenario ALL --reps 500 --cores 0
Rscript scripts/run_stress_tests_v2.R
Rscript scripts/merge_v2_results.R --reps 500 --dir results/v2

# 3. Empirical analyses (NHANES Adults 20+, NHANES SurveyYr negative control,
#    NHANES all-ages supplement, and Diabetes p = 9 contrast)
Rscript scripts/nhanes/import_nhanes.R
Rscript scripts/diabetes/import_diabetes.R
Rscript scripts/nhanes/analyze_plan1_empirical.R

# 4. Publication figures (main Figs 1-4 and Supplementary Figs S1-S4)
Rscript scripts/make_v2_publication_figures.R

# 5. Compile manuscript, anonymous copy, supplement, and cover letter
Set-Location paper
pdflatex -interaction=nonstopmode main.tex; bibtex main; pdflatex -interaction=nonstopmode main.tex; pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main_anonymous.tex; bibtex main_anonymous; pdflatex -interaction=nonstopmode main_anonymous.tex; pdflatex -interaction=nonstopmode main_anonymous.tex
pdflatex -interaction=nonstopmode supplement.tex; bibtex supplement; pdflatex -interaction=nonstopmode supplement.tex; pdflatex -interaction=nonstopmode supplement.tex
pdflatex -interaction=nonstopmode cover_letter.tex
```

## Key Outputs

- `R/pooling_check.R`: Standalone single-file R audit function.
- `results/v2/`: Complete 500-replication simulation CSVs (`main_grid_all_mc500.csv`, `p_extension_all_mc500.csv`, `mixed_benchmark_all_mc500.csv`, `stress_tests_s6_s7_mc500.csv`), summary tables, and `figures/`.
- `results/v2_empirical/`: All empirical CSVs, text audit logs, and plots.
- `submission_v2/`: Ready-to-upload submission bundle (`manuscript_with_author_details.pdf`, `manuscript_anonymous.pdf`, `supplementary_material.pdf`, `cover_letter.pdf`, `abstract_for_portal.txt`).
