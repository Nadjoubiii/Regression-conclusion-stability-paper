# Auditing Pooled Regression Coefficients Across Subpopulations: A Two-Stage Diagnostic and Partial-Pooling Workflow

This repository contains the modular R library (`v3/R/diagnostics.R`), 500-replication Monte Carlo simulation suites, four empirical case studies, publication figures, and submission-ready LaTeX manuscripts targeting *The American Statistician* (Statistical Practice section).

Two complete, self-contained manuscript versions are preserved side by side:
- **v3 (Recommended Submission):** `v3/`, `paper_v3/`, and `submission_v3/` (*Auditing Pooled Regression Coefficients Across Subpopulations: A Two-Stage Diagnostic and Partial-Pooling Workflow*). Introduces the two-stage decomposition (Stage 1 intercept confounding vs. Stage 2 pure slope heterogeneity), HC3 Rademacher multiplier bootstrap simultaneous inference, exact Frisch-Waugh-Lovell (FWL) slope weights, disaggregated `lme4` mixed-model benchmarks across $G \in \{3, 15, 40\}$, four contrasting case studies (NHANES SurveyYr, Palmer Penguins, NHANES AgeDecade, Diabetes by Sex), and clean modular R code.
- **v2 (First-Pass Archive):** `R/pooling_check.R`, `paper/`, `results/v2/`, and `submission_v2/` (*Does One Regression Fit All Subgroups? A Diagnostic Workflow for Auditing Pooled Coefficients*). Preserved untouched for provenance and comparison.

## Quick Start (v3 Modular R Library)

```r
source("v3/R/diagnostics.R")

# Example: Pure Simpson's paradox in Palmer Penguins (Regime 2: M2 fixed effects sufficient)
peng <- na.omit(datasets::penguins[, c("bill_dep", "bill_len", "species")])
audit_peng <- pooling_audit(
  bill_dep ~ bill_len,
  data = peng,
  group = "species",
  delta = 0.10,
  n_boot = 2000,
  cv_repeats = 20
)
print(audit_peng)
plot(audit_peng, term = "bill_len")
```

`v3/R/diagnostics.R` is organized into six short, documented helpers orchestrated by `pooling_audit()`:
- `prepare_audit_data()`: complete-case cleanup and factor alignment
- `fit_model_ladder()`: fits M1 (Pooled), M2 (Group FE), M3 (Targeted Interactions), M4 (Separate Subgroup OLS), and M5 (`lme4` random-slopes partial pooling) plus the nested M2-vs-M3 $F$-test
- `compute_two_stage_audit()`: Stage 1 intercept confounding shift, Stage 2 unconstrained HC3 $Z$-drift, and Rademacher multiplier bootstrap simultaneous critical values and adjusted $p$-values
- `compute_pooling_weights()`: exact FWL within-group weights (`S_xx^{-1} S_{xx,g}`), naive pooled OLS weights, and spillover norm
- `compute_stratified_cv()`: strictly out-of-sample repeated stratified $K$-fold CV across M1, M2, M4, and M5
- `classify_audit_outcome()`: four-regime verdict against the analyst's domain margin $\delta$

## Software Requirements

- R 4.5+ (for built-in `datasets::penguins`; on R 4.4 install `palmerpenguins`)
- R packages: `ggplot2`, `patchwork`, `scales`, `splines`, `lme4` (for M5 mixed models), `NHANES`, and `lars`
- LaTeX distribution with `pdflatex`, `bibtex`, and `tikz`

## Reproducing v3 Results

Run commands from the repository root:

```powershell
# 1. Unit tests verifying exact equivalence (< 1e-12) to lm()/anova() and FWL identity
Rscript v3/scripts/00_test_v3_library.R

# 2. 500-replication simulation suites (also runnable in parallel on GitHub Actions:
#    .github/workflows/run_v3_simulations.yml)
Rscript v3/scripts/01_run_bootstrap_calibration.R --scenario ALL --reps 500 --n-boot 400 --cores 4
Rscript v3/scripts/02_run_mixed_by_G.R --scenario ALL --reps 500 --cores 4
Rscript v3/scripts/05_merge_results.R --dir v3/results --reps 500

# 3. Four empirical case studies (NHANES SurveyYr, Palmer Penguins, NHANES AgeDecade, Diabetes)
Rscript v3/scripts/03_run_case_studies.R

# 4. Publication figures (main Figs 2-5 and Supplementary Figs S1-S2)
Rscript v3/scripts/04_make_v3_figures.R

# 5. Compile v3 manuscript, anonymous copy, supplement, anonymous supplement, and cover letter
Set-Location paper_v3
foreach ($d in @("manuscript_v3", "manuscript_v3_anonymous", "supplement_v3", "supplement_v3_anonymous")) {
  pdflatex -interaction=nonstopmode "$d.tex"; bibtex $d; pdflatex -interaction=nonstopmode "$d.tex"; pdflatex -interaction=nonstopmode "$d.tex"
}
pdflatex -interaction=nonstopmode cover_letter_v3.tex
```

## Submission-Ready Bundles

- **`submission_v3/` (Primary):**
  - `manuscript_with_author_details.pdf` (16 pages)
  - `manuscript_anonymous.pdf` (15 pages, verified double-blind clean)
  - `supplementary_material.pdf` (6 pages)
  - `supplementary_material_anonymous.pdf` (6 pages, verified double-blind clean)
  - `cover_letter.pdf` (1 page)
  - `abstract_for_portal.txt`
- **`submission_v2/` (Archive):** Full compiled v2 submission bundle.
