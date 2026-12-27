# Auditing Pooled Regression Coefficients Across Subpopulations: A Symmetric Two-Stage Diagnostic and Partial-Pooling Workflow

This repository contains the modular R library (`v4/R/diagnostics.R`), intensive 2,000-replication Monte Carlo simulation suites (1,248,000 total simulated datasets), four empirical case studies (5,000 bootstrap draws and 50x5 repeated stratified CV), publication figures, and submission-ready LaTeX manuscripts targeting *The American Statistician* (Statistical Practice section).

Three self-contained manuscript checkpoints are preserved side by side for full provenance:
- **v4 (Recommended Final Submission):** `v4/`, `paper_v4/`, and `submission_v4/` (*Auditing Pooled Regression Coefficients Across Subpopulations: A Symmetric Two-Stage Diagnostic and Partial-Pooling Workflow*). Adds symmetric Stage 1 + Stage 2 HC3 Rademacher multiplier bootstrap inference, null-imposed restricted (M2) wild HC3 residuals compared directly against exact block-GLS HC3 robust Wald tests and classical $F$-tests, ten scenarios S1--S10 (adding sparse rogue subgroup S9 and heavy-tailed skewed non-Gaussian heteroscedastic errors S10), $p \in \{2, 5, 10\}$, 2,000-replication bootstrap + 1,000-replication disaggregated `lme4` benchmarks with exact MCSEs, paired M5 win rates, sequential convergence verification ($r > 0.999$ against v3), and $\delta \in \{0.05, 0.10, 0.15, 0.20\}$ sensitivity grids.
- **v3 (500-Rep Two-Stage Archive):** `v3/`, `paper_v3/`, and `submission_v3/` (independent 500-rep cloud run used for cross-run replication verification).
- **v2 (First-Pass Plan 1 Archive):** `R/pooling_check.R`, `paper/`, `results/v2/`, and `submission_v2/`.

## Quick Start (v4 Modular R Library)

```r
source("v4/R/diagnostics.R")

# Example: Pure Simpson's paradox in Palmer Penguins (Regime 2: M2 fixed effects sufficient)
peng <- na.omit(datasets::penguins[, c("bill_dep", "bill_len", "species")])
aud <- pooling_audit(
  bill_dep ~ bill_len,
  data = peng,
  group = "species",
  delta = 0.10,
  n_boot = 5000,
  cv_repeats = 50
)
print(aud)
audit_delta_sensitivity(aud, deltas = c(0.05, 0.10, 0.15, 0.20))
plot(aud, term = "bill_len")
```

`v4/R/diagnostics.R` is organized into eight short, documented helpers orchestrated by `pooling_audit()`:
- `prepare_audit_data()`: complete-case cleanup and factor alignment
- `fit_model_ladder()`: fits M1 (Pooled), M2 (Group FE), M3 (Interaction), M4 (Separate OLS), and M5 (`lme4` random-slopes partial pooling) plus the nested M2-vs-M3 $F$-test
- `compute_hc3_wald_test()`: exact $O(G p^3)$ block-GLS HC3 robust Wald test
- `compute_two_stage_audit()`: symmetric Stage 1 and Stage 2 simultaneous HC3 Rademacher multiplier bootstraps (restricted M2 default or unrestricted M4)
- `compute_pooling_weights()`: exact FWL within-group weights (`S_xx^{-1} S_{xx,g}`), naive pooled OLS weights, and spillover norm
- `compute_stratified_cv()`: strictly out-of-sample repeated stratified $K$-fold CV across M1, M2, M4, and M5
- `classify_audit_outcome()` and `audit_delta_sensitivity()`: four-regime verdict and margin sensitivity grid

## Reproducing v4 Results

Run commands from the repository root:

```powershell
# 1. Exact mathematical unit tests (< 1e-12 vs lm()/anova() and brute-force HC3 Wald)
Rscript v4/scripts/00_test_v4_library.R

# 2. Intensive cloud simulation suites (runnable in parallel on GitHub Actions:
#    .github/workflows/run_v4_simulations.yml; 30 jobs, 1,248,000 simulated datasets)
Rscript v4/scripts/01_run_bootstrap_suite.R --scenario ALL --part all --reps 2000 --n-boot 500 --cores 4
Rscript v4/scripts/02_run_mixed_suite.R --scenario ALL --reps 1000 --cores 4
Rscript v4/scripts/05_merge_v4_results.R --dir v4/results --boot-reps 2000 --mixed-reps 1000
Rscript v4/scripts/06_audit_mc_consistency.R

# 3. High-precision empirical case studies (5,000 bootstrap draws, 50x5 CV, delta sensitivity)
Rscript v4/scripts/03_run_case_studies_v4.R

# 4. Publication figures (main Figs 2-5 and Supplementary Figs S1-S2)
Rscript v4/scripts/04_make_v4_figures.R

# 5. Compile v4 manuscript, anonymous copy, supplement, anonymous supplement, and cover letter
Set-Location paper_v4
foreach ($d in @("manuscript_v4", "manuscript_v4_anonymous", "supplement_v4", "supplement_v4_anonymous")) {
  pdflatex -interaction=nonstopmode "$d.tex"; bibtex $d; pdflatex -interaction=nonstopmode "$d.tex"; pdflatex -interaction=nonstopmode "$d.tex"
}
pdflatex -interaction=nonstopmode cover_letter_v4.tex
```

## Submission-Ready Bundles

- **`submission_v4/` (Primary Recommended Submission):**
  - `manuscript_with_author_details.pdf`
  - `manuscript_anonymous.pdf` (verified double-blind clean)
  - `supplementary_material.pdf`
  - `supplementary_material_anonymous.pdf` (verified double-blind clean)
  - `cover_letter.pdf`
  - `abstract_for_portal.txt`
- **`submission_v3/` & `submission_v2/`:** Preserved earlier checkpoints.
