# cran-comments

## Submission

This is a new submission of **svytmle** (version 0.1.0).

The package provides a survey-weighted, cross-fitted Targeted Maximum Likelihood
Estimator of the population average treatment effect with a design-based
(Taylor-series linearization) variance, accompanying the preprint Karim (2026),
"Cross-Fitted Survey-Weighted TMLE with Design-Based Variance for Causal Machine
Learning", arXiv:2606.30918.

## R CMD check results

0 errors | 0 warnings | 0 notes

## Test environments

- Local: Windows 11, R 4.5.1.
- (Before submission, also run: win-builder devel + release, and macOS via R-hub /
  GitHub Actions.)

## Notes

- The NHANES vignettes are precomputed (CRAN-safe); they display the as-run
  five-arm results and provide the code/pipeline pointers to rebuild the analytic
  frames from public NHANES files, but do not download data at build time.
- Examples and the default tests use a small `SL.glm` library so they run quickly;
  the full-library equivalence checks are opt-in via environment variables.
