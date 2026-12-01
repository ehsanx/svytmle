# Reproducibility environments

The current manuscript was run with the archived 0.1.3.9000 build. The [manuscript repository](https://github.com/ehsanx/svytmle3/tree/c51c76f) includes that source, the original environment and the complete analysis reports.

Version 0.1.4 checks the corrected reference engine on identical local inputs and seeds. The older NHANES tables came from the July ARC single-imputation run. In the e-cigarette example, the reconstructed domain covariates match the cached local frame. Replaying estimator seed 20261607 recovers all five ARC rows at four decimal places. The local example previously used seed 20260607. The cross-fitted estimate moved from +2.58 to +4.23 percentage points when only the fitting seed changed. The installed package includes the full comparison and commands in `system.file("equivalence", "README.md", package = "svytmle")`.

## Local validation environment

`R version 4.5.1 (2025-06-13 ucrt)`

| Package | Version |
|---|---|
| SuperLearner | 2.0.29 |
| tmle | 2.1.1 |
| survey | 4.4.8 |
| surveyCV | 0.2.0 |
| earth | 5.3.4 |
| glmnet | 4.1.10 |
| gam | 1.22.6 |

## Cluster environment (as run — the preprint's simulation study + NHANES MI/sensitivity runs)

`R version 4.4.0 (2024-04-24)`

| Package | Version |
|---|---|
| SuperLearner | 2.0.40 |
| tmle | 2.1.1 |
| survey | 4.5 |
| surveyCV | 0.2.0 |
| earth | 5.3.5 |
| gam | 1.22.7 |
| glmnet | 5.0 |
| ranger | 0.18.0 |

(The cluster matrix is recorded in the preprint code repository's
`SESSIONINFO.md` — <https://github.com/ehsanx/Survey-TMLE-codes> — and in
the per-run manifests of the private reproducibility archive.)
