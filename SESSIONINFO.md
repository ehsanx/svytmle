# Reproducibility — software environment (svytmle)

The package's equivalence checks compare it with the **as-run pipeline of
the arXiv preprint** Karim (2026), arXiv:2606.30918 (see `inst/equivalence/`):

- **Gate (b)** — on a fixed-seed simulated draw, `svytmle(arms = "all")` is
  **bitwise identical** to the reference implementation
  (`survey-tmle2/codes/estimators.R`, the engine behind the preprint).
- **Gate (a)** — with seed `20260607` and the default library
  `SL.glm + SL.earth + SL.glmnet`, the package reproduces the preprint
  repository's locked five-arm NHANES preview
  (`Nhanes/results/local_preview_summary.csv`) at its quoted (4-decimal)
  precision for the primary Fully-Aware-CF row and the three single-fit
  rows of every example; per-arm full-precision deltas against the locked
  RDS are reported in the gate output. The CV comparison row is the
  documented exception (the preview predates the engine's CV-arm
  refinement; the pre-fix engine reproduces it bitwise — see
  `inst/equivalence/README.md`).

Both gates were run in the **local** environment below — the same
environment that produced the locked NHANES preview — which is what makes
bitwise comparison meaningful for gate (b). On other package versions or
BLAS builds, SuperLearner/tmle numerics can shift in the trailing digits;
the testthat suite detects a version mismatch and falls back to a loose
tolerance, but the recorded equivalence results refer to the environment
below.

## Package-gate environment (local; also produced the locked NHANES preview)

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
