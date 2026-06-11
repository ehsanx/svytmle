# svytmle

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![R](https://img.shields.io/badge/R-%E2%89%A5%204.1-276DC3.svg)](https://www.r-project.org/)

**Survey-weighted, cross-fitted TMLE of the population average treatment
effect (ATE) with a design-based variance for complex survey data.**

`svytmle()` takes a `survey::svydesign` plus an
outcome/treatment/covariate specification and returns the population ATE
(risk difference) with a design-based (Taylor-series linearization) SE and
a t-reference confidence interval whose degrees of freedom are the design
df (#PSUs − #strata). The default estimator is, exactly, the certified
recipe of the accompanying paper (Karim 2025, submitted) — *certified*
meaning numerically equivalent, at fixed seed, to the paper's as-run
pipeline, as verified by the package's equivalence gates (below):

- **PSU-level cross-fitting** — folds are whole first-stage sampling units
  (PSUs) nested within strata; within each stratum the balanced cyclic
  fold-size pattern is assigned to PSUs in random order (a 3-PSU stratum
  splits 2–1; with 2 PSUs per stratum this is
  leave-one-PSU-per-stratum-out). This is what removes the Donsker-class
  complexity restriction on the nuisance learners while respecting the
  dependence unit of the design.
- **Unweighted out-of-fold nuisance fits** — the outcome regression and
  propensity score are fit *without* survey weights (valid under sampling
  ignorability, S ⊥ (A, Y) | C; also avoids weighted-fit separation), and
  predicted out-of-fold.
- **Propensity truncation** — out-of-fold propensities truncated to
  [0.05, 0.95].
- **Survey weights only at targeting and variance** — targeting uses the
  `tmle` engine's arm-specific two-parameter logistic fluctuation
  (ε₀, ε₁) on the clever covariates (H0W, H1W) with the survey weights as
  observation weights.
- **Design-based variance** — the per-unit efficient influence function
  is reconstructed *unweighted* from the targeted nuisances (avoiding
  double-weighting), and `survey::svymean` supplies the stratified-cluster
  linearization variance; CIs use t with df = #PSU − #strata.
- **Domain analyses** — with `subset = ~ ...`, nuisances are fit on the
  domain while the variance is computed on the full design then subset
  (subset the design, not the data).

> **Name disambiguation:** `svytmle` is not `survtmle` (TMLE for
> *survival* outcomes) and not `tmle` (iid-data TMLE; used internally
> here for the targeting step only).

## Installation

Not yet on CRAN. From a local checkout:

```r
# install.packages(c("survey", "SuperLearner", "surveyCV", "tmle",
#                    "earth", "glmnet"))
devtools::install("path/to/svytmle", build_vignettes = TRUE)
```

## Quick start

```r
library(svytmle)

# a simulated stratified two-stage survey with known truth
pop <- make_population("standard", "simple", truth_M = 2e4L)
obs <- draw_sample(pop, sample_seed = 7L)
des <- survey::svydesign(ids = ~cluster, strata = ~strata,
                         weights = ~weight, data = obs)

set.seed(1)
fit <- svytmle(des, outcome = "Y", treatment = "A",
               covariates = c("L1", "L2", "L3", "L4"))
fit            # certified cross-fitted estimate + design-based 95% t CI
summary(fit)   # adds targeting/overlap diagnostics

# the paper's five-arm benchmark, in the as-run order (Fully-Aware /
# Partially-Aware / Non-Aware / Fully-Aware-CV / Fully-Aware-CF):
set.seed(1)
svytmle(des, "Y", "A", c("L1", "L2", "L3", "L4"), arms = "all")$results
```

The default learner library is the paper's certified NHANES library,
`c("SL.glm", "SL.earth", "SL.glmnet")`; pass any SuperLearner library via
`learners`.

## Vignettes

| Vignette | Content |
|---|---|
| `svytmle-simulation` | Quickstart on the paper's simulation DGP (known truth). |
| `nhanes-E1-sleep-obesity` | Short sleep → obesity (6 cycles; the stable example). |
| `nhanes-E2-food-insecurity-depression` | Food insecurity → depression (weights change the magnitude). |
| `nhanes-E3-ecig-hypertension` | E-cigarettes → hypertension (the headline: significance overturns at the weighting step; df = 30). |
| `nhanes-E4-gdm-hypertension` | GDM history → hypertension (rare exposure; the truncation floor binds). |

The NHANES vignettes are precomputed (CRAN-safe): they display the as-run
five-arm results and give the exact code + pipeline pointers
(<https://github.com/ehsanx/Survey-TMLE-codes>) to rebuild the analytic
frames from public NHANES files via `nhanesA`.

## Correctness gates (how this package is certified)

The package engine is a byte-faithful port of the paper's reference
implementation, and two equivalence gates pin it there
(`inst/equivalence/`):

1. **Simulation gate** (`equiv_sim.R`): on a fixed-seed draw,
   `svytmle(arms = "all")` is **bitwise identical** (point estimates, SEs,
   dfs, CIs, diagnostics) to the reference `run_estimators()`.
2. **NHANES gate** (`equiv_nhanes.R`): with seed 20260607 and the
   certified library, the package reproduces the paper repository's
   locked five-arm preview for E1–E4 at quoted (4-decimal) precision —
   the certified Fully-Aware-CF row (the gate criterion) plus the three
   single-fit arms. The Fully-Aware-CV comparison row is the documented
   exception: the locked preview predates a refinement of that arm
   (unweighted nuisances on real-data domains), and
   `equiv_nhanes_oldcv.R` shows the pre-refinement engine reproduces the
   locked CV row exactly.

The testthat suite re-checks gate (1) against frozen reference fixtures
on every run (the default fast test uses an `SL.glm` library, where the
CV comparison arm self-skips; the full certified-library test and the
NHANES gate are opt-in via environment variables — see
`tests/testthat/test-equivalence.R`). In the certification environment,
any mismatch is treated as a package bug and tolerances are never
widened; on other package versions the fixture test degrades to a loose
sanity tolerance, because SuperLearner/tmle numerics legitimately drift
across versions. Version matrix: see `SESSIONINFO.md` in the source
repository.

The gates default to the maintainer's working repository, but the
simulation gate and the test fixtures can be reproduced by anyone
against the public code repository
(<https://github.com/ehsanx/Survey-TMLE-codes>): its `R/estimators.R`
is byte-identical to the certified reference (the SHA-256 is recorded in
this package's `R/engine.R` header), and the gate scripts accept its
layout via the `SVYTMLE_REF` environment variable.

## Reproducibility contract

All randomness comes from R's RNG: `set.seed()` immediately before
`svytmle()` gives a deterministic fit. No random numbers are consumed
between your `set.seed()` and the engine, and `arms = "all"` preserves
the paper's exact arm order (and therefore its RNG stream).

## Citation

Karim, M. E. (2025). *A practical guide to valid causal inference with
TMLE in complex surveys: a survey design-aware variance estimator and
application.* Submitted. Code: <https://github.com/ehsanx/Survey-TMLE-codes>.

## License

GPL (>= 3).
