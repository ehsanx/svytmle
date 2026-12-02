# svytmle

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![R](https://img.shields.io/badge/R-%E2%89%A5%204.1-276DC3.svg)](https://www.r-project.org/)

**Survey-weighted, cross-fitted TMLE and AIPW for standardized contrasts in
complex surveys.**

`svytmle()` takes a `survey::svydesign` plus an outcome / treatment /
covariate specification and returns a standardized contrast (a risk difference
for binary outcomes). A causal interpretation requires identification
assumptions. The primary estimator holds out whole first-stage sampling units
(PSUs), pools the held-out predictions for targeting, and uses stratified
ultimate-cluster linearization without a first-stage finite-population correction.

## Scope and theory

Run `vignette("theory-to-software", package = "svytmle")` to draw two samples
from the same population, choose folds for each design, and reconstruct the
estimates and paired standard error. The tutorial is also available on pkgdown.
[Which theory applies to my survey fit?](https://ehsanx.github.io/svytmle/articles/theory-to-software.html)

Choose the row that describes the survey's **true sampling design**. Each
result requires the design and learning conditions in its source.

| Sampling design | Package configuration | Result |
| --- | --- | --- |
| One PSU drawn per true sampling stratum, with independent blocks arranged in fixed variance pairs | Index a block as a PSU and a pair as a stratum in `svydesign()`. Use `arms = "cf"`, `family = "binomial"`, `variance = "linearization"` and a fixed fold count. Rule S uses `fold_rule = "psu_within_strata"` and `cf_folds = 2`. Rule W uses `fold_rule = "whole_strata"` with equal numbers of pairs per fold. Set `strict_folds = TRUE` to require the chosen count. | The paired-stratum manuscript gives asymptotic results for cross-fitted AIPW and, under additional conditions on the common targeting step, pooled TMLE. Domains use the full variance design and condition on positive true-block population domain counts. [Reproduction materials v1.0.0](https://github.com/ehsanx/svyDR-code/releases/tag/v1.0.0) |
| Multiple PSUs drawn by simple random sampling without replacement within each true sampling stratum | Use whole-PSU folds with `fold_rule = "psu_within_strata"`. The fixed fold count must divide every stratum's sampled PSU count. Use the cross-fitted estimator and ultimate-cluster linearization. | Theorem 1 and Corollary 1 cover AIPW and a pooled TMLE variant for a finite-population score contrast under their conditions. [Finite-population methods preprint](https://arxiv.org/abs/2610.36402v1) |
| Replicate variance, Gaussian outcomes, multiple imputation, relative effects, or the single-fit and internal-CV comparison arms | The package provides these features for their documented inputs. A direct `svrepdesign` uses row-level folds. | These configurations fall outside the two results above. See `?svytmle` and the individual function reference pages. |

The paired design result uses known inclusion weights and fold randomization
independent of population generation and sampling. Either setting of
`nuisance_weights` requires the fits to learn the target population regressions
at the rates in the manuscript.
Use `aipw = TRUE` to compute AIPW from the same initial fits as TMLE.
`fit$scope` checks the realized paired configuration for S and W. The
manuscript also covers independently drawn, uniformly balanced whole-block
folds (U), which can be supplied through `folds`. Fold replay cannot verify
the original randomization or the design and learning assumptions.

The 2015–2018 NHANES example estimates a standardized association in the
measured domain. Its interval treats masking and final weight adjustments as
negligible at the inference scale. The reported Student-*t* interval uses a
small-sample approximation to an asymptotic result. See the paired example
and the *Theory and scope* section of `?svytmle` for details.

## How the estimator works

- **PSU-level cross-fitting** — folds are whole PSUs within strata. The
  requested number of folds (`cf_folds`, default 5) is reduced to the smallest
  number of PSUs in any stratum, but not below 2; the number used is reported
  in `fit$diagnostics$cf_V_eff`. Within each stratum, PSUs are assigned to
  folds at random so that fold sizes differ by at most one PSU (a 3-PSU
  stratum with 2 folds splits 2–1). Each stratum's extra PSUs go to the
  lowest-numbered folds, so across the whole sample fold sizes can differ by
  more than one PSU. With 2 PSUs per stratum this is
  leave-one-PSU-per-stratum-out.
- **Unweighted out-of-fold nuisance fits (default)** — the outcome regression and
  propensity score are fit *without* survey weights (this assumes sampling
  ignorability, S ⊥ (A, Y) | C, and avoids weighted-fit separation), and
  predicted out-of-fold. When sampling may be informative given C, pass
  `nuisance_weights = "survey"` (0.1.2+) to fit them with the survey weights,
  corrected for each training fold's PSU selection.
- **Truncation and clipping** — out-of-fold propensities are truncated to
  [0.05, 0.95] (`g_bound`), and binary-outcome predictions are clipped to
  [0.001, 0.999] before targeting.
- **Pooled weighted targeting** — the out-of-fold predictions of all folds
  enter one targeting step of the `tmle` engine: an arm-specific
  two-parameter logistic fluctuation (ε₀, ε₁) on the clever covariates
  (H0W, H1W), with the survey weights as observation weights.
- **Ultimate-cluster variance** — the per-unit influence function is
  reconstructed *unweighted* from the targeted nuisances (avoiding
  double-weighting), and `survey::svymean` supplies the stratified
  ultimate-cluster linearization variance, without a first-stage
  finite-population correction; CIs use Student-*t* with df = #PSU − #strata.
- **Domain (sub-population) analyses** — with `subset = ~ ...`, nuisances are
  fit on the domain while the variance is computed on the full design then
  subset (subset the design, not the data).

> **Name disambiguation:** `svytmle` is not `survtmle` (TMLE for *survival*
> outcomes) and not `tmle` (i.i.d.-data TMLE; used internally here for the
> targeting step only).

## Installation

```r
# install.packages(c("survey", "SuperLearner", "surveyCV", "tmle",
#                    "earth", "glmnet"))
# remotes::install_github("ehsanx/svytmle")   # the repository's default branch
devtools::install("path/to/svytmle", build_vignettes = TRUE)
```

Not yet on CRAN.

## Quick start

```r
library(svytmle)

# Fit the standardized contrast after checking the survey design above.
des <- survey::svydesign(ids = ~psu, strata = ~stratum, weights = ~w,
                         data = mydata)
set.seed(1)
fit <- svytmle(des, outcome = "Y", treatment = "A",
               covariates = c("age", "sex", "bmi"))
fit            # cross-fitted ATE + design-based 95% t CI
summary(fit)   # adds targeting / overlap diagnostics
tidy(fit)      # a tidy one-row data frame

# the full five-arm comparison, design-naive through fully design-aware:
svytmle(des, "Y", "A", c("age", "sex", "bmi"), arms = "all")$results
```

No survey data handy? A built-in stratified two-stage data-generating process
with a known truth gives a self-contained example:

```r
pop <- make_population("standard", "simple", truth_M = 2e4L)
obs <- draw_sample(pop, sample_seed = 7L)
des <- survey::svydesign(ids = ~cluster, strata = ~strata,
                         weights = ~weight, data = obs)
svytmle(des, "Y", "A", c("L1", "L2", "L3", "L4"))
```

The default learner library is `c("SL.glm", "SL.earth", "SL.glmnet")`; pass any
SuperLearner library via `learners`. Also available: risk ratios / odds ratios
(`riskratio()`, `oddsratio()`), continuous outcomes (`family = "gaussian"`),
multiple imputation (`svytmle_mi()`), replicate-weight variance
(`variance = "replicate"`, accepting a `svrepdesign` directly), overlap /
design-effect diagnostics (`overlap()`, `deff()`), and a survey-weighted AIPW
comparator (`svyaipw()`).

## Variance-method and compute benchmarks

`variance_methods()` compares the design-based linearization SE with
replicate-weight methods (delete-one-PSU jackknife, BRR, Fay's BRR, Rao–Wu–Yue
subbootstrap) on the *same* fitted influence function — and, optionally, a
full-refit cluster bootstrap. `benchmark_compute()` times the estimator
variants.

```r
fit <- svytmle(des, "Y", "A", covariates)
variance_methods(fit)                                     # SE, SE-ratio, CI, timing
variance_methods(fit, design = des, methods = "bootstrap", B = 200)
benchmark_compute(des, "Y", "A", covariates)              # per-estimator wall/CPU
```

## Vignettes

| Vignette | Content |
|---|---|
| `theory-to-software` | Match a sampling design to its result and read the fold table, scope check, estimates, and interval. |
| `svytmle-simulation` | A worked example on the built-in simulation DGP (known truth). |
| `nhanes-paired-sleep` | Current manuscript. The 2015–2018 measured-domain association was +2.80 points (nominal 95% interval −0.60 to +6.20). |
| `nhanes-E1-sleep-obesity` | Earlier six-cycle short sleep and obesity analysis. |
| `nhanes-E2-food-insecurity-depression` | Food insecurity and depression (weights change the magnitude). |
| `nhanes-E3-ecig-hypertension` | E-cigarettes and hypertension (sensitivity to the fitting seed). |
| `nhanes-E4-gdm-hypertension` | GDM history and hypertension (rare exposure; the truncation floor binds). |

Run `vignette("nhanes-paired-sleep", package = "svytmle")` after installing with vignettes. The article builds the design from public NCHS tables and fits both learner libraries. The four earlier examples display the archived July single-imputation tables. For the e-cigarette example, replaying the July estimator seed reproduced all five rows. The installed verification notes are available with `file.show(system.file("equivalence", "README.md", package = "svytmle"))`.

The paired-stratum paper used version 0.1.3.9000 at [package commit `859d5b2`](https://github.com/ehsanx/svytmle/tree/859d5b2). Version 0.1.4 can report outcome and propensity ensemble weights by outer fold (`return_learner_weights = TRUE`). To label an observational contrast, use `print(fit, estimand_label = "standardized prevalence difference")`.

## Reproducibility

A fit is deterministic given `set.seed()` immediately before `svytmle()`, with
the same data and package versions. The finite-population methods preprint
used an independent simulation implementation. Its application used
`svytmle` 0.1.2 (commit `5534234`), included in the
[svycf-reproducibility v1.1.1 release](https://github.com/ehsanx/svycf-reproducibility/releases/tag/v1.1.1).

## Citation

Run `citation("svytmle")` for the software citation. For the statistical
method, cite the work that corresponds to the sampling design in the table above.

## Implementation history

The engine originated in the reference implementation for Karim (2026),
*Cross-Fitted Survey-Weighted TMLE with Design-Based Variance for Causal Machine
Learning*. That preprint documents the original estimator and four earlier
NHANES analyses. The equivalence scripts compare the implementations at fixed
seeds. [Equivalence scripts](https://github.com/ehsanx/svytmle/blob/master/inst/equivalence/README.md) · [Original preprint](https://arxiv.org/abs/2606.30918v2) · [Original analysis code](https://github.com/ehsanx/Survey-TMLE-codes)

## License

GPL (>= 3).
