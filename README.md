# svytmle

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![R](https://img.shields.io/badge/R-%E2%89%A5%204.1-276DC3.svg)](https://www.r-project.org/)

**Survey-weighted, cross-fitted TMLE of the population average treatment
effect (ATE) for complex survey data.**

`svytmle()` takes a `survey::svydesign` plus an outcome / treatment /
covariate specification and returns a standardized contrast (a risk difference for binary outcomes). A causal interpretation requires identification assumptions. The
nuisance models are cross-fitted on folds of whole first-stage sampling units
(PSUs) within strata. The standard error is the stratified ultimate-cluster
linearization variance, without a first-stage finite-population correction,
and the confidence interval uses a Student-*t* reference on the design degrees
of freedom (#PSUs − #strata). The function accepts the stratified, multistage,
unequally weighted designs of real surveys (NHANES, BRFSS, NHIS, …);
[Scope and theory](#scope-and-theory) explains which settings have
established theoretical results.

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

## Scope and theory

The package implements more than current theory covers. Accepting a design
or option does not establish valid inference for it.

- **Established results.** A separate methods paper (Karim, 2026,
  *Finite-population inference for cross-fitted estimators of treatment
  contrasts in stratified multistage surveys*, arXiv:2610.36402) gives sufficient
  conditions under which the cross-fitted AIPW estimator, and a
  pooled-targeting TMLE variant, are asymptotically normal under the joint
  model–design law (population generation and sampling) about a
  finite-population contrast: the census average of the AIPW estimating
  function at the true nuisance functions. The
  conditions include first-stage stratified simple random sampling of PSUs
  without replacement, a fixed number of whole-PSU folds with exactly equal
  within-stratum shares, a model for how the clusters are generated, and
  convergence-rate conditions on the nuisance estimators. Under them the
  ultimate-cluster variance is consistent for a with-replacement variance
  that is at least the without-replacement design variance.
- **One PSU per sampling stratum.** A manuscript in preparation treats whole-block holdout and the paired variance at fitted scores. It requires a prespecified pairing and assumptions about the masked units and final weights for its NHANES application.
- **Where the package differs from the equal-allocation design.** The automatic folds are exactly balanced
  only when the number of folds divides every stratum's PSU count, so in
  general they are outside that exact-balance result.
- **Numerical work for the finite-population paper (arXiv:2610.36402).** Its simulations used an
  independent implementation, not this package. Its application used
  `svytmle` 0.1.2 (commit `5534234`); the paper's reproduction materials
  ([svycf-reproducibility v1.1.1](https://github.com/ehsanx/svycf-reproducibility/releases/tag/v1.1.1))
  include that exact build.
- **Other features** — unequal-probability selection of PSUs within strata,
  replicate-weight designs and variance, domain analyses, multiple
  imputation, risk and odds ratios, continuous outcomes, and the single-fit
  and other comparison arms — are implemented but not covered by that
  result. This neither establishes nor rules out their validity.

The *Theory and scope* section of `?svytmle` gives the details.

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

# estimate the ATE on your own survey data:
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
the same data and package versions. The estimation engine is a port of the
reference implementation accompanying the arXiv preprint (Karim, 2026); the
scripts in `inst/equivalence/` compare the two at fixed seeds (see
`inst/equivalence/README.md`). These comparisons check the port, not the
estimator's statistical properties.

## References

Karim, M. E. (2026). *Cross-Fitted Survey-Weighted TMLE with Design-Based
Variance for Causal Machine Learning.* arXiv:2606.30918.
<https://arxiv.org/abs/2606.30918>. Code:
<https://github.com/ehsanx/Survey-TMLE-codes>. The preprint this package
accompanies.

Karim, M. E. (2026). *Finite-population inference for cross-fitted estimators
of treatment contrasts in stratified multistage surveys.* arXiv:2610.36402.
<https://arxiv.org/abs/2610.36402>. The separate methods paper.

Run `citation("svytmle")` to cite the package and the preprint.

## License

GPL (>= 3).
