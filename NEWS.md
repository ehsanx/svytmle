# svytmle 0.1.4

* Cross-fitted TMLE can return the original SuperLearner coefficients for each outer fold and nuisance regression. Use `return_learner_weights = TRUE`. The new `estimand_label` argument to `print()` can label an adjusted association.
* A supplied full-design split can verify the fold rule even when a PSU contains no sampled domain members. The variance retains the zero contribution. The help distinguishes sampled counts, population counts and design degrees of freedom.
* The new 2015–2018 NHANES vignette reproduces the manuscript configuration. Its archived analysis stays pinned to `859d5b2`. Existing fold rules, defaults, comparison arms and estimands remain available.
* The earlier e-cigarette example's July ARC table uses estimator seed 20261607. Using it with the corrected engine reproduces all five rows; seed 20260607 reproduces the older local configuration. Simulation reference fixtures now use the corrected independent engine. The equivalence notes document both checks.

# svytmle 0.1.3.9000 (development, branch `contract-alignment`; not a release)

Alignment with a draft theory for designs that draw one PSU per stratum (the
public NHANES files, with two pseudo-PSUs in every variance stratum). Every
addition is an explicit option whose default is the behaviour of 0.1.3.

* **Existing calls compute what they computed in 0.1.3.** For calls that use
  only the arguments of 0.1.3, the estimates, standard errors, degrees of
  freedom, intervals, `results`, `diagnostics`, the fold of every PSU and the
  state of the random-number generator after the call are identical, bit for
  bit, under the dependency versions of the fixture (tmle 2.1.1, SuperLearner
  2.0.29, survey 4.4.8, surveyCV 0.2.0, glmnet 4.1.10, gam 1.22.6, earth
  5.3.4; R 4.5.1).
  * **How it is checked.** `tests/testthat/fixtures/ref_v013_contract.rds`
    was recorded from a build of tag `v0.1.3` and holds 16 calls:
    `svytmle()` with every arm, on a domain, with nested PSU ids, with a
    three-PSU stratum, in both nuisance modes, with a continuous outcome and
    with replicate variance; `svyaipw()`; `svytmle_mi()`; and two calls in
    which `tmle()` itself consumes random numbers. `test-contract-compat.R`
    replays them. The generator script is beside the fixture.
  * **The silent reduction of `cf_folds` is kept**, and no warning was added
    to any existing call.
  * **One engine.** The out-of-fold fits of the cross-fitted TMLE arm and of
    AIPW-CF are computed by one function (`.cf_oof()`), in the order of calls
    the two loops had.
* **New arguments of `svytmle()`**, all after the arguments of 0.1.3:
  * `fold_rule = c("psu_within_strata", "whole_strata")`. The first is the
    rule of every earlier version. The second permutes the fold labels over
    the strata, so the PSUs of a stratum are never divided between training
    and held-out data (rule (W) of the draft; five folds of six strata on a
    30-stratum design).
  * `strict_folds = FALSE`. `TRUE` stops with an error when the requested
    number of folds cannot be honoured, instead of reducing it.
  * `folds = NULL`. A saved fold assignment (the `folds` element of a fit).
    It replaces the partition and nothing else: the random numbers of a fold
    draw are still consumed, so the same seed with the saved folds reproduces
    the earlier fit exactly.
  * `aipw = FALSE`. `TRUE` adds a row `AIPW-CF` to `results`, computed from
    the same folds and the same out-of-fold fits as the TMLE. It uses no
    random numbers.
  * `return_oof = FALSE`, `fold_disagreement = FALSE`, `rare_level_min = 0`:
    the out-of-fold fitted values; a measure of disagreement between the fits
    of the folds; a warning for a categorical level with few persons in a
    training fold.
  * `svyaipw()` gains `fold_rule`, `strict_folds`, `folds` and
    `rare_level_min`.
* **New elements of a fitted object**, all after the elements of 0.1.3, none of
  which changed: `folds` (the fold of every analysed PSU), `cf_diagnostics`
  (folds requested and used; the share of raw out-of-fold propensities outside
  the truncation bounds), `targeting` (the fluctuation and, for each exposure
  group, the weighted score at zero and the information), `tmle_settings`,
  `versions`, `oof`, `fold_disagreement`, `fold_fits`, `level_counts`,
  `scope`, `fold_rule`, `strict_folds`.
* **Settings of `tmle()` passed explicitly.** The engine used to inherit
  `fluctuation`, `target.gwt`, `gbound`, `alpha`, `automate`, `B`,
  `prescreenW.g` and `evalATT` from the defaults of tmle. Every `tmle()` call
  now passes them, with the values tmle 2.1.1 computes itself. Numbers under
  tmle 2.1.1 are unchanged. Under a later tmle with other defaults the package
  now keeps these values.
* **Training weights when whole strata are held out.** With
  `nuisance_weights = "survey"` the training weights are the survey weights
  times `m_h / m_train,h`, normalised to mean one. That factor exists only for
  a stratum with a PSU in the training fold. Under `fold_rule =
  "whole_strata"` every training stratum is complete, so the factor is 1 and
  the training weights are the survey weights divided by their mean over the
  training rows. Nothing is done for the strata that are held out, and the
  warning about a stratum absent from a training fold is not given for them.
* **What the draft theory covers** is stated in `?svytmle`, and the `scope`
  element of a fit says whether a call was of that kind. Keeping an option
  keeps a capability of the software; it does not extend the theory to it.
* **Intentional differences from 0.1.3, complete list.**
  1. Fitted objects have the additional elements listed above, so
     `names(fit)` is longer and two whole objects from the two versions are
     not `identical()`. Every element of 0.1.3 is.
  2. `svytmle()` and `svyaipw()` have the additional arguments listed above.
  3. `tmle()` receives the explicit settings listed above.
  4. Internal functions: `make_cf_folds()` has `rule` and `strict`;
     `.cf_train_weights()` has `held_out_whole`; `run_estimators()` and
     `aipw_arms()` have the new options and return `diagnostics$cf`; new
     internal functions in `R/engine.R` and `R/contract.R`.
  5. `?svytmle` and `?svyaipw` describe the above. The printed output of a
     fit is unchanged; it still calls the estimand the population ATE.
  6. The version number.
  Nothing else: no default, no clipping or truncation constant, no message.
* **`test-equivalence.R` and its two fixtures: cause of the mismatch found.**
  The note under 0.1.2 calls it a drift of the environment. It is not. The
  fixtures `ref_sim_glm.rds` and `ref_sim_full.rds` were written on 2026-06-10
  from the reference engine as it was before the single-fit arms passed
  `cvQinit = FALSE` (the correction of 0.1.1). With that argument removed,
  0.1.3 reproduces `ref_sim_glm.rds` with difference zero in this environment;
  with it, no release since 0.1.1 can. The test is skipped unless
  `NOT_CRAN=true`, and then fails in 0.1.3 and here in the same five
  expectations, with identical values. The test and its fixtures are left as
  they are. The two calls are in the new fixture, which locks the values of
  0.1.3.
* **The NHANES developer gate of the same file also fails at 0.1.3, and here
  in the same way.** It runs only when `SVYTMLE_NHANES_DIR` is set. On the E3
  example both builds give, to four decimals, 0.0346 (Fully-Aware and
  Partially-Aware), 0.0732 (Non-Aware) and 0.0258 (Fully-Aware-CF), with
  standard errors 0.0259, 0.0301, 0.0154 and 0.0197. The locked table has
  0.0351, 0.0351, 0.0730 and 0.0423, and so does
  `inst/extdata/nhanes_five_arm_preview.csv`, which the NHANES vignettes
  quote. That the two builds agree is one more check that existing calls are
  unchanged. Why neither reproduces the locked table was not established:
  with `cvQinit = FALSE` removed, 0.1.3 gives 0.0308, 0.0691 and 0.0377, so
  the change of 0.1.1 is not the whole explanation. Nothing was changed on
  this account; it is recorded for whoever next revises the vignettes.
* The pkgdown site under `docs/` has not been rebuilt.

# svytmle 0.1.3

* **Scope, documentation and citations corrected; numerical behaviour is
  unchanged.** Defaults, clipping constants, dependencies and interfaces are
  those of 0.1.2. The only R code changes reword five diagnostic messages:
  the FPC warning now says only that a supplied FPC is ignored; the PPS and
  calibration errors no longer cite a paper section; the replicate-design
  error says that only `svytmle(..., variance = "replicate")` accepts
  replicate-weight designs and that `svyaipw()` needs a linearization
  design; and the minimum-covariate error no longer refers to a paper's
  analyses.
* **Scope.** The package description no longer says that PSU-level
  cross-fitting makes inference valid under any stratified, multistage or
  unequal-probability design. `?svytmle` now separates what is implemented
  from what is established. Results are available for the cross-fitted AIPW
  and pooled-targeting TMLE estimators under first-stage stratified simple
  random sampling of PSUs without replacement, exactly balanced folds and
  stated model and nuisance-rate conditions (Karim, 2026, arXiv:2610.36402).
  The package's automatic folds are only approximately balanced in general,
  and that paper's simulations used an independent implementation.
* **Implementation described as it is:** whole-PSU folds within strata, the
  automatic reduction of the fold count, within-stratum fold balance,
  default unweighted versus opt-in survey-weighted nuisance fits, truncation
  and clipping bounds, pooled targeting, the stratified ultimate-cluster
  variance without a first-stage finite-population correction, and Student-t
  intervals.
* **Citations.** The accompanying paper is cited as the arXiv preprint
  arXiv:2606.30918, not as a submitted manuscript, and references to a
  "published" or "validated" analysis now describe the equivalence checks
  against the preprint's reference implementation. `citation("svytmle")` also
  lists the package itself with its version. The separate methods paper is
  cited as arXiv:2610.36402.
* **NHANES vignettes** now quote the shipped single-imputation preview table
  (`inst/extdata/nhanes_five_arm_preview.csv`, unchanged) and attribute
  multiple-imputation results to the preprint. In E3 the preview's
  cross-fitted intervals just exclude zero, while the preprint's
  multiple-imputation intervals cover it; the vignette previously described
  every design-aware arm as null.
* **`svyaipw()` help** no longer inherits `svytmle()` text on replicate-weight
  designs, `variance = "replicate"` or targeting: it rejects replicate-weight
  designs and always reports the linearization SE.
* The application in the methods paper used svytmle 0.1.2 (commit
  `5534234`); its results remain tied to that build.

# svytmle 0.1.2

* **New opt-in `nuisance_weights = c("unweighted", "survey")`** for `svytmle()`,
  `svyaipw()` and `svytmle_mi()`.
  * **Default `"unweighted"` is unchanged.** It reproduces the previous release
    bit-for-bit, RNG stream included, on the nine fixture cases listed below,
    checked by `tests/testthat/test-nuisance-weights.R`.
  * **What `"survey"` does.** The cross-fitted arm's out-of-fold outcome and
    propensity fits (and the CV arm's full-sample fits) use the survey weights.
    Within each training fold they are rescaled by `m_h / m_train,h`, the
    stratum's PSU count over its PSUs in that fold, and normalised to mean 1.
    Use it when sampling may be informative given the covariates.
  * **What is unchanged.** Targeting, the influence-function reconstruction and
    the design variance are the same in both modes.
  * **Where the mode is recorded.** In the fitted object (`$nuisance_weights`),
    and in the printed header when `"survey"`.
* **Learners must honour the weights in survey mode.** SuperLearner passes
  weights to a learner only through `obsWeights`, and several stock wrappers
  ignore them, notably `SL.earth` from the default library. So
  `nuisance_weights = "survey"` now stops for known weight-ignoring wrappers,
  and warns for wrappers it cannot confirm.
  * **New exported `SL.earth.w`:** a weight-honouring drop-in for `SL.earth`.
    With equal weights it fits the same model.
  * **Default mode is untouched by this check.**
* **`variance_methods()` full-refit bootstrap** now refits in the fitted object's
  nuisance mode. Objects from before 0.1.2 refit as `"unweighted"`, as before.
* **Survey mode warns** when a domain leaves a stratum with no PSU in a
  cross-fit training fold.
* **The backward-compatibility fixture** (`ref_legacy_nuisance.rds`) was
  generated from a checkout of commit a1a4a30. It records results,
  diagnostics and the RNG state for nine cases:
  * all arms, the CV arm and the domain path;
  * both AIPW protocols;
  * `family = "gaussian"` and `variance = "replicate"`;
  * two sequential fits;
  * `svytmle_mi`.
* The pkgdown site under `docs/` has not been rebuilt for 0.1.2.
* **Known environment note.** In the development environment on 2026-09-24,
  `test-equivalence.R` ("SL.glm, all arms") no longer matches its 2026-06-11
  fixture, on the unmodified 0.1.1 source as well as the installed 0.1.1 build.
  tmle, SuperLearner, survey and R are at the recorded versions. The drift
  predates this release and is not caused by it.

# svytmle 0.1.1

* **Correctness fix — single-fit arms.** The Fully-Aware and Non-Aware single-fit
  arms now pass `cvQinit = FALSE` to `tmle()`. `tmle` >= 2.x defaults `cvQinit = TRUE`,
  which cross-validates the initial outcome model — so the "single-fit" arms were
  quietly cross-validating Q, understating their coverage collapse under aggressive
  learners. This aligns svytmle with the corrected paper engine.
* **EIF g-bounds.** `.eif_from_tmle()` now reconstructs the influence function with
  the fit's own g-bounds (`fit$g$bound`), replicating `tmle`'s internal bounding,
  instead of a fixed `1e-3` truncation. The primary cross-fitted (`arms = "cf"`) path
  is unaffected by either change.
* Refreshed the shipped NHANES five-arm preview
  (`inst/extdata/nhanes_five_arm_preview.csv`) to the corrected-engine values.

# svytmle 0.1.0.9000 (development)

Applied-coverage additions (target B + user-facing C-subset; the primary
`arms = "cf"` path stays bit-for-bit identical — verified by the equivalence
tests at tolerance 1e-12). See `packaging/svyplan.md` in the analysis repo.

* **`svytmle_mi()`** — multiple-imputation pooling of the primary estimator by
  Rubin's rules with the **Barnard-Rubin (1999) small-sample df** anchored on the
  survey design df (not `n - 1`). Takes a *list* of completed-data survey designs;
  reproduces the headline NHANES Table-2 path and matches `mice::pool()`.
* **`svyaipw()`** — a first-class survey-weighted AIPW *comparator* (single-fit +
  cross-fit), with the Equation-8 design SE (CI basis) and a survey JKn replicate
  SE (`se_jkn`). Byte-faithful port of the paper's AIPW benchmark. Not validated;
  the validated-equivalence claim stays scoped to `svytmle(arms = "cf")`.
* **`variance_methods()`** — variance-method benchmark (Web Table S35): compare
  the design-based linearization SE with the delete-one-PSU jackknife, BRR, Fay's
  BRR, and the Rao--Wu--Yue subbootstrap on the *same* fitted influence function,
  plus an optional full-refit cluster bootstrap (`B > 0`, needs the original
  design) that re-cross-fits every nuisance. Reports SE, SE-ratio, CI, and timing.
* **`benchmark_compute()`** — per-estimator compute benchmark (Web Table S36):
  time the wall-clock/CPU cost of the design-awareness arms, survey AIPW, the
  RR/OR delta post-processor, and a deployable Super Learner. Neither benchmark
  touches the estimation engine, so the equivalence claim is unaffected.
* **`riskratio()` / `oddsratio()`** — relative effects directly from a fit (wire
  `delta_rr_or()` over the stored per-arm components); `riskratio()` returns the
  ratio of means for a continuous outcome.
* **`family = "gaussian"`** is now reachable from `svytmle()` (and `svytmle_mi()`)
  for a bounded continuous outcome (mean difference) — an opt-in, **unvalidated**
  branch separate from the binary-RD primary path.
* **Replicate-weight variance** via `variance = "replicate"`: keeps the primary
  point estimate and per-unit influence function but takes the SE and t-df from a
  replicate-weight design (`as.svrepdesign(..., type = replicate_type)`, default
  JKn). A `survey::svrepdesign` is now accepted directly (forcing replicate
  variance with observation-level cross-fitting), unlocking BRFSS / NHIS-BRR /
  CCHS / ACS / DHS. Supports `arms` `"cf"`/`"fa"`; validated only on a
  linearization design.
* **Rubin-pooled relative effects under MI**: `riskratio()` / `oddsratio()` now
  have `svytmle_mi` methods that pool the per-imputation log-RR / log-OR (or
  log-ratio-of-means) across imputations on the log scale and exponentiate.
* **`tidy()` / `glance()`** (broom, via `generics`) and **`deff()`** (the
  clustering design effect + ICC of a fitted arm's influence function).
* **pkgdown site** (`_pkgdown.yml`, grouped reference) for GitHub Pages
  (`https://ehsanx.github.io/svytmle/`).
* **E4 example refreshed for the `RHD180` sentinel-recode fix** (the analysis
  repo's N1 fix, `777/999` not `7777/9999`): the shipped E4 preview row, the
  equivalence fixture, and the E4 vignette now carry the corrected numbers
  (primary CF 0.0057 -> 0.0141; MI CF -> 0.013). E1-E3 unchanged.
* **`confint(level = )`** now re-levels a fit without refitting (the design df is
  fixed); added **`as.data.frame()`** (named CI columns) and **`overlap()`**
  (propensity positivity / mass-at-floor diagnostic).
* `man/` regenerated (incl. `delta_rr_or.Rd`); `DESCRIPTION` `URL`/`BugReports`
  point at the package repo; `generics` added to Imports. `R CMD check` 0/0/0.
  _Remaining for CRAN: a real maintainer email._

# svytmle 0.1.0

* Initial package build around the primary five-arm survey-TMLE engine of
  Karim (2026, submitted): `svytmle()` takes a `survey::svydesign` plus an
  outcome/treatment/covariate specification and returns the population ATE
  with a design-based (Taylor linearization) SE and t-reference CI
  (df = #PSU - #strata).
* Defaults are the paper's primary cross-fitted estimator exactly:
  PSU-level cross-fitting with balanced (cyclic-size, randomized) fold
  allocation within strata,
  unweighted out-of-fold nuisance fits, [0.05, 0.95] truncation of the
  out-of-fold propensity, survey weights only at the targeting and variance
  steps, and the arm-specific two-parameter fluctuation (epsilon0, epsilon1)
  on (H0W, H1W) via the `tmle` engine with an unweighted EIF reconstruction.
* `arms = "all"` reproduces the paper's five-arm benchmark in the as-run
  order; equivalence with the reference implementation is verified by the
  tests in `tests/testthat/` and the scripts in `inst/equivalence/`.
* Ships the paper's simulation DGP (`make_population()`, `draw_sample()`).
* Tier-1 estimand feature: the engine now exposes the per-arm targeted means and
  influence functions (`diagnostics$arms`, additive and non-breaking -- the scalar
  ATE and its EIF are byte-identical), and the new exported `delta_rr_or()` turns
  them into design-based delta-method Wald intervals for the **risk ratio** and
  **odds ratio** (binary) or the **ratio of means** (continuous). `run_estimators()`
  gains a `family` argument (`"binomial"` default, `"gaussian"` for a bounded
  continuous outcome via the [0,1] device), threaded through every arm. Theory:
  the RR/OR + bounded-continuous corollary (paper Web Appendix A). _P5 TODO before
  CRAN: regenerate `man/` via `devtools::document()`, add `tidy()`/`broom`,
  `confint(level=)`, and the S3 wiring of `delta_rr_or()` into the `svytmle` object._
