# =====================================================================
# svytmle.R — the user-facing wrapper around the primary engine
#
# Translates a survey::svydesign + variable spec into the engine's data
# contract EXACTLY as the as-run NHANES driver did
# (survey-tmle2/Nhanes/R/03_run_estimators.R): recover the raw design
# columns, one-hot encode the domain covariates via model.matrix, attach
# the encoded columns NA-padded to the full frame, then call
# run_estimators() with nest = TRUE and the domain indicator. No random
# numbers are consumed between the caller's set.seed() and the engine.
# =====================================================================

# known SuperLearner wrapper -> backing package map (for friendly errors)
.learner_backing <- c(SL.earth = "earth", SL.glmnet = "glmnet", SL.gam = "gam",
                      SL.ranger = "ranger", SL.xgboost = "xgboost",
                      SL.nnet = "nnet", SL.rpart = "rpart",
                      SL.randomForest = "randomForest", SL.ksvm = "kernlab",
                      SL.svm = "e1071", SL.bartMachine = "bartMachine")

.check_learners <- function(learners) {
  if (!is.character(learners) || length(learners) < 1)
    stop("`learners` must be a character vector of SuperLearner wrapper names.",
         call. = FALSE)
  need <- unique(.learner_backing[learners])
  need <- need[!is.na(need)]
  if (length(need)) {
    have <- vapply(need, requireNamespace, logical(1), quietly = TRUE)
    if (any(!have))
      stop("the requested learner library needs package(s) ",
           paste(sQuote(need[!have]), collapse = ", "),
           " -- install them, or pass a different `learners` library ",
           "(e.g. learners = \"SL.glm\").", call. = FALSE)
  }
  invisible(TRUE)
}

# ---------------------------------------------------------------------------
# .prepare_engine_input(): shared design->engine-frame translation used by both
# svytmle() and svyaipw(). Recovers the raw design columns, validates the spec,
# routes nested-id / domain analyses, coerces the outcome (family-aware) and
# treatment to the engine's contract, and one-hot encodes the covariates EXACTLY
# as the reference NHANES driver did. Consumes NO random numbers (the contract:
# nothing between the caller's set.seed() and the engine). Extracted verbatim
# from svytmle()'s former body (the primary cf path is unchanged; guarded by
# the equivalence tests) with the single addition of the gaussian outcome branch.
# ---------------------------------------------------------------------------
.prepare_engine_input <- function(design, outcome, treatment, covariates,
                                  subset = NULL, family = "binomial",
                                  allow_replicate = FALSE) {
  is_rep <- inherits(design, "svyrep.design")
  .check_design(design, allow_replicate = allow_replicate)
  vars <- design$variables
  n_full <- nrow(vars)
  # A replicate-weight design carries no PSU/strata for the engine's PSU-level
  # cross-fitting: use the full-sample weights and an observation-level fold
  # structure (strata = 1, each row its own "PSU" -> random V-fold cross-fitting,
  # the i.i.d. DML default). The design is still captured through its replicate
  # weights at the variance step (.se_replicate). For a linearization design the
  # primary PSU-level structure is recovered as usual.
  ext  <- if (is_rep)
    list(strata = rep(1L, n_full), cluster = seq_len(n_full),
         weight = as.numeric(stats::weights(design, type = "sampling")),
         source = "svrep")
  else .design_extract(design)

  if (inherits(covariates, "formula")) covariates <- all.vars(covariates)
  if (!is.character(covariates) || length(covariates) < 1)
    stop("`covariates` must be a character vector of column names or a ",
         "one-sided formula.", call. = FALSE)
  for (nm in c(outcome, treatment, covariates))
    if (!nm %in% names(vars))
      stop("column '", nm, "' not found in the design variables.", call. = FALSE)
  if (outcome %in% covariates || treatment %in% covariates)
    stop("`covariates` must not contain the outcome or treatment column.",
         call. = FALSE)
  if (identical(outcome, treatment))
    stop("`outcome` and `treatment` must be different columns.", call. = FALSE)
  if (anyDuplicated(covariates))
    stop("`covariates` contains duplicated name(s): ",
         paste(sQuote(unique(covariates[duplicated(covariates)])), collapse = ", "),
         call. = FALSE)

  # every stratum must contribute >= 2 first-stage PSUs (the design df and the
  # linearization variance need them; survey would otherwise error only after
  # the expensive nuisance fits, or silently under options(survey.lonely.psu=))
  psu_key <- unique(data.frame(s = ext$strata, c = ext$cluster,
                               stringsAsFactors = FALSE))
  per_str <- table(psu_key$s)
  if (any(per_str < 2L))
    stop("stratum/strata ", paste(sQuote(names(per_str)[per_str < 2L]),
                                  collapse = ", "),
         " contribute only one PSU; the primary design-based variance needs ",
         ">= 2 PSUs per stratum. Collapse such strata before building the ",
         "svydesign.", call. = FALSE)

  inpop <- .resolve_subset(subset, vars)
  # nested (repeating-across-strata) PSU ids cannot ride the engine's
  # whole-sample path; route them through the domain path with an all-TRUE
  # indicator -- numerically identical for the fa/pa/na/cf arms.
  if (is.null(inpop) && anyDuplicated(psu_key$c))
    inpop <- rep(TRUE, n_full)
  rows  <- if (is.null(inpop)) seq_len(n_full) else which(inpop)

  Yv <- if (identical(family, "gaussian"))
          .num_outcome(vars[[outcome]], outcome, rows)
        else .binary01(vars[[outcome]], outcome, rows)
  Av <- .binary01(vars[[treatment]], treatment, rows)

  # ---- assemble the engine frame exactly as the reference NHANES driver ----
  obs <- vars
  covdf <- droplevels(obs[rows, covariates, drop = FALSE])
  if (anyNA(covdf)) {
    bad <- names(covdf)[vapply(covdf, anyNA, logical(1))]
    stop("covariate(s) ", paste(sQuote(bad), collapse = ", "), " have missing ",
         "values on the analytic domain. svytmle() does not impute; impute ",
         "first (see the NHANES vignettes for a multiple-imputation workflow).",
         call. = FALSE)
  }
  mm <- model.matrix(~ ., data = covdf)[, -1, drop = FALSE]
  if (ncol(mm) < 2)
    stop("`covariates` encode to ", ncol(mm), " design-matrix column(s); the ",
         "engine needs at least two. Add covariates.", call. = FALSE)
  stopifnot(nrow(mm) == length(rows))
  wnames <- make.names(colnames(mm), unique = TRUE); colnames(mm) <- wnames
  clash <- intersect(wnames, c("Y", "A", "strata", "cluster", "weight"))
  if (length(clash))
    stop("encoded covariate name(s) ", paste(sQuote(clash), collapse = ", "),
         " collide with the engine's reserved columns; rename the covariate(s).",
         call. = FALSE)
  for (j in seq_along(wnames)) {
    obs[[wnames[j]]] <- NA_real_
    obs[[wnames[j]]][rows] <- mm[, j]
  }
  obs$Y <- Yv
  obs$A <- Av
  obs$strata  <- ext$strata
  obs$cluster <- ext$cluster
  obs$weight  <- ext$weight

  list(ext = ext, inpop = inpop, rows = rows, obs = obs, wnames = wnames,
       n_full = n_full, covariates = covariates,
       covdf = covdf)   # the analysed rows' covariates before encoding (for level counts)
}

# ---------------------------------------------------------------------------
# .check_cf_options(): validate the options added in 0.1.3.9000. Consumes no
# random numbers. `need_cf` says whether the cross-fitted arm is among the arms.
# ---------------------------------------------------------------------------
.check_cf_options <- function(strict_folds, folds, rare_level_min, has_cf,
                              flags = list(), fold_rule = "psu_within_strata") {
  for (nm in c("strict_folds", names(flags))) {
    val <- if (nm == "strict_folds") strict_folds else flags[[nm]]
    if (!is.logical(val) || length(val) != 1L || is.na(val))
      stop("`", nm, "` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(rare_level_min) || length(rare_level_min) != 1L || is.na(rare_level_min) ||
      rare_level_min < 0)
    stop("`rare_level_min` must be a single number, 0 or larger (0 gives no warning).", call. = FALSE)
  used <- c(strict_folds = strict_folds, folds = !is.null(folds),
            fold_rule = !identical(fold_rule, "psu_within_strata"),
            vapply(flags, isTRUE, logical(1)))
  if (!has_cf && any(used))
    stop("`", paste(names(used)[used], collapse = "`, `"), "` concern(s) the cross-fitted arm; ",
         "include \"cf\" in `arms`.", call. = FALSE)
  invisible(TRUE)
}

#' Survey-weighted cross-fitted TMLE for the population ATE
#'
#' Estimates the population average treatment effect (risk difference) from
#' complex survey data. Nuisance models are cross-fitted on folds of whole
#' first-stage sampling units (PSUs) within strata, targeting is one pooled
#' survey-weighted step, and the standard error is the stratified
#' ultimate-cluster linearization variance. The default `arms = "cf"` is the
#' recommended cross-fitted estimator; `arms = "all"` adds four
#' design-awareness comparison arms.
#'
#' @details
#' The primary estimator (`"cf"`, *Fully-Aware-CF*) is:
#'
#' * **PSU-level cross-fitting.** Folds are whole PSUs within strata (a PSU is
#'   identified by its stratum and PSU id). The requested number of folds
#'   `cf_folds` is reduced to the smallest number of analysed PSUs in any
#'   stratum, but not below 2; the number used, `V`, is reported as
#'   `diagnostics$cf_V_eff`. When every stratum has at least 2 analysed PSUs,
#'   every training fold therefore contains PSUs from every stratum. Within
#'   each stratum the fold labels `rep_len(1:V, m_h)` are randomly permuted
#'   over the stratum's `m_h` PSUs: a stratum's folds are exactly balanced when
#'   `V` divides `m_h`, and otherwise differ in size by at most one PSU.
#'   Because each stratum's extra PSUs go to the lowest-numbered folds,
#'   whole-sample fold sizes can differ by more than one PSU (by up to the
#'   number of strata whose PSU count is not a multiple of `V`). With 2 PSUs
#'   per stratum this is leave-one-PSU-per-stratum-out. Every stratum of the
#'   full design must contribute at least 2 PSUs; in a domain analysis a
#'   stratum with a single domain PSU is absent from one training fold, which
#'   `nuisance_weights = "survey"` warns about. This is the default,
#'   `fold_rule = "psu_within_strata"`. With `fold_rule = "whole_strata"` the
#'   fold labels are permuted over the strata instead, and both PSUs of a
#'   stratum share a fold. `strict_folds = TRUE` replaces the silent reduction
#'   of `cf_folds` by an error. The fold of every analysed PSU is returned in
#'   `$folds`, and a saved assignment can be supplied through `folds`.
#' * **Nuisance fits.** By default (`nuisance_weights = "unweighted"`) the
#'   outcome regression and the propensity score are fit on the training folds
#'   without survey weights and predicted on the held-out fold. This assumes
#'   sampling is ignorable given the covariates (S independent of (A, Y) given
#'   the covariates) and avoids weighted-fit separation. When sampling may be
#'   informative given the covariates (for example stage-2 selection
#'   probabilities that depend on facility caseload), set
#'   `nuisance_weights = "survey"`: the fold-specific fits then use the survey
#'   weights, rescaled within each training fold by `m_h / m_train,h` (the
#'   stratum's PSU count over its PSUs in the training fold) and normalised to
#'   mean 1, so that each training fold is reweighted to the population.
#'   Every learner must use SuperLearner's `obsWeights`: survey mode refuses
#'   wrappers that ignore them (e.g. `SL.earth`; use [SL.earth.w]).
#'   Targeting, the influence function and the design variance are the same
#'   in both modes. When whole strata are held out
#'   (`fold_rule = "whole_strata"`), every training stratum is complete, the
#'   factor `m_h / m_train,h` is 1, and the training weights are the survey
#'   weights divided by their mean over the training rows. Nothing is done to
#'   make the training strata stand for the strata that are held out: they
#'   contribute no row, and no warning is given for their absence. The fits
#'   then estimate the regressions of the training strata pooled with their
#'   weights.
#' * **Truncation and clipping.** Out-of-fold propensity predictions are
#'   truncated to `[g_bound, 1 - g_bound]` (default `[0.05, 0.95]`), and for a
#'   binary outcome the out-of-fold outcome predictions are clipped to
#'   `[0.001, 0.999]` before targeting. (The `"cv"` comparison arm's
#'   full-sample predictions receive the same truncation and clipping; the
#'   single-fit arms use the `tmle` engine's internal bounds.)
#' * **Pooled weighted targeting.** The out-of-fold predictions of all folds
#'   enter one call to [tmle::tmle()]: a single arm-specific two-parameter
#'   logistic fluctuation (epsilon0, epsilon1) on the clever covariates (H0W,
#'   H1W), common to all folds, with the survey weights as observation
#'   weights. In the default mode survey weights enter only at this step and
#'   at the variance step. The settings of that call that earlier versions
#'   left to the defaults of `tmle` are passed explicitly, with the values
#'   `tmle` 2.1.1 uses by itself, and are returned in `$tmle_settings`:
#'   `fluctuation = "logistic"`, `target.gwt = FALSE`, the internal lower
#'   bound `gbound = 5 / sqrt(n) / log(n)` for the two denominators, the
#'   internal bound `alpha = 0.9995` for the initial outcome fit,
#'   `automate = FALSE`, `B = 1`, `prescreenW.g = TRUE` and `evalATT = TRUE`.
#'   After the truncation and clipping above, the two internal bounds are
#'   inactive for a binary outcome when `n` exceeds about 300 at
#'   `g_bound = 0.05`; `$cf_diagnostics$tmle_gbound_active` says whether the
#'   internal bound acted. The last two settings concern work inside `tmle()`
#'   that does not enter the estimate (a covariate-prescreening lasso, and
#'   side results for the treated and the untreated) but can consume random
#'   numbers, so they are kept at their earlier values. The targeted fit is
#'   not clipped after the targeting step. `$targeting` returns the
#'   fluctuation and, for each exposure group, the weighted score at zero and
#'   the information.
#' * **Variance and intervals.** The per-unit influence function is
#'   reconstructed unweighted from the targeted `Qstar` and `g1W` (feeding the
#'   weight-incorporated `IC.ATE` to `svymean` would weight it twice). Its
#'   variance is the stratified ultimate-cluster linearization variance,
#'   computed by `survey::svymean()` on the PSU/strata design without a
#'   first-stage finite-population correction (an FPC in `design` is ignored,
#'   with a warning). Confidence intervals use a Student-t reference with the
#'   design degrees of freedom (number of PSUs minus number of strata).
#' * **Domain (sub-population) analyses.** With `subset`, nuisances and
#'   targeting are fit on the domain, while the variance is computed on the
#'   FULL design then subset (subset the design, not the data), so PSUs
#'   partially intersecting the domain contribute correctly.
#'
#' The comparison arms complete a five-arm design-awareness comparison:
#' *Fully-Aware* (`"fa"`; single weighted SuperLearner fit + weighted
#' targeting, clustered design SE), *Partially-Aware* (`"pa"`; same point
#' estimate, weighted SE ignoring clustering), *Non-Aware* (`"na"`;
#' unweighted TMLE, iid SE), and *Fully-Aware-CV* (`"cv"`; internal
#' cross-validation instead of cross-fitting; needs at least two learners).
#' On domain analyses the CV arm fits its nuisances unweighted, like the
#' primary arm (in the default mode; with `nuisance_weights = "survey"` both
#' are survey-weighted) -- but on a whole-sample analysis of a design with
#' globally unique PSU ids, the CV arm uses WEIGHTED nuisances as a
#' simulation foil: it is a deliberately handicapped
#' comparator there, not a recommended estimator. The CV arm's internal CV
#' asks `surveyCV::folds.svy` for PSU-id-clustered folds; when the PSU id
#' variable has fewer distinct values than `inner_cv_folds` (as with NHANES
#' `SDMVPSU`, coded 1--3 within stratum), it falls back to SuperLearner's
#' default row-level CV.
#' Whole-sample analyses of designs whose PSU ids repeat across strata are
#' routed through the domain machinery (with an all-`TRUE` domain), which
#' carries the nesting information; the primary arm is numerically
#' unaffected, and the CV arm then uses its real-data (unweighted)
#' convention.
#'
#' **Data and designs.** Binary outcome and binary treatment, coded 0/1
#' (logical is accepted; for a two-level factor the SECOND level is coded 1,
#' with a message -- relevel first if your exposure level is not the second);
#' `family = "gaussian"` allows a bounded continuous outcome. Designs declared
#' as PPS without replacement and calibrated or post-stratified designs are
#' rejected.
#'
#' **Theory and scope.** The function accepts more designs and options than
#' current theory covers, and accepting an input does not establish valid
#' inference for it. A separate methods paper (Karim, 2026, arXiv:2610.36402;
#' see References) gives sufficient conditions under which the cross-fitted
#' AIPW estimator, and a pooled-targeting TMLE variant, are asymptotically
#' normal under the joint model--design law (population generation and
#' sampling) about a finite-population contrast: the census average of the
#' AIPW estimating function at the true nuisance functions. The conditions
#' include stratified simple random
#' sampling of PSUs without replacement at the first stage (the second stage
#' may use unequal probabilities), a fixed number of whole-PSU folds with
#' exactly equal within-stratum shares, a model for how the population's
#' clusters are generated, convergence-rate conditions on the nuisance
#' estimators, targeting conditions and further regularity conditions. Under
#' them the ultimate-cluster variance estimator is consistent for a
#' with-replacement variance that is at least the without-replacement design
#' variance. The result is asymptotic; it does not establish the finite-sample
#' accuracy of the Student-t or any other interval. The automatic folds
#' described above are exactly balanced only when `V` divides every stratum's
#' PSU count, so in general they are outside that exact-balance result. The
#' paper's simulations used an independent implementation and do not test
#' this package's functions. Unequal-probability selection of PSUs within
#' strata, replicate-weight designs and variance, domain analyses, multiple
#' imputation, relative effects, continuous outcomes and the comparison arms
#' are implemented but are not covered by that result; this neither
#' establishes nor rules out their validity.
#'
#' **Designs that draw one PSU per stratum (draft theory, unpublished).** The
#' result above needs every stratum in every training fold. Designs such as
#' NHANES draw one PSU from each design stratum, and their public files release
#' variance strata that hold two pseudo-PSUs each, so cross-fitting by PSU holds
#' out whole design strata. A separate result for that case is in preparation.
#' It has written proofs, which have been examined by model-based reviews only;
#' no human specialist has reviewed it and it is not published. It treats the
#' cross-fitted AIPW estimator, and the TMLE with one targeting step pooled over
#' the folds, when whole *blocks* are held out and the variance is estimated
#' from fixed *pairs* of blocks. A block is a design stratum from which one PSU
#' is drawn, or a PSU taken with certainty. In the design object passed to this
#' function a PSU plays the part of a block and a stratum the part of a pair, so
#' every stratum must hold exactly two PSUs. The computation that the draft is
#' about is this configuration, and no other:
#'
#' * `arms = "cf"` (with `aipw = TRUE` for the AIPW estimate from the same
#'   fits), a binary outcome and `variance = "linearization"`;
#' * a number of folds fixed in advance, with `strict_folds = TRUE`, and one of
#'   two fold rules: rule (S), `fold_rule = "psu_within_strata"` with
#'   `cf_folds = 2`, which puts one PSU of every stratum in each fold; or rule
#'   (W), `fold_rule = "whole_strata"` with a `cf_folds` that divides the number
#'   of strata, which keeps the two PSUs of a stratum together;
#' * nuisance fits on the training folds only. Either setting of
#'   `nuisance_weights` is allowed. The setting decides which regressions the
#'   fits estimate, which bears on an assumption and not on the computation;
#' * propensities truncated at `g_bound` and outcome fits clipped at 0.001
#'   before one pooled targeting step, and no clipping after it;
#' * the variance on the full design, also for a subpopulation selected with
#'   `subset`. An empty sampled PSU contributes zero. To verify its fold, supply the
#'   assignment for all design PSUs. The domain result conditions on positive *population*
#'   counts in the true blocks. Those counts are unobserved. Design degrees of freedom
#'   use PSUs with analysed rows, so an empty unit can reduce the reported degrees of freedom.
#'
#' For a standardized association, use
#' `print(fit, estimand_label = "standardized prevalence difference")`.
#' This changes the printed heading only. For two folds, the RMS values in
#' `fold_disagreement` equal half the corresponding between-fit distances.
#'
#' The `scope` element of a fit says whether a call was of this kind
#' (`scope$covered`) and, if not, why not (`scope$why_not`). It describes the
#' computation. It cannot say whether the assumptions of the draft hold. For
#' public NHANES files several of them are open: the released weights are
#' adjusted and are not known inclusion weights; pseudo-PSUs are masked and are
#' not documented to be whole blocks; positivity at the truncation level and the
#' convergence of the fits concern quantities that are not observed. The draft
#' is asymptotic in the number of blocks and gives no finite-sample guarantee at
#' 30 pairs. What its interval is about is not the finite-population average
#' treatment effect. It is the population mean of the estimating function at
#' the pooled regressions or, under a further lemma for fixed blocks with two
#' whole independent blocks in every pair, the covariate-standardized
#' difference under the law that generated the population. A causal reading
#' needs identification assumptions that the draft does not make. Everything
#' else this function accepts is kept as software and is not covered by the
#' draft: other numbers of folds and the silent reduction of `cf_folds`, strata
#' with other than two PSUs, the comparison arms, continuous outcomes,
#' replicate-weight variance, multiple imputation and relative effects.
#'
#' A call in that configuration, for a design `des` with two PSUs in every
#' stratum:
#'
#' ```r
#' set.seed(20261123)
#' fit <- svytmle(des, outcome = "y", treatment = "a", covariates = covs,
#'                subset = ~ in_population,
#'                learners = c("SL.glm", "SL.gam", "SL.glmnet"), arms = "cf",
#'                cf_folds = 2, g_bound = 0.05, level = 0.95,
#'                nuisance_weights = "survey",
#'                fold_rule = "psu_within_strata", strict_folds = TRUE,
#'                aipw = TRUE, return_oof = TRUE)
#' fit$scope$covered    # TRUE, or see fit$scope$why_not
#' fit$folds            # save with the result
#' ```
#'
#' **Relation to the arXiv preprint.** The engine is a port of the reference
#' implementation accompanying Karim (2026). Scripts in
#' `system.file("equivalence", package = "svytmle")` compare the two at fixed
#' seeds; such comparisons check the port, not the estimator's statistical
#' properties.
#'
#' **Reproducibility.** All randomness (fold assignment, SuperLearner
#' cross-validation) comes from R's RNG: call `set.seed()` before
#' `svytmle()`. No random numbers are consumed between your `set.seed()`
#' and the engine, and `arms = "all"` runs the arms in a fixed order, so a fit
#' is reproducible given the same seed, data, and package versions. The
#' versions of `svytmle`, `tmle`, `SuperLearner`, `survey` and R that computed
#' a fit are returned in `$versions`. The options added in version 0.1.3.9000
#' (`fold_rule`, `strict_folds`, `folds`, `aipw`, `return_oof`,
#' `fold_disagreement`, `rare_level_min`) leave a call that does not use them
#' exactly as it was in 0.1.3: same folds, same estimates, same state of the
#' random-number generator afterwards. `aipw`, `return_oof` and
#' `rare_level_min` use no random numbers at all.
#'
#' @param design a survey design object from [survey::svydesign()] (the FULL
#'   design -- select analytic domains with `subset`, do not pass a
#'   `subset()`-ed design). PPS and calibrated/post-stratified designs are
#'   rejected. A replicate-weight design ([survey::svrepdesign()]) is accepted
#'   and forces `variance = "replicate"`; because it carries no PSU/strata, its
#'   cross-fitting falls back to observation-level folds (each row its own
#'   unit).
#' @param outcome name of the binary (0/1) outcome column in the design's
#'   variables.
#' @param treatment name of the binary (0/1) treatment column.
#' @param covariates character vector (or one-sided formula) of adjustment
#'   covariate columns. Factors are one-hot encoded; covariates must be
#'   complete on the analytic domain (impute first -- see the vignettes).
#' @param learners SuperLearner library for the nuisance fits. The default
#'   `c("SL.glm", "SL.earth", "SL.glmnet")` requires the `earth` and `glmnet`
#'   packages.
#' @param subset optional analytic-domain selector: a one-sided formula over
#'   the design variables (e.g. `~ age >= 20`) or a full-length logical
#'   vector. Default `NULL` analyses the whole sample.
#' @param arms `"cf"` (default, the recommended estimator), `"all"` (the
#'   five design-awareness arms, in a fixed run order), or a
#'   character subset of `c("fa", "pa", "na", "cv", "cf")`.
#' @param cf_folds requested number of cross-fitting folds (default 5),
#'   reduced to the smallest number of analysed PSUs in any stratum, but not
#'   below 2 (see Details).
#' @param inner_cv_folds folds for the `"cv"` comparison arm's internal CV.
#' @param family outcome family: `"binomial"` (default, the primary binary
#'   risk-difference estimator) or `"gaussian"` for a bounded continuous
#'   outcome (mean difference). The gaussian branch is a separate, opt-in
#'   estimator: the outcome is rescaled to `[0, 1]` for the logistic
#'   fluctuation, the treatment model stays binomial, and the Q-side clipping
#'   is skipped.
#' @param variance variance estimator: `"linearization"` (default, the primary
#'   design-based Taylor SE) or `"replicate"`, which keeps the same point
#'   estimate and per-unit influence function but takes the SE (and the
#'   t-reference df) from a replicate-weight design. `"replicate"` supports
#'   `arms` `"cf"` and/or `"fa"` only (the foil arms are linearization
#'   comparisons), and unlocks designs that ship replicate weights (BRFSS,
#'   NHIS-BRR, CCHS, ACS, DHS). With a replicate-weight `design` the folds are
#'   observation-level; see `design`.
#' @param replicate_type replicate scheme passed to [survey::as.svrepdesign()]
#'   when `variance = "replicate"` and `design` is a linearization design
#'   (default `"JKn"`, the stratified delete-one-PSU jackknife). Ignored when
#'   `design` already carries replicate weights.
#' @param g_bound truncation bound for the propensity predictions supplied
#'   to targeting by the `"cf"` (out-of-fold) and `"cv"` (full-sample) arms
#'   (default 0.05, i.e. truncation to `[0.05, 0.95]`).
#' @param level confidence level (default 0.95) for the t reference (design
#'   df). `confint()` can re-level a fitted object without refitting (the df
#'   does not depend on the level).
#' @param nuisance_weights `"unweighted"` (default; assumes sampling is
#'   ignorable given `covariates`) or `"survey"`
#'   (opt-in): the cross-fitted arm's out-of-fold nuisance fits, and the `"cv"`
#'   arm's full-sample fits, use normalised survey weights, with the
#'   training-fold PSU-selection correction for the cross-fitted arm. Every
#'   learner must honour SuperLearner's `obsWeights`: survey mode stops for
#'   wrappers known to ignore them (`SL.earth` among them; use
#'   `"SL.earth.w"`) and warns for wrappers it cannot confirm. The single-fit
#'   `"fa"`/`"pa"` arms pass the survey weights to SuperLearner in both modes
#'   (a learner that ignores `obsWeights` stays unweighted there too), and the
#'   `"na"` foil stays unweighted. The mode is recorded in the fitted object.
#' @param fold_rule how whole PSUs are assigned to the folds of the `"cf"` arm.
#'   `"psu_within_strata"` (default, the rule of every earlier version): the
#'   fold labels are randomly permuted over the PSUs of each stratum,
#'   independently across strata. `"whole_strata"`: the fold labels
#'   `rep_len(1:V, S)` are randomly permuted over the `S` strata and every PSU
#'   takes the fold of its stratum, so the PSUs of a stratum are never divided
#'   between training and held-out data; `cf_folds` is reduced to `S` if it
#'   exceeds it.
#' @param strict_folds `FALSE` (default) keeps the silent reduction of
#'   `cf_folds` described in Details. `TRUE` stops with an error when the
#'   requested number of folds cannot be honoured: under `"psu_within_strata"`
#'   when some stratum has fewer analysed PSUs than `cf_folds`; under
#'   `"whole_strata"` when `cf_folds` exceeds the number of strata or does not
#'   divide it; and for supplied `folds` when they do not form `cf_folds`
#'   folds.
#' @param folds an optional saved fold assignment to use instead of a new
#'   draw: the `folds` element of an earlier fit (a data frame with columns
#'   `stratum`, `psu` and `fold`), or the fit itself. PSUs are matched on the
#'   (stratum, PSU) pair, and every analysed PSU must be listed. The supplied
#'   folds replace the partition and nothing else: the random numbers that a
#'   fold draw would have used are still consumed, so under the same seed a
#'   call with the folds returned by an earlier, otherwise identical call
#'   reproduces that call exactly.
#' @param aipw `TRUE` adds a row `AIPW-CF` to `results`: the cross-fitted AIPW
#'   estimate computed from the same folds and the same out-of-fold fits as
#'   the cross-fitted TMLE, truncated and clipped alike, with the same variance
#'   estimator and degrees of freedom. It needs the `"cf"` arm, a binary
#'   outcome and `variance = "linearization"`. It uses no random numbers, so
#'   the TMLE row and the state of the random-number generator after the call
#'   are those of the same call without it. ([svyaipw()] fits its single-fit
#'   protocol before it draws folds, so under one seed it shares neither folds
#'   nor fits with `svytmle()`.)
#' @param return_oof `TRUE` returns the out-of-fold fitted values in `$oof`
#'   (see Value).
#' @param fold_disagreement `TRUE` returns `$fold_disagreement` (see Value). It
#'   predicts from every fold's fit at all analysed rows, after the estimates
#'   are complete.
#' @param return_learner_weights If TRUE, return `$learner_weights`, one row per outer fold,
#'   regression (outcome or propensity), and SuperLearner candidate, including zero weights.
#'   These ensemble coefficients come from the original fits and require no refitting.
#' @param rare_level_min a count; the default 0 gives no warning. When
#'   positive, a warning is given if a level of a categorical covariate has
#'   fewer than this many persons in the training data of a fold. The counts
#'   are returned in `$level_counts` whatever the value.
#'
#' @return An object of class `svytmle`: a list whose main element
#'   `results` is a data frame with one row per arm (`method`, the ATE `b`,
#'   design-based `se`, design `df`, and `lcl`/`ucl` from the t reference).
#'   `coef()`, `confint()`, `print()` and `summary()` methods report the
#'   primary cross-fitted arm as the primary estimate when present
#'   (`confint(fit, parm = "cf")` accepts the arm codes or the method
#'   labels). Diagnostics (targeting epsilon magnitudes, propensity ranges,
#'   effective V) are in `$diagnostics`; the per-arm targeted means and
#'   influence functions needed for relative effects are in
#'   `$arm_components` (see [riskratio()] / [oddsratio()]).
#'
#'   Since version 0.1.3.9000 the object has further elements; those above are
#'   as they were. They are `NULL` when the `"cf"` arm did not run.
#'
#'   * `folds`: the fold of every analysed PSU, a data frame with `stratum`,
#'     `psu`, `fold` and the number `n` of analysed persons. It can be passed
#'     back through the `folds` argument.
#'   * `cf_diagnostics`: a list with the number of folds requested and used,
#'     the fold rule and the shape of the realized folds, the share of raw
#'     out-of-fold propensities outside `[g_bound, 1 - g_bound]`
#'     (`g_raw_outside`, with `g_raw_below`, `g_raw_above`, a weighted share
#'     and the raw range), the share of persons with a raw outcome prediction
#'     outside the clipping bounds, `tmle`'s internal bound and whether it
#'     acted, and the smallest count of a categorical level in a training fold.
#'   * `targeting`: the fluctuation `epsilon` and, for each exposure group
#'     (`a0`, `a1`), the weighted score at zero (`score0`), the information,
#'     the score at the fluctuation, `solved` (that score is at most `1e-8` in
#'     absolute value) and `within_truncation` (the fluctuation is at most
#'     `g_bound` in absolute value). With `g_a` the truncated propensity of
#'     group `a` and `Q_a` the clipped outcome fit, both out of fold, and `N`
#'     the sum of the weights, `score0` is `sum(w * 1(A == a) * (Y - Q_a) /
#'     g_a) / N` and the information is `sum(w * 1(A == a) * Q_a * (1 - Q_a) /
#'     g_a^2) / N`. If a targeting equation has a zero within the truncation
#'     level, the fluctuation is at most `e` times `|score0|` over the
#'     information (`bound`) in every sample. These describe a sample; they
#'     establish no condition. For `family = "gaussian"` only the fluctuation
#'     is returned.
#'   * `tmle_settings`, `versions`: the settings passed to `tmle()` and the
#'     versions of the packages that computed the fit.
#'   * `oof` (with `return_oof = TRUE`): one row per analysed person with its
#'     row in the design, stratum, PSU, fold, weight, exposure and outcome; the
#'     raw out-of-fold fits (`Q1_raw`, `Q0_raw`, `g_raw`); the clipped and
#'     truncated fits that both estimators use (`Q1`, `Q0`, `g`); and the
#'     targeted fit (`Q1_star`, `Q0_star`).
#'   * `fold_disagreement` (with `fold_disagreement = TRUE`): for each fold,
#'     the weighted root mean square, over the analysed rows, of the difference
#'     between that fold's fitted functions and their mean over the folds, for
#'     the outcome fit of each group, for `1 / g` and for `1 / (1 - g)`, with
#'     `norm` the root of the sum of their squares, and `rms_g` for the
#'     propensity itself. Each row is a training row of all fits but one, so
#'     this describes the sample and bounds nothing. With `return_oof = TRUE`
#'     the fitted values of every fold's fit at all rows are in `fold_fits`.
#'   * `level_counts`: for every level of every categorical covariate and
#'     every fold, the number of persons with that level in the training data
#'     of the fold, in all and by exposure group.
#'   * `scope`: whether the computation is the one that the draft theory for
#'     designs with one PSU per stratum is about (`covered`), the fold rule the
#'     realized folds follow (`rule`: `"S"`, `"W"` or `NA`), the reasons when
#'     it is not covered (`why_not`), and notes on the sample. See Details.
#'
#' @references Karim, M. E. (2026). Cross-Fitted Survey-Weighted TMLE with
#'   Design-Based Variance for Causal Machine Learning. arXiv:2606.30918.
#'   <https://arxiv.org/abs/2606.30918>
#'
#'   Karim, M. E. (2026). Finite-population inference for cross-fitted
#'   estimators of treatment contrasts in stratified multistage surveys.
#'   arXiv:2610.36402. <https://arxiv.org/abs/2610.36402>
#'
#' @seealso [svytmle_mi()] for multiple-imputation (Rubin) pooling;
#'   [svyaipw()] for the AIPW comparator; [riskratio()] / [oddsratio()] for
#'   relative effects from a fit; [make_population()] and [draw_sample()] for
#'   the simulation DGP; the package vignettes for the NHANES analyses.
#'
#' @export
#' @examples
#' \donttest{
#' pop <- make_population("standard", "simple", truth_M = 1e4L)
#' obs <- draw_sample(pop, sample_seed = 7L)
#' des <- survey::svydesign(ids = ~cluster, strata = ~strata,
#'                          weights = ~weight, data = obs)
#' set.seed(1)
#' fit <- svytmle(des, outcome = "Y", treatment = "A",
#'                covariates = c("L1", "L2", "L3", "L4"),
#'                learners = "SL.glm")   # single-learner library for speed
#' fit
#' }
svytmle <- function(design, outcome, treatment, covariates,
                    learners = c("SL.glm", "SL.earth", "SL.glmnet"),
                    subset = NULL,
                    arms = "cf",
                    family = c("binomial", "gaussian"),
                    variance = c("linearization", "replicate"),
                    replicate_type = "JKn",
                    cf_folds = 5L,
                    inner_cv_folds = 5L,
                    g_bound = 0.05,
                    level = 0.95,
                    nuisance_weights = c("unweighted", "survey"),
                    fold_rule = c("psu_within_strata", "whole_strata"),
                    strict_folds = FALSE,
                    folds = NULL,
                    aipw = FALSE,
                    return_oof = FALSE,
                    fold_disagreement = FALSE,
                    rare_level_min = 0, return_learner_weights = FALSE) {
  family   <- match.arg(family)
  variance <- match.arg(variance)
  nuisance_weights <- match.arg(nuisance_weights)
  fold_rule <- match.arg(fold_rule)
  # a replicate-weight design can only yield a replicate variance
  if (inherits(design, "svyrep.design")) variance <- "replicate"
  if (!is.numeric(level) || length(level) != 1 || level <= 0 || level >= 1)
    stop("`level` must be a single number in (0, 1).", call. = FALSE)
  if (!is.numeric(g_bound) || length(g_bound) != 1 || g_bound <= 0 || g_bound >= 0.5)
    stop("`g_bound` must be a single number in (0, 0.5).", call. = FALSE)

  eng_arms <- if (identical(arms, "all")) c("fa", "pa", "na", "cv", "cf")
              else match.arg(arms, c("fa", "pa", "na", "cv", "cf"),
                             several.ok = TRUE)
  if (variance == "replicate") {
    bad <- setdiff(eng_arms, c("fa", "cf"))
    if (length(bad))
      stop("variance = \"replicate\" supports arms \"cf\" and \"fa\" only (the ",
           "foil arms ", paste(sQuote(bad), collapse = ", "), " are ",
           "linearization-variance comparisons). Use arms = \"cf\" and/or \"fa\".",
           call. = FALSE)
  }
  if ("cv" %in% eng_arms && length(learners) < 2) {
    if (all(eng_arms == "cv"))
      stop("arms = \"cv\" needs a multi-learner library (the engine skips the ",
           "internal-CV comparison arm for a single learner); add learners or ",
           "request other arms.", call. = FALSE)
    warning("the Fully-Aware-CV comparison arm needs a multi-learner library; ",
            "it will be skipped (as in the reference engine).", call. = FALSE)
  }
  .check_learners(learners)
  .check_nuisance_learners(learners, nuisance_weights)
  if (identical(nuisance_weights, "survey") && !any(c("cf", "cv") %in% eng_arms))
    warning("nuisance_weights = \"survey\" affects only the \"cf\" and \"cv\" arms; ",
            "it has no effect on the requested arms.", call. = FALSE)
  # options added in 0.1.3.9000 (their defaults leave the 0.1.3 computation as it was)
  .check_cf_options(strict_folds, folds, rare_level_min, has_cf = "cf" %in% eng_arms,
                    flags = list(aipw = aipw, return_oof = return_oof,
                                 fold_disagreement = fold_disagreement,
                                 return_learner_weights = return_learner_weights),
                    fold_rule = fold_rule)
  if (isTRUE(aipw) && !identical(family, "binomial"))
    stop("aipw = TRUE supports a binary outcome only (family = \"binomial\"), as svyaipw() does.",
         call. = FALSE)
  if (isTRUE(aipw) && variance == "replicate")
    stop("aipw = TRUE is available with variance = \"linearization\" only.", call. = FALSE)

  prep <- .prepare_engine_input(design, outcome, treatment, covariates,
                                subset = subset, family = family,
                                allow_replicate = (variance == "replicate"))
  ext <- prep$ext; inpop <- prep$inpop; rows <- prep$rows; wnames <- prep$wnames

  # ---- the primary engine (no RNG consumed before this call) ----
  r <- run_estimators(prep$obs, learners = learners, V_cf = cf_folds,
                      inner_cv_folds = inner_cv_folds, g_oof_bound = g_bound,
                      W_cols = wnames, nest = TRUE, inpop = inpop,
                      family = family, arms = eng_arms,
                      nuisance_weights = nuisance_weights,
                      fold_rule = fold_rule, strict_folds = strict_folds, folds = folds,
                      aipw = aipw, return_oof = return_oof,
                      fold_disagreement = fold_disagreement, return_learner_weights = return_learner_weights)
  if (is.null(r$results))
    stop("no estimator arm was run (requested: ",
         paste(eng_arms, collapse = ", "), ").", call. = FALSE)

  # ---- what the cross-fitted arm reports beside its estimate (0.1.3.9000) ----
  cfx <- r$diagnostics$cf
  fold_tab <- lev_tab <- scope <- cf_diag <- NULL
  if (!is.null(cfx)) {
    fold_tab <- .fold_table(ext$strata[rows], ext$cluster[rows], cfx$fold)
    lev_tab  <- .level_fold_counts(prep$covdf, prep$obs$A[rows], cfx$fold)
    .warn_rare_levels(lev_tab, rare_level_min)
    cf_diag <- list(
      folds_requested = cfx$info$V_requested, folds_used = cfx$info$V_used,
      fold_rule = cfx$info$rule, fold_shape = cfx$info$shape,
      folds_supplied = cfx$info$supplied, strict_folds = cfx$info$strict,
      g_bound = g_bound,
      g_raw_outside = cfx$propensity$outside, g_raw_below = cfx$propensity$below,
      g_raw_above = cfx$propensity$above,
      g_raw_outside_weighted = cfx$propensity$outside_weighted,
      g_raw_min = cfx$propensity$raw_min, g_raw_max = cfx$propensity$raw_max,
      q_raw_outside = cfx$outcome_fit$outside,
      tmle_gbound = cfx$tmle_internal$gbound, tmle_gbound_active = cfx$tmle_internal$active,
      min_level_count = if (is.null(lev_tab)) NA_integer_ else min(lev_tab$n_train))
    scope <- .theory_scope(cfx$info, fold_tab, ext$strata, ext$cluster, inpop, family, variance,
                           cfx$tmle_internal, cfx$targeting, supplied_folds = folds)
  }

  rr <- r$results
  if (variance == "replicate") {
    # swap the linearization SE for the replicate-weight SE of each arm's EIF
    # (the point estimate is unchanged); df becomes the replicate degrees of freedom.
    rep_des <- if (inherits(design, "svyrep.design")) design
               else as.svrepdesign(design, type = replicate_type)
    for (k in seq_len(nrow(rr))) {
      comp <- r$diagnostics$arms[[rr$method[k]]]
      sr   <- .se_replicate(comp$eif1 - comp$eif0, rep_des, inpop)
      rr$se[k] <- sr$se; rr$df[k] <- sr$df
    }
  }
  crit <- qt(1 - (1 - level) / 2, pmax(1, rr$df))   # t reference
  rr$lcl <- rr$b - crit * rr$se
  rr$ucl <- rr$b + crit * rr$se
  rownames(rr) <- NULL

  structure(list(
    results     = rr,
    diagnostics = r$diagnostics$drow,
    g_fa        = r$diagnostics$g_fa,
    g_cf        = r$diagnostics$g_cf,
    # per-arm targeted means + influence functions for riskratio()/oddsratio()
    # (engine stores Fully-Aware and Fully-Aware-CF when those arms run), with
    # the full-length design columns + domain selector delta_rr_or() needs.
    arm_components = r$diagnostics$arms,
    design_cols = list(strata = ext$strata, cluster = ext$cluster, weight = ext$weight),
    inpop       = inpop,
    nest        = TRUE,
    family      = family,
    estimator   = "tmle",
    variance    = variance,
    replicate_type = if (variance != "replicate") NA_character_
                     else if (inherits(design, "svyrep.design")) "design"
                     else replicate_type,
    call        = match.call(),
    outcome     = outcome,
    treatment   = treatment,
    covariates  = prep$covariates,
    covariate_columns = wnames,
    learners    = learners,
    arms        = eng_arms,
    level       = level,
    g_bound     = g_bound,
    cf_folds    = cf_folds,
    nuisance_weights = nuisance_weights,
    n           = prep$n_full,
    n_domain    = length(rows),
    n_psu       = length(unique(paste(ext$strata[rows], ext$cluster[rows]))),
    n_strata    = length(unique(ext$strata[rows])),
    extraction  = ext$source,
    # ---- fields added in 0.1.3.9000; every field above is as in 0.1.3 ----
    folds          = fold_tab,                 # the fold of every analysed PSU
    cf_diagnostics = cf_diag,                  # folds requested/used, raw propensities outside the bounds
    targeting      = if (is.null(cfx)) NULL else cfx$targeting,
    tmle_settings  = .tmle_explicit(length(rows)),
    versions       = .pkg_versions(),
    oof            = if (is.null(cfx)) NULL else cfx$oof,
    fold_disagreement = if (is.null(cfx)) NULL else cfx$fold_disagreement,
    fold_fits      = if (is.null(cfx)) NULL else cfx$fold_fits,
    level_counts   = lev_tab,
    scope          = scope,
    fold_rule      = fold_rule,
    strict_folds   = strict_folds,
    learner_weights = if (!is.null(cfx)) cfx$learner_weights
  ), class = "svytmle")
}
