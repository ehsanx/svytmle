# =====================================================================
# engine.R — the primary five-arm survey-TMLE engine (tmle-package based)
#
# PROVENANCE: byte-faithful port of the reference implementation
#   (the paper's as-run engine, 2026-06-10 state; SHA-256
#   A38A7814A8E3CF2A2CD72BEB392FB59676F7C3C79F5AE863E84B33BCE6969CBC,
#   identical to the public Survey-TMLE-codes repository's R/estimators.R).
# The ONLY modifications, each marked [PKG-EDIT], are:
#   (1) the library() block is removed (dependencies come from NAMESPACE);
#   (2) run_estimators() gains an `arms` argument with enabling guards so a
#       caller can run a subset of arms; with all five arms enabled the
#       call sequence — and therefore the RNG stream — is IDENTICAL to the
#       reference implementation;
#   (3) the diagnostics block is assembled conditionally on the enabled
#       arms (identical content and column order when all arms run);
#   (4) run_estimators() gains `nuisance_weights` (2026-09-24). The default
#       "unweighted" takes EXACTLY the reference code path (same calls, same
#       RNG stream; verified bit-for-bit by tests/testthat/test-nuisance-weights.R
#       against outputs recorded from the unmodified package). "survey" is an
#       opt-in mode that fits the cross-fitted (and CV-arm) nuisances with
#       normalised survey weights, including the training-fold PSU-selection
#       correction (.cf_train_weights); targeting, EIF reconstruction and the
#       design variance are untouched.
#   (5) contract alignment (0.1.3.9000, 2026-11-23). Every addition is an explicit
#       option whose default takes the 0.1.3 code path, with the same calls in the
#       same order and so the same random-number stream; verified bit-for-bit,
#       fold assignment and generator state included, by
#       tests/testthat/test-contract-compat.R against outputs recorded from the
#       unmodified tag v0.1.3. What was added:
#       - the out-of-fold fits of the cross-fitted TMLE arm and of AIPW-CF are
#         computed by one function, .cf_oof(), shared by run_estimators() and
#         aipw_arms();
#       - make_cf_folds() gains `rule` ("psu_within_strata", the 0.1.3 rule, or
#         "whole_strata") and `strict`; a saved fold assignment can be supplied;
#       - every tmle() call passes explicitly the settings it used to inherit
#         from tmle's defaults (.tmle_explicit()), with the values tmle 2.1.1
#         computes itself;
#       - run_estimators() can return, from the SAME out-of-fold fits, the AIPW
#         estimate beside the TMLE estimate, the out-of-fold fitted values, the
#         fluctuation with the score at zero and the information of each arm,
#         and a measure of disagreement between the fits of the folds.
# DO NOT "improve" this file: numerical equivalence with the as-run
# pipeline is verified by tests/ and inst/equivalence/ and any change here
# invalidates that equivalence.
#
# Engine decision (Phase-2 smoke, 2026-06-06): the hand-rolled single-step
# fluctuation hit perfect separation (eps -> 1e14) under realistic informative
# weights. The mature `tmle` package is robust and is what the project's NHANES
# analysis already uses. We use tmle() for the (robust) TARGETING, then
# RECONSTRUCT the per-unit EIF from its targeted Qstar + g1W and apply Eq 8 via
# svymean -- avoiding the double-weighting that inflates the SE if IC.ATE
# (already weight-incorporated) is fed straight to svymean.
#
# Arms:
#   1. Fully-Aware     weighted tmle() fit + targeting; design SE (Eq 8)
#   2. Partially-Aware same psi/EIF; SE = WEIGHTED design SE WITHOUT clustering
#   3. Non-Aware       unweighted tmle(); iid SE
#   4. Fully-Aware-CV  cluster-aware INTERNAL CV, full-sample nuisance fit -> tmle
#                      targeting; design SE  (NOT cross-fitted; SL tier only).
#                      Nuisances fit WEIGHTED on the simulation path (a deliberate
#                      foil) but UNWEIGHTED on the real-data domain path (inpop
#                      supplied) -- identical to the CF arm, valid under
#                      S _||_ (A,Y) | C -- so on real data CV and CF differ ONLY
#                      in internal-CV vs PSU-level cross-fitting.
#   5. Fully-Aware-CF  PSU-level cross-fitted: UNWEIGHTED per-fold nuisance fits
#                      (consistent by sampling-ignorability; avoids per-fold
#                      separation) -> tmle() weighted POOLED targeting; design SE
#
# Data contract (draw_sample): L1..L4, A, Y, strata, cluster (globally-unique
# PSU id), weight.  svydesign uses ids=~cluster (no nest needed).
#
# Generality (added 2026-06-07 for the NHANES application): run_estimators() also
# takes W_cols (arbitrary covariate names; default the simulation's L1..L4), nest
# (TRUE when PSU ids repeat across strata, as in NHANES SDMVPSU), and inpop (a
# logical over rows of `obs` selecting a SUB-POPULATION/domain). With inpop given,
# nuisances + targeting are fit on the sub-population, but the design variance is
# computed on the FULL design then subset()-ed to the domain -- i.e. subset the
# DESIGN, not the data, preserving the full stratum/PSU structure so PSUs that
# partially intersect the domain contribute correctly to the domain variance
# (EpiMethods surveydata8). NOTE: survey::degf excludes PSUs with no in-domain
# observations (subset() zero-weights them), so a wholly-absent PSU does NOT add
# df; in the four NHANES examples every PSU intersects every domain, so the
# domain df equal the full-design df. With inpop = NULL (the
# default) the behaviour is byte-identical to the locked simulation.
# =====================================================================

# [PKG-EDIT] library() block removed; see NAMESPACE / DESCRIPTION.

# ---- reconstruct the per-unit EIF from a tmle fit's targeted nuisances -------
# Uses the fit's OWN g-bounds (fit$g$bound) and replicates tmle's internal
# bounding exactly: fit$g$g1W is stored RAW; the fluctuation floored A's
# denominator at .bound(g1W, gbound) and (1-A)'s at .bound(1-g1W, gbound)
# INDEPENDENTLY. Reconstructing with any other truncation (the old hard-coded
# 1e-3) yields an EIF the targeting step did not solve, exactly where raw g
# escapes the bound (aggressive learners / limited overlap).
.eif_from_tmle <- function(fit, Y, A, w, gbound = NULL) {
  Qst <- fit$Qstar                          # n x 2 : [Q*(A=0,W), Q*(A=1,W)]
  if (is.null(gbound)) {                    # DEFAULT: replicate the fit's own bounding
    gb <- fit$g$bound
    if (is.null(gb)) gb <- c(1e-3, 1 - 1e-3)      # defensive: fits lacking $bound
    .tb <- function(x) pmin(pmax(x, min(gb)), max(gb))
    g1den <- .tb(fit$g$g1W)                 # denominator for the A=1 score
    g0den <- .tb(1 - fit$g$g1W)             # denominator for the A=0 score
  } else {                                  # LEGACY: explicit symmetric truncation
    g1 <- pmin(pmax(fit$g$g1W, gbound), 1 - gbound)
    g1den <- g1; g0den <- 1 - g1
  }
  Q0s <- Qst[, 1]; Q1s <- Qst[, 2]
  QAs <- ifelse(A == 1, Q1s, Q0s)
  H   <- A / g1den - (1 - A) / g0den
  psi <- weighted.mean(Q1s - Q0s, w)
  # per-arm decomposition (for RR/OR + continuous; additive, non-breaking: D1 - D0
  # reproduces the contrast EIF below and psi1 - psi0 the scalar psi exactly, so
  # existing callers that read only $psi/$eif are unaffected). The RR/OR post-
  # processor (R/estimands-rr-or.R) consumes psi1/psi0/eif1/eif0.
  psi1 <- weighted.mean(Q1s, w); psi0 <- weighted.mean(Q0s, w)
  eif1 <- (A / g1den)       * (Y - Q1s) + Q1s - psi1
  eif0 <- ((1 - A) / g0den) * (Y - Q0s) + Q0s - psi0
  list(psi = psi, eif = H * (Y - QAs) + (Q1s - Q0s) - psi,
       psi1 = psi1, psi0 = psi0, eif1 = eif1, eif0 = eif0)
}

# ---- design SE of an EIF: Eq 8 (clustered) or weighted-no-cluster ------------
# Returns the SE and the design degrees of freedom (for a t-reference CI; the
# clustered design has df ~ #PSU - #strata, the unclustered design df ~ n-1).
.se_des <- function(eif, strata, cluster, weight, clustered = TRUE, nest = FALSE, inpop = NULL) {
  if (is.null(inpop)) {                       # simulation path -- unchanged
    dat <- data.frame(eif = eif, strata = strata, cluster = cluster, weight = weight)
    des <- if (clustered)
      svydesign(ids = ~cluster, strata = ~strata, weights = ~weight, data = dat)
    else
      svydesign(ids = ~1, weights = ~weight, data = dat)
    return(list(se = as.numeric(SE(svymean(~eif, des))), df = survey::degf(des)))
  }
  # sub-population (domain) path: build the design on the FULL sample, then
  # subset() it to the domain (EpiMethods surveydata8: subset the DESIGN, not the
  # data) so partially-covered PSUs contribute correctly to the domain variance.
  # NOTE: survey::degf drops PSUs with no in-domain rows, so wholly-absent PSUs
  # do NOT add df (none occur in the four NHANES example domains).
  # `eif` is over the in-pop rows; strata/cluster/weight/inpop are full-length.
  eif_full <- numeric(length(inpop)); eif_full[inpop] <- eif
  dat <- data.frame(eif = eif_full, strata = strata, cluster = cluster,
                    weight = weight, .inpop = inpop)
  des <- if (clustered)
    svydesign(ids = ~cluster, strata = ~strata, weights = ~weight, data = dat, nest = nest)
  else
    svydesign(ids = ~1, weights = ~weight, data = dat)
  des <- subset(des, .inpop)
  list(se = as.numeric(SE(svymean(~eif, des))), df = survey::degf(des))
}

# ---- cross-fit folds: whole PSUs, never part of a PSU ------------------------
# rule = "psu_within_strata" (default; the only rule before 0.1.3.9000): within
#   each stratum the labels rep_len(1:V, m_h) are randomly permuted over its m_h
#   PSUs, independently across strata; V is reduced to the smallest number of
#   PSUs in any stratum, not below 2, so EVERY training fold still spans EVERY
#   stratum (no cross-stratum extrapolation). With 2 PSUs per stratum this is
#   leave-one-PSU-per-stratum-out.
# rule = "whole_strata" [PKG-EDIT] (5): the labels rep_len(1:V, S) are randomly
#   permuted over the S strata and every PSU takes the label of its stratum, so
#   the PSUs of a stratum are never divided between training and held-out data.
#   V is reduced to S when it exceeds it.
# strict = TRUE [PKG-EDIT] (5): stop when the requested V cannot be honoured
#   (and, for whole strata, when V does not divide the number of strata) instead
#   of reducing it silently. strict = FALSE keeps the silent reduction of 0.1.3.
# With the defaults the calls to the random-number generator are those of 0.1.3.
make_cf_folds <- function(strata, cluster, V,
                          rule = c("psu_within_strata", "whole_strata"), strict = FALSE) {
  rule <- match.arg(rule)
  # key folds on the (stratum, PSU) PAIR, so this is correct whether the PSU id
  # is globally unique (simulation) or repeats across strata (NHANES SDMVPSU).
  # When the id is already globally unique this is identical to the original.
  ucl <- paste(strata, cluster, sep = "\r")
  key <- unique(data.frame(strata = strata, cluster = cluster, ucl = ucl,
                           stringsAsFactors = FALSE))
  key <- key[order(key$strata), ]
  V_req <- as.integer(V)
  if (identical(rule, "psu_within_strata")) {
    min_psu <- min(tapply(key$ucl, key$strata, length))
    V_eff <- max(2L, min(as.integer(V), as.integer(min_psu)))
    if (isTRUE(strict) && !identical(V_eff, V_req))
      stop("cf_folds = ", V_req, " cannot be honoured with folds of PSUs inside strata: the smallest ",
           "number of analysed PSUs in a stratum is ", min_psu, ", which allows ", V_eff,
           " folds (strict_folds = TRUE). Request cf_folds = ", V_eff,
           ", or use fold_rule = \"whole_strata\".", call. = FALSE)
    key$fold <- ave(seq_len(nrow(key)), key$strata,
                    FUN = function(ix) sample(rep_len(1:V_eff, length(ix))))
    unit <- "psu"
  } else {
    us  <- unique(key$strata)                 # sorted, because `key` is
    n_s <- length(us)
    if (n_s < 2L)
      stop("fold_rule = \"whole_strata\" needs at least two strata with analysed PSUs.", call. = FALSE)
    V_eff <- max(2L, min(V_req, n_s))
    if (isTRUE(strict) && (!identical(V_eff, V_req) || n_s %% V_eff != 0L))
      stop("cf_folds = ", V_req, " cannot be honoured with whole strata in folds: there are ", n_s,
           " strata with analysed PSUs, and equal folds need a number of folds that divides ", n_s,
           " (strict_folds = TRUE).", call. = FALSE)
    sf <- sample(rep_len(1:V_eff, n_s))
    key$fold <- sf[match(key$strata, us)]
    unit <- "stratum"
  }
  fold <- key$fold[match(ucl, key$ucl)]
  attr(fold, "unit") <- unit; attr(fold, "V_eff") <- V_eff
  fold
}

# ---- [PKG-EDIT] (5) a saved fold assignment, matched to the analysed PSUs ------
# `folds`: a data frame with columns stratum, psu and fold (the `folds` element of
# a fitted object), or a fitted object. PSUs are matched on the (stratum, PSU)
# pair. Entries for PSUs that are not analysed are ignored.
.saved_folds <- function(folds, strata, cluster, V, strict = FALSE) {
  if (inherits(folds, "svytmle")) folds <- folds$folds
  if (!is.data.frame(folds) || !all(c("stratum", "psu", "fold") %in% names(folds)))
    stop("`folds` must be the `folds` element of a fitted object (or the object itself): ",
         "a data frame with columns `stratum`, `psu` and `fold`.", call. = FALSE)
  f <- folds$fold
  if (!is.numeric(f) || anyNA(f) || any(f != round(f)) || any(f < 1))
    stop("`folds$fold` must hold positive whole numbers without missing values.", call. = FALSE)
  key_s <- paste(as.character(folds$stratum), as.character(folds$psu), sep = "\r")
  if (anyDuplicated(key_s))
    stop("`folds` lists a (stratum, PSU) pair more than once.", call. = FALSE)
  key_d <- paste(as.character(strata), as.character(cluster), sep = "\r")
  m <- match(key_d, key_s)
  if (anyNA(m)) {
    miss <- unique(sub("\r", " / ", key_d[is.na(m)], fixed = TRUE))
    stop("`folds` has no entry for ", length(miss), " analysed PSU(s) (stratum / PSU): ",
         paste(utils::head(miss, 5L), collapse = ", "), if (length(miss) > 5L) ", ..." else "",
         call. = FALSE)
  }
  fold <- as.integer(f[m])
  V_used <- length(unique(fold))
  if (V_used < 2L)
    stop("the supplied `folds` put every analysed PSU in one fold.", call. = FALSE)
  if (isTRUE(strict) && !identical(V_used, as.integer(V)))
    stop("the supplied `folds` form ", V_used, " folds among the analysed PSUs, not the requested ",
         "cf_folds = ", as.integer(V), " (strict_folds = TRUE).", call. = FALSE)
  attr(fold, "unit") <- "psu"; attr(fold, "V_eff") <- V_used
  fold
}

# ---- [PKG-EDIT] (4) training-fold survey weights for nuisance_weights = "survey"
# A training fold holds m_train,h of the m_h analysed PSUs of stratum h, so each
# training PSU stands for m_h / m_train,h times as many population PSUs as it does
# in the full sample. Weights w_i * m_h / m_train,h (stratum of i), normalised to
# mean 1 over the training rows (raw survey weights can diverge glm's IRLS; the
# normalisation leaves every weighted fit's estimating equations unchanged).
# PSUs are keyed on the (stratum, PSU) pair, as in make_cf_folds().
#
# [PKG-EDIT] (5) Strata that are held out whole. The factor m_h / m_train,h is
# defined for a stratum with a PSU in the training fold and for no other. When
# whole strata are held out (fold_rule = "whole_strata", or supplied folds of
# that shape) every training stratum is complete, so the factor is 1 for every
# training row and the training weights are the survey weights divided by their
# mean over the training rows. Nothing is done for the strata that are held out:
# they contribute no row, and the sample holds nothing from which a training row
# could be made to stand for them. (The analogue of the factor one level up,
# each training stratum standing for S / S_train strata, is the same constant
# for every training row and cancels in the normalisation.) The fit therefore
# estimates the regressions of the training strata pooled with their weights;
# its distance from the regressions pooled over all strata is part of the error
# of the fit. `held_out_whole = TRUE` says that the absence of a stratum from
# the training fold is by design, and suppresses the warning below.
.cf_train_weights <- function(w, strata, cluster, fold, v, held_out_whole = FALSE) {
  tr   <- which(fold != v)
  miss <- setdiff(unique(as.character(strata)), unique(as.character(strata[tr])))
  if (length(miss) && !isTRUE(held_out_whole))   # e.g. a domain with a single PSU in some stratum
    warning("nuisance_weights = \"survey\": stratum/strata ", paste(sQuote(miss), collapse = ", "),
            " have no PSU in cross-fit training fold ", v, " (fewer than 2 analysed PSUs); ",
            "their held-out rows are predicted from a fit that excludes them. Consider collapsing strata.",
            call. = FALSE)
  psu  <- paste(strata, cluster, sep = "\r")
  m_h  <- tapply(psu, strata, function(x) length(unique(x)))
  m_tr <- tapply(psu[tr], strata[tr], function(x) length(unique(x)))
  s    <- as.character(strata[tr])
  wt   <- w[tr] * as.numeric(m_h[s] / m_tr[s])
  wt / mean(wt)
}

# ---- helper: SuperLearner fit returning a predictor closure -----------------
# For a SINGLE-learner library the internal CV only weights one learner (weight=1
# regardless of V) and the final fit is on all data either way, so V=2 is
# statistically identical to V=10 but ~5x cheaper -- a free speedup on the
# single-learner rungs (L1, L4). Multi-learner libraries keep the default CV.
.sl <- function(Y, X, weights = NULL, learners, family = binomial()) {
  cvc <- if (length(learners) == 1L) list(V = 2L) else list()
  fit <- SuperLearner(Y = Y, X = X, family = family, SL.library = learners,
                      obsWeights = if (is.null(weights)) rep(1, length(Y)) else weights,
                      cvControl = cvc)
  predictor <- function(newX) as.numeric(predict(fit, newdata = newX)$pred)
  attr(predictor, "learner_weights") <- stats::setNames(as.numeric(fit$coef), fit$libraryNames)
  predictor
}

# ---- [PKG-EDIT] (5) the tmle() settings the engine used to inherit ------------
# Until 0.1.3 the engine relied on tmle's defaults for the form of the fluctuation,
# for its internal bounds and for what else tmle() computes. They are now passed
# explicitly in every tmle() call, with the values tmle 2.1.1 uses by itself, so
# that a change of those defaults in a later tmle release cannot change the
# engine's numbers unnoticed:
#   fluctuation = "logistic", target.gwt = FALSE   the fluctuation of the paper:
#                 clever covariates (1 - A)/(1 - g) and A/g, weights = obsWeights;
#   gbound      = 5 / sqrt(n) / log(n)   tmle's internal lower bound for the two
#                 denominators g and 1 - g (tmle's own default formula, n = rows
#                 analysed). After the engine's truncation to [g_bound, 1 - g_bound]
#                 it is inactive whenever it is at most g_bound, i.e. for n above
#                 about 300 when g_bound = 0.05; when it is larger it is the bound
#                 that acts, as it was before, and .eif_from_tmle() follows it;
#   alpha       = 0.9995   tmle's internal bounds [0.0005, 0.9995] for the initial
#                 outcome fit on the [0, 1] scale, inactive for a binary outcome
#                 after the engine's clipping to [0.001, 0.999];
#   automate    = FALSE    (TRUE would overrule target.gwt and gbound);
#   B           = 1        no bootstrap inside tmle();
#   prescreenW.g = TRUE, evalATT = TRUE   switches for work that does not enter the
#                 estimate the engine reads: a covariate-prescreening lasso, and
#                 ATT/ATC side results. In tmle 2.1.1 both can run although Q and
#                 g1W are supplied (the lasso when the smaller exposure group has
#                 fewer than four persons per covariate column; a refit of g for
#                 ATT/ATC when over a tenth of one group lies beyond the range of
#                 the other), and both then consume random numbers. They are kept
#                 at tmle's values so that the random-number stream of every call
#                 is that of 0.1.3.
# tmle() never clips the targeted fit: Qstar is the inverse logit of the shifted
# logit (checked in the source of 2.1.1 and by the reference calculation in the
# tests), which the theory for the pooled targeting step requires.
.tmle_default_gbound <- function(n) 5 / sqrt(n) / log(n)
.tmle_explicit <- function(n) {
  list(fluctuation = "logistic", target.gwt = FALSE, gbound = .tmle_default_gbound(n),
       alpha = 0.9995, automate = FALSE, B = 1, prescreenW.g = TRUE, evalATT = TRUE)
}

# ---- [PKG-EDIT] (5) out-of-fold nuisance fits, shared by TMLE-CF and AIPW-CF ---
# Draws (or takes) the folds, fits the outcome regression and the propensity on
# the rows outside each fold and predicts on the fold. The calls, their order and
# their arguments are those of the cross-fit loops that run_estimators() and
# aipw_arms() each carried until 0.1.3, so with the default arguments the
# random-number stream is unchanged.
#   folds      a saved assignment (see .saved_folds). It replaces the partition and
#              nothing else: the random numbers that a fold draw would have used
#              are still consumed, so that under the same seed a call with the
#              folds an earlier call returned reproduces that call exactly.
#   keep_fits  keep the fitted predictors of every fold (for the diagnostic of
#              disagreement between folds); nothing is predicted from them here.
# Returns the RAW out-of-fold predictions (before truncation and clipping).
.cf_oof <- function(d, W, XA, Xa1, Xa0, w, learners, Qfam, V_cf, nw_survey,
                    fold_rule = "psu_within_strata", strict_folds = FALSE, folds = NULL,
                    keep_fits = FALSE, return_learner_weights = FALSE) {
  n <- nrow(d)
  supplied <- !is.null(folds)
  if (!supplied) {
    fold <- make_cf_folds(d$strata, d$cluster, V_cf, rule = fold_rule, strict = strict_folds)
  } else {
    fold <- .saved_folds(folds, d$strata, d$cluster, V_cf, strict = strict_folds)
    try(make_cf_folds(d$strata, d$cluster, V_cf, rule = fold_rule), silent = TRUE)  # consume, discard
  }
  # shape of the realized partition: is every stratum inside one fold?
  folds_per_stratum <- tapply(as.integer(fold), as.character(d$strata), function(f) length(unique(f)))
  whole <- all(folds_per_stratum == 1L)
  by_design <- if (supplied) whole else identical(fold_rule, "whole_strata")
  Q0o <- Q1o <- g1o <- numeric(n)
  fits <- list()
  weights_by_fold <- list()
  for (v in sort(unique(fold))) {
    tr <- which(fold != v); ho <- which(fold == v)
    wt <- if (nw_survey) .cf_train_weights(w, d$strata, d$cluster, fold, v, held_out_whole = by_design) else NULL   # [PKG-EDIT] (4)
    qf <- .sl(d$Y[tr], XA[tr, ], weights = wt, learners, family = Qfam)        # default UNWEIGHTED (ignorability)
    gf <- .sl(d$A[tr], W[tr, ],  weights = wt, learners, family = binomial())
    Q1o[ho] <- qf(Xa1[ho, ]); Q0o[ho] <- qf(Xa0[ho, ]); g1o[ho] <- gf(W[ho, ])
    if (return_learner_weights) {
      qw <- attr(qf, "learner_weights"); gw <- attr(gf, "learner_weights")
      weights_by_fold[[as.character(v)]] <- data.frame(
        fold = v, regression = rep(c("outcome", "propensity"), c(length(qw), length(gw))),
        learner = c(names(qw), names(gw)), weight = unname(c(qw, gw)), row.names = NULL)
    }
    if (keep_fits) fits[[as.character(v)]] <- list(qf = qf, gf = gf)
  }
  info <- list(rule = if (supplied) "supplied" else fold_rule, supplied = supplied,
               V_requested = as.integer(V_cf), V_used = length(unique(as.integer(fold))),
               strict = isTRUE(strict_folds),
               shape = if (whole) "whole_strata"
                       else if (all(folds_per_stratum > 1L)) "psu_within_strata" else "mixed")
  list(fold = fold, Q1 = Q1o, Q0 = Q0o, g1 = g1o, fits = fits, info = info,
       learner_weights = if (return_learner_weights) do.call(rbind, unname(weights_by_fold)))
}

# ---- [PKG-EDIT] (5) the AIPW score and its weighted mean ----------------------
# Used by aipw_arms() and, when AIPW is asked for beside the TMLE, by
# run_estimators(); Q1, Q0 clipped and g1 truncated by the caller.
.aipw_score <- function(Y, A, Q1, Q0, g1, w) {
  D <- A * (Y - Q1) / g1 - (1 - A) * (Y - Q0) / (1 - g1) + Q1 - Q0
  list(D = D, psi = sum(w * D) / sum(w))
}

# ---- [PKG-EDIT] (5) the targeting step, as the theory names its parts ---------
# For arm a (0 or 1), with g_1 = g and g_0 = 1 - g the denominators tmle used and
# Q the clipped initial fit, all out of fold, and N = sum of the weights:
#   score0[a]      S_a(0) = sum w 1{A = a} (Y - Q_a) / g_a / N
#   information[a] J_a    = sum w 1{A = a} Q_a (1 - Q_a) / g_a^2 / N
#   epsilon[a]     the fluctuation, score_at_epsilon[a] = S_a(epsilon_a)
# If S_a has a zero within the truncation level, |epsilon_a| <= e |S_a(0)| / J_a
# in every sample (`bound`). Binary outcome only: for family = "gaussian" tmle
# works on a rescaled outcome and only the fluctuation is returned.
.targeting_parts <- function(fit, Y, A, w, Q0, Q1, g_bound, binary = TRUE, tol = 1e-8) {
  eps <- as.numeric(fit$epsilon); names(eps) <- c("a0", "a1")
  na2 <- c(a0 = NA_real_, a1 = NA_real_)
  out <- list(epsilon = eps, score0 = na2, information = na2, score_at_epsilon = na2,
              bound = na2, solved = c(a0 = NA, a1 = NA),
              within_truncation = abs(eps) <= g_bound, tolerance = tol)
  if (!binary) return(out)
  gb <- fit$g$bound
  if (is.null(gb)) gb <- c(1e-3, 1 - 1e-3)
  tb <- function(x) pmin(pmax(x, min(gb)), max(gb))
  g1 <- tb(fit$g$g1W); g0 <- tb(1 - fit$g$g1W)
  N  <- sum(w)
  Qs <- fit$Qstar
  out$score0      <- c(a0 = sum(w * (1 - A) * (Y - Q0) / g0) / N, a1 = sum(w * A * (Y - Q1) / g1) / N)
  out$information <- c(a0 = sum(w * (1 - A) * Q0 * (1 - Q0) / g0^2) / N,
                       a1 = sum(w * A * Q1 * (1 - Q1) / g1^2) / N)
  out$score_at_epsilon <- c(a0 = sum(w * (1 - A) * (Y - Qs[, 1]) / g0) / N,
                            a1 = sum(w * A * (Y - Qs[, 2]) / g1) / N)
  out$bound  <- exp(1) * abs(out$score0) / out$information
  out$solved <- abs(out$score_at_epsilon) <= tol
  out
}

# ---- [PKG-EDIT] (5) disagreement between the fits of the folds ----------------
# Every fold's fit is evaluated at all analysed rows, truncated and clipped as in
# the estimator. With x_v = (Q_v(1, .), Q_v(0, .), 1 / g_v, 1 / (1 - g_v)) and xbar
# the mean of the x_v over the folds, the weighted root mean square over the
# analysed rows of each component of x_v - xbar is returned, with `norm` the root
# of the sum of their squares: the sample analogue of the distance that the
# between-block term of the theory is bounded by (it does not involve the true
# regressions). `rms_g` is the same for g itself. With two folds, x_1 - x_2 has
# norm 2 * norm. Every row is a training row of all fits but one, so in-sample
# fit counts as disagreement; the measure describes the sample, it bounds nothing.
.fold_disagreement <- function(fits, W, Xa1, Xa0, w, g_bound, qbound) {
  vs <- names(fits)
  ev <- lapply(fits, function(f) {
    g <- pmin(pmax(f$gf(W), g_bound), 1 - g_bound)
    list(Q1 = qbound(f$qf(Xa1)), Q0 = qbound(f$qf(Xa0)), g = g)
  })
  comp <- list(Q1 = lapply(ev, `[[`, "Q1"), Q0 = lapply(ev, `[[`, "Q0"),
               inv_g = lapply(ev, function(e) 1 / e$g), inv_1mg = lapply(ev, function(e) 1 / (1 - e$g)),
               g = lapply(ev, `[[`, "g"))
  rms <- function(lst) {
    m <- Reduce(`+`, lst) / length(lst)
    vapply(lst, function(x) sqrt(sum(w * (x - m)^2) / sum(w)), numeric(1))
  }
  r <- lapply(comp, rms)
  tab <- data.frame(fold = as.integer(vs), rms_Q1 = r$Q1, rms_Q0 = r$Q0, rms_inv_g = r$inv_g,
                    rms_inv_1mg = r$inv_1mg, rms_g = r$g, stringsAsFactors = FALSE)
  tab$norm <- sqrt(tab$rms_Q1^2 + tab$rms_Q0^2 + tab$rms_inv_g^2 + tab$rms_inv_1mg^2)
  rownames(tab) <- NULL
  list(table = tab, values = list(Q1 = do.call(cbind, comp$Q1), Q0 = do.call(cbind, comp$Q0),
                                  g = do.call(cbind, comp$g)))
}

# =============================== driver =====================================
# learners: SuperLearner library vector (e.g. "SL.glm" or c("SL.glm","SL.gam",...)).
# [PKG-EDIT] `arms` added: character subset of c("fa","pa","na","cv","cf").
# With the default (all five) the call sequence and RNG stream are identical
# to the reference implementation.
# [PKG-EDIT] (5) fold_rule, strict_folds, folds: see make_cf_folds() and .cf_oof().
#   aipw = TRUE adds the cross-fitted AIPW estimate computed from the SAME
#   out-of-fold fits and folds as the cross-fitted TMLE (binary outcome);
#   return_oof = TRUE returns the out-of-fold fitted values; fold_disagreement =
#   TRUE adds .fold_disagreement(). None of the three consumes a random number
#   before the estimates are complete, and with their defaults (FALSE) nothing
#   they do is run.
run_estimators <- function(obs, learners = "SL.glm", V_cf = 5L, inner_cv_folds = 5L,
                           g_oof_bound = 0.05, W_cols = c("L1", "L2", "L3", "L4"),
                           nest = FALSE, inpop = NULL, family = "binomial",
                           arms = c("fa", "pa", "na", "cv", "cf"),
                           nuisance_weights = c("unweighted", "survey"),     # [PKG-EDIT] (4)
                           fold_rule = c("psu_within_strata", "whole_strata"),   # [PKG-EDIT] (5)
                           strict_folds = FALSE, folds = NULL, aipw = FALSE,
                           return_oof = FALSE, fold_disagreement = FALSE, return_learner_weights = FALSE) {
  # [PKG-EDIT] arm guards (no RNG is consumed by these checks)
  arms  <- match.arg(arms, several.ok = TRUE)
  nuisance_weights <- match.arg(nuisance_weights)            # [PKG-EDIT] (4) no RNG consumed
  fold_rule <- match.arg(fold_rule)                          # [PKG-EDIT] (5) no RNG consumed
  nw_survey <- identical(nuisance_weights, "survey")
  do_fa <- any(c("fa", "pa") %in% arms)
  do_na <- "na" %in% arms
  do_cv <- "cv" %in% arms
  do_cf <- "cf" %in% arms
  # inpop = NULL -> whole sample (simulation default, behaviour unchanged).
  # inpop = logical over rows of `obs` -> a sub-population/domain: nuisances and
  # targeting are fit on the domain `d`, while the design variance is computed on
  # the FULL design subset to the domain (see .se_des / header).
  sub <- if (is.null(inpop)) seq_len(nrow(obs)) else which(inpop)
  d   <- obs[sub, , drop = FALSE]
  n   <- nrow(d); w <- d$weight
  W   <- d[, W_cols, drop = FALSE]
  XA  <- d[, c("A", W_cols), drop = FALSE]
  Xa1 <- data.frame(A = 1, W); Xa0 <- data.frame(A = 0, W)
  # Outcome family: 'binomial' (binary, default) or 'gaussian' (bounded continuous,
  # the [0,1] device). The treatment (g) model is ALWAYS binomial; Qfam/qbound are
  # the Q-side family + truncation, the latter skipped for gaussian.
  Qfam   <- if (identical(family, "gaussian")) gaussian() else binomial()
  qbound <- if (identical(family, "gaussian")) function(Q) Q else function(Q) pmin(pmax(Q, 1e-3), 1 - 1e-3)
  # variance closure: simulation path uses the domain rows directly; domain path
  # builds the FULL design and subset()s it to inpop.
  se_des <- function(eif, clustered)
    if (is.null(inpop)) .se_des(eif, d$strata, d$cluster, w, clustered)
    else .se_des(eif, obs$strata, obs$cluster, obs$weight, clustered, nest = nest, inpop = inpop)
  res <- list(); diag <- list()
  ts <- .tmle_explicit(n)                                    # [PKG-EDIT] (5) no RNG consumed

  ## ---- Fully-Aware + Partially-Aware (shared weighted tmle fit) ----
  if (do_fa) {                                               # [PKG-EDIT] guard
    fa <- tmle(Y = d$Y, A = d$A, W = W, family = family, obsWeights = w,
               Q.SL.library = learners, g.SL.library = learners,
               cvQinit = FALSE,   # TRUE single fit: tmle >= 2.x defaults cvQinit=TRUE
               # (cross-validated initial Q), which would CV the outcome side --
               # not the single-fit comparator the paper describes.
               fluctuation = ts$fluctuation, target.gwt = ts$target.gwt,   # [PKG-EDIT] (5)
               gbound = ts$gbound, alpha = ts$alpha, automate = ts$automate, B = ts$B,
               prescreenW.g = ts$prescreenW.g, evalATT = ts$evalATT)
    e_fa <- .eif_from_tmle(fa, d$Y, d$A, w)
    if ("fa" %in% arms) {                                    # [PKG-EDIT] guard
      s_fa <- se_des(e_fa$eif, TRUE)
      res$FullyAware     <- data.frame(method = "Fully-Aware",     b = e_fa$psi, se = s_fa$se, df = s_fa$df)
    }
    if ("pa" %in% arms) {                                    # [PKG-EDIT] guard
      s_pa <- se_des(e_fa$eif, FALSE)
      res$PartiallyAware <- data.frame(method = "Partially-Aware", b = e_fa$psi, se = s_pa$se, df = s_pa$df)
    }
  }

  ## ---- Non-Aware (unweighted) ----
  if (do_na) {                                               # [PKG-EDIT] guard
    na <- tmle(Y = d$Y, A = d$A, W = W, family = family,
               Q.SL.library = learners, g.SL.library = learners,
               cvQinit = FALSE,   # TRUE single fit (see Fully-Aware note above)
               fluctuation = ts$fluctuation, target.gwt = ts$target.gwt,   # [PKG-EDIT] (5)
               gbound = ts$gbound, alpha = ts$alpha, automate = ts$automate, B = ts$B,
               prescreenW.g = ts$prescreenW.g, evalATT = ts$evalATT)
    e_na <- .eif_from_tmle(na, d$Y, d$A, rep(1, n))
    res$NonAware <- data.frame(method = "Non-Aware", b = e_na$psi,
                               se = sqrt(var(e_na$eif) / n), df = n - 1)
  }

  ## ---- Fully-Aware-CV (cluster-aware internal CV; SL tier only) ----
  if (do_cv && length(learners) > 1) {                       # [PKG-EDIT] guard (reference: length(learners) > 1)
    vr <- tryCatch(split(seq_len(n),
                         surveyCV::folds.svy(d, nfolds = inner_cv_folds, clusterID = "cluster")),
                   error = function(e) NULL)
    cvc <- if (is.null(vr)) list() else list(V = length(vr), validRows = vr)
    # Real-data domain (inpop supplied): fit CV-arm nuisances UNWEIGHTED, exactly
    # like the primary CF arm (valid under S _||_ (A,Y) | C), so CV and CF differ
    # only in internal-CV vs cross-fitting and the weighted full-sample fit cannot
    # separate (cf. the E2/L2 sign-flip). Simulation path keeps weighted CV as a foil.
    w_cv <- if (nw_survey) w / mean(w)                       # [PKG-EDIT] (4) opt-in weighted
            else if (is.null(inpop)) w else rep(1, n)
    qg <- SuperLearner(d$Y, XA, family = Qfam, SL.library = learners,
                       obsWeights = w_cv, cvControl = cvc)
    gg <- SuperLearner(d$A, W,  family = binomial(), SL.library = learners,
                       obsWeights = w_cv, cvControl = cvc)
    Qcv <- cbind(as.numeric(predict(qg, Xa0)$pred), as.numeric(predict(qg, Xa1)$pred))
    gcv <- pmin(pmax(as.numeric(predict(gg, W)$pred), g_oof_bound), 1 - g_oof_bound)
    cv <- tmle(Y = d$Y, A = d$A, W = W, family = family, obsWeights = w,
               Q = qbound(Qcv), g1W = gcv,
               fluctuation = ts$fluctuation, target.gwt = ts$target.gwt,   # [PKG-EDIT] (5)
               gbound = ts$gbound, alpha = ts$alpha, automate = ts$automate, B = ts$B,
               prescreenW.g = ts$prescreenW.g, evalATT = ts$evalATT)
    e_cv <- .eif_from_tmle(cv, d$Y, d$A, w)
    s_cv <- se_des(e_cv$eif, TRUE)
    res$FullyAwareCV <- data.frame(method = "Fully-Aware-CV", b = e_cv$psi, se = s_cv$se, df = s_cv$df)
  }

  ## ---- Fully-Aware-CF (cross-fitted; UNWEIGHTED per-fold fits) ----
  cf_extra <- NULL                                           # [PKG-EDIT] (5)
  if (do_cf) {                                               # [PKG-EDIT] guard
    # [PKG-EDIT] (5) the fold loop is .cf_oof(), shared with aipw_arms(): same
    # calls in the same order as the loop that stood here until 0.1.3.
    cfit <- .cf_oof(d, W, XA, Xa1, Xa0, w, learners, Qfam, V_cf, nw_survey,
                    fold_rule = fold_rule, strict_folds = strict_folds, folds = folds,
                    keep_fits = isTRUE(fold_disagreement), return_learner_weights = return_learner_weights)
    fold <- cfit$fold
    Q0o <- cfit$Q0; Q1o <- cfit$Q1; g1_raw <- cfit$g1
    g1o <- pmin(pmax(g1_raw, g_oof_bound), 1 - g_oof_bound)
    Qoo <- qbound(cbind(Q0o, Q1o))
    cf <- tmle(Y = d$Y, A = d$A, W = W, family = family, obsWeights = w,
               Q = Qoo, g1W = g1o,                                # weighted POOLED targeting
               fluctuation = ts$fluctuation, target.gwt = ts$target.gwt,   # [PKG-EDIT] (5)
               gbound = ts$gbound, alpha = ts$alpha, automate = ts$automate, B = ts$B,
               prescreenW.g = ts$prescreenW.g, evalATT = ts$evalATT)
    e_cf <- .eif_from_tmle(cf, d$Y, d$A, w)
    s_cf <- se_des(e_cf$eif, TRUE)
    res$FullyAwareCF <- data.frame(method = "Fully-Aware-CF", b = e_cf$psi, se = s_cf$se, df = s_cf$df)

    # ---- [PKG-EDIT] (5) additions; arithmetic on what is already computed ----
    binary <- !identical(family, "gaussian")
    gb_in  <- min(cf$g$bound)                 # tmle's internal bound, as passed above
    cf_extra <- list(
      fold = as.integer(fold), info = cfit$info, learner_weights = cfit$learner_weights,
      propensity = list(
        g_bound = g_oof_bound,
        outside = mean(g1_raw < g_oof_bound | g1_raw > 1 - g_oof_bound),
        below   = mean(g1_raw < g_oof_bound), above = mean(g1_raw > 1 - g_oof_bound),
        outside_weighted = sum(w * (g1_raw < g_oof_bound | g1_raw > 1 - g_oof_bound)) / sum(w),
        raw_min = min(g1_raw), raw_max = max(g1_raw)),
      outcome_fit = list(
        clip = if (binary) c(1e-3, 1 - 1e-3) else c(NA_real_, NA_real_),
        outside = if (binary) mean(Q1o < 1e-3 | Q1o > 1 - 1e-3 | Q0o < 1e-3 | Q0o > 1 - 1e-3) else NA_real_),
      targeting = .targeting_parts(cf, d$Y, d$A, w, Qoo[, 1], Qoo[, 2], g_oof_bound, binary = binary),
      tmle_internal = list(gbound = gb_in, active = gb_in > g_oof_bound,
                           alpha = ts$alpha, settings = ts))
    if (isTRUE(aipw)) {
      if (!binary)
        stop("aipw = TRUE supports a binary outcome only (family = \"binomial\"), as svyaipw() does.",
             call. = FALSE)
      # the clipped fit and the truncated propensity that the targeting step received
      ai <- .aipw_score(d$Y, d$A, Qoo[, 2], Qoo[, 1], g1o, w)
      s_ai <- se_des(ai$D - ai$psi, TRUE)
      res$AIPWCF <- data.frame(method = "AIPW-CF", b = ai$psi, se = s_ai$se, df = s_ai$df)
      cf_extra$aipw <- list(psi = ai$psi, score_centered = ai$D - ai$psi)
    }
    if (isTRUE(return_oof))
      cf_extra$oof <- data.frame(
        row = sub, stratum = d$strata, psu = d$cluster, fold = as.integer(fold),
        weight = w, A = d$A, Y = d$Y,
        Q1_raw = Q1o, Q0_raw = Q0o, g_raw = g1_raw,
        Q1 = Qoo[, 2], Q0 = Qoo[, 1], g = g1o,
        Q1_star = cf$Qstar[, 2], Q0_star = cf$Qstar[, 1], stringsAsFactors = FALSE)
    if (isTRUE(fold_disagreement)) {            # predictions from the kept fits come last
      fdis <- .fold_disagreement(cfit$fits, W, Xa1, Xa0, w, g_oof_bound, qbound)
      cf_extra$fold_disagreement <- fdis$table
      if (isTRUE(return_oof)) cf_extra$fold_fits <- fdis$values
    }
  }

  # ---- per-rep diagnostics (kept for reviewer-proofing) ----
  # [PKG-EDIT] assembled conditionally on the enabled arms; with all arms the
  # content and column order are identical to the reference implementation.
  drow <- list()
  if (do_fa) {
    g_fa <- fa$g$g1W
    drow$eps_fa   <- max(abs(fa$epsilon))         # FA targeting fluctuation
    drow$g_fa_min <- min(g_fa); drow$g_fa_max <- max(g_fa)
  }
  if (do_cf) {
    drow$eps_cf   <- max(abs(cf$epsilon))         # CF targeting fluctuation
    drow$g_cf_min <- min(g1o); drow$g_cf_max <- max(g1o)   # out-of-fold propensity range
    drow$cf_V_eff <- attr(fold, "V_eff")
  }
  drow <- as.data.frame(drow)
  # g_fa / g_cf added (2026-06-07) for NHANES overlap diagnostics; the simulation
  # driver ignores them, so this is non-breaking.
  # `arms` surfaces the per-arm psi_hat + EIF components (single-fit FA, cross-fit
  # CF) for the RR/OR delta-method post-processor (delta_rr_or); additive.
  arm_comp <- list()
  if (do_fa) arm_comp[["Fully-Aware"]]    <- list(psi1 = e_fa$psi1, psi0 = e_fa$psi0,
                                                  eif1 = e_fa$eif1, eif0 = e_fa$eif0)
  if (do_cf) arm_comp[["Fully-Aware-CF"]] <- list(psi1 = e_cf$psi1, psi0 = e_cf$psi0,
                                                  eif1 = e_cf$eif1, eif0 = e_cf$eif0)
  diag <- list(eif_fa = if (do_fa) e_fa$eif else NULL,
               g_fa   = if (do_fa) fa$g$g1W else NULL,
               g_cf   = if (do_cf) g1o else NULL,
               drow   = drow, arms = arm_comp,
               nuisance_weights = nuisance_weights,                # [PKG-EDIT] (4) recorded
               cf     = cf_extra)                                  # [PKG-EDIT] (5) additions, NULL without the cf arm
  list(results = do.call(rbind, res), diagnostics = diag)
}
