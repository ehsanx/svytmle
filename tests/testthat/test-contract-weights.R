# Training weights of nuisance_weights = "survey" when whole strata are held out (0.1.3.9000).
# Decision: the factor m_h / m_train,h exists for a stratum with a PSU in the training fold and
# for no other. With whole strata held out every training stratum is complete, the factor is 1,
# and the training weights are the survey weights divided by their mean over the training rows.
# Nothing is done for the strata that are held out, and their absence is not warned about.

test_that(".cf_train_weights with whole strata held out: plain survey weights, mean one", {
  d <- nh_frame(n_strata = 10L, m = 10L)
  set.seed(3)
  fold <- make_cf_folds(d$stratum, d$psu, V = 5L, rule = "whole_strata")
  for (v in 1:5) {
    tr <- which(fold != v)
    expect_silent(wt <- .cf_train_weights(d$w, d$stratum, d$psu, fold, v, held_out_whole = TRUE))
    expect_identical(wt, d$w[tr] / mean(d$w[tr]))          # the factor is exactly 1
    expect_equal(mean(wt), 1)
  }
  # the same folds without the flag: the factor is the same, and 0.1.3's warning is kept
  expect_warning(wt0 <- .cf_train_weights(d$w, d$stratum, d$psu, fold, 1L), "have no PSU in cross-fit training fold")
  expect_identical(wt0, d$w[fold != 1L] / mean(d$w[fold != 1L]))
})

test_that(".cf_train_weights is unchanged for folds inside strata, three-PSU strata included", {
  strata  <- c(1, 1, 1, 1, 2, 2)
  cluster <- c("a", "a", "b", "c", "d", "e")
  fold    <- c(1, 1, 2, 2, 1, 2)
  w       <- c(2, 2, 4, 6, 1, 3)
  expect_equal(.cf_train_weights(w, strata, cluster, fold, 1), c(6, 9, 6) / 7)     # as in 0.1.2
  expect_identical(.cf_train_weights(w, strata, cluster, fold, 1, held_out_whole = TRUE),
                   .cf_train_weights(w, strata, cluster, fold, 1))
})

test_that("whole strata with weighted fits: no warning for held-out strata, fits use the plain training weights", {
  nh <- nh_frame(m = 14L); des <- nh_design(nh)
  msgs <- character(0)
  set.seed(12)
  fit <- withCallingHandlers(
    svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 5L, nuisance_weights = "survey",
            fold_rule = "whole_strata", strict_folds = TRUE, aipw = TRUE, return_oof = TRUE),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("have no PSU in cross-fit training fold", msgs)))
  # reference: glm on the rows outside each fold, weights w / mean(w) over those rows
  o <- fit$oof
  X <- as.data.frame(stats::model.matrix(~ ., nh[, nh_covs])[, -1, drop = FALSE])
  ref <- ref_glm_oof(X, o$Y, o$A, o$fold, train_w = function(tr, v) o$weight[tr] / mean(o$weight[tr]))
  expect_equal(o$Q1_raw, ref$Q1, tolerance = 1e-10)
  expect_equal(o$Q0_raw, ref$Q0, tolerance = 1e-10)
  expect_equal(o$g_raw,  ref$g,  tolerance = 1e-10)
  # and they differ from unweighted fits on the same folds
  set.seed(12)
  fu <- suppressWarnings(svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 5L,
                                 fold_rule = "whole_strata", folds = fit$folds, return_oof = TRUE))
  expect_gt(max(abs(fu$oof$g_raw - o$g_raw)), 1e-4)
  refu <- ref_glm_oof(X, o$Y, o$A, o$fold)
  expect_equal(fu$oof$g_raw, refu$g, tolerance = 1e-10)
})

test_that("folds inside strata with weighted fits: fitted values follow m_h / m_train,h", {
  pp <- rep(2L, 12L); pp[c(3L, 7L)] <- 3L
  nh <- nh_frame(n_strata = 12L, psu_per = pp, m = 30L); des <- nh_design(nh)
  set.seed(13)
  fit <- suppressWarnings(svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 2L,
                                  nuisance_weights = "survey", return_oof = TRUE))
  o <- fit$oof
  psu <- paste(o$stratum, o$psu)
  m_h <- tapply(psu, o$stratum, function(x) length(unique(x)))
  tw <- function(tr, v) {
    m_tr <- tapply(psu[tr], o$stratum[tr], function(x) length(unique(x)))
    s <- as.character(o$stratum[tr])
    wt <- o$weight[tr] * as.numeric(m_h[s] / m_tr[s])
    wt / mean(wt)
  }
  X <- as.data.frame(stats::model.matrix(~ ., nh[, nh_covs])[, -1, drop = FALSE])
  ref <- ref_glm_oof(X, o$Y, o$A, o$fold, train_w = tw)
  expect_equal(o$g_raw, ref$g, tolerance = 1e-10)
  expect_equal(o$Q1_raw, ref$Q1, tolerance = 1e-10)
  # with a three-PSU stratum the factor is not constant, so plain training weights give other fits
  ref_plain <- ref_glm_oof(X, o$Y, o$A, o$fold, train_w = function(tr, v) o$weight[tr] / mean(o$weight[tr]))
  expect_gt(max(abs(ref_plain$g - o$g_raw)), 1e-6)
})

test_that("supplied folds that hold out whole strata are treated as that design", {
  nh <- nh_frame(m = 14L); des <- nh_design(nh)
  set.seed(14)
  fw <- suppressWarnings(svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 5L,
                                 nuisance_weights = "survey", fold_rule = "whole_strata", return_oof = TRUE))
  msgs <- character(0)
  set.seed(14)
  f2 <- withCallingHandlers(
    svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 5L, nuisance_weights = "survey",
            folds = fw$folds, return_oof = TRUE),      # fold_rule left at its default
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("have no PSU in cross-fit training fold", msgs)))
  expect_identical(f2$cf_diagnostics$fold_shape, "whole_strata")
  expect_identical(f2$cf_diagnostics$fold_rule, "supplied")
  expect_equal(f2$oof$g_raw, fw$oof$g_raw, tolerance = 1e-12)
})
