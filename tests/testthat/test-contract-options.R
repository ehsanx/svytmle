# Option checks, the warning for rare categorical levels, the scope statement and the documented
# configuration (0.1.3.9000; contract changes 5 and 8)

test_that("the new options are validated, and need the cross-fitted arm", {
  des <- tiny_design()
  cv <- c("x1", "x2")
  expect_error(svytmle(des, "Y", "A", cv, learners = "SL.glm", strict_folds = NA), "TRUE or FALSE")
  expect_error(svytmle(des, "Y", "A", cv, learners = "SL.glm", aipw = "yes"), "TRUE or FALSE")
  expect_error(svytmle(des, "Y", "A", cv, learners = "SL.glm", return_oof = c(TRUE, FALSE)), "TRUE or FALSE")
  expect_error(svytmle(des, "Y", "A", cv, learners = "SL.glm", rare_level_min = -1), "0 or larger")
  expect_error(svytmle(des, "Y", "A", cv, learners = "SL.glm", fold_rule = "by_region"), "should be one of")
  expect_error(svytmle(des, "Y", "A", cv, learners = "SL.glm", arms = "fa", aipw = TRUE), "cross-fitted arm")
  expect_error(svytmle(des, "Y", "A", cv, learners = "SL.glm", arms = "fa", fold_rule = "whole_strata"), "cross-fitted arm")
  expect_error(svytmle(des, "Y", "A", cv, learners = "SL.glm", arms = c("fa", "na"), strict_folds = TRUE), "cross-fitted arm")
  expect_error(svytmle(des, "Y", "A", cv, learners = "SL.glm", family = "gaussian", aipw = TRUE), "binary outcome")
  expect_error(svytmle(des, "Y", "A", cv, learners = "SL.glm", variance = "replicate", aipw = TRUE), "linearization")
  expect_error(svyaipw(des, "Y", "A", cv, learners = "SL.glm", arms = "sf", strict_folds = TRUE), "cross-fitted arm")
  # without the cross-fitted arm the added fields are NULL and nothing else changes
  set.seed(3)
  f <- svytmle(des, "Y", "A", cv, learners = "SL.glm", arms = "fa")
  expect_null(f$folds); expect_null(f$targeting); expect_null(f$scope); expect_null(f$cf_diagnostics)
  expect_named(f$versions, c("svytmle", "tmle", "SuperLearner", "survey", "R"))
})

test_that("counts of categorical levels in the training folds are returned, and rare levels can be warned about", {
  nh <- nh_frame(m = 14L)
  levels(nh$f3) <- c("a", "b", "c", "d")
  nh$f3[nh$stratum == 1L & nh$psu == 1L][1:4] <- "d"     # a level seen in one PSU only
  nh$b01 <- as.numeric(nh$x1 > 0)                        # numeric 0/1: categorical
  nh$lg  <- nh$x2 == 1                                   # logical: categorical
  des <- nh_design(nh)
  covs <- c("x1", "f3", "b01", "lg")
  set.seed(41)
  expect_warning(
    fit <- svytmle(des, "Y", "A", covs, learners = "SL.glm", cf_folds = 2L, rare_level_min = 5),
    "fewer than 5 persons in the training data")
  lc <- fit$level_counts
  expect_named(lc, c("covariate", "level", "fold", "n_train", "n_train_exposed", "n_train_unexposed"))
  expect_setequal(unique(lc$covariate), c("f3", "b01", "lg"))          # x1 is continuous
  expect_identical(nrow(lc), (4L + 2L + 2L) * 2L)
  expect_identical(lc$n_train_exposed + lc$n_train_unexposed, lc$n_train)
  # level d sits in one PSU: none in the training data of that PSU's fold, four in the other
  fd <- fit$folds$fold[fit$folds$stratum == 1L & fit$folds$psu == 1L]
  expect_identical(lc$n_train[lc$covariate == "f3" & lc$level == "d" & lc$fold == fd], 0L)
  expect_identical(lc$n_train[lc$covariate == "f3" & lc$level == "d" & lc$fold != fd], 4L)
  expect_identical(fit$cf_diagnostics$min_level_count, 0L)
  # a direct count for another cell
  set.seed(41)
  f2 <- suppressWarnings(svytmle(des, "Y", "A", covs, learners = "SL.glm", cf_folds = 2L, return_oof = TRUE))
  o <- f2$oof
  expect_identical(lc$n_train_exposed[lc$covariate == "lg" & lc$level == "TRUE" & lc$fold == 2L],
                   sum(nh$lg[o$row] & o$fold != 2L & o$A == 1))
  # the default gives no warning of this kind (0.1.3 gave none); the counts are returned all the same
  msgs <- character(0)
  set.seed(41)
  f0 <- withCallingHandlers(
    svytmle(des, "Y", "A", covs, learners = "SL.glm", cf_folds = 2L),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("training data of a cross-fitting fold", msgs)))
  expect_identical(f0$level_counts, lc)
  expect_identical(f0$results, f2$results)
  # no categorical covariate: NULL
  set.seed(1)
  fc <- svytmle(tiny_design(), "Y", "A", c("x1", "x2"), learners = "SL.glm")
  expect_null(fc$level_counts)
  expect_identical(fc$cf_diagnostics$min_level_count, NA_integer_)
  # svyaipw() has the same check
  set.seed(41)
  expect_warning(svyaipw(des, "Y", "A", covs, learners = "SL.glm", cf_folds = 2L, arms = "cf", rare_level_min = 5),
                 "fewer than 5 persons")
})

test_that("scope: which computations the draft theory is about", {
  nh <- nh_frame(m = 14L); des <- nh_design(nh)
  run <- function(...) { set.seed(51); suppressWarnings(svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", ...)) }
  s <- run(cf_folds = 2L, strict_folds = TRUE)$scope
  expect_identical(s$rule, "S"); expect_true(s$covered); expect_length(s$why_not, 0L)
  expect_false(any(grepl("strict_folds|supplied", s$notes)))
  expect_match(s$meaning, "says nothing about the assumptions")
  # the same folds without strict mode: covered, with a note
  s <- run(cf_folds = 2L)$scope
  expect_true(s$covered); expect_true(any(grepl("strict_folds = FALSE", s$notes)))
  # the default call: five folds requested, two used
  s <- run()$scope
  expect_identical(s$rule, "S"); expect_false(s$covered)
  expect_match(s$why_not, "changed from the 5 requested to 2")
  # rule W; and whole strata in unequal folds
  s <- run(cf_folds = 5L, fold_rule = "whole_strata", strict_folds = TRUE)$scope
  expect_identical(s$rule, "W"); expect_true(s$covered)
  s <- run(cf_folds = 4L, fold_rule = "whole_strata")$scope
  expect_true(is.na(s$rule)); expect_false(s$covered); expect_match(s$why_not, "unequal numbers of strata")
  # supplied folds: covered when of shape S, with a note that their randomness is not checked
  f <- run(cf_folds = 2L, strict_folds = TRUE)
  s <- run(cf_folds = 2L, strict_folds = TRUE, folds = f$folds)$scope
  expect_true(s$covered); expect_true(any(grepl("folds were supplied", s$notes)))
  # a continuous outcome, a replicate variance
  s <- run(cf_folds = 2L, strict_folds = TRUE, family = "gaussian")$scope
  expect_false(s$covered); expect_match(paste(s$why_not, collapse = " "), "continuous")
  s <- run(cf_folds = 2L, strict_folds = TRUE, variance = "replicate")$scope
  expect_false(s$covered); expect_match(paste(s$why_not, collapse = " "), "replicate-weight variance")
  # a stratum with three PSUs
  pp <- rep(2L, 30L); pp[30L] <- 3L
  des3 <- nh_design(nh_frame(psu_per = pp, m = 14L))
  set.seed(51)
  s <- suppressWarnings(svytmle(des3, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 2L, strict_folds = TRUE))$scope
  expect_false(s$covered)
  expect_match(paste(s$why_not, collapse = " "), "other than two PSUs")
  expect_match(paste(s$why_not, collapse = " "), "neither rule \\(S\\)")
})

test_that("the documented configuration runs and is reported as covered", {
  skip_on_cran()
  skip_if_not_installed("gam"); skip_if_not_installed("glmnet")
  nh <- nh_frame(); des <- nh_design(nh)
  set.seed(20261123)
  fit <- suppressWarnings(svytmle(des, outcome = "Y", treatment = "A", covariates = nh_covs, subset = ~dom,
                                  learners = c("SL.glm", "SL.gam", "SL.glmnet"), arms = "cf",
                                  cf_folds = 2, g_bound = 0.05, level = 0.95, nuisance_weights = "survey",
                                  fold_rule = "psu_within_strata", strict_folds = TRUE,
                                  aipw = TRUE, return_oof = TRUE))
  expect_true(fit$scope$covered)
  expect_identical(fit$scope$rule, "S")
  expect_identical(fit$results$method, c("Fully-Aware-CF", "AIPW-CF"))
  expect_identical(fit$results$df, c(30L, 30L))
  expect_identical(fit$nuisance_weights, "survey")
  expect_identical(fit$cf_diagnostics$folds_used, 2L)
  expect_true(all(fit$targeting$solved))
  # both estimators against the reference, from the returned fitted values
  o <- fit$oof
  ai <- ref_aipw(o$Y, o$A, o$weight, o$Q1, o$Q0, o$g)
  tm <- ref_tmle(o$Y, o$A, o$weight, o$Q1, o$Q0, o$g, lower = fit$cf_diagnostics$tmle_gbound)
  v  <- function(z) ref_var_full(z, o$row, nh$stratum, nh$psu, nh$w)
  expect_equal(fit$results$b[2L], ai$psi, tolerance = 1e-12)
  expect_equal(fit$results$se[2L]^2, v(ai$score), tolerance = 1e-12)
  expect_equal(fit$results$b[1L], tm$psi, tolerance = 1e-8)
  expect_equal(fit$results$se[1L], sqrt(v(tm$score)), tolerance = 1e-8)
  # the same call without the added arguments is the old-style call of the v0.1.3 fixture: the TMLE
  # row is that fit's (checked bit-for-bit in test-contract-compat.R under seed 14)
  set.seed(20261123)
  old <- suppressWarnings(svytmle(des, outcome = "Y", treatment = "A", covariates = nh_covs, subset = ~dom,
                                  learners = c("SL.glm", "SL.gam", "SL.glmnet"), arms = "cf",
                                  cf_folds = 2, g_bound = 0.05, level = 0.95, nuisance_weights = "survey"))
  expect_identical(fit$results[1L, ], old$results)
  expect_identical(fit$folds, old$folds)
})
