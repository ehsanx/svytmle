test_that("ensemble weights come from the original fits and reporting preserves the estimate and RNG", {
  design <- tiny_design()
  run <- function(weights) svytmle(design, "Y", "A", c("x1", "x2"),
    learners = c("SL.glm", "SL.mean"), cf_folds = 2L, return_learner_weights = weights)
  set.seed(424); original <- run(FALSE); end <- .Random.seed
  set.seed(424); fit <- run(TRUE)
  expect_identical(.Random.seed, end)
  expect_identical(fit$results, original$results)
  expect_null(original$learner_weights)
  weights <- fit$learner_weights
  expect_equal(nrow(weights), 8L)
  expect_setequal(weights$learner, c("SL.glm_All", "SL.mean_All"))
  expect_setequal(weights$regression, c("outcome", "propensity"))
  expect_equal(as.vector(tapply(weights$weight, list(weights$fold, weights$regression), sum)), rep(1, 4))
  expect_output(print(fit, estimand_label = "standardized prevalence difference"), "standardized prevalence difference")
  expect_output(print(original), "population ATE")
})

test_that("a complete supplied assignment can verify empty sampled domain units", {
  nh <- nh_frame()
  nh$dom2 <- nh$dom & !(nh$stratum == 3L & nh$psu == 2L)
  design <- nh_design(nh)
  set.seed(51)
  full <- svytmle(design, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 2L, strict_folds = TRUE)
  set.seed(51)
  domain <- suppressWarnings(svytmle(design, "Y", "A", nh_covs, learners = "SL.glm",
    subset = ~dom2, folds = full$folds, cf_folds = 2L, strict_folds = TRUE))
  expect_identical(domain$scope$rule, "S")
  expect_true(domain$scope$covered)
  expect_match(paste(domain$scope$notes, collapse = " "), "positive population domain counts")
  expect_match(paste(domain$scope$notes, collapse = " "), "degrees of freedom")
  expect_equal(domain$results$df, 29L)

  # A table read from another program may store whole-number fold IDs as doubles.
  whole <- full$folds
  strata <- unique(whole$stratum)
  whole$fold <- as.numeric(1L + (match(whole$stratum, strata) %% 2L))
  set.seed(51)
  domain_w <- svytmle(design, "Y", "A", nh_covs, learners = "SL.glm",
    subset = ~dom2, folds = whole, cf_folds = 2L, strict_folds = TRUE)
  expect_identical(domain_w$scope$rule, "W")
  expect_true(domain_w$scope$covered)
})
