# Compatibility with tag v0.1.3 (added with 0.1.3.9000).
# For old-style calls -- arguments that exist in 0.1.3 -- the results, the diagnostics, the
# fold of every PSU and the state of the random-number generator after the call must equal
# those recorded from the unmodified package built from the tag
# (fixtures/make_v013_contract_fixture.R). Bit-for-bit: no tolerance, and none to be added.

v013 <- function() {
  f <- testthat::test_path("fixtures", "ref_v013_contract.rds")
  skip_if_not(file.exists(f), "v0.1.3 fixture missing")
  ref <- readRDS(f)
  now <- vapply(names(ref$versions), function(p)
    if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else NA_character_,
    character(1))
  skip_if(!identical(unname(now), unname(ref$versions)),
          "dependency versions differ from those of the v0.1.3 fixture")
  ref
}

v013_calls <- function() {
  L4  <- c("L1", "L2", "L3", "L4")
  obs <- sim_draw(42L); des <- sim_design(obs)
  tf  <- tiny_frame(H = 3L, J = 6L, n0 = 15L, seed = 5L); tf$dom <- tf$x2 > -1
  tdes <- survey::svydesign(ids = ~cluster, strata = ~strata, weights = ~weight, data = tf)
  nh  <- nh_frame(); ndes <- nh_design(nh)
  pp  <- rep(2L, 30L); pp[30L] <- 3L
  nh3 <- nh_frame(psu_per = pp); ndes3 <- nh_design(nh3)
  rt  <- rare_trt_frame(31L); rdes <- tiny_design(rt)
  sp  <- separated_frame(41L); sdes <- tiny_design(sp)
  lib3 <- c("SL.glm", "SL.gam", "SL.glmnet")
  list(
    equiv_glm_all = function() svytmle(des, "Y", "A", L4, learners = "SL.glm", arms = "all"),
    equiv_full_all = function() svytmle(des, "Y", "A", L4, learners = c("SL.glm", "SL.earth", "SL.glmnet"), arms = "all"),
    sim_cf_glm = function() svytmle(des, "Y", "A", L4, learners = "SL.glm"),
    sim_cf_glm_survey = function() svytmle(des, "Y", "A", L4, learners = "SL.glm", nuisance_weights = "survey"),
    tiny_dom_all_2lrn = function() svytmle(tdes, "Y", "A", c("x1", "x2", "f1"), learners = c("SL.glm", "SL.glmnet"),
                                           subset = ~dom, arms = "all", cf_folds = 3L),
    nh_paper_like = function() svytmle(ndes, "Y", "A", nh_covs, learners = lib3, subset = ~dom, arms = "cf",
                                       cf_folds = 2L, g_bound = 0.05, level = 0.95, nuisance_weights = "survey"),
    nh_cf_default_folds = function() svytmle(ndes, "Y", "A", nh_covs, learners = "SL.glm"),
    nh_three_psu = function() svytmle(ndes3, "Y", "A", nh_covs, learners = "SL.glm", nuisance_weights = "survey"),
    sim_aipw_glm = function() svyaipw(des, "Y", "A", L4, learners = "SL.glm"),
    tiny_dom_aipw_survey = function() svyaipw(tdes, "Y", "A", c("x1", "x2", "f1"), learners = c("SL.glm", "SL.glmnet"),
                                              subset = ~dom, arms = "cf", cf_folds = 3L, nuisance_weights = "survey"),
    nh_aipw_2folds = function() svyaipw(ndes, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 2L),
    sim_gaussian_cf = function() svytmle(des, "Y", "A", L4, learners = "SL.glm", arms = "cf", family = "gaussian"),
    sim_replicate_cf_fa = function() svytmle(des, "Y", "A", L4, learners = "SL.glm", arms = c("fa", "cf"), variance = "replicate"),
    rare_trt_prescreen = function() svytmle(rdes, "Y", "A", c("x1", "x2", "f1", "x3", "x4"), learners = "SL.glm"),
    separated_att_refit = function() svytmle(sdes, "Y", "A", c("x1", "x2"), learners = "SL.glm"),
    mi_ambient = function() svytmle_mi(list(tiny_design(tiny_frame(seed = 21L)), tiny_design(tiny_frame(seed = 22L))),
                                       "Y", "A", c("x1", "x2"), learners = "SL.glm"))
}

replay_v013 <- function(nm, ref, calls) {
  rc <- ref$cases[[nm]]
  set.seed(rc$seed)
  f <- suppressMessages(suppressWarnings(calls[[nm]]()))
  rng <- .Random.seed
  expect_identical(f$results, rc$results, label = paste(nm, "results"))
  expect_identical(f$diagnostics, rc$diagnostics, label = paste(nm, "diagnostics"))
  expect_identical(rng, rc$rng, label = paste(nm, "state of the random-number generator"))
  if (!inherits(f, "svytmle_mi")) {           # the fold of every PSU, through the returned field
    expect_identical(canon_folds(f$folds$stratum, f$folds$psu, f$folds$fold), rc$folds[[1L]],
                     label = paste(nm, "folds"))
    expect_identical(f$cf_diagnostics$folds_used, rc$V_eff[[1L]], label = paste(nm, "folds used"))
  }
  invisible(f)
}

test_that("old-style calls reproduce v0.1.3 bit-for-bit: results, diagnostics, folds, RNG state", {
  skip_on_cran()
  ref <- v013(); calls <- v013_calls()
  expect_setequal(names(calls), names(ref$cases))
  for (nm in setdiff(names(ref$cases), c("equiv_full_all", "nh_paper_like")))
    replay_v013(nm, ref, calls)
})

test_that("the shape of the paper's configuration, as an old-style call, reproduces v0.1.3", {
  skip_on_cran()
  skip_if_not_installed("gam"); skip_if_not_installed("glmnet")
  ref <- v013(); calls <- v013_calls()
  f <- replay_v013("nh_paper_like", ref, calls)
  # 30 strata of two PSUs, two folds requested and used: rule (S), although not in strict mode
  expect_identical(f$scope$rule, "S")
})

test_that("the default three-learner call of test-equivalence.R reproduces v0.1.3", {
  skip_on_cran()
  skip_if(Sys.getenv("SVYTMLE_EXTENDED") != "1",
          "set SVYTMLE_EXTENDED=1 for the full-library v0.1.3 comparison (a few minutes)")
  skip_if_not_installed("earth"); skip_if_not_installed("glmnet")
  ref <- v013(); calls <- v013_calls()
  replay_v013("equiv_full_all", ref, calls)
})

test_that("options that use no random numbers leave an old-style call as it was", {
  skip_on_cran()
  ref <- v013()
  nh <- nh_frame(); ndes <- nh_design(nh)
  rc <- ref$cases$nh_cf_default_folds
  set.seed(rc$seed)
  f <- suppressWarnings(svytmle(ndes, "Y", "A", nh_covs, learners = "SL.glm",
                                aipw = TRUE, return_oof = TRUE, rare_level_min = 3))
  expect_identical(f$results[1L, ], rc$results)          # the TMLE row
  expect_identical(f$diagnostics, rc$diagnostics)
  expect_identical(.Random.seed, rc$rng)
  expect_identical(f$results$method, c("Fully-Aware-CF", "AIPW-CF"))
  # the diagnostic that predicts from the kept fits runs after the estimates
  set.seed(rc$seed)
  f2 <- suppressWarnings(svytmle(ndes, "Y", "A", nh_covs, learners = "SL.glm", fold_disagreement = TRUE))
  expect_identical(f2$results, rc$results)
  expect_identical(.Random.seed, rc$rng)                 # SL.glm predicts without random numbers
})

test_that("explicit defaults of the new arguments equal omitting them", {
  skip_on_cran()
  ref <- v013()
  obs <- sim_draw(42L); des <- sim_design(obs)
  rc <- ref$cases$sim_cf_glm_survey
  set.seed(rc$seed)
  f <- suppressWarnings(svytmle(des, "Y", "A", c("L1", "L2", "L3", "L4"), learners = "SL.glm",
                                nuisance_weights = "survey", fold_rule = "psu_within_strata",
                                strict_folds = FALSE, folds = NULL, aipw = FALSE, return_oof = FALSE,
                                fold_disagreement = FALSE, rare_level_min = 0))
  expect_identical(f$results, rc$results)
  expect_identical(f$diagnostics, rc$diagnostics)
  expect_identical(.Random.seed, rc$rng)
  rc <- ref$cases$nh_aipw_2folds
  nh <- nh_frame(); ndes <- nh_design(nh)
  set.seed(rc$seed)
  a <- suppressWarnings(svyaipw(ndes, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 2L,
                                fold_rule = "psu_within_strata", strict_folds = FALSE, folds = NULL,
                                rare_level_min = 0))
  expect_identical(a$results, rc$results)
  expect_identical(a$diagnostics, rc$diagnostics)
  expect_identical(.Random.seed, rc$rng)
})

test_that("the fields of 0.1.3 are all present, in their order, before the added ones", {
  f013 <- c("results", "diagnostics", "g_fa", "g_cf", "arm_components", "design_cols", "inpop", "nest",
            "family", "estimator", "variance", "replicate_type", "call", "outcome", "treatment",
            "covariates", "covariate_columns", "learners", "arms", "level", "g_bound", "cf_folds",
            "nuisance_weights", "n", "n_domain", "n_psu", "n_strata", "extraction")
  set.seed(2)
  fit <- svytmle(tiny_design(), "Y", "A", c("x1", "x2"), learners = "SL.glm")
  expect_identical(names(fit)[seq_along(f013)], f013)
  expect_identical(names(fit$diagnostics), c("eps_cf", "g_cf_min", "g_cf_max", "cf_V_eff"))
  expect_identical(names(fit$results), c("method", "b", "se", "df", "lcl", "ucl"))
  a013 <- c("results", "diagnostics", "family", "estimator", "call", "outcome", "treatment", "covariates",
            "covariate_columns", "learners", "arms", "level", "g_bound", "cf_folds", "nuisance_weights",
            "n", "n_domain", "n_psu", "n_strata", "extraction")
  set.seed(2)
  afit <- suppressWarnings(svyaipw(tiny_design(), "Y", "A", c("x1", "x2"), learners = "SL.glm"))
  expect_identical(names(afit)[seq_along(a013)], a013)
  # formals: the arguments of 0.1.3 keep their order and defaults; the new ones follow
  old <- c("design", "outcome", "treatment", "covariates", "learners", "subset", "arms", "family",
           "variance", "replicate_type", "cf_folds", "inner_cv_folds", "g_bound", "level",
           "nuisance_weights")
  expect_identical(names(formals(svytmle))[seq_along(old)], old)
  expect_identical(eval(formals(svytmle)$fold_rule)[1L], "psu_within_strata")
  for (a in c("strict_folds", "aipw", "return_oof", "fold_disagreement"))
    expect_identical(formals(svytmle)[[a]], FALSE)
  expect_null(formals(svytmle)$folds)
  expect_identical(formals(svytmle)$rare_level_min, 0)
})
