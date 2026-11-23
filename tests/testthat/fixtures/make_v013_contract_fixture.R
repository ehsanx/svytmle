# Generates ref_v013_contract.rds: for old-style calls (arguments that exist in 0.1.3), the
# results, the diagnostics, the fold of every PSU and the state of the random-number generator
# after the call, from the UNMODIFIED package at tag v0.1.3 (commit eecbfb7).
# test-contract-compat.R requires the current package to reproduce every case bit-for-bit.
#
# Regenerate from a build of the tag, never from a later source tree:
#   git archive v0.1.3 | tar -x -C <dir>
#   R CMD INSTALL --library=<lib> <dir>
#   Rscript --vanilla tests/testthat/fixtures/make_v013_contract_fixture.R <lib> <this repo>
# The helper files of this repository are sourced for the data sets only; they hold no
# estimation code.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2)
.libPaths(c(args[1], .libPaths()))
repo <- args[2]
suppressPackageStartupMessages({ library(survey); library(SuperLearner); library(svytmle) })
stopifnot(as.character(utils::packageVersion("svytmle")) == "0.1.3")
source(file.path(repo, "tests", "testthat", "helper-sim.R"))
source(file.path(repo, "tests", "testthat", "helper-contract.R"))
out <- file.path(repo, "tests", "testthat", "fixtures", "ref_v013_contract.rds")

# the folds the package draws: capture the arguments and the value of make_cf_folds()
ns <- asNamespace("svytmle")
cap <- new.env(); cap$folds <- list()
suppressMessages(trace("make_cf_folds", where = ns, print = FALSE, exit = quote({
  cap <- get("cap", envir = globalenv())
  cap$folds[[length(cap$folds) + 1L]] <- list(stratum = strata, psu = cluster, fold = returnValue())
})))

cases <- list()
run <- function(label, seed, expr) {
  cap$folds <- list()
  set.seed(seed)
  f <- suppressMessages(suppressWarnings(expr))
  rng <- .Random.seed
  cases[[label]] <<- list(
    seed = seed, results = f$results, diagnostics = f$diagnostics, rng = rng,
    folds = lapply(cap$folds, function(z) canon_folds(z$stratum, z$psu, z$fold)),
    V_eff = vapply(cap$folds, function(z) as.integer(attr(z$fold, "V_eff")), integer(1)))
  cat(sprintf("%-28s rows %d | fold draws %d\n", label, nrow(f$results), length(cap$folds)))
}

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

# the two calls of test-equivalence.R, whose own fixtures predate the 0.1.1 change of the
# single-fit arms (cvQinit = FALSE) and so do not match any release since
run("equiv_glm_all", 20260607L, svytmle(des, "Y", "A", L4, learners = "SL.glm", arms = "all"))
run("equiv_full_all", 20260607L, svytmle(des, "Y", "A", L4, learners = c("SL.glm", "SL.earth", "SL.glmnet"), arms = "all"))
# cross-fitted arm, both nuisance modes, default fold count
run("sim_cf_glm", 11L, svytmle(des, "Y", "A", L4, learners = "SL.glm"))
run("sim_cf_glm_survey", 12L, svytmle(des, "Y", "A", L4, learners = "SL.glm", nuisance_weights = "survey"))
# all arms on a domain, internal bound of tmle active (n = 270)
run("tiny_dom_all_2lrn", 13L, svytmle(tdes, "Y", "A", c("x1", "x2", "f1"), learners = c("SL.glm", "SL.glmnet"),
                                      subset = ~dom, arms = "all", cf_folds = 3L))
# the shape of the paper's configuration, as 0.1.3 runs it: 30 strata of two PSUs, nested ids,
# a subpopulation, the pinned library, weighted fits, two folds
run("nh_paper_like", 14L, svytmle(ndes, "Y", "A", nh_covs, learners = lib3, subset = ~dom, arms = "cf",
                                  cf_folds = 2L, g_bound = 0.05, level = 0.95, nuisance_weights = "survey"))
# the same design, default fold count: 5 requested, 2 used, silently
run("nh_cf_default_folds", 15L, svytmle(ndes, "Y", "A", nh_covs, learners = "SL.glm"))
# a stratum with three PSUs
run("nh_three_psu", 16L, svytmle(ndes3, "Y", "A", nh_covs, learners = "SL.glm", nuisance_weights = "survey"))
# AIPW comparator: both protocols; cross-fit only with weighted fits on a domain
run("sim_aipw_glm", 17L, svyaipw(des, "Y", "A", L4, learners = "SL.glm"))
run("tiny_dom_aipw_survey", 18L, svyaipw(tdes, "Y", "A", c("x1", "x2", "f1"), learners = c("SL.glm", "SL.glmnet"),
                                         subset = ~dom, arms = "cf", cf_folds = 3L, nuisance_weights = "survey"))
run("nh_aipw_2folds", 22L, svyaipw(ndes, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 2L))
# other branches of the engine
run("sim_gaussian_cf", 19L, svytmle(des, "Y", "A", L4, learners = "SL.glm", arms = "cf", family = "gaussian"))
run("sim_replicate_cf_fa", 20L, svytmle(des, "Y", "A", L4, learners = "SL.glm", arms = c("fa", "cf"), variance = "replicate"))
# calls in which tmle() itself consumes random numbers although Q and g1W are supplied
run("rare_trt_prescreen", 23L, svytmle(rdes, "Y", "A", c("x1", "x2", "f1", "x3", "x4"), learners = "SL.glm"))
run("separated_att_refit", 24L, svytmle(sdes, "Y", "A", c("x1", "x2"), learners = "SL.glm"))
# multiple imputation on the ambient stream
run("mi_ambient", 21L, svytmle_mi(list(tiny_design(tiny_frame(seed = 21L)), tiny_design(tiny_frame(seed = 22L))),
                                  "Y", "A", c("x1", "x2"), learners = "SL.glm"))

suppressMessages(untrace("make_cf_folds", where = ns))
saveRDS(list(cases = cases,
             generated_from = "svytmle 0.1.3 at tag v0.1.3 (commit eecbfb7), installed from git archive",
             versions = vapply(c("tmle", "SuperLearner", "survey", "surveyCV", "glmnet", "gam", "earth"),
                               function(p) as.character(utils::packageVersion(p)), character(1)),
             R = R.version.string), out, version = 2)
cat("v0.1.3 contract fixture written:", length(cases), "cases ->", out, "\n")
