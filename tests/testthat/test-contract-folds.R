# Fold rules, strict mode, returned folds and saved folds (0.1.3.9000; contract changes 1, 2, 10)

fold_by_psu <- function(strata, cluster, fold) {
  first <- !duplicated(paste(strata, cluster))
  data.frame(s = strata[first], c = cluster[first], f = as.integer(fold)[first])
}

test_that("whole strata: both PSUs of a stratum share a fold, and folds are equal when V divides S", {
  d <- nh_frame(n_strata = 30L, m = 12L)
  set.seed(4)
  fold <- make_cf_folds(d$stratum, d$psu, V = 5L, rule = "whole_strata")
  expect_identical(attr(fold, "V_eff"), 5L)
  expect_identical(attr(fold, "unit"), "stratum")
  k <- fold_by_psu(d$stratum, d$psu, fold)
  expect_true(all(tapply(k$f, k$s, function(f) length(unique(f))) == 1L))   # never split
  expect_identical(as.integer(table(k$f)), rep(12L, 5L))                    # 6 strata = 12 PSUs per fold
  # an independent draw with the same seed: labels rep_len(1:V, S) permuted over the sorted strata
  set.seed(4)
  sf <- sample(rep_len(1:5, 30L))
  expect_identical(as.integer(fold), sf[match(d$stratum, sort(unique(d$stratum)))])
})

test_that("whole strata: unequal folds differ by one stratum, and V is reduced to the number of strata", {
  d <- nh_frame(n_strata = 7L, m = 10L)
  set.seed(1)
  fold <- make_cf_folds(d$stratum, d$psu, V = 3L, rule = "whole_strata")
  per <- table(tapply(as.integer(fold), d$stratum, function(f) f[1L]))
  expect_identical(sort(as.integer(per)), c(2L, 2L, 3L))
  set.seed(1)
  fold9 <- make_cf_folds(d$stratum, d$psu, V = 9L, rule = "whole_strata")
  expect_identical(attr(fold9, "V_eff"), 7L)          # silent reduction, as for the other rule
  d1 <- d[d$stratum == 1L, ]
  expect_error(make_cf_folds(d1$stratum, d1$psu, V = 2L, rule = "whole_strata"), "at least two strata")
})

test_that("whole strata: every stratum is equally likely to be in every fold", {
  d <- nh_frame(n_strata = 10L, m = 6L)
  first <- !duplicated(d$stratum)
  set.seed(99)
  hits <- vapply(1:3000, function(i)
    make_cf_folds(d$stratum, d$psu, V = 5L, rule = "whole_strata")[first] == 1L, logical(10))
  expect_lt(max(abs(rowMeans(hits) - 1 / 5)), 0.03)
  expect_identical(unique(colSums(hits)), 2)          # exactly two strata in fold 1 in every draw
})

test_that("strict mode stops where the default reduces the number of folds silently", {
  d <- nh_frame(n_strata = 30L, m = 12L)              # two PSUs per stratum
  set.seed(2); f5 <- make_cf_folds(d$stratum, d$psu, V = 5L)
  expect_identical(attr(f5, "V_eff"), 2L)             # the silent reduction of 0.1.3, kept
  expect_error(make_cf_folds(d$stratum, d$psu, V = 5L, strict = TRUE), "cannot be honoured")
  set.seed(2); f2 <- make_cf_folds(d$stratum, d$psu, V = 2L, strict = TRUE)
  expect_identical(as.integer(f2), as.integer(f5))    # same draw: strict changes no random number
  expect_error(make_cf_folds(d$stratum, d$psu, V = 4L, rule = "whole_strata", strict = TRUE),
               "divides 30")
  expect_error(make_cf_folds(d$stratum, d$psu, V = 31L, rule = "whole_strata", strict = TRUE),
               "cannot be honoured")
  expect_silent(make_cf_folds(d$stratum, d$psu, V = 5L, rule = "whole_strata", strict = TRUE))
})

test_that("the default rule draws exactly as in 0.1.3 (an independent draw with the same seed)", {
  d <- nh_frame(n_strata = 12L, psu_per = rep(c(2L, 3L), 6L), m = 8L)
  set.seed(8); fold <- make_cf_folds(d$stratum, d$psu, V = 2L)
  k <- fold_by_psu(d$stratum, d$psu, fold)
  set.seed(8)
  ref <- unlist(lapply(sort(unique(k$s)), function(h) sample(rep_len(1:2, sum(k$s == h)))))
  expect_identical(k$f[order(k$s)], ref)
})

test_that("svytmle() returns the fold of every analysed PSU, and it is the partition that was used", {
  nh <- nh_frame(m = 14L); des <- nh_design(nh)
  set.seed(5)
  fit <- svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 2L, return_oof = TRUE)
  expect_named(fit$folds, c("stratum", "psu", "fold", "n"))
  expect_identical(nrow(fit$folds), 60L)
  expect_identical(sum(fit$folds$n), nrow(nh))
  expect_true(all(tapply(fit$folds$fold, fit$folds$stratum, function(f) setequal(f, 1:2))))
  # the per-person folds of the returned fitted values agree with the PSU table
  m <- match(paste(fit$oof$stratum, fit$oof$psu), paste(fit$folds$stratum, fit$folds$psu))
  expect_identical(fit$oof$fold, fit$folds$fold[m])
  expect_identical(fit$oof$row, seq_len(nrow(nh)))
  expect_identical(fit$cf_diagnostics$folds_requested, 2L)
  expect_identical(fit$cf_diagnostics$folds_used, 2L)
  set.seed(5)
  fit5 <- svytmle(des, "Y", "A", nh_covs, learners = "SL.glm")           # 5 requested
  expect_identical(fit5$cf_diagnostics$folds_requested, 5L)
  expect_identical(fit5$cf_diagnostics$folds_used, 2L)
  expect_identical(fit5$diagnostics$cf_V_eff, 2L)                        # the old field, unchanged
  expect_identical(fit5$folds, fit$folds)                                # same seed, same draw
  expect_error(svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", strict_folds = TRUE),
               "cannot be honoured")
})

test_that("saved folds replace the partition and nothing else", {
  skip_on_cran()
  nh <- nh_frame(m = 14L); des <- nh_design(nh)
  lib <- c("SL.glm", "SL.glmnet")                    # internal cross-validation uses random numbers
  set.seed(31); f1 <- suppressWarnings(svytmle(des, "Y", "A", nh_covs, learners = lib, cf_folds = 2L))
  r1 <- .Random.seed
  # same seed, the folds f1 returned: the same fit, the same generator state
  set.seed(31); f2 <- suppressWarnings(svytmle(des, "Y", "A", nh_covs, learners = lib, cf_folds = 2L, folds = f1$folds))
  expect_identical(f2$results, f1$results)
  expect_identical(.Random.seed, r1)
  expect_identical(f2$folds, f1$folds)
  expect_true(f2$cf_diagnostics$folds_supplied)
  # the fit object itself is accepted
  set.seed(31); f3 <- suppressWarnings(svytmle(des, "Y", "A", nh_covs, learners = lib, cf_folds = 2L, folds = f1))
  expect_identical(f3$results, f1$results)
  # another seed: the partition stays, only the learners' internal splits change
  set.seed(32); f4 <- suppressWarnings(svytmle(des, "Y", "A", nh_covs, learners = lib, cf_folds = 2L, folds = f1$folds))
  expect_identical(f4$folds, f1$folds)
  set.seed(32); f5 <- suppressWarnings(svytmle(des, "Y", "A", nh_covs, learners = lib, cf_folds = 2L))
  expect_false(identical(f5$folds, f1$folds))        # without `folds`, seed 32 draws other folds
  # folds given in another row order and as character columns are matched on the (stratum, PSU) pair
  sh <- f1$folds[sample(nrow(f1$folds)), ]
  sh$stratum <- as.character(sh$stratum); sh$psu <- as.character(sh$psu)
  set.seed(31); f6 <- suppressWarnings(svytmle(des, "Y", "A", nh_covs, learners = lib, cf_folds = 2L, folds = sh))
  expect_identical(f6$results, f1$results)
})

test_that("saved folds can be reused on a subpopulation and by svyaipw(); bad folds are refused", {
  nh <- nh_frame(m = 14L); des <- nh_design(nh)
  set.seed(6); f1 <- svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 2L)
  set.seed(7)
  fd <- svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 2L, subset = ~dom, folds = f1$folds)
  m <- match(paste(fd$folds$stratum, fd$folds$psu), paste(f1$folds$stratum, f1$folds$psu))
  expect_identical(fd$folds$fold, f1$folds$fold[m])
  set.seed(7)
  a <- suppressWarnings(svyaipw(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 2L, arms = "cf", folds = f1$folds))
  expect_identical(a$folds[, c("stratum", "psu", "fold")], f1$folds[, c("stratum", "psu", "fold")])
  # refused: a PSU without an entry, a PSU listed twice, bad labels, one fold only, wrong count in strict mode
  expect_error(svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", folds = f1$folds[-1L, ]), "no entry for 1 analysed PSU")
  expect_error(svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", folds = rbind(f1$folds, f1$folds[1L, ])), "more than once")
  bad <- f1$folds; bad$fold[1L] <- 1.5
  expect_error(svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", folds = bad), "whole numbers")
  one <- f1$folds; one$fold <- 1L
  expect_error(svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", folds = one), "one fold")
  expect_error(svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", folds = list(1, 2)), "data frame")
  expect_error(svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 5L, strict_folds = TRUE,
                       folds = f1$folds), "form 2 folds")
  # entries for PSUs that are not analysed are ignored
  extra <- rbind(f1$folds, data.frame(stratum = 99L, psu = 1L, fold = 2L, n = 0L))
  set.seed(6); fx <- svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 2L, folds = extra)
  expect_identical(fx$results, f1$results)
})

test_that("whole-strata folds end to end: five folds of six strata, AIPW and TMLE on the same fits", {
  nh <- nh_frame(m = 14L); des <- nh_design(nh)
  set.seed(9)
  fw <- suppressWarnings(svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 5L,
                                 fold_rule = "whole_strata", strict_folds = TRUE, aipw = TRUE))
  expect_identical(fw$cf_diagnostics$folds_used, 5L)
  expect_identical(fw$cf_diagnostics$fold_shape, "whole_strata")
  expect_identical(as.integer(table(fw$folds$fold)), rep(12L, 5L))
  expect_true(all(tapply(fw$folds$fold, fw$folds$stratum, function(f) length(unique(f))) == 1L))
  expect_identical(fw$results$method, c("Fully-Aware-CF", "AIPW-CF"))
  expect_identical(fw$results$df, c(30L, 30L))        # the variance is on the pairs, whatever the folds
  expect_identical(fw$scope$rule, "W")
  expect_true(fw$scope$covered)
  # svyaipw() accepts the rule too
  set.seed(9)
  aw <- suppressWarnings(svyaipw(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 5L, arms = "cf",
                                 fold_rule = "whole_strata", strict_folds = TRUE))
  expect_identical(as.integer(table(aw$folds$fold)), rep(12L, 5L))
  expect_identical(aw$cf_diagnostics$fold_rule, "whole_strata")
})
