# The estimates and what is returned with them, against an independent calculation in base R
# from the same out-of-fold fitted values (0.1.3.9000; contract changes 3, 4, 7, 9).
# Tolerances. Quantities that are arithmetic on the fitted values (AIPW, its variance, the score
# at zero, the information, shares) are compared at 1e-12. The targeted estimate depends on the
# root of two score equations, which tmle finds by iteratively reweighted least squares and the
# reference by Newton's method to machine precision: fluctuation 1e-6, estimate, standard error
# and targeted fit 1e-8.

full_design_ref <- function(fit, nh) {
  o <- fit$oof
  list(o = o,
       aipw = ref_aipw(o$Y, o$A, o$weight, o$Q1, o$Q0, o$g),
       tmle = ref_tmle(o$Y, o$A, o$weight, o$Q1, o$Q0, o$g, lower = fit$cf_diagnostics$tmle_gbound),
       var  = function(z) ref_var_full(z, o$row, nh$stratum, nh$psu, nh$w))
}

test_that("AIPW and TMLE from one set of fits equal the reference (whole sample, rule S)", {
  nh <- nh_frame(m = 16L); des <- nh_design(nh)
  set.seed(21)
  fit <- svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 2L, strict_folds = TRUE,
                 aipw = TRUE, return_oof = TRUE)
  r <- full_design_ref(fit, nh); o <- r$o
  # the returned fitted values: truncation at g_bound, clipping at 0.001
  expect_identical(o$g,  clip01(o$g_raw, 0.05, 0.95))
  expect_identical(o$Q1, clip01(o$Q1_raw, 1e-3, 1 - 1e-3))
  expect_identical(o$Q0, clip01(o$Q0_raw, 1e-3, 1 - 1e-3))
  # AIPW row
  ai <- fit$results[fit$results$method == "AIPW-CF", ]
  expect_equal(ai$b, r$aipw$psi, tolerance = 1e-12)
  expect_equal(ai$se^2, r$var(r$aipw$score), tolerance = 1e-12)
  # TMLE row
  tm <- fit$results[fit$results$method == "Fully-Aware-CF", ]
  expect_equal(tm$b, r$tmle$psi, tolerance = 1e-8)
  expect_equal(tm$se, sqrt(r$var(r$tmle$score)), tolerance = 1e-8)
  expect_identical(tm$df, 30L); expect_identical(ai$df, 30L)
  expect_equal(tm$ucl - tm$b, stats::qt(0.975, 30) * tm$se, tolerance = 1e-12)
  # targeting: fluctuation, score at zero, information; the targeted fit is not clipped again
  expect_equal(fit$targeting$epsilon, r$tmle$eps, tolerance = 1e-6)
  expect_equal(fit$targeting$score0, r$tmle$score0, tolerance = 1e-12)
  expect_equal(fit$targeting$information, r$tmle$information, tolerance = 1e-12)
  expect_true(all(fit$targeting$solved))
  expect_identical(unname(fit$targeting$within_truncation), unname(abs(fit$targeting$epsilon) <= 0.05))
  expect_lt(max(abs(fit$targeting$score_at_epsilon)), 1e-8)
  expect_true(all(abs(fit$targeting$epsilon) <= fit$targeting$bound))
  expect_equal(o$Q1_star, r$tmle$Q1s, tolerance = 1e-8)
  expect_equal(o$Q0_star, r$tmle$Q0s, tolerance = 1e-8)
  expect_equal(stats::qlogis(o$Q1_star) - stats::qlogis(o$Q1), fit$targeting$epsilon[["a1"]] / o$g, tolerance = 1e-10)
  expect_equal(stats::qlogis(o$Q0_star) - stats::qlogis(o$Q0), fit$targeting$epsilon[["a0"]] / (1 - o$g), tolerance = 1e-10)
  # the old diagnostic is the larger of the two fluctuations
  expect_identical(fit$diagnostics$eps_cf, max(abs(fit$targeting$epsilon)))
  # identity (3) of the theory: the targeted estimate is the weighted mean of the targeted score
  sc <- o$A / o$g * (o$Y - o$Q1_star) - (1 - o$A) / (1 - o$g) * (o$Y - o$Q0_star) + o$Q1_star - o$Q0_star
  expect_equal(sum(o$weight * sc) / sum(o$weight), tm$b, tolerance = 1e-8)
})

test_that("the variance of a subpopulation is computed on the full design", {
  nh <- nh_frame(m = 16L)
  nh$dom2 <- nh$dom & !(nh$stratum == 3L & nh$psu == 2L)   # one PSU without a member of the domain
  des <- nh_design(nh)
  for (dom in c("dom", "dom2")) {
    set.seed(22)
    fit <- suppressWarnings(svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 2L,
                                    subset = stats::as.formula(paste0("~", dom)), aipw = TRUE, return_oof = TRUE))
    r <- full_design_ref(fit, nh); o <- r$o
    expect_identical(o$row, which(nh[[dom]]))
    ai <- fit$results[fit$results$method == "AIPW-CF", ]
    tm <- fit$results[fit$results$method == "Fully-Aware-CF", ]
    expect_equal(ai$b, r$aipw$psi, tolerance = 1e-12)
    expect_equal(ai$se^2, r$var(r$aipw$score), tolerance = 1e-12, label = paste(dom, "AIPW variance on the full design"))
    expect_equal(tm$b, r$tmle$psi, tolerance = 1e-8)
    expect_equal(tm$se, sqrt(r$var(r$tmle$score)), tolerance = 1e-8, label = paste(dom, "TMLE variance on the full design"))
    # the variance of the domain rows taken as a design of their own is a different number
    # when a PSU is empty: its partner is then alone in its stratum
    if (dom == "dom2") {
      expect_identical(nrow(fit$folds), 59L)
      # the empty PSU stays in its pair with total zero: the stratum's term is the square of the other total
      t3 <- sum(o$weight[o$stratum == 3L] * (r$aipw$score[o$stratum == 3L])) / sum(o$weight)
      v_other <- r$var(r$aipw$score) - t3^2
      keep <- o$stratum != 3L
      tot <- tapply((o$weight * r$aipw$score / sum(o$weight))[keep], paste(o$stratum, o$psu)[keep], sum)
      st  <- tapply(o$stratum[keep], paste(o$stratum, o$psu)[keep], function(x) x[1])
      expect_equal(v_other, sum(tapply(tot, st, function(t) (t[1] - t[2])^2)), tolerance = 1e-12)
      expect_false(fit$scope$covered)
      expect_match(paste(fit$scope$why_not, collapse = " "), "fold assignment of every design PSU")
      expect_identical(ai$df, 29L)                   # survey's count: PSUs with members minus strata
    } else {
      expect_identical(ai$df, 30L)
    }
  }
})

test_that("rule W and weighted fits: AIPW and TMLE equal the reference", {
  nh <- nh_frame(m = 16L); des <- nh_design(nh)
  set.seed(23)
  fit <- suppressWarnings(svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 5L,
                                  nuisance_weights = "survey", fold_rule = "whole_strata", strict_folds = TRUE,
                                  subset = ~dom, aipw = TRUE, return_oof = TRUE))
  r <- full_design_ref(fit, nh)
  ai <- fit$results[2L, ]; tm <- fit$results[1L, ]
  expect_equal(ai$b, r$aipw$psi, tolerance = 1e-12)
  expect_equal(ai$se^2, r$var(r$aipw$score), tolerance = 1e-12)
  expect_equal(tm$b, r$tmle$psi, tolerance = 1e-8)
  expect_equal(tm$se, sqrt(r$var(r$tmle$score)), tolerance = 1e-8)
  expect_equal(fit$targeting$score0, r$tmle$score0, tolerance = 1e-12)
  expect_equal(fit$targeting$information, r$tmle$information, tolerance = 1e-12)
})

test_that("the AIPW row equals svyaipw() on the same folds, and sharing changes nothing else", {
  nh <- nh_frame(m = 16L); des <- nh_design(nh)
  set.seed(24); f0 <- svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 2L)
  r0 <- .Random.seed
  set.seed(24); f1 <- svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 2L, aipw = TRUE)
  expect_identical(.Random.seed, r0)
  expect_identical(f1$results[1L, ], f0$results)
  expect_identical(f1$arm_components, f0$arm_components)   # no AIPW entry: riskratio() and others see what they saw
  set.seed(1)
  a <- suppressWarnings(svyaipw(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 2L, arms = "cf", folds = f1$folds))
  expect_equal(f1$results$b[2L], a$results$b, tolerance = 1e-12)
  expect_equal(f1$results$se[2L], a$results$se, tolerance = 1e-12)
  expect_identical(f1$results$df[2L], a$results$df)
  # methods work with the added row; the TMLE row stays the primary one
  expect_named(coef(f1), "Fully-Aware-CF")
  expect_identical(rownames(confint(f1)), c("Fully-Aware-CF", "AIPW-CF"))
  expect_identical(rownames(confint(f1, parm = "aipw_cf")), "AIPW-CF")
  expect_output(print(f1), "AIPW-CF")
  expect_identical(tidy(f1)$term, c("Fully-Aware-CF", "AIPW-CF"))
})

test_that("shares outside the bounds, internal bound of tmle, versions and settings are reported", {
  sp <- separated_frame(41L); des <- tiny_design(sp)     # strong separation, n = 400
  set.seed(25)
  fit <- suppressWarnings(svytmle(des, "Y", "A", c("x1", "x2"), learners = "SL.glm", cf_folds = 2L,
                                  aipw = TRUE, return_oof = TRUE))
  o <- fit$oof; d <- fit$cf_diagnostics
  expect_gt(d$g_raw_outside, 0)
  expect_identical(d$g_raw_outside, mean(o$g_raw < 0.05 | o$g_raw > 0.95))
  expect_identical(d$g_raw_below, mean(o$g_raw < 0.05))
  expect_identical(d$g_raw_above, mean(o$g_raw > 0.95))
  expect_equal(d$g_raw_outside_weighted, sum(o$weight * (o$g_raw < 0.05 | o$g_raw > 0.95)) / sum(o$weight), tolerance = 1e-12)
  expect_identical(c(d$g_raw_min, d$g_raw_max), range(o$g_raw))
  expect_identical(d$q_raw_outside, mean(o$Q1_raw < 1e-3 | o$Q1_raw > 1 - 1e-3 | o$Q0_raw < 1e-3 | o$Q0_raw > 1 - 1e-3))
  # the same definition as svyaipw()'s own diagnostic
  set.seed(1)
  a <- suppressWarnings(svyaipw(des, "Y", "A", c("x1", "x2"), learners = "SL.glm", cf_folds = 2L, folds = fit$folds))
  expect_identical(a$diagnostics$g_cf_outside_floor, d$g_raw_outside)
  # tmle's internal bound: 5 / sqrt(n) / log(n), inactive here (n = 400)
  n <- nrow(sp)
  expect_identical(d$tmle_gbound, 5 / sqrt(n) / log(n))
  expect_false(d$tmle_gbound_active)
  expect_identical(fit$tmle_settings,
                   list(fluctuation = "logistic", target.gwt = FALSE, gbound = 5 / sqrt(n) / log(n),
                        alpha = 0.9995, automate = FALSE, B = 1, prescreenW.g = TRUE, evalATT = TRUE))
  expect_named(fit$versions, c("svytmle", "tmle", "SuperLearner", "survey", "R"))
  expect_identical(fit$versions[["tmle"]], as.character(utils::packageVersion("tmle")))
  expect_identical(fit$versions[["svytmle"]], as.character(utils::packageVersion("svytmle")))
  # the estimates still equal the reference where propensities are truncated
  r <- list(aipw = ref_aipw(o$Y, o$A, o$weight, o$Q1, o$Q0, o$g),
            tmle = ref_tmle(o$Y, o$A, o$weight, o$Q1, o$Q0, o$g, lower = d$tmle_gbound))
  expect_equal(fit$results$b[2L], r$aipw$psi, tolerance = 1e-12)
  expect_equal(fit$results$b[1L], r$tmle$psi, tolerance = 1e-8)
})

test_that("a small sample in which tmle's internal bound acts: reported, and the reference follows it", {
  tf <- tiny_frame(H = 3L, J = 6L, n0 = 15L, seed = 5L)   # n = 270: bound 0.0544 > 0.05
  set.seed(260)
  tf$A <- stats::rbinom(nrow(tf), 1, stats::plogis(2.2 * tf$x1))
  des <- tiny_design(tf)
  set.seed(26)
  fit <- suppressWarnings(svytmle(des, "Y", "A", c("x1", "x2"), learners = "SL.glm", cf_folds = 3L, return_oof = TRUE))
  d <- fit$cf_diagnostics; o <- fit$oof
  expect_true(d$tmle_gbound_active)
  expect_gt(d$tmle_gbound, 0.05)
  r <- ref_tmle(o$Y, o$A, o$weight, o$Q1, o$Q0, o$g, lower = d$tmle_gbound)
  expect_equal(fit$results$b, r$psi, tolerance = 1e-8)
  expect_equal(fit$targeting$score0, r$score0, tolerance = 1e-12)
  expect_false(fit$scope$covered)
  expect_match(paste(fit$scope$why_not, collapse = " "), "internal bound")
})

test_that("disagreement between the fits of the folds", {
  nh <- nh_frame(m = 16L); des <- nh_design(nh)
  set.seed(27)
  fit <- svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 2L, fold_disagreement = TRUE, return_oof = TRUE)
  fd <- fit$fold_disagreement; ff <- fit$fold_fits; o <- fit$oof
  expect_named(fd, c("fold", "rms_Q1", "rms_Q0", "rms_inv_g", "rms_inv_1mg", "rms_g", "norm"))
  expect_identical(fd$fold, 1:2)
  expect_equal(fd$norm[1L], fd$norm[2L], tolerance = 1e-12)   # two folds: both are half the distance
  # the fit of the fold a person is in, at that person, is the out-of-fold value
  expect_equal(ff$g[cbind(seq_len(nrow(o)), o$fold)], o$g, tolerance = 1e-12)
  expect_equal(ff$Q1[cbind(seq_len(nrow(o)), o$fold)], o$Q1, tolerance = 1e-12)
  # reference from the returned values: weighted root mean square of the difference of the two fits
  w <- o$weight; rms <- function(x) sqrt(sum(w * x^2) / sum(w))
  d12 <- sqrt(rms(ff$Q1[, 1] - ff$Q1[, 2])^2 + rms(ff$Q0[, 1] - ff$Q0[, 2])^2 +
              rms(1 / ff$g[, 1] - 1 / ff$g[, 2])^2 + rms(1 / (1 - ff$g[, 1]) - 1 / (1 - ff$g[, 2]))^2)
  expect_equal(2 * fd$norm[1L], d12, tolerance = 1e-12)
  expect_equal(2 * fd$rms_g[1L], rms(ff$g[, 1] - ff$g[, 2]), tolerance = 1e-12)
  expect_gt(fd$norm[1L], 0)
  # five folds
  set.seed(27)
  f5 <- suppressWarnings(svytmle(des, "Y", "A", nh_covs, learners = "SL.glm", cf_folds = 5L,
                                 fold_rule = "whole_strata", fold_disagreement = TRUE))
  expect_identical(nrow(f5$fold_disagreement), 5L)
  expect_null(f5$fold_fits)                                    # only with return_oof = TRUE
})
