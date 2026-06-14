# P1 feature smoke: family=gaussian, riskratio/oddsratio, svytmle_mi, svyaipw,
# confint(level=), as.data.frame, overlap. SL.glm for speed.
suppressMessages(pkgload::load_all("E:/GitHub/svytmle", quiet = TRUE))
ok <- function(tag, expr) {
  r <- tryCatch({ expr; "PASS" }, error = function(e) paste("FAIL:", conditionMessage(e)))
  cat(sprintf("[%-22s] %s\n", tag, r))
}
pop <- make_population("standard", "simple", truth_M = 1e4L)
obs <- draw_sample(pop, sample_seed = 7L)
des <- survey::svydesign(ids = ~cluster, strata = ~strata, weights = ~weight, data = obs)

# 1. regression: default cf still works
set.seed(1)
fit <- svytmle(des, "Y", "A", c("L1","L2","L3","L4"), learners = "SL.glm")
ok("cf default", stopifnot(fit$results$method == "Fully-Aware-CF", is.finite(fit$results$b)))

# 2. arms='all' still runs (single-learner SL.glm correctly SKIPS the CV arm ->
#    4 rows: fa/pa/na/cf; CV needs >=2 learners, as in the reference engine)
set.seed(1)
fit_all <- suppressWarnings(
  svytmle(des, "Y", "A", c("L1","L2","L3","L4"), learners = "SL.glm", arms = "all"))
ok("arms=all (4 rows, SL.glm)", stopifnot(nrow(fit_all$results) == 4L,
   !("Fully-Aware-CV" %in% fit_all$results$method)))

# 3. RR/OR from a fit (need fa+cf components -> arms='all' or c('fa','cf'))
set.seed(1)
fit2 <- svytmle(des, "Y", "A", c("L1","L2","L3","L4"), learners = "SL.glm", arms = c("fa","cf"))
rr <- riskratio(fit2); orr <- oddsratio(fit2)
ok("riskratio(cf)", stopifnot(rr$estimand == "RR", is.finite(rr$est), rr$lo < rr$est, rr$est < rr$hi))
ok("oddsratio(cf)", stopifnot(orr$estimand == "OR", is.finite(orr$est)))
ok("riskratio(fa)", stopifnot(is.finite(riskratio(fit2, arm = "fa")$est)))

# 4. family='gaussian' (continuous bounded outcome)
obs2 <- obs; obs2$Ycont <- pmin(pmax(0.3*obs$Y + 0.1*obs$L1 + 0.5, 0), 1)
des2 <- survey::svydesign(ids = ~cluster, strata = ~strata, weights = ~weight, data = obs2)
set.seed(1)
fitg <- svytmle(des2, "Ycont", "A", c("L1","L2","L3","L4"), learners = "SL.glm",
                family = "gaussian", arms = c("fa","cf"))
ok("family=gaussian", stopifnot(identical(fitg$family, "gaussian"), is.finite(fitg$results$b[1])))
ok("gaussian RR(ratio)", stopifnot(riskratio(fitg)$estimand == "RR"))
ok("gaussian OR errors", {
  e <- tryCatch(oddsratio(fitg), error = function(e) "err"); stopifnot(identical(e, "err")) })

# 5. svytmle_mi: pool over a few designs
designs <- lapply(1:4, function(k)
  survey::svydesign(ids = ~cluster, strata = ~strata, weights = ~weight,
                    data = draw_sample(pop, sample_seed = 100L + k)))
mi <- svytmle_mi(designs, "Y", "A", c("L1","L2","L3","L4"), learners = "SL.glm", seed = 1L)
ok("svytmle_mi", stopifnot(inherits(mi, "svytmle_mi"), mi$M == 4L,
                            mi$results$method == "Fully-Aware-CF",
                            is.finite(mi$results$fmi), mi$results$se > 0))

# 6. svyaipw: AIPW comparator
set.seed(1)
ai <- svyaipw(des, "Y", "A", c("L1","L2","L3","L4"), learners = "SL.glm")
ok("svyaipw (2 arms)", stopifnot(inherits(ai, "svyaipw"), nrow(ai$results) == 2L,
                                  all(c("AIPW-SF","AIPW-CF") %in% ai$results$method),
                                  ai$results$se_jkn > 0, ai$results$se_lin > 0))

# 7. methods: confint re-level, as.data.frame, overlap, print
ok("confint default", stopifnot(nrow(confint(fit)) == 1L))
ci90 <- confint(fit, level = 0.90)
ok("confint(level=.9)", stopifnot((ci90[1,2]-ci90[1,1]) < (confint(fit)[1,2]-confint(fit)[1,1])))
ok("as.data.frame", stopifnot(is.data.frame(as.data.frame(fit)),
                               "conf.low" %in% names(as.data.frame(fit))))
ok("overlap", stopifnot(is.data.frame(overlap(fit2)), "pct_at_floor" %in% names(overlap(fit2))))
ok("print cf 'certified'", stopifnot(any(grepl("certified", capture.output(print(fit))))))
ok("print aipw label", stopifnot(any(grepl("AIPW", capture.output(print(ai))))))
ok("print mi label", stopifnot(any(grepl("MI-pooled", capture.output(print(mi))))))
cat("\n--- sample output ---\n"); print(rr); print(ai$results); print(mi$results[, c("method","b","se","df","lcl","ucl","fmi")])
cat("\nSMOKE_P1 DONE\n")
