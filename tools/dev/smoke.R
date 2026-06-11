# quick smoke: load the package (pkgload), simulate, run all arms with SL.glm
pkgload::load_all("E:/GitHub/svytmle", quiet = TRUE)
pop <- make_population("standard", "simple", truth_M = 1e4L)
obs <- draw_sample(pop, sample_seed = 7L)
cat("n =", nrow(obs), " df_design =", attr(obs, "checks")$df_design, "\n")
des <- survey::svydesign(ids = ~cluster, strata = ~strata, weights = ~weight, data = obs)
set.seed(1)
t0 <- proc.time()[3]
fit <- svytmle(des, outcome = "Y", treatment = "A",
               covariates = c("L1", "L2", "L3", "L4"),
               learners = "SL.glm", arms = "all")
cat(sprintf("[%.1fs]\n", proc.time()[3] - t0))
print(fit)
print(summary(fit))
print(coef(fit)); print(confint(fit))
# default arms = "cf" path
set.seed(1)
fit2 <- svytmle(des, outcome = "Y", treatment = "A",
                covariates = c("L1", "L2", "L3", "L4"), learners = "SL.glm")
print(fit2$results)
cat("truth psi:", pop$truth$psi, "\n")
