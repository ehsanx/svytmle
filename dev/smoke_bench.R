suppressMessages(library(svytmle))
set.seed(1)
pop <- make_population("standard", "simple", truth_M = 2e4L)
obs <- draw_sample(pop, sample_seed = 7L)
des <- survey::svydesign(ids = ~cluster, strata = ~strata, weights = ~weight, data = obs)
set.seed(1)
fit <- suppressWarnings(svytmle(des, "Y", "A", c("L1", "L2", "L3", "L4"), learners = "SL.glm"))

cat("--- variance_methods (frozen-EIF routes) ---\n")
print(suppressWarnings(variance_methods(fit, seed = 1)), row.names = FALSE)

cat("\n--- + full-refit bootstrap (B = 10) ---\n")
print(suppressWarnings(variance_methods(fit, design = des, methods = "bootstrap", B = 10, seed = 1)),
      row.names = FALSE)

cat("\n--- benchmark_compute (arms + aipw + rr_or) ---\n")
print(suppressWarnings(benchmark_compute(des, "Y", "A", c("L1", "L2", "L3", "L4"),
                                         learners = "SL.glm",
                                         what = c("arms", "aipw", "rr_or"), seed = 1)),
      row.names = FALSE)
cat("\nSMOKE OK\n")
