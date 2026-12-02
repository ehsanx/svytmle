# Synthetic regression case for the settings used by the paired-stratum paper.
paired_pin_values <- function() {
  design <- nh_design(nh_frame(m = 12L))
  set.seed(20261123L)
  fit <- svytmle(design, "Y", "A", nh_covs, subset = ~dom, arms = "cf",
                 learners = c("SL.glm", "SL.gam", "SL.glmnet"),
                 strict_folds = TRUE, cf_folds = 2L, nuisance_weights = "survey",
                 g_bound = 0.05, aipw = TRUE, return_oof = TRUE)
  list(results = fit$results, folds = fit$folds, oof = fit$oof,
       targeting = fit$targeting, rng = .GlobalEnv$.Random.seed)
}
