# Run from the package checkout with the candidate version installed.
# Rscript inst/equivalence/equiv_nhanes.R E3
# SVYTMLE_REF selects the reference checkout. SVYTMLE_ANALYTIC can supply rebuilt frames.
# Optional SVYTMLE_J2 selects the archived single-imputation output directory.
# With no example arguments, verify the archive only. Explicit examples each perform two fits.
ids <- commandArgs(trailingOnly = TRUE)
stopifnot(all(ids %in% paste0("E", 1:4)))
archive <- Sys.getenv("SVYTMLE_J2")
fields <- c("b", "se", "lcl", "ucl", "df")
if (nzchar(archive)) {
  runs <- read.csv(file.path(archive, "R06_mi_summary.csv"))
  published <- read.csv("inst/extdata/nhanes_five_arm_preview.csv")
  key <- function(x) paste(x$example, x$method)
  ix <- match(key(published), key(runs))
  stopifnot(nrow(published) == 20L, !anyNA(ix), !anyDuplicated(key(runs)),
            all(runs$M[ix] == 1L))
  for (nm in fields) stopifnot(all.equal(published[[nm]], runs[[nm]][ix], tolerance = 1e-12))
  cat("All 20 published rows match the July ARC single-imputation archive.\n")
}
if (!length(ids) && !nzchar(archive)) stop("Supply an example ID or set SVYTMLE_J2 to the archived output folder.")
if (length(ids)) {
  suppressPackageStartupMessages({library(svytmle); library(survey); library(surveyCV); library(tmle)})
  ref <- Sys.getenv("SVYTMLE_REF", "../Survey-TMLE-codes")
  analytic <- Sys.getenv("SVYTMLE_ANALYTIC", file.path(ref, "Nhanes", "analytic"))
  reference <- new.env()
  paths <- file.path(ref, c("R", "codes"), "estimators.R")
  stopifnot(any(file.exists(paths)))
  sys.source(paths[file.exists(paths)][1L], envir = reference)
  learners <- c("SL.glm", "SL.earth", "SL.glmnet")
}
for (id in ids) {
  obs <- readRDS(file.path(analytic, paste0(id, "_imputed.rds")))
  covs <- attr(obs, "covs")
  domain <- which(obs$inpop)
  mm <- model.matrix(~ ., droplevels(obs[domain, covs, drop = FALSE]))[, -1, drop = FALSE]
  cols <- make.names(colnames(mm), unique = TRUE)
  engine_data <- obs
  for (j in seq_along(cols)) {
    engine_data[[cols[j]]] <- NA_real_
    engine_data[[cols[j]]][domain] <- mm[, j]
  }
  engine_data$strata <- obs$SDMVSTRA
  engine_data$cluster <- obs$SDMVPSU
  engine_data$weight <- obs$WTMEC_POOLED
  des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTMEC_POOLED, data = obs, nest = TRUE)
  set.seed(20260607L)
  expected <- reference$run_estimators(engine_data, learners = learners, V_cf = 5L,
    inner_cv_folds = 5L, W_cols = cols, nest = TRUE, inpop = obs$inpop)$results
  expected$lcl <- expected$b - qt(.975, expected$df) * expected$se
  expected$ucl <- expected$b + qt(.975, expected$df) * expected$se
  set.seed(20260607L)
  fit <- svytmle(des, "Y", "A", covs, learners = learners, subset = ~inpop, arms = "all")
  stopifnot(identical(expected$method, fit$results$method))
  for (field in fields) stopifnot(max(abs(fit$results[[field]] - expected[[field]])) < 1e-10)
  print(fit$results[, c("method", fields)])
  cat(id, ": all five arms match the local corrected reference.\n")
}
