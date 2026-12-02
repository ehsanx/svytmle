# From the package root, supply a library installed from commit 859d5b2.
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
.libPaths(c(args[1L], .libPaths()))
library(svytmle)
stopifnot(as.character(packageVersion("svytmle")) == "0.1.3.9000")
source("tests/testthat/helper-contract.R")
source("tests/testthat/helper-paired-pin.R")
deps <- c("survey", "tmle", "SuperLearner", "surveyCV", "glmnet", "gam", "nnls")
versions <- vapply(deps, function(p) as.character(packageVersion(p)), character(1))
saveRDS(list(commit = "859d5b2", R = as.character(getRversion()), platform = R.version$platform,
             versions = versions, values = paired_pin_values()),
        "tests/testthat/fixtures/ref_paired_859d5b2.rds", version = 3)
