# From the manuscript checkout at c51c76f, run this script with the same three
# arguments as the manuscript driver: <NHANES raw cache> <library containing 0.1.4> estimate.
# Evaluating only through the primary fit leaves the paper's archived folds and outputs untouched.
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L, args[3] == "estimate")
driver <- parse("application/analysis_2015_2018.R")
primary <- quote(P <- fit_one(d$analysed, label = "primary: TMLE, rule (S), weighted fits"))
i <- which(vapply(driver, identical, logical(1), y = primary))
stopifnot(length(i) == 1L)
eval(driver[seq_len(i)], globalenv())
stopifnot(as.character(packageVersion("svytmle")) == "0.1.4",
          identical(P$fit$folds, readRDS("application/analysis_2015_2018_folds_estimate.rds")))
report <- readLines("application/interaction_sensitivity.out")
stopifnot(identical(capture.output(show(P)), report[startsWith(report, P$label)]))
set.seed(SEED)
expanded <- svytmle(des, "Y", "A", COVX, subset = d$analysed, learners = c(LIB, "SL.ranger"),
  arms = "cf", cf_folds = 2L, strict_folds = TRUE, folds = P$fit$folds,
  nuisance_weights = "survey", g_bound = G_BOUND, aipw = TRUE, return_learner_weights = TRUE)
row <- expanded$results[expanded$results$method == "Fully-Aware-CF", ]
observed <- round(as.numeric(unlist(row[c("b","se","lcl","ucl")])), 4)
stopifnot(identical(observed, c(.0256,.0170,-.0091,.0602)), row$df == 30,
          all(expanded$targeting$solved), identical(expanded$folds, P$fit$folds))
forest <- subset(expanded$learner_weights, learner == "SL.ranger_All")
reported <- read.table(text = report[grep("^ fold +target +weight",report) + 0:4], header = TRUE)
stopifnot(identical(as.integer(forest$fold), as.integer(reported$fold)),
          identical(forest$regression, reported$target), max(abs(forest$weight - reported$weight)) < 1e-6)
show(P)
print(row)
print(forest, row.names = FALSE)
cat("Both paper estimates and intervals, all 60 unit assignments and four forest weights reproduced.\n")
