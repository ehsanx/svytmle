# Run in a scratch directory, using the installed pin or release candidate.
# Rscript /path/to/package/dev/check-paired-paper.R /path/to/package/vignettes/nhanes-paired-sleep.Rmd
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
article <- readLines(args[1], encoding = "UTF-8")
labels <- c("public-files", "survey-design", "primary", "forest")
for (label in labels) {
  start <- which(startsWith(article, paste0("```{r ", label, ",")))
  stopifnot(length(start) == 1L)
  end <- which(seq_along(article) > start & article == "```")[1]
  eval(parse(text = article[seq.int(start + 1L, end - 1L)]), globalenv())
}
numbers <- function(fit) {
  row <- fit$results[fit$results$method == "Fully-Aware-CF", ]
  stopifnot(nrow(row) == 1L, row$df == 30, all(fit$targeting$solved))
  as.numeric(unlist(row[c("b", "se", "lcl", "ucl")]))
}
stopifnot(identical(round(numbers(primary), 4), c(.0280, .0166, -.0060, .0620)),
          identical(round(numbers(forest), 4), c(.0256, .0170, -.0091, .0602)),
          identical(primary$folds, forest$folds), nrow(primary$folds) == 60L,
          all(table(primary$folds$stratum, primary$folds$fold) == 1L))
if (with_reporting) {
  weights <- subset(forest$learner_weights, learner == "SL.ranger_All")
  stopifnot(identical(as.integer(weights$fold), c(1L, 1L, 2L, 2L)),
            identical(weights$regression, rep(c("outcome", "propensity"), 2L)),
            identical(round(weights$weight, 6), c(.418793, .161861, .180535, .027503)))
}
print(rbind(primary = numbers(primary), forest = numbers(forest)), digits = 10)
cat("Verified vignette from public data with svytmle", as.character(packageVersion("svytmle")), "\n")
