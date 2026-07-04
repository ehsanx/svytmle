pkgload::load_all(".", quiet = TRUE)
source("./tests/testthat/helper-sim.R")
dat <- tiny_frame()
des <- tiny_design(dat)
set.seed(2)
out <- tryCatch(svytmle(des, "Y", "A", "x1", learners = "SL.glm"),
                error = function(e) {cat("ERROR:", conditionMessage(e), "\n"); NULL})
if (!is.null(out)) print(out$results)
traceback()
