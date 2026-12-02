# dump per-example frame metadata for the vignettes
for (id in c("E1", "E2", "E3", "E4")) {
  o <- readRDS(file.path(Sys.getenv("SVYTMLE_ANALYTIC", "../Survey-TMLE-codes/nhanes/analytic"),
                         paste0(id, "_imputed.rds")))
  s <- which(o$inpop)
  cat("==", id, "|", attr(o, "example"), "\n")
  cat("covs:", paste(attr(o, "covs"), collapse = ", "), "\n")
  cat("n_full:", nrow(o), " n_domain:", length(s),
      " A_prev:", round(mean(o$A[s]), 4), " Y_prev:", round(mean(o$Y[s]), 4), "\n")
  cat("strata:", length(unique(o$SDMVSTRA[s])),
      " psu:", length(unique(paste(o$SDMVSTRA[s], o$SDMVPSU[s]))),
      " cycles:", paste(sort(unique(o$SDDSRVYR[s])), collapse = ","), "\n")
  fac <- names(o)[vapply(o, is.factor, logical(1))]
  cat("factor covs:", paste(intersect(attr(o, "covs"), fac), collapse = ", "), "\n\n")
}
