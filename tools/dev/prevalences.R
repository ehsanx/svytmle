for (id in c("E1", "E2", "E3", "E4")) {
  o <- readRDS(file.path(Sys.getenv("SVYTMLE_ANALYTIC", "../Survey-TMLE-codes/nhanes/analytic"),
                         paste0(id, "_imputed.rds")))
  s <- which(o$inpop); w <- o$WTMEC_POOLED[s]
  cat(id,
      "A_unw", sprintf("%.4f", mean(o$A[s])),
      "Y_unw", sprintf("%.4f", mean(o$Y[s])),
      "A_wt",  sprintf("%.4f", weighted.mean(o$A[s], w)),
      "Y_wt",  sprintf("%.4f", weighted.mean(o$Y[s], w)), "\n")
}
