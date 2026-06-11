# =====================================================================
# methods.R — print/summary/coef/confint for svytmle fits
# =====================================================================

# the primary (certified) row: Fully-Aware-CF when present, else the first arm
.primary_row <- function(x) {
  i <- match("Fully-Aware-CF", x$results$method)
  if (is.na(i)) 1L else i
}

#' @export
print.svytmle <- function(x, digits = 4, ...) {
  rr <- x$results
  cat(sprintf(
    "svytmle: survey-weighted TMLE of the population ATE (risk difference)\n  outcome '%s' ~ treatment '%s' | %d covariate column(s)\n  n = %d%s; %d PSUs in %d strata (design df = %d); learners: %s\n\n",
    x$outcome, x$treatment, length(x$covariate_columns),
    x$n,
    if (x$n_domain < x$n) sprintf(" (analytic domain n = %d)", x$n_domain) else "",
    x$n_psu, x$n_strata, x$n_psu - x$n_strata,
    paste(x$learners, collapse = " + ")))
  out <- rr
  num <- vapply(out, is.numeric, logical(1))
  out[num] <- lapply(out[num], function(z) round(z, digits))
  print(out, row.names = FALSE)
  i <- .primary_row(x)
  lab <- if ("Fully-Aware-CF" %in% rr$method)
    "Primary (certified cross-fitted) estimate"
  else
    "Estimate (NOT the certified cross-fitted arm; rerun with arms = \"cf\")"
  cat(sprintf(
    "\n%s: %s = %.*f, %g%% CI [%.*f, %.*f] (t, df = %d)\n",
    lab, rr$method[i], digits, rr$b[i], 100 * x$level,
    digits, rr$lcl[i], digits, rr$ucl[i], rr$df[i]))
  invisible(x)
}

#' @export
summary.svytmle <- function(object, ...) {
  structure(list(fit = object), class = "summary.svytmle")
}

#' @export
print.summary.svytmle <- function(x, digits = 4, ...) {
  f <- x$fit
  print(f, digits = digits)
  d <- f$diagnostics
  if (is.data.frame(d) && nrow(d) == 1 && ncol(d) > 0) {
    cat("\nDiagnostics:\n")
    if (!is.null(d$eps_cf))
      cat(sprintf("  CF targeting |epsilon| max: %.4g; out-of-fold g range: [%.3f, %.3f]; effective V: %d\n",
                  d$eps_cf, d$g_cf_min, d$g_cf_max, d$cf_V_eff))
    if (!is.null(d$eps_fa))
      cat(sprintf("  FA targeting |epsilon| max: %.4g; fitted g range: [%.3f, %.3f]\n",
                  d$eps_fa, d$g_fa_min, d$g_fa_max))
    cat(sprintf("  propensity truncation bound: [%.3g, %.3g]\n",
                f$g_bound, 1 - f$g_bound))
  }
  invisible(x)
}

#' @export
coef.svytmle <- function(object, ...) {
  i <- .primary_row(object)
  stats::setNames(object$results$b[i], object$results$method[i])
}

#' @export
confint.svytmle <- function(object, parm, level = NULL, ...) {
  rr <- object$results
  if (!is.null(level) && !identical(level, object$level))
    stop("the interval level is fixed at fit time (level = ", object$level,
         ", because the t reference uses the design df); refit with a ",
         "different `level`.", call. = FALSE)
  m <- as.matrix(rr[, c("lcl", "ucl")])
  rownames(m) <- rr$method
  colnames(m) <- paste0(100 * c((1 - object$level) / 2,
                                1 - (1 - object$level) / 2), " %")
  if (!missing(parm)) {
    codes <- c(fa = "Fully-Aware", pa = "Partially-Aware", na = "Non-Aware",
               cv = "Fully-Aware-CV", cf = "Fully-Aware-CF")
    parm <- ifelse(parm %in% names(codes), codes[parm], parm)
    bad <- setdiff(parm, rownames(m))
    if (length(bad))
      stop("unknown arm(s) ", paste(sQuote(bad), collapse = ", "),
           "; available: ", paste(rownames(m), collapse = ", "), call. = FALSE)
    m <- m[parm, , drop = FALSE]
  }
  m
}
