# =====================================================================
# contract.R -- what the wrappers add to a fitted object since 0.1.3.9000
#
# Helpers for the fields that svytmle() and svyaipw() return beside those of
# 0.1.3: the fold of every PSU, the versions of the packages that computed the
# fit, counts of categorical levels in the training folds, and a statement of
# whether the computation is the one a stated result is about. None of them
# draws a random number, and none changes an existing field.
# =====================================================================

# versions of the packages that determine the numbers
.pkg_versions <- function() {
  v <- function(p) as.character(utils::packageVersion(p))
  c(svytmle = v("svytmle"), tmle = v("tmle"), SuperLearner = v("SuperLearner"),
    survey = v("survey"), R = paste(R.version$major, R.version$minor, sep = "."))
}

# the fold of every analysed PSU: one row per (stratum, PSU) pair, in the types
# of the design's own columns, with the number of analysed persons
.fold_table <- function(strata, cluster, fold) {
  key   <- paste(strata, cluster, sep = "\r")
  first <- !duplicated(key)
  tab <- data.frame(stratum = strata[first], psu = cluster[first],
                    fold = as.integer(fold)[first], stringsAsFactors = FALSE)
  tab$n <- as.integer(table(factor(key, levels = key[first])))
  tab <- tab[order(tab$stratum, tab$psu), , drop = FALSE]
  rownames(tab) <- NULL
  tab
}

# persons per level of every categorical covariate in the TRAINING data of each
# fold (the rows outside the fold), in all and by exposure group. Categorical:
# factor, character, logical, or numeric with no value other than 0 and 1.
.level_fold_counts <- function(covdf, A, fold) {
  fold <- as.integer(fold)
  vs <- sort(unique(fold))
  out <- list()
  for (nm in names(covdf)) {
    x <- covdf[[nm]]
    categorical <- is.factor(x) || is.character(x) || is.logical(x) ||
      (is.numeric(x) && all(x %in% c(0, 1)))
    if (!categorical) next
    lev <- if (is.factor(x)) levels(x) else sort(unique(as.character(x)))
    xc  <- as.character(x)
    for (l in lev) {
      hit <- xc == l
      for (v in vs) {
        tr <- fold != v
        out[[length(out) + 1L]] <- data.frame(
          covariate = nm, level = l, fold = v, n_train = sum(hit & tr),
          n_train_exposed = sum(hit & tr & A == 1), n_train_unexposed = sum(hit & tr & A == 0),
          stringsAsFactors = FALSE)
      }
    }
  }
  if (!length(out)) return(NULL)
  tab <- do.call(rbind, out)
  rownames(tab) <- NULL
  tab
}

.warn_rare_levels <- function(tab, rare_level_min) {
  if (is.null(tab) || !(rare_level_min > 0)) return(invisible(NULL))
  bad <- tab[tab$n_train < rare_level_min, , drop = FALSE]
  if (!nrow(bad)) return(invisible(NULL))
  bad <- bad[order(bad$n_train), , drop = FALSE]
  w1  <- bad[1L, ]
  n_lev <- nrow(unique(bad[, c("covariate", "level")]))
  warning(n_lev, " level(s) of categorical covariates have fewer than ", rare_level_min,
          " persons in the training data of a cross-fitting fold (smallest: covariate ",
          sQuote(w1$covariate), ", level ", sQuote(w1$level), ", fold ", w1$fold, ": ", w1$n_train,
          "). A level that is absent from a training fold gives a rank-deficient fit that treats it ",
          "as the reference level; a level with very few persons can give fitted probabilities of ",
          "exactly 0 or 1. See the `level_counts` element of the fit.", call. = FALSE)
  invisible(NULL)
}

# Is the computation the one for which a result is stated?
# The result in question (in preparation; see ?svytmle, "Designs that draw one
# PSU per stratum") treats cross-fitted AIPW and the TMLE with one pooled
# targeting step when whole blocks are held out and the variance is estimated
# from pairs of blocks. In the design object a PSU is a block and a stratum is a
# pair. `covered = TRUE` describes the COMPUTATION only.
.theory_scope <- function(info, fold_tab, strata_all, cluster_all, inpop, family, variance,
                          tmle_internal, targeting, supplied_folds = NULL) {
  why <- character(0); notes <- character(0)
  if (!identical(family, "binomial"))
    why <- c(why, "the outcome is continuous (family = \"gaussian\"); the result is for an outcome in [0, 1] fitted and clipped as a probability")
  if (!identical(variance, "linearization"))
    why <- c(why, "the variance is a replicate-weight variance; the result is for the paired linearization variance")
  psu_all <- unique(data.frame(s = as.character(strata_all), c = as.character(cluster_all),
                               stringsAsFactors = FALSE))
  per_all <- table(psu_all$s)
  if (any(per_all != 2L))
    why <- c(why, paste0(sum(per_all != 2L), " stratum/strata of the design hold other than two PSUs; the variance estimator of the result is a sum over pairs"))
  fold_assignment_known <- TRUE
  if (!is.null(inpop) && !all(inpop)) {
    in_dom <- unique(paste(as.character(strata_all)[inpop], as.character(cluster_all)[inpop], sep = "\r"))
    n_empty <- nrow(psu_all) - length(in_dom)
    if (n_empty > 0L) {
      notes <- c(notes, paste0(n_empty, " design PSU(s) have zero sampled domain members and contribute zero ",
                               "to the paired variance. The theorem conditions on positive population domain counts. ",
                               "Design degrees of freedom use PSUs with analysed rows and may fall below the number of pairs. ",
                               "Retain the original full-design fold table to verify future fits."))
      if (inherits(supplied_folds, "svytmle")) supplied_folds <- supplied_folds$folds
      key <- paste(psu_all$s, psu_all$c, sep = "\r")
      ix <- match(key, paste(supplied_folds$stratum, supplied_folds$psu, sep = "\r"))
      if (!anyNA(ix) && length(unique(supplied_folds$fold[ix])) == info$V_used) {
        fold_tab <- supplied_folds[ix, c("stratum", "psu", "fold"), drop = FALSE]
        fold_tab$fold <- as.integer(fold_tab$fold)
      } else {
        fold_assignment_known <- FALSE
        why <- c(why, "The fold assignment of every design PSU cannot be verified from the analysed rows; supply a full-design fold table.")
      }
    }
  }
  # which rule do the realized folds follow?
  per_str <- split(fold_tab$fold, as.character(fold_tab$stratum))
  n_psu   <- vapply(per_str, length, integer(1))
  n_fold  <- vapply(per_str, function(f) length(unique(f)), integer(1))
  rule <- NA_character_
  if (info$V_used == 2L && all(n_psu == 2L) && all(n_fold == 2L)) {
    rule <- "S"
  } else if (all(n_fold == 1L) && all(n_psu == 2L)) {
    strata_per_fold <- table(vapply(per_str, function(f) f[1L], integer(1)))
    if (length(unique(as.integer(strata_per_fold))) == 1L) rule <- "W"
    else why <- c(why, "whole strata are held out, but the folds hold unequal numbers of strata; rule (W) has equal folds")
  }
  if (is.na(rule) && fold_assignment_known && !any(grepl("unequal numbers of strata", why)))
    why <- c(why, "the realized folds are neither rule (S) (two folds, one PSU of every two-PSU stratum in each) nor rule (W) (whole two-PSU strata in equal folds)")
  if (!identical(info$V_requested, info$V_used))
    why <- c(why, paste0("the number of folds was changed from the ", info$V_requested, " requested to ", info$V_used,
                         "; the result takes the number of folds as chosen in advance (strict_folds = TRUE stops instead)"))
  if (isTRUE(tmle_internal$active))
    why <- c(why, sprintf("tmle's internal bound (%.4f for this number of rows) exceeds g_bound, so the propensity is in effect truncated at that bound and not at g_bound",
                          tmle_internal$gbound))
  if (isTRUE(info$supplied))
    notes <- c(notes, "the folds were supplied; that they were drawn at random, independently of the data, is not checked")
  else if (!isTRUE(info$strict))
    notes <- c(notes, "strict_folds = FALSE: the requested number of folds was honoured here, but would have been reduced silently on a design that does not allow it")
  if (identical(family, "binomial")) {
    if (!all(targeting$solved))
      notes <- c(notes, sprintf("in this sample a targeting equation is not solved to within %g", targeting$tolerance))
    if (!all(targeting$within_truncation))
      notes <- c(notes, "in this sample a fluctuation exceeds the truncation level; the argument for the targeted estimator works on the event that it does not")
  }
  list(rule = rule, covered = length(why) == 0L, why_not = why, notes = notes,
       meaning = paste(
         "covered = TRUE says that the computation is the one a stated result is about:",
         "whole PSUs held out by fold rule (S) or (W), fits on the training folds only,",
         "truncation and clipping at fixed levels, one pooled targeting step that is not",
         "clipped afterwards, and the variance from pairs of PSUs on the full design.",
         "It says nothing about the assumptions of that result, which no software can check:",
         "known inclusion weights, PSUs that are independent blocks, positivity at the",
         "truncation level, and convergence of the fits."))
}
