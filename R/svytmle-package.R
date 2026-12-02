#' svytmle: survey-weighted cross-fitted TMLE with design-based variance
#'
#' [svytmle()] estimates covariate-standardized contrasts from complex survey
#' data. Its primary estimator holds out whole first-stage sampling units,
#' pools their predictions for targeting, and uses stratified ultimate-cluster
#' linearization without a first-stage finite-population correction. A causal
#' interpretation requires additional identification assumptions.
#' See `vignette("theory-to-software", package = "svytmle")` for worked
#' examples of the paired and multi-PSU designs and `citation("svytmle")`
#' for the software citation.
#'
#' Not to be confused with the `survtmle` package (TMLE for *survival*
#' outcomes) or the `tmle` package (iid-data TMLE, used internally here for
#' the targeting step).
#'
#' @keywords internal
#' @import SuperLearner
#' @importFrom survey svydesign svymean SE degf as.svrepdesign withReplicates
#' @importFrom tmle tmle
#' @importFrom stats ave binomial gaussian model.matrix plogis predict qt rbinom
#'   rnorm sd uniroot var weighted.mean weights
#' @importFrom utils globalVariables
"_PACKAGE"

# non-standard evaluation used inside the primary engine (.se_des subsets
# the rebuilt design on the .inpop indicator column)
utils::globalVariables(".inpop")
