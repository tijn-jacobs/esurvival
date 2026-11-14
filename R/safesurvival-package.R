#' safesurvival: Test martingales for right-censored data
#'
#' Two-sample tests for right-censored data built from test martingales. The
#' type I error is at most \eqn{\alpha} at every sample size, also when the
#' data are inspected after every event. The main function is [esurvdiff()].
#' The weights are described in [weights], [settings] and [weight_oracle()].
#'
#' @references
#' de Roos, D. and Jacobs, T. (2026). Test martingales for right-censored
#'   data. arXiv:XXXX.XXXXX. \doi{10.48550/arXiv.XXXX.XXXXX}
#'
#' @keywords internal
#' @useDynLib safesurvival, .registration = TRUE
#' @importFrom Rcpp sourceCpp
"_PACKAGE"
