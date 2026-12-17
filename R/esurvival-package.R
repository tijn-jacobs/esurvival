#' esurvival: Test martingales for right-censored data
#'
#' Two-sample tests for right-censored data built from test martingales. The
#' type I error is at most \eqn{\alpha} at every sample size, also when the
#' data are inspected after every event. With competing risks, the tests
#' compare the cause-specific hazards of one cause, several causes or all
#' causes. The main function is [esurvdiff()].
#' The weights are described in [weights], [settings] and [weight_oracle()].
#'
#' @references
#' De Roos, D. and Jacobs, T. (2026). Test martingales for right-censored
#'   data. arXiv preprint arXiv:2612.12826.
#'   <https://arxiv.org/abs/2612.12826>
#'
#' @keywords internal
#' @useDynLib esurvival, .registration = TRUE
#' @importFrom Rcpp sourceCpp
"_PACKAGE"
