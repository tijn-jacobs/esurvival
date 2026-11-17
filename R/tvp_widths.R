#' Default window widths of the time-varying prequential estimator
#'
#' The window widths over which the time-varying prequential (TVP) test averages by default:
#' \deqn{\{L n^{-1/3},\ L/12,\ L/6,\ L/3,\ \infty\}.}
#' The width \eqn{L n^{-1/3}} shrinks with the sample size and balances the
#' variance and the bias of the estimate. The fixed widths follow slow changes
#' of the hazard ratio, and \eqn{\infty} suits a constant hazard ratio. To
#' change the grid, start from it, for example
#' `h = c(tvp_widths(L, n), L / 24)`.
#'
#' @param L The planned length of follow-up, in the time unit of the data.
#'   Fix it in the design, not from the observed follow-up.
#' @param n The total sample size of the two groups.
#'
#' @return A numeric vector of five window widths.
#'
#' @examples
#' tvp_widths(L = 5, n = 400)
#'
#' @seealso [esurvdiff()]
#' @export
tvp_widths <- function(L, n) {
  if (!is.numeric(L) || length(L) != 1L || !is.finite(L) || L <= 0) {
    stop("`L` must be a single positive finite number.")
  }
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1) {
    stop("`n` must be a single positive number.")
  }
  L * c(n^(-1 / 3), 1 / 12, 1 / 6, 1 / 3, Inf)
}
