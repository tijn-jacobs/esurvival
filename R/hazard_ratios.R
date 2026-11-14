#' Hazard-ratio families for oracle weights
#'
#' Hazard ratios \eqn{\theta(t)} of group 2 to group 1 for use in
#' [weight_oracle()]. All functions are vectorised in every argument.
#'
#' * `hr_ph()`: the constant hazard ratio \eqn{\theta(t) = \theta}.
#' * `hr_delayed()`: \eqn{\theta(t) = 1} before the onset \eqn{t_0} and
#'   \eqn{\theta(t) = \theta} from \eqn{t_0} on.
#' * `hr_crossing()`: \eqn{\theta(t) = (t^\ast / t)^\gamma}, the hazard ratio
#'   of two Weibull distributions. It crosses one at \eqn{t^\ast}. For
#'   \eqn{\gamma > 0} group 2 has the higher hazard before \eqn{t^\ast} and
#'   the lower hazard afterwards. For \eqn{\gamma < 0} the order is reversed.
#' * `hr_waning()`: \eqn{\theta(t) = \theta} before \eqn{t_1} and
#'   \eqn{\theta(t) = 1} after \eqn{t_2}. In between, \eqn{\log\theta(t)}
#'   falls linearly to zero. For \eqn{t_1 = t_2} the effect stops abruptly.
#' * `hr_loglinear()`: \eqn{\theta(t) = \exp(\beta_0 + \beta_1 t)}.
#' * `hr_piecewise(k)`: returns the function
#'   `function(t, cut1, ..., cut<k-1>, theta1, ..., theta<k>)` of a hazard
#'   ratio that is constant on `k` pieces. It equals `theta1` before `cut1`,
#'   `theta<j>` between `cut<j-1>` and `cut<j>`, and `theta<k>` after
#'   `cut<k-1>`. The cut points must increase. A mixture can run over the cut
#'   points and the hazard ratios.
#'
#' Any other vectorised function of time and parameters works in the same
#' way.
#'
#' @param t Time.
#' @param t0 Onset of the effect.
#' @param theta Hazard ratio of group 2 to group 1 during the effect.
#' @param t_star Crossing time, where \eqn{\theta(t^\ast) = 1}.
#' @param gamma Exponent: direction and speed of the crossing.
#' @param t1,t2 Start and end of the waning period, \eqn{t_1 \le t_2}.
#' @param beta0,beta1 Intercept and slope of the log hazard ratio.
#' @param k Number of pieces, at least two.
#'
#' @return A numeric vector of hazard ratios; `hr_piecewise()` returns a
#'   hazard-ratio function.
#'
#' @examples
#' hr_delayed(c(1, 2, 3), t0 = 2, theta = 0.5)
#' hr_crossing(c(0.2, 0.4, 0.8), t_star = 0.4, gamma = -0.5)
#' hr_waning(c(0, 0.25, 0.5, 1), t1 = 0, t2 = 0.5, theta = 0.3)
#' hr_loglinear(c(0, 1, 2), beta0 = 0, beta1 = -0.5)
#'
#' # Three pieces: no effect, then an effect from a cut point in [1, 2], then
#' # half of it after time 3
#' hr3 <- hr_piecewise(3)
#' hr3(c(0.5, 1.5, 4), cut1 = 1, cut2 = 3, theta1 = 1, theta2 = 0.5, theta3 = 0.75)
#' weight_oracle(hr3, params = list(cut1 = prior_uniform(1, 2, n = 5), cut2 = 3,
#'                                  theta1 = 1, theta2 = prior_lognormal(0, 0.5),
#'                                  theta3 = 0.75))
#'
#' @seealso [weight_oracle()]
#' @name hazard_ratios
NULL


#' @rdname hazard_ratios
#' @export
hr_ph <- function(t, theta) {
  theta + 0 * t
}


#' @rdname hazard_ratios
#' @export
hr_delayed <- function(t, t0, theta) {
  1 + (t >= t0) * (theta - 1)
}


#' @rdname hazard_ratios
#' @export
hr_crossing <- function(t, t_star, gamma) {
  (t_star / t)^gamma
}


#' @rdname hazard_ratios
#' @export
hr_waning <- function(t, t1, t2, theta) {
  theta^.waning_omega(t, t1, t2)
}

# Share omega(t) of the full effect in the waning family: 1 before t1, linear
# down to 0 at t2, 0 afterwards; 1{t < t1} for t1 = t2.
.waning_omega <- function(t, t1, t2) {
  n    <- max(length(t), length(t1), length(t2))
  t    <- rep_len(t, n)
  t1   <- rep_len(t1, n)
  t2   <- rep_len(t2, n)
  ramp <- pmin(1, pmax(0, (t2 - t) / (t2 - t1)))
  ifelse(t2 > t1, ramp, as.numeric(t < t1))
}


#' @rdname hazard_ratios
#' @export
hr_loglinear <- function(t, beta0, beta1) {
  exp(beta0 + beta1 * t)
}


#' @rdname hazard_ratios
#' @export
hr_piecewise <- function(k = 2) {
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k < 2 || k != round(k)) {
    stop("`k` must be a whole number of at least two pieces.")
  }
  k           <- as.integer(k)
  cut_names   <- paste0("cut", seq_len(k - 1L))
  theta_names <- paste0("theta", seq_len(k))

  f <- function() {
    a <- mget(c("t", cut_names, theta_names), envir = environment())
    n <- max(lengths(a))
    a <- lapply(a, rep_len, length.out = n)
    piece <- 1L + Reduce(`+`, lapply(a[cut_names], function(cc) a$t >= cc))
    th <- matrix(unlist(a[theta_names], use.names = FALSE), nrow = n)
    th[cbind(seq_len(n), piece)]
  }
  formals(f) <- stats::setNames(rep(alist(x = ), 1L + length(cut_names) + k),
                                c("t", cut_names, theta_names))
  attr(f, "label") <- sprintf("hr_piecewise(%d)", k)
  f
}
