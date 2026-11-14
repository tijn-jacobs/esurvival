#' Ready-made weights for common alternatives
#'
#' Weights for four common alternatives: proportional hazards, a delayed
#' effect, a waning effect and crossing hazards. Each describes the shape of
#' the hazard ratio \eqn{\theta(t)} of group 2 to group 1. The defaults are
#' those of the paper.
#'
#' * `weight_ph()`: proportional hazards, \eqn{\theta(t) = \theta^\ast}
#'   ([hr_ph()]).
#' * `weight_delayed()`: no effect before the onset \eqn{t_0} and the hazard
#'   ratio \eqn{\theta^\ast} afterwards ([hr_delayed()]). The onset has no
#'   default. Give one value, several plausible values (mixed with equal
#'   weights) or a prior.
#' * `weight_waning()`: the hazard ratio \eqn{\theta^\ast} before \eqn{t_1},
#'   which returns to one between \eqn{t_1} and \eqn{t_2} ([hr_waning()]). By
#'   default the weight mixes over the 65 pairs \eqn{t_1 \le t_2} with
#'   \eqn{t_2 > 0} on the grid \eqn{\{0, L/10, \ldots, L\}}.
#' * `weight_crossing()`: the hazard ratio \eqn{(t^\ast / t)^\gamma}, which
#'   crosses one at \eqn{t^\ast} ([hr_crossing()]). By default the weight
#'   mixes over \eqn{t^\ast \in \{0.05, 0.15, \ldots, 0.95\} \times L} and
#'   \eqn{\gamma \in \{-2, -1.75, \ldots, 2\}}.
#'
#' The effect size \eqn{\theta^\ast} is set by `theta`:
#' * `"drj"` (default): the De Roos–Jacobs estimate from the events at which
#'   the full effect acts. With the default `h = Inf`, all these events count
#'   equally. For a waning period with \eqn{t_1 = 0} there are no such
#'   events, and the weight is zero.
#' * `"cox"`: the smoothed Cox estimate of [weight_av_logrank()]. Only for
#'   `weight_ph()` and `weight_delayed()`.
#' * a number: the oracle weight at this hazard ratio.
#' * a vector or a prior: a mixture over the hazard ratio, for example
#'   `prior_lognormal(0, 0.5)`. To restrict the hazard ratio, truncate the
#'   prior; `theta_range` does not apply.
#'
#' Fix all choices before seeing the data. They affect the power, never the
#' validity.
#'
#' @param theta The effect size: `"drj"` (default), `"cox"`, a number, a
#'   vector or a prior.
#' @param theta_range The range of an estimated hazard ratio. Default
#'   `c(0, Inf)`. Use `c(0, 1)` for a one-sided test of a lower hazard in
#'   group 2.
#' @param h,a The window widths and the shrinkage constant of the De
#'   Roos–Jacobs estimate (see [weight_drj()]).
#' @param t0 The onset: a number, a vector of plausible onsets or a prior.
#' @param L The planned length of follow-up, which sets the default grids of
#'   `weight_waning()` and `weight_crossing()`.
#' @param window The waning periods: a data frame or [prior_joint()] with the
#'   columns `t1` and `t2`. Replaces the default grid.
#' @param t_star,gamma The crossing times and the exponents: numbers,
#'   vectors or priors. Replace the default grids.
#'
#' @return A weight object of class `"esurv_weight"` for [esurvdiff()].
#'
#' @examples
#' weight_ph()                                       # De Roos–Jacobs, all past events
#' weight_ph(prior_lognormal(0, 0.5, n = 20))        # mixture over the effect size
#' weight_delayed(t0 = c(1, 2, 3))                   # plug-in after each onset, mixed
#' weight_delayed(t0 = c(1, 2, 3), theta_range = c(0, 1))   # benefit only
#' weight_delayed(t0 = prior_uniform(1, 3, n = 5), theta = prior_beta(5, 5))
#' weight_waning(L = 5)
#' weight_waning(L = 5, theta = prior_lognormal(0, 0.5, n = 20))
#' weight_crossing(L = 5)
#'
#' @seealso [weights], [weight_oracle()], [hazard_ratios], [priors]
#' @name settings
NULL


#' @rdname settings
#' @export
weight_ph <- function(theta = "drj", theta_range = c(0, Inf), h = Inf, a = 0.5) {
  switch(.effect_type(theta),
    drj   = weight_drj(h = h, a = a, theta_range = theta_range),
    cox   = weight_av_logrank(theta_range = theta_range),
    fixed = weight_av_logrank(theta = theta),
    prior = weight_oracle(hr_ph, params = list(theta = theta))
  )
}


#' @rdname settings
#' @export
weight_delayed <- function(t0, theta = "drj", theta_range = c(0, Inf), h = Inf, a = 0.5) {
  if (missing(t0)) {
    stop("Give the onset `t0` of the delayed effect: a value, a set of plausible ",
         "onsets, or a prior on the onset.")
  }
  type <- .effect_type(theta)
  if (type %in% c("fixed", "prior")) {
    return(weight_oracle(hr_delayed, params = list(t0 = t0, theta = theta)))
  }
  on   <- .grid_values(t0, "t0")
  make <- if (type == "drj") {
    function(s) weight_drj(h = h, a = a, t0 = s, theta_range = theta_range)
  } else {
    function(s) weight_av_logrank(t0 = s, theta_range = theta_range)
  }
  comps <- lapply(on$values, make)
  if (length(comps) == 1L) return(comps[[1L]])
  weight_mixture(comps, prior = on$weights,
                 label = sprintf("delayed effect: %s after %d onsets in [%s, %s]",
                                 if (type == "drj") "De Roos\u2013Jacobs" else "av_logrank",
                                 length(comps), format(min(on$values)),
                                 format(max(on$values))))
}


#' @rdname settings
#' @export
weight_waning <- function(L = NULL, window = NULL, theta = "drj", theta_range = c(0, Inf),
                          h = Inf, a = 0.5) {
  if (is.null(window)) {
    if (is.null(L)) {
      stop("Give the planned length of follow-up `L` for the default waning periods, ",
           "or the periods `window`.")
    }
    .check_L(L)
    pts    <- L * (0:10) / 10
    g      <- expand.grid(t1 = pts, t2 = pts)
    window <- prior_joint(g[g$t1 <= g$t2 & g$t2 > 0, ])
  }
  if (is.data.frame(window)) window <- prior_joint(window)
  if (!inherits(window, "esurv_prior_joint") ||
      !setequal(names(window$data), c("t1", "t2"))) {
    stop("`window` must be a data frame or prior_joint() with the columns t1 and t2.")
  }
  wd <- window$data
  if (any(wd$t1 > wd$t2)) stop("Every waning period needs t1 <= t2.")

  type <- .effect_type(theta)
  if (type == "cox") {
    stop("theta = \"cox\" is not available for a waning effect; use \"drj\", a value or a prior.")
  }
  if (type %in% c("fixed", "prior")) {
    return(weight_oracle(hr_waning, params = list(window = window, theta = theta)))
  }
  comps <- lapply(seq_len(nrow(wd)), function(i) {
    .waning_drj(wd$t1[i], wd$t2[i], h, a, theta_range)
  })
  if (length(comps) == 1L) return(comps[[1L]])
  weight_mixture(comps, prior = window$weights,
                 label = sprintf("waning effect: De Roos\u2013Jacobs over %d waning periods",
                                 length(comps)))
}


#' @rdname settings
#' @export
weight_crossing <- function(L = NULL, t_star = NULL, gamma = seq(-2, 2, by = 0.25)) {
  if (is.null(t_star)) {
    if (is.null(L)) {
      stop("Give the planned length of follow-up `L` for the default crossing times, ",
           "or the crossing times `t_star`.")
    }
    .check_L(L)
    t_star <- L * seq(0.05, 0.95, by = 0.1)
  }
  weight_oracle(hr_crossing, params = list(t_star = t_star, gamma = gamma))
}


# ---------------------------------------------------------------------------
# Internal helpers.
# ---------------------------------------------------------------------------

.effect_type <- function(theta) {
  if (is.character(theta)) {
    if (length(theta) == 1L && theta %in% c("drj", "cox")) return(theta)
  } else if (inherits(theta, "esurv_prior")) {
    return("prior")
  } else if (is.numeric(theta) && length(theta) >= 1L && all(is.finite(theta)) &&
             all(theta > 0)) {
    return(if (length(theta) == 1L) "fixed" else "prior")
  }
  stop("`theta` must be \"drj\" (plug-in), \"cox\", a positive number, ",
       "a vector of positive numbers or a prior.")
}

# Values and weights of a number, a vector or a prior.
.grid_values <- function(x, name) {
  if (inherits(x, "esurv_prior")) return(list(values = x$values, weights = x$weights))
  if (is.numeric(x) && length(x) >= 1L && all(is.finite(x))) {
    return(list(values = as.numeric(x), weights = rep(1 / length(x), length(x))))
  }
  stop(sprintf("`%s` must be a number, a vector of numbers or a prior.", name))
}

# De Roos–Jacobs plug-in for one waning period: the full effect is estimated
# from the events before t1, and the weight uses theta_hat^omega(t).
.waning_drj <- function(t1, t2, h, a, theta_range) {
  force(t1)
  force(t2)
  w <- weight_drj(h = h, a = a, theta_range = theta_range)
  w$shape       <- function(t) list(omega = .waning_omega(t, t1, t2), mask = t < t1)
  w$shape_label <- sprintf("; waning t1 = %s, t2 = %s", format(t1), format(t2))
  w$label       <- sub("\\)$", paste0(w$shape_label, ")"), w$label)
  w
}
