#' Weights for `esurvdiff`
#'
#' Constructors for the weight of the test martingale in [esurvdiff()]. The
#' shortcuts `"logrank"`, `"av_logrank"` and `"drj"` of [esurvdiff()] call
#' them. The notation is that of [esurvdiff()]: \eqn{Y_j} is the number at
#' risk in group \eqn{j}, and \eqn{\theta} is the hazard ratio of group 2 to
#' group 1. A positive weight gains evidence at events in group 1.
#'
#' * `weight_logrank()`: the log-rank weight \eqn{W = Y_1 Y_2 / (Y_1 + Y_2)}.
#' * `weight_av_logrank()`: the anytime-valid log-rank test of ter Schure et
#'   al. (2024), the oracle weight
#'   \eqn{W = (1 - \theta) Y_1 Y_2 / (Y_1 + \theta Y_2)}. With
#'   `theta = NULL` (default), \eqn{\theta} is a smoothed Cox estimate from
#'   the earlier events.
#' * `weight_drj()`: the De Roos–Jacobs test, the oracle weight at a local
#'   estimate of \eqn{\theta(t)}, averaged over window widths. See Details of
#'   [esurvdiff()].
#' * `weight_function()`: your own weight, a function of the history `state`
#'   (see [esurvdiff()]). With `vectorised = TRUE` the function is called
#'   once, with every field of `state` a vector over all steps, and the test
#'   martingale runs in C++. The function must then use vectorised operations,
#'   such as `pmin()` and `ifelse()` instead of `min()` and `if`. It may not
#'   use `past`, `censored` or `E`.
#' * `weight_mixture()`: the average of the test martingales of several
#'   weights, with prior weights `prior`. The average is again a test
#'   martingale.
#'
#' The weights `weight_av_logrank()` and `weight_drj()` take an onset `t0`
#' and a range `theta_range`. Before `t0` the weight is zero, and the
#' estimate uses only the events from `t0` on. The estimate is clipped to
#' `theta_range`. Fix both before seeing the data.
#'
#' For the oracle weight at a hazard ratio that is a function of time, see
#' [weight_oracle()].
#'
#' @param theta The hazard ratio under the alternative, or `NULL` (default)
#'   for an estimate from the earlier events.
#' @param L The planned length of follow-up, in the time unit of the data.
#'   It sets the default widths [drj_widths()]. Fix it in the design, not
#'   from the observed follow-up.
#' @param h Window widths that replace the default widths (`Inf` allowed).
#' @param a The shrinkage constant. Default `1/2`.
#' @param t0 The onset of the effect. Default `0`, no onset.
#' @param theta_range The range `c(lower, upper)` of the estimated hazard
#'   ratio. Default `c(0, Inf)`. Use `c(0, 1)` for a one-sided test of a
#'   lower hazard in group 2.
#' @param fun A function of one argument `state` that returns the weight.
#' @param vectorised Call `fun` once on vectors and run the test martingale
#'   in C++. Default `FALSE`.
#' @param ... The weights to mix: weight objects, the strings `"logrank"` or
#'   `"av_logrank"`, or functions of `state`, or one list of these. Names
#'   become labels.
#' @param prior Nonnegative prior weights of the components. Equal by
#'   default.
#' @param label A short description for printed output.
#' @param x A weight.
#'
#' @return An object of class `"esurv_weight"`.
#'
#' @references
#' ter Schure, J., Perez-Ortiz, M. F., Ly, A., & Grunwald, P. (2024).
#'   The Anytime-Valid Logrank Test: Error Control Under Continuous
#'   Monitoring with Unlimited Horizon. *NEJSDS* 2(2):190-214.
#'
#' @examples
#' weight_av_logrank(0.6)
#' weight_drj(L = 5)
#' weight_drj(h = c(0.5, 1, Inf), a = 1)
#'
#' # Plug-in after a delayed onset, one-sided for a treatment benefit,
#' # mixed over three onsets
#' weight_mixture(lapply(c(1, 1.5, 2), function(s)
#'   weight_drj(L = 5, t0 = s, theta_range = c(0, 1))))
#' weight_av_logrank(t0 = 2, theta_range = c(0, 1))
#'
#' # A delayed-effect mixture combined with the De Roos–Jacobs test
#' w <- weight_mixture(
#'   delayed = weight_oracle(hr_delayed, params = list(t0 = c(1, 2),
#'                                                     theta = prior_lognormal(0, 0.5))),
#'   drj     = weight_drj(L = 5),
#'   prior   = c(0.7, 0.3)
#' )
#' w
#'
#' @seealso [esurvdiff()], [weight_oracle()]
#' @name weights
NULL


#' @rdname weights
#' @export
weight_logrank <- function() {
  .new_weight("esurv_weight_logrank", list(), "logrank", hr_type = FALSE)
}


#' @rdname weights
#' @export
weight_av_logrank <- function(theta = NULL, t0 = 0, theta_range = c(0, Inf)) {
  .check_onset(t0, theta_range)
  extra  <- .onset_label(t0, theta_range)
  fields <- list(theta = NULL, t0 = as.numeric(t0), theta_range = as.numeric(theta_range))
  if (is.null(theta)) {
    return(.new_weight("esurv_weight_av_logrank", fields,
                       sprintf("av_logrank (prequential%s)", extra)))
  }
  if (!is.numeric(theta) || length(theta) != 1L || !is.finite(theta) || !(theta > 0)) {
    stop("`theta` must be a single positive, finite number, or NULL for the prequential estimate.")
  }
  fields$theta <- as.numeric(theta)
  .new_weight("esurv_weight_av_logrank", fields,
              sprintf("av_logrank (theta = %g%s)", theta, extra))
}


#' @rdname weights
#' @export
weight_drj <- function(L = NULL, h = NULL, a = 0.5, t0 = 0, theta_range = c(0, Inf)) {
  if (is.null(h)) {
    if (is.null(L)) {
      stop("The De Roos\u2013Jacobs weight needs the planned length of follow-up `L` ",
           "for its default widths, or your own widths `h`.")
    }
    .check_L(L)
  } else if (!is.numeric(h) || length(h) < 1L || anyNA(h) || any(h <= 0)) {
    stop("`h` must be a numeric vector of positive window widths (`Inf` allowed).")
  }
  if (!is.numeric(a) || length(a) != 1L || !is.finite(a) || !(a > 0)) {
    stop("The shrinkage constant `a` must be a single positive number.")
  }
  .check_onset(t0, theta_range)
  extra <- .onset_label(t0, theta_range)
  label <- if (is.null(h)) {
    sprintf("De Roos\u2013Jacobs (default widths for L = %s%s%s)", format(L),
            if (a != 0.5) sprintf("; a = %s", format(a)) else "", extra)
  } else {
    .drj_label(h, a, extra)
  }
  .new_weight("esurv_weight_drj",
              list(L = L, h = if (is.null(h)) NULL else as.numeric(h), a = as.numeric(a),
                   t0 = as.numeric(t0), theta_range = as.numeric(theta_range)),
              label)
}


#' @rdname weights
#' @export
weight_function <- function(fun, label = "user-supplied", vectorised = FALSE) {
  if (!is.function(fun)) stop("`fun` must be a function of `state`.")
  if (!is.character(label) || length(label) != 1L) stop("`label` must be a single string.")
  if (!is.logical(vectorised) || length(vectorised) != 1L || is.na(vectorised)) {
    stop("`vectorised` must be TRUE or FALSE.")
  }
  .new_weight("esurv_weight_function", list(fun = fun, vectorised = vectorised), label,
              hr_type = FALSE)
}


#' @rdname weights
#' @export
weight_mixture <- function(..., prior = NULL, label = NULL) {
  comps <- list(...)
  if (length(comps) == 1L && is.list(comps[[1L]]) && !inherits(comps[[1L]], "esurv_weight")) {
    comps <- comps[[1L]]
  }
  if (length(comps) < 1L) stop("`weight_mixture()` needs at least one weight.")
  nm <- names(comps)
  if (is.null(nm)) nm <- rep("", length(comps))
  comps <- lapply(unname(comps), .as_weight)
  prior <- .prior_weights(prior, length(comps), "prior")
  if (!is.null(label) && (!is.character(label) || length(label) != 1L)) {
    stop("`label` must be a single string.")
  }
  .new_weight("esurv_weight_mixture",
              list(components = comps, prior = prior, component_names = nm,
                   custom_label = label),
              if (is.null(label)) sprintf("mixture of %d weights", length(comps)) else label,
              hr_type = all(vapply(comps, function(w) isTRUE(w$hr_type), logical(1))))
}


#' @rdname weights
#' @export
print.esurv_weight <- function(x, ...) {
  cat("Weight: ", x$label, "\n", sep = "")
  if (inherits(x, "esurv_weight_oracle") && length(x$param_labels)) {
    cat("Parameters:\n")
    width <- max(nchar(names(x$param_labels)))
    for (nm in names(x$param_labels)) {
      cat(sprintf("  %-*s  %s\n", width, nm, x$param_labels[[nm]]))
    }
    cat("Components: ", format(length(x$weights), big.mark = ",", scientific = FALSE),
        "\n", sep = "")
  }
  if (inherits(x, "esurv_weight_mixture")) {
    n_comp <- length(x$components)
    cat("Components (prior weight):\n")
    for (j in seq_len(min(n_comp, 10L))) {
      lab <- x$components[[j]]$label
      if (nzchar(x$component_names[j])) lab <- paste0(x$component_names[j], ": ", lab)
      cat(sprintf("  %-6s %s\n", formatC(x$prior[j], digits = 3, format = "g"), lab))
    }
    if (n_comp > 10L) cat(sprintf("  ... and %d more\n", n_comp - 10L))
  }
  invisible(x)
}


# ---------------------------------------------------------------------------
# Internal: construction and conversion.
# ---------------------------------------------------------------------------

# `hr_type` marks weights that are oracle weights at some hazard ratio, for
# which the hazard ratio implied by the weight is reported as `theta_hat`.
.new_weight <- function(class, fields, label, hr_type = TRUE) {
  structure(c(fields, list(label = label, hr_type = hr_type)),
            class = c(class, "esurv_weight"))
}

# Turn the `weight` argument of esurvdiff() into a weight object.
.as_weight <- function(weight, ...) {
  if (inherits(weight, "esurv_weight")) return(weight)
  if (is.function(weight)) return(weight_function(weight))
  if (!is.character(weight) || length(weight) != 1L) {
    stop("`weight` must be a weight such as `weight_drj()` or `weight_oracle()`, ",
         "a single character string, or a function.")
  }
  args <- list(...)
  or <- function(x, default) if (is.null(x)) default else x
  if (identical(weight, "drj") && is.null(args[["L"]]) && is.null(args[["h"]])) {
    stop("The weight \"drj\", the default of esurvdiff(), is the De Roos\u2013Jacobs test. ",
         "It needs the planned length of follow-up `L`, e.g. `L = 5`, or window widths `h`. ",
         "Use `weight = \"logrank\"` for the log-rank weight.")
  }
  t0          <- or(args[["t0"]], 0)
  theta_range <- or(args[["theta_range"]], c(0, Inf))
  switch(weight,
    "logrank"    = weight_logrank(),
    "av_logrank" = weight_av_logrank(theta = args[["theta"]], t0 = t0,
                                     theta_range = theta_range),
    "drj"        = weight_drj(L = args[["L"]], h = args[["h"]], a = or(args[["a"]], 0.5),
                              t0 = t0, theta_range = theta_range),
    stop(sprintf(paste0("Unknown built-in weight: \"%s\". Use one of \"logrank\", ",
                        "\"av_logrank\", \"drj\", a weight object, or a function."), weight))
  )
}

.check_L <- function(L) {
  if (!is.numeric(L) || length(L) != 1L || !is.finite(L) || L <= 0) {
    stop("`L` must be a single positive finite number.")
  }
}

.drj_label <- function(h, a, extra = "") {
  fmt  <- function(x) paste(formatC(x, digits = 4, format = "g", width = 1), collapse = ", ")
  core <- if (length(h) == 1L) sprintf("h = %s", fmt(h)) else sprintf("mixture over h = %s", fmt(h))
  if (a != 0.5) core <- sprintf("%s; a = %s", core, format(a))
  sprintf("De Roos\u2013Jacobs (%s%s)", core, extra)
}

.check_onset <- function(t0, theta_range) {
  if (!is.numeric(t0) || length(t0) != 1L || is.na(t0) || t0 == Inf) {
    stop("`t0` must be a single number: the onset of the effect.")
  }
  if (!is.numeric(theta_range) || length(theta_range) != 2L || anyNA(theta_range) ||
      theta_range[1L] < 0 || !(theta_range[2L] > 0) || theta_range[1L] > theta_range[2L]) {
    stop("`theta_range` must be c(lower, upper) with 0 <= lower <= upper and upper > 0.")
  }
}

.onset_label <- function(t0, theta_range) {
  out <- ""
  if (t0 > 0) out <- paste0(out, sprintf("; t0 = %s", format(t0)))
  if (theta_range[1L] > 0 || is.finite(theta_range[2L])) {
    out <- paste0(out, sprintf("; theta in [%s, %s]", format(theta_range[1L]),
                               format(theta_range[2L])))
  }
  out
}

.onset_params <- function(w) {
  list(t0 = w$t0, theta_lo = w$theta_range[1L], theta_hi = w$theta_range[2L])
}


# ---------------------------------------------------------------------------
# Internal: the test martingale of a weight object on an events table.
#
# Returns list(log_e, W, factor, theta_hat, admissible, label, hr_type):
# log_e is log E(t) at each distinct event time, W the weight at the start
# of the time, factor the factor for the time (NULL: derived from log_e),
# theta_hat the hazard ratio of the weight (NULL if not applicable) and
# label the description of the weight as used, e.g. with resolved widths.
# `n` is the total sample size.
# ---------------------------------------------------------------------------
.weight_eprocess <- function(w, events, n) {
  if (inherits(w, "esurv_weight_mixture")) return(.mixture_eprocess(w, events, n))
  if (inherits(w, "esurv_weight_oracle"))  return(.oracle_eprocess(events, w))
  if (inherits(w, "esurv_weight_function")) {
    res <- if (isTRUE(w$vectorised)) .vectorised_eprocess(events, w$fun)
           else .compute_eprocess_R(events, w$fun)
    return(list(log_e = res$log_e, W = res$W, factor = res$factor, theta_hat = NULL,
                admissible = res$admissible, label = w$label, hr_type = FALSE))
  }

  spec <- if (inherits(w, "esurv_weight_logrank")) {
    list(kind = 0L, params = list(), label = w$label)
  } else if (inherits(w, "esurv_weight_av_logrank")) {
    if (is.null(w$theta)) {
      list(kind = 3L, params = .onset_params(w), label = w$label)
    } else {
      list(kind = 1L, params = c(list(theta = w$theta), .onset_params(w)), label = w$label)
    }
  } else if (inherits(w, "esurv_weight_drj")) {
    h <- if (is.null(w$h)) drj_widths(w$L, n) else w$h
    params <- c(list(h = as.numeric(h), a = w$a), .onset_params(w))
    extra  <- .onset_label(w$t0, w$theta_range)
    if (!is.null(w[["shape"]])) {
      sh <- w[["shape"]](events$t)
      params$omega <- as.numeric(sh$omega)
      params$mask  <- as.numeric(sh$mask)
      extra <- paste0(extra, w[["shape_label"]])
    }
    list(kind = 4L, params = params, label = .drj_label(h, w$a, extra))
  } else {
    stop("Unknown weight class: ", class(w)[1L], ".")
  }

  raw <- compute_eprocess_cpp(
    t           = events$t,
    Y1          = as.integer(events$Y1),
    Y2          = as.integer(events$Y2),
    d1          = as.integer(events$d1),
    d2          = as.integer(events$d2),
    weight_kind = spec$kind,
    params      = spec$params
  )
  list(log_e      = raw$log_e,
       W          = raw$W,
       factor     = raw$factor,
       theta_hat  = if (all(is.na(raw$theta_hat))) NULL else raw$theta_hat,
       admissible = as.logical(raw$admissible),
       label      = spec$label,
       hr_type    = w$hr_type)
}

# Average of the component test martingales with prior weights; the weight is the
# evidence-weighted average of the component weights at the start of each time.
.mixture_eprocess <- function(w, events, n) {
  parts <- lapply(w$components, .weight_eprocess, events = events, n = n)
  K     <- nrow(events)
  lp    <- log(w$prior)

  L    <- matrix(vapply(seq_along(parts), function(j) parts[[j]]$log_e + lp[j], numeric(K)),
                 nrow = K)
  Wc   <- matrix(vapply(parts, function(p) p$W, numeric(K)), nrow = K)
  prev <- rbind(lp, L[-K, , drop = FALSE])

  m <- apply(prev, 1L, max)
  P <- exp(prev - m)
  P[m == -Inf, ] <- 0
  den <- rowSums(P)
  W   <- ifelse(den > 0, rowSums(P * Wc) / pmax(den, .Machine$double.xmin), 0)

  label <- if (!is.null(w[["custom_label"]])) {
    w[["custom_label"]]
  } else if (length(parts) > 4L) {
    sprintf("mixture of %d weights", length(parts))
  } else {
    labels <- vapply(seq_along(parts), function(j) {
      lab <- parts[[j]]$label
      if (nzchar(w$component_names[j])) lab <- w$component_names[j]
      sprintf("%s [%s]", lab, formatC(w$prior[j], digits = 3, format = "g"))
    }, "")
    paste0("mixture of ", paste(labels, collapse = " + "))
  }

  list(log_e      = .row_logsumexp(L),
       W          = W,
       factor     = NULL,
       theta_hat  = if (isTRUE(w$hr_type)) .implied_theta(events, W) else NULL,
       admissible = all(vapply(parts, function(p) isTRUE(p$admissible), logical(1))),
       label      = label,
       hr_type    = w$hr_type,
       components = list(log_e  = L - rep(lp, each = K),
                         labels = vapply(seq_along(parts), function(j) {
                           if (nzchar(w$component_names[j])) w$component_names[j]
                           else parts[[j]]$label
                         }, ""),
                         prior  = w$prior))
}

# Hazard ratio theta at which the oracle weight equals W.
.implied_theta <- function(events, W) {
  Y1 <- events$Y1
  Y2 <- events$Y2
  ok <- Y1 > 0 & Y2 > 0
  out <- rep(NA_real_, length(W))
  out[ok] <- Y1[ok] * (Y2[ok] - W[ok]) / (Y2[ok] * (Y1[ok] + W[ok]))
  out
}

.row_logsumexp <- function(L) {
  m   <- apply(L, 1L, max)
  out <- m + log(rowSums(exp(L - m)))
  out[m == -Inf] <- -Inf
  out
}
