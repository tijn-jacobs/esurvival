#' Oracle weight for a hazard-ratio function, with mixtures over its parameters
#'
#' The oracle weight at a hazard ratio \eqn{\theta(t)} of group 2 to group 1,
#' \deqn{W(t) = \frac{(1 - \theta(t))\, Y_1(t)\, Y_2(t)}{Y_1(t) + \theta(t)\, Y_2(t)},}
#' with the notation of [esurvdiff()]. This weight makes the test martingale
#' grow fastest when \eqn{\theta(t)} is the true hazard ratio. The hazard
#' ratio can be a number, a vectorised function of time, or such a function
#' with a prior on its parameters. With a prior, the test martingale is the
#' prior-weighted average of the test martingales of the components.
#'
#' The function is evaluated once at all event times, and the test
#' martingales run in C++. Mixtures with many components, such as
#' \eqn{10^5} Monte Carlo draws, are therefore fast.
#'
#' The test is valid for every hazard ratio and every prior that is fixed
#' before seeing the data. The choice affects only the power.
#'
#' @param hr The hazard ratio of group 2 to group 1: a positive number, or a
#'   vectorised function whose first argument is the time and whose other
#'   arguments are the parameters, such as [hr_delayed()],
#'   [hr_crossing()] or [hr_waning()]. It must return positive, finite
#'   values.
#' @param params The parameters of `hr`. A named list with one entry per
#'   parameter: a number (fixed), a numeric vector (grid with equal weights),
#'   or a prior such as [prior_beta()] or [prior_grid()]. The mixture runs
#'   over all combinations, with the product of the prior weights. A
#'   [prior_joint()] entry, or a data frame, gives a joint prior on several
#'   parameters at once.
#'
#' @return An object of class `c("esurv_weight_oracle", "esurv_weight")`
#'   with the hazard-ratio function `hr`, the mixture `components` (a data
#'   frame with one row per component), their prior `weights` and a `label`.
#'
#' @examples
#' # A simulated trial with a delayed effect: hazard 1 in both arms, and 0.4
#' # in the treatment arm from time 0.5 on; censoring between times 1 and 3
#' set.seed(1)
#' n  <- 150
#' e  <- rexp(n)
#' tt <- c(rexp(n), ifelse(e < 0.5, e, 0.5 + (e - 0.5) / 0.4))
#' cc <- runif(2 * n, 1, 3)
#' trial <- data.frame(time = pmin(tt, cc), status = as.integer(tt <= cc),
#'                     arm = factor(rep(c("control", "treatment"), each = n)))
#'
#' # Constant hazard ratio: the anytime-valid log-rank test at theta = 0.5
#' esurvdiff(Surv(time, status) ~ arm, data = trial, weight = weight_oracle(0.5))
#'
#' # One delayed alternative, as an anonymous function
#' esurvdiff(Surv(time, status) ~ arm, data = trial,
#'           weight = weight_oracle(function(t) ifelse(t < 0.5, 1, 0.4)))
#'
#' # Delayed effect: three onsets, log-normal prior on theta after the onset
#' w <- weight_oracle(hr_delayed,
#'                    params = list(t0 = c(0.25, 0.5, 0.75),
#'                                  theta = prior_lognormal(0, 0.5, n = 10)))
#' w
#' esurvdiff(Surv(time, status) ~ arm, data = trial, weight = w)
#'
#' # Monte Carlo draws from a beta prior that favours treatment
#' w <- weight_oracle(hr_delayed,
#'                    params = list(t0 = c(0.25, 0.5, 0.75),
#'                                  theta = prior_beta(5, 5, n = 1000, method = "mc")))
#' esurvdiff(Surv(time, status) ~ arm, data = trial, weight = w)
#'
#' # Crossing hazards on a grid
#' weight_oracle(hr_crossing, params = list(t_star = seq(0.25, 2.25, 0.5),
#'                                          gamma = seq(-2, 2, 1)))
#'
#' # Waning effect: joint grid of waning periods, normal quantiles on log theta
#' g <- expand.grid(t1 = seq(0, 2, 0.5), t2 = seq(0, 2, 0.5))
#' weight_oracle(hr_waning,
#'               params = list(window = prior_joint(g[g$t1 <= g$t2 & g$t2 > 0, ]),
#'                             theta = prior_lognormal(0, 0.5, n = 5)))
#'
#' @seealso [esurvdiff()], [hazard_ratios], [priors]
#' @export
weight_oracle <- function(hr, params = list()) {
  if (is.numeric(hr)) {
    if (length(hr) != 1L || !is.finite(hr) || !(hr > 0)) {
      stop("A constant `hr` must be a single positive, finite number.")
    }
    if (length(params)) stop("`params` is only used when `hr` is a function.")
    value <- as.numeric(hr)
    fun   <- function(t) rep(value, length(t))
    comps <- data.frame(row.names = 1L)
    return(.new_oracle(fun, comps, 1, sprintf("oracle (theta = %s)", format(value)),
                       character(0)))
  }
  if (!is.function(hr)) stop("`hr` must be a positive number or a function of time.")

  expr    <- substitute(hr)
  hr_name <- if (!is.null(attr(hr, "label"))) {
    attr(hr, "label")
  } else if (is.name(expr)) {
    as.character(expr)
  } else if (is.call(expr) && is.name(expr[[1L]]) &&
             as.character(expr[[1L]]) %in% c("::", ":::")) {
    as.character(expr[[3L]])
  } else {
    "user hazard ratio"
  }

  blocks <- .param_blocks(params)
  mix    <- .combine_blocks(blocks)
  .check_hr_args(hr, names(mix$components))

  B <- length(mix$weights)
  label <- if (B == 1L && ncol(mix$components) > 0L) {
    vals <- vapply(mix$components, function(v) format(signif(v, 4)), "")
    sprintf("oracle, %s(%s)", hr_name, paste(names(vals), vals, sep = " = ", collapse = ", "))
  } else if (B == 1L) {
    sprintf("oracle, %s", hr_name)
  } else {
    sprintf("oracle, %s (mixture over %s components)", hr_name,
            format(B, big.mark = ",", scientific = FALSE))
  }
  param_labels <- unlist(lapply(unname(blocks), function(b) {
    stats::setNames(b$label, paste(names(b$values), collapse = ", "))
  }))
  .new_oracle(hr, mix$components, mix$weights, label, param_labels)
}


# ---------------------------------------------------------------------------
# Internal: construction.
# ---------------------------------------------------------------------------

.new_oracle <- function(hr, components, weights, label, param_labels) {
  structure(
    list(hr = hr, components = components, weights = weights, label = label,
         param_labels = param_labels, hr_type = TRUE),
    class = c("esurv_weight_oracle", "esurv_weight")
  )
}

# Turn `params` into a list of blocks, each with a data frame of parameter
# values (one column per parameter, one row per value), weights and a label.
.param_blocks <- function(params) {
  if (is.data.frame(params)) params <- list(prior_joint(params))
  if (inherits(params, "esurv_prior_joint")) params <- list(params)
  if (!is.list(params) || inherits(params, "esurv_prior")) {
    stop("`params` must be a named list of parameter values or priors, or a data frame.")
  }
  nm <- names(params)
  if (is.null(nm)) nm <- rep("", length(params))
  Map(function(x, name) {
    if (inherits(x, "esurv_prior_joint")) {
      return(list(values = x$data, weights = x$weights, label = x$label))
    }
    if (name == "") stop("Every entry of `params` needs a name, except joint priors.")
    if (is.numeric(x)) x <- prior_grid(x)
    if (!inherits(x, "esurv_prior")) {
      stop(sprintf("Parameter `%s` must be a number, a numeric vector or a prior.", name))
    }
    list(values = stats::setNames(data.frame(x$values), name), weights = x$weights,
         label = x$label)
  }, params, nm)
}

# All combinations of the blocks, with the product of their weights.
.combine_blocks <- function(blocks) {
  if (length(blocks) == 0L) return(list(components = data.frame(row.names = 1L), weights = 1))
  all_names <- unlist(lapply(blocks, function(b) names(b$values)))
  if (anyDuplicated(all_names)) {
    stop("Parameter names in `params` must be distinct: ",
         paste(unique(all_names[duplicated(all_names)]), collapse = ", "), ".")
  }
  idx  <- expand.grid(unname(lapply(blocks, function(b) seq_along(b$weights))),
                      KEEP.OUT.ATTRS = FALSE)
  cols <- list()
  for (j in seq_along(blocks)) {
    for (nm in names(blocks[[j]]$values)) cols[[nm]] <- blocks[[j]]$values[[nm]][idx[[j]]]
  }
  weights <- Reduce(`*`, Map(function(b, i) b$weights[i], blocks, idx))
  list(components = list2DF(cols), weights = weights / sum(weights))
}

# The parameters must match the arguments of `hr` after the time.
.check_hr_args <- function(hr, pnames) {
  f <- formals(hr)
  if (length(f) < 1L || names(f)[1L] == "...") {
    stop("`hr` must take the time as its first argument.")
  }
  if (names(f)[1L] %in% pnames) {
    stop(sprintf("`%s` is the time argument of `hr`, not a parameter.", names(f)[1L]))
  }
  rest <- f[-1L]
  rest <- rest[names(rest) != "..."]
  if (!"..." %in% names(f)) {
    extra <- setdiff(pnames, names(rest))
    if (length(extra)) {
      stop("`hr` has no argument ", paste0("`", extra, "`", collapse = ", "), ".")
    }
  }
  no_default <- names(rest)[!nzchar(as.character(rest))]
  missing <- setdiff(no_default, pnames)
  if (length(missing)) {
    stop("`params` misses the argument ", paste0("`", missing, "`", collapse = ", "),
         " of `hr`.")
  }
  invisible(TRUE)
}


# ---------------------------------------------------------------------------
# Internal: the test martingale of an oracle weight.
#
# The components are processed in chunks of at most
# getOption("esurvival.chunk_size", 2e6) hazard ratios. For each chunk
# the C++ kernel returns log sum_b w_b E_b(t) and the evidence-weighted mean
# weight; the chunks are combined on the log scale.
# ---------------------------------------------------------------------------
.oracle_eprocess <- function(events, w) {
  K  <- nrow(events)
  B  <- length(w$weights)
  C  <- max(1L, as.integer(getOption("esurvival.chunk_size", 2e6) %/% K))
  Y1 <- as.integer(events$Y1)
  Y2 <- as.integer(events$Y2)
  d1 <- as.integer(events$d1)
  d2 <- as.integer(events$d2)

  log_e      <- rep(-Inf, K)
  W          <- numeric(K)
  log_w      <- -Inf
  admissible <- TRUE
  keep       <- B > 1L && B <= getOption("esurvival.max_components", 200L)
  comp       <- list()

  # Built-in hazard-ratio families are evaluated inside C++, without the
  # K x C matrix of hazard ratios.
  builtin <- .builtin_hr(w$hr)
  if (!is.null(builtin)) {
    t_ev <- as.numeric(events$t)
    P    <- as.matrix(w$components[builtin$args])
    storage.mode(P) <- "double"
  }

  for (start in seq(1L, B, by = C)) {
    idx <- start:min(B, start + C - 1L)
    r <- if (is.null(builtin)) {
      oracle_mixture_cpp(Y1, Y2, d1, d2, .oracle_theta(w, events$t, idx),
                         w$weights[idx], keep)
    } else {
      oracle_mixture_builtin_cpp(Y1, Y2, d1, d2, t_ev, builtin$family,
                                 P[idx, , drop = FALSE], w$weights[idx], keep)
    }
    if (isFALSE(r$ok)) .stop_bad_hr(events$t)
    admissible <- admissible && r$admissible
    if (keep) comp[[length(comp) + 1L]] <- r$components

    # Evidence at the start of each time, before and from this chunk.
    lw_c   <- log(sum(w$weights[idx]))
    lp_old <- c(log_w, log_e[-K])
    lp_new <- c(lw_c, r$log_e[-K])
    m      <- pmax(lp_old, lp_new)
    a      <- ifelse(m == -Inf, 0, exp(lp_old - m))
    b      <- ifelse(m == -Inf, 0, exp(lp_new - m))
    W      <- ifelse(a + b > 0, (a * W + b * r$W) / (a + b), 0)

    log_e <- .log_add(log_e, r$log_e)
    log_w <- .log_add(log_w, lw_c)
  }

  list(
    log_e      = log_e,
    W          = W,
    factor     = NULL,
    theta_hat  = .implied_theta(events, W),
    admissible = admissible,
    label      = w$label,
    components = if (keep) {
      list(log_e  = do.call(cbind, comp),
           labels = .component_labels(w$components),
           prior  = w$weights)
    }
  )
}

# "t0 = 2, theta = 0.5" for each row of the mixture components.
.component_labels <- function(components) {
  if (ncol(components) == 0L) return(rep("", nrow(components)))
  cols <- Map(function(v, nm) paste(nm, "=", format(signif(v, 3), trim = TRUE)),
              components, names(components))
  do.call(paste, c(unname(cols), sep = ", "))
}

# Hazard ratios of the components idx at the event times t, as a K x C matrix.
.oracle_theta <- function(w, t, idx) {
  K    <- length(t)
  C    <- length(idx)
  args <- lapply(w$components, function(v) rep(v[idx], each = K))
  th   <- do.call(w$hr, c(list(rep(t, times = C)), args))
  if (!is.numeric(th) || !(length(th) %in% c(1L, K * C))) {
    stop("`hr` must return one hazard ratio per time; is it vectorised in all arguments?")
  }
  th <- rep_len(as.numeric(th), K * C)
  if (any(!is.finite(th)) || any(th <= 0)) .stop_bad_hr(t)
  matrix(th, nrow = K, ncol = C)
}

.stop_bad_hr <- function(t) {
  stop("`hr` must give positive, finite hazard ratios at every event time",
       if (any(t <= 0)) paste0("; there are events at time ", format(min(t)),
                               ", where e.g. hr_crossing() is 0 or infinite") else "",
       ".")
}

# The family code of oracle_mixture_builtin_cpp() and the parameter names in
# argument order when `hr` is one of the built-in hazard ratios, else NULL.
# The C++ evaluation follows the R definitions in R/hazard_ratios.R exactly.
.builtin_hr <- function(hr) {
  if (identical(hr, hr_ph))        return(list(family = 1L, args = "theta"))
  if (identical(hr, hr_delayed))   return(list(family = 2L, args = c("t0", "theta")))
  if (identical(hr, hr_crossing))  return(list(family = 3L, args = c("t_star", "gamma")))
  if (identical(hr, hr_waning))    return(list(family = 4L, args = c("t1", "t2", "theta")))
  if (identical(hr, hr_loglinear)) return(list(family = 5L, args = c("beta0", "beta1")))
  NULL
}

.log_add <- function(a, b) {
  m   <- pmax(a, b)
  out <- m + log(exp(a - m) + exp(b - m))
  out[m == -Inf] <- -Inf
  out
}
