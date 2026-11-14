#' Priors for the parameters of an oracle weight
#'
#' Priors for the parameters of a hazard ratio in [weight_oracle()] and
#' [settings]. Each prior is replaced by `n` equally weighted points when it
#' is created. With `method = "quantile"` (default), the points are the
#' quantiles at levels \eqn{(i - 1/2)/n}, \eqn{i = 1, \ldots, n}. With
#' `method = "mc"`, they are `n` random draws. Set the seed and draw before
#' seeing the data. The number of points affects the power, never the
#' validity.
#'
#' `prior_grid()` gives fixed values with optional weights. A number or a
#' vector in [weight_oracle()] is the same as `prior_grid()` with equal
#' weights. `prior_joint()` gives a joint prior on several parameters, one
#' row of a data frame per point. `prior_dist()` takes any distribution of R
#' by name, such as `"weibull"`, or by its quantile function.
#'
#' @param values The grid values.
#' @param weights Nonnegative weights, one per value or per row of `data`.
#'   Equal by default.
#' @param data A data frame with one column per parameter and one row per
#'   point.
#' @param min,max The range of the uniform, log-uniform or scaled beta prior.
#' @param mean,sd The mean and standard deviation of the normal prior.
#' @param meanlog,sdlog The mean and standard deviation of the logarithm, for
#'   the log-normal prior.
#' @param shape1,shape2 The shape parameters of the beta prior.
#' @param shape,rate The shape and rate of the gamma prior, and the rate of
#'   the exponential prior.
#' @param name The name of an R distribution with the quantile function
#'   `q<name>` and the distribution function `p<name>`.
#' @param ... The parameters of the distribution `name`, such as
#'   `shape = 2`.
#' @param quantile,cdf The quantile function and, for truncation, the
#'   distribution function of a distribution without a name in R.
#' @param lower,upper Truncation bounds. For example,
#'   `prior_lognormal(0, 0.5, upper = 1)` allows only a lower hazard in
#'   group 2.
#' @param n The number of points. Default 25.
#' @param method `"quantile"` (default) or `"mc"`.
#'
#' @return An object of class `"esurv_prior"` with the component `values`,
#'   their `weights` and a `label`; `prior_joint()` returns an object of
#'   class `"esurv_prior_joint"` with `data`, `weights` and `label`.
#'
#' @examples
#' prior_normal(0, 1, n = 5)
#' prior_lognormal(0, 0.5, upper = 1, n = 20)
#' prior_beta(5, 5, n = 100)
#' prior_dist("weibull", shape = 2, scale = 3, n = 10)
#' prior_grid(c(2, 3, 4), weights = c(1, 2, 1))
#'
#' # Waning periods (t1, t2) with t1 <= t2 on a grid: a joint prior
#' g <- expand.grid(t1 = seq(0, 1, 0.25), t2 = seq(0, 1, 0.25))
#' prior_joint(g[g$t1 <= g$t2 & g$t2 > 0, ])
#'
#' @seealso [weight_oracle()]
#' @name priors
NULL


#' @rdname priors
#' @export
prior_grid <- function(values, weights = NULL) {
  if (!is.numeric(values) || length(values) < 1L || any(!is.finite(values))) {
    stop("`values` must be a numeric vector of finite values.")
  }
  weights <- .prior_weights(weights, length(values))
  label <- if (length(values) == 1L) {
    format(values)
  } else if (length(values) <= 6L) {
    sprintf("grid {%s}", paste(format(values), collapse = ", "))
  } else {
    sprintf("grid of %d values in [%s, %s]", length(values),
            format(min(values)), format(max(values)))
  }
  if (length(unique(weights)) > 1L) label <- paste0(label, ", unequal weights")
  structure(list(values = as.numeric(values), weights = weights, label = label),
            class = "esurv_prior")
}


#' @rdname priors
#' @export
prior_joint <- function(data, weights = NULL) {
  if (!is.data.frame(data) || nrow(data) < 1L || ncol(data) < 1L) {
    stop("`data` must be a data frame with at least one row and one column.")
  }
  if (is.null(names(data)) || any(names(data) == "") || anyDuplicated(names(data))) {
    stop("The columns of `data` must have distinct names.")
  }
  ok <- vapply(data, function(x) is.numeric(x) && all(is.finite(x)), logical(1))
  if (!all(ok)) stop("Every column of `data` must be numeric with finite values.")
  data <- as.data.frame(lapply(data, as.numeric))
  rownames(data) <- NULL
  weights <- .prior_weights(weights, nrow(data))
  label <- sprintf("joint prior on (%s), %d rows", paste(names(data), collapse = ", "), nrow(data))
  structure(list(data = data, weights = weights, label = label),
            class = "esurv_prior_joint")
}


#' @rdname priors
#' @export
prior_uniform <- function(min = 0, max = 1, lower = -Inf, upper = Inf,
                          n = 25, method = c("quantile", "mc")) {
  .check_range(min, max)
  .new_prior(sprintf("Uniform(%s, %s)", format(min), format(max)),
             function(u) stats::qunif(u, min, max),
             function(x) stats::punif(x, min, max),
             lower, upper, n, method)
}


#' @rdname priors
#' @export
prior_loguniform <- function(min, max, lower = -Inf, upper = Inf,
                             n = 25, method = c("quantile", "mc")) {
  .check_range(min, max)
  if (!(min > 0)) stop("`min` must be positive for a log-uniform prior.")
  lmin <- log(min)
  lmax <- log(max)
  .new_prior(sprintf("LogUniform(%s, %s)", format(min), format(max)),
             function(u) exp(lmin + u * (lmax - lmin)),
             function(x) pmin(1, pmax(0, (log(pmax(x, min)) - lmin) / (lmax - lmin))),
             lower, upper, n, method)
}


#' @rdname priors
#' @export
prior_normal <- function(mean = 0, sd = 1, lower = -Inf, upper = Inf,
                         n = 25, method = c("quantile", "mc")) {
  .check_scalar(mean, "mean")
  .check_positive(sd, "sd")
  .new_prior(sprintf("Normal(%s, %s)", format(mean), format(sd)),
             function(u) stats::qnorm(u, mean, sd),
             function(x) stats::pnorm(x, mean, sd),
             lower, upper, n, method)
}


#' @rdname priors
#' @export
prior_lognormal <- function(meanlog = 0, sdlog = 1, lower = -Inf, upper = Inf,
                            n = 25, method = c("quantile", "mc")) {
  .check_scalar(meanlog, "meanlog")
  .check_positive(sdlog, "sdlog")
  .new_prior(sprintf("LogNormal(%s, %s)", format(meanlog), format(sdlog)),
             function(u) stats::qlnorm(u, meanlog, sdlog),
             function(x) stats::plnorm(x, meanlog, sdlog),
             lower, upper, n, method)
}


#' @rdname priors
#' @export
prior_beta <- function(shape1, shape2, min = 0, max = 1, lower = -Inf, upper = Inf,
                       n = 25, method = c("quantile", "mc")) {
  .check_positive(shape1, "shape1")
  .check_positive(shape2, "shape2")
  .check_range(min, max)
  label <- sprintf("Beta(%s, %s)", format(shape1), format(shape2))
  if (min != 0 || max != 1) label <- sprintf("%s on [%s, %s]", label, format(min), format(max))
  .new_prior(label,
             function(u) min + (max - min) * stats::qbeta(u, shape1, shape2),
             function(x) stats::pbeta((x - min) / (max - min), shape1, shape2),
             lower, upper, n, method)
}


#' @rdname priors
#' @export
prior_gamma <- function(shape, rate = 1, lower = -Inf, upper = Inf,
                        n = 25, method = c("quantile", "mc")) {
  .check_positive(shape, "shape")
  .check_positive(rate, "rate")
  .new_prior(sprintf("Gamma(%s, %s)", format(shape), format(rate)),
             function(u) stats::qgamma(u, shape = shape, rate = rate),
             function(x) stats::pgamma(x, shape = shape, rate = rate),
             lower, upper, n, method)
}


#' @rdname priors
#' @export
prior_exponential <- function(rate = 1, lower = -Inf, upper = Inf,
                              n = 25, method = c("quantile", "mc")) {
  .check_positive(rate, "rate")
  .new_prior(sprintf("Exponential(%s)", format(rate)),
             function(u) stats::qexp(u, rate),
             function(x) stats::pexp(x, rate),
             lower, upper, n, method)
}


#' @rdname priors
#' @export
prior_dist <- function(name = NULL, ..., quantile = NULL, cdf = NULL,
                       lower = -Inf, upper = Inf, n = 25, method = c("quantile", "mc")) {
  if (!is.null(name)) {
    if (!is.character(name) || length(name) != 1L) {
      stop("`name` must be a single string such as \"weibull\".")
    }
    env  <- parent.frame()
    qfun <- get0(paste0("q", name), envir = env, mode = "function")
    pfun <- get0(paste0("p", name), envir = env, mode = "function")
    if (is.null(qfun) || is.null(pfun)) {
      stop(sprintf("No functions `q%s` and `p%s` found for the distribution \"%s\".",
                   name, name, name))
    }
    args <- list(...)
    q <- function(u) do.call(qfun, c(list(u), args))
    p <- function(x) do.call(pfun, c(list(x), args))
    arg_text <- if (length(args)) {
      paste(names(args), vapply(args, function(a) paste(format(a), collapse = ","), ""),
            sep = " = ", collapse = ", ")
    } else {
      ""
    }
    label <- sprintf("%s(%s)", name, arg_text)
  } else {
    if (!is.function(quantile)) {
      stop("Give the name of a distribution or its quantile function `quantile`.")
    }
    if ((is.finite(lower) || is.finite(upper)) && !is.function(cdf)) {
      stop("Truncation with `lower` or `upper` needs the distribution function `cdf`.")
    }
    q <- quantile
    p <- cdf
    label <- "user distribution"
  }
  .new_prior(label, q, p, lower, upper, n, method)
}


#' @rdname priors
#' @param x A prior.
#' @export
print.esurv_prior <- function(x, ...) {
  cat("Prior: ", x$label, "\n", sep = "")
  invisible(x)
}


#' @rdname priors
#' @export
print.esurv_prior_joint <- function(x, ...) {
  cat("Prior: ", x$label, "\n", sep = "")
  invisible(x)
}


# ---------------------------------------------------------------------------
# Internal helpers.
# ---------------------------------------------------------------------------

# Discretise a distribution with quantile function q and distribution
# function p, truncated to [lower, upper], into n equally weighted values.
.new_prior <- function(label, q, p, lower, upper, n, method) {
  method <- match.arg(method, c("quantile", "mc"))
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1 || n != round(n)) {
    stop("`n` must be a positive whole number.")
  }
  if (!is.numeric(lower) || !is.numeric(upper) || length(lower) != 1L ||
      length(upper) != 1L || is.na(lower) || is.na(upper) || !(lower < upper)) {
    stop("`lower` and `upper` must be numbers with `lower < upper`.")
  }
  Fa <- if (is.finite(lower)) p(lower) else 0
  Fb <- if (is.finite(upper)) p(upper) else 1
  if (!(Fb > Fa)) stop("The prior has no probability between `lower` and `upper`.")

  u <- if (method == "quantile") (seq_len(n) - 0.5) / n else stats::runif(n)
  values <- q(Fa + (Fb - Fa) * u)
  if (!is.numeric(values) || length(values) != n || any(!is.finite(values))) {
    stop("The prior gives non-finite values; check its parameters.")
  }

  if (is.finite(lower) || is.finite(upper)) {
    label <- sprintf("%s truncated to [%s, %s]", label, format(lower), format(upper))
  }
  n_text <- format(n, big.mark = ",", scientific = FALSE)
  label  <- sprintf("%s, %s %s", label, n_text,
                    if (method == "quantile") "quantile points" else "Monte Carlo draws")
  structure(list(values = as.numeric(values), weights = rep(1 / n, n), label = label),
            class = "esurv_prior")
}

.prior_weights <- function(weights, n, arg = "weights") {
  if (is.null(weights)) return(rep(1 / n, n))
  if (!is.numeric(weights) || length(weights) != n || any(!is.finite(weights)) ||
      any(weights < 0) || !(sum(weights) > 0)) {
    stop("`", arg, "` must be ", n, " nonnegative numbers with a positive sum.")
  }
  weights / sum(weights)
}

.check_scalar <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x)) {
    stop(sprintf("`%s` must be a single finite number.", name))
  }
}

.check_positive <- function(x, name) {
  .check_scalar(x, name)
  if (!(x > 0)) stop(sprintf("`%s` must be positive.", name))
}

.check_range <- function(min, max) {
  .check_scalar(min, "min")
  .check_scalar(max, "max")
  if (!(min < max)) stop("`min` must be smaller than `max`.")
}
