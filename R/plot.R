#' Plot an `esurvdiff` object
#'
#' Plots one view of a fit. `lines()` adds a view of another fit to an
#' existing plot. The views, chosen with `type`:
#' * `"testmartingale"` (default): \eqn{E(t)} on a log scale, with the line
#'   \eqn{1/\alpha}.
#' * `"km"`: the Kaplan–Meier estimates of the two groups, with the censoring
#'   times marked.
#' * `"na"`: the Nelson–Aalen estimates of the cumulative hazards of the two
#'   groups.
#' * `"hazard_diff"`: the difference of the two Nelson–Aalen estimates, group
#'   1 minus group 2.
#' * `"pvalue"`: the p-value \eqn{1 / \max_{s \le t} E(s)} over time.
#' * `"factor"`: the factor of \eqn{E(t)} at each event time, coloured by the
#'   group of the events.
#' * `"weight"`: the weight \eqn{W(t)}.
#' * `"theta_hat"`: the hazard ratio of the weight, for oracle weights.
#' * `"components"`: the test martingales of the components of a mixture in
#'   grey, and the mixture in black. Only for mixtures with at most 200
#'   components.
#'
#' @inheritParams print.esurvdiff
#' @param type The view (see Description). Partial matching is allowed.
#'   `lines()` takes `"testmartingale"`, `"pvalue"`, `"weight"`,
#'   `"theta_hat"` and `"hazard_diff"`.
#' @param ... Options of the view:
#'   \describe{
#'     \item{`col`}{The colour. Two colours for `"km"`, `"na"` and
#'       `"factor"`.}
#'     \item{`lwd`, `xlab`, `ylab`, `main`}{Line width and labels.}
#'     \item{`alpha`}{The level for the line \eqn{1/\alpha}, or \eqn{\alpha}
#'       in `"pvalue"`. The line is drawn when `alpha` is given here or to
#'       [esurvdiff()].}
#'     \item{`show_threshold`, `show_alpha`}{`TRUE` or `FALSE` to draw or
#'       omit this line anyway.}
#'     \item{`legend_pos`}{`"below"` (default) or a keyword of
#'       [graphics::legend()] such as `"topright"`.}
#'     \item{`mark_time`}{For `"km"`: mark the censoring times. Default
#'       `TRUE`.}
#'   }
#'   Other arguments, such as `xlim`, go to [plot()].
#'
#' @return `x`, invisibly.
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
#' fit  <- esurvdiff(Surv(time, status) ~ arm, data = trial,
#'                   weight = weight_delayed(t0 = c(0.25, 0.5, 0.75)))
#' fit2 <- esurvdiff(Surv(time, status) ~ arm, data = trial, weight = "logrank")
#'
#' plot(fit)                       # running test martingale, log scale
#' plot(fit, type = "km")          # Kaplan-Meier curves, censoring times marked
#' plot(fit, type = "na")          # Nelson-Aalen cumulative hazards
#' plot(fit, type = "theta_hat")   # hazard ratio of the weight
#' plot(fit, type = "components")  # test martingales of the three onsets
#'
#' # Several tests in one figure, see also plot_testmartingales()
#' plot(fit, main = "")
#' lines(fit2, col = "steelblue")
#'
#' @importFrom graphics abline legend lines matplot par points
#' @importFrom utils tail
#' @export
plot.esurvdiff <- function(x,
                           type = c("testmartingale", "km", "na", "hazard_diff",
                                    "pvalue", "factor", "weight", "theta_hat",
                                    "components"),
                           ...) {
  type <- match.arg(type)
  switch(type,
    components  = .plot_components(x, ...),
    testmartingale = .plot_testmartingale(x, ...),
    km          = .plot_km(x, ...),
    na          = .plot_na(x, ...),
    hazard_diff = .plot_hazard_diff(x, ...),
    pvalue      = .plot_pvalue(x, ...),
    factor      = .plot_factor(x, ...),
    weight      = .plot_weight(x, ...),
    theta_hat   = .plot_theta_hat(x, ...)
  )
  invisible(x)
}


# ---------------------------------------------------------------------------
# Running test martingale (default panel).
# ---------------------------------------------------------------------------
.plot_testmartingale <- function(x,
                           col            = "black",
                           lwd            = 2,
                           xlab           = "time",
                           ylab           = "Test martingale",
                           main           = paste0("Test martingale: ",
                                                   x$weight_label),
                           show_threshold = NULL,
                           alpha          = NULL,
                           ylim           = NULL,
                           ...) {
  a <- .plot_alpha(x, alpha, show_threshold)
  if (is.null(ylim)) ylim <- .log_ylim(x$events$e_value, if (!is.null(a)) 1 / a)
  plot(x$events$t, x$events$e_value, type = "s",
       log = "y", col = col, lwd = lwd, ylim = ylim,
       xlab = xlab, ylab = ylab, main = main, ...)
  if (!is.null(a)) abline(h = 1 / a, lty = 2, col = "red")
}


# ---------------------------------------------------------------------------
# Kaplan-Meier curves per group.
#
# Computed directly from the events table: at each event the running
# survival in the affected group is multiplied by (1 - 1/Y).
# ---------------------------------------------------------------------------
.plot_km <- function(x,
                     col        = c("steelblue", "tomato"),
                     lwd        = 2,
                     xlab       = "time",
                     ylab       = "S(t)",
                     main       = "Kaplan-Meier curves",
                     legend_pos = "below",
                     mark_time  = TRUE,
                     ...) {
  lev   <- x$group_levels
  if (identical(legend_pos, "below")) {
    op <- .bottom_margin(2L, 2L)
    on.exit(par(op), add = TRUE)
  }
  cens  <- x$censored
  t_max <- max(x$events$t, if (!is.null(cens)) cens$t)
  km    <- function(d, Y) cumprod(1 - d / Y)

  plot(NA, type = "n", xlim = c(0, t_max), ylim = c(0, 1),
       xlab = xlab, ylab = ylab, main = main, ...)
  .add_step_path(x$events, "d1", "Y1", t_max, fn = km, start_y = 1,
                 col = col[1L], lwd = lwd)
  .add_step_path(x$events, "d2", "Y2", t_max, fn = km, start_y = 1,
                 col = col[2L], lwd = lwd)
  if (mark_time && !is.null(cens) && nrow(cens) > 0L) {
    for (j in 1:2) {
      p  <- .group_path(x$events, paste0("d", j), paste0("Y", j), km)
      ct <- cens$t[cens$group == j]
      points(ct, c(1, p$y)[findInterval(ct, p$t) + 1L], pch = 3, cex = 0.6, col = col[j])
    }
  }
  .add_legend(legend_pos, lev, col = col, lwd = lwd, ncol = 2L)
}


# ---------------------------------------------------------------------------
# Nelson-Aalen cumulative-hazard curves per group.
# ---------------------------------------------------------------------------
.plot_na <- function(x,
                     col        = c("steelblue", "tomato"),
                     lwd        = 2,
                     xlab       = "time",
                     ylab       = expression(hat(A)(t)),
                     main       = "Nelson-Aalen cumulative hazards",
                     legend_pos = "below",
                     ...) {
  lev   <- x$group_levels
  t_max <- max(x$events$t)
  if (identical(legend_pos, "below")) {
    op <- .bottom_margin(2L, 2L)
    on.exit(par(op), add = TRUE)
  }

  # Compute upper y limit from both groups' terminal A.
  na_max <- max(
    .group_path(x$events, "d1", "Y1", function(d, Y) cumsum(d / Y))$y,
    .group_path(x$events, "d2", "Y2", function(d, Y) cumsum(d / Y))$y,
    0
  )

  plot(NA, type = "n", xlim = c(0, t_max), ylim = c(0, na_max * 1.05),
       xlab = xlab, ylab = ylab, main = main, ...)
  .add_step_path(x$events, "d1", "Y1", t_max,
                 fn = function(d, Y) cumsum(d / Y), start_y = 0,
                 col = col[1L], lwd = lwd)
  .add_step_path(x$events, "d2", "Y2", t_max,
                 fn = function(d, Y) cumsum(d / Y), start_y = 0,
                 col = col[2L], lwd = lwd)
  .add_legend(legend_pos, lev, col = col, lwd = lwd, ncol = 2L)
}


# ---------------------------------------------------------------------------
# Running cumulative-hazard difference X(t) = A1_hat(t) - A2_hat(t).
# The mean-zero martingale that the test is built on.
# ---------------------------------------------------------------------------
.plot_hazard_diff <- function(x,
                              col  = "darkviolet",
                              lwd  = 2,
                              xlab = "time",
                              ylab = expression(hat(A)[1](t) - hat(A)[2](t)),
                              main = "Cumulative-hazard difference",
                              ...) {
  ev <- x$events

  incr <- ifelse(ev$Y1 > 0, ev$d1 / ev$Y1, 0) - ifelse(ev$Y2 > 0, ev$d2 / ev$Y2, 0)
  X    <- cumsum(incr)

  plot(c(0, ev$t), c(0, X), type = "s",
       col = col, lwd = lwd,
       xlab = xlab, ylab = ylab, main = main, ...)
}


# ---------------------------------------------------------------------------
# Running p-value, 1 / max(1, cummax(e_value)), valid under continuous monitoring.
# Monotonically non-increasing and at most one.
# ---------------------------------------------------------------------------
.plot_pvalue <- function(x,
                         col        = "tomato",
                         lwd        = 2,
                         xlab       = "time",
                         ylab       = "p-value",
                         main       = paste0("Running p-value: ",
                                             x$weight_label),
                         show_alpha = NULL,
                         alpha      = NULL,
                         ylim       = c(0, 1),
                         ...) {
  a <- .plot_alpha(x, alpha, show_alpha)
  p <- 1 / pmax(1, cummax(x$events$e_value))
  plot(x$events$t, p, type = "s",
       col = col, lwd = lwd,
       xlab = xlab, ylab = ylab, main = main,
       ylim = ylim, ...)
  if (!is.null(a)) abline(h = a, lty = 2, col = "grey50")
}


# ---------------------------------------------------------------------------
# Factor per distinct event time, coloured by which group had the events.
# A time with events in both groups (a mixed tie block) is drawn in grey.
# ---------------------------------------------------------------------------
.plot_factor <- function(x,
                         col        = c("steelblue", "tomato"),
                         lwd        = 1,
                         xlab       = "time",
                         ylab       = "Factor per event time",
                         main       = "Factor per event time",
                         legend_pos = "below",
                         ...) {
  ev    <- x$events
  lev   <- x$group_levels
  mixed <- ev$d1 > 0L & ev$d2 > 0L
  cols  <- ifelse(mixed, "grey40", ifelse(ev$d1 > 0L, col[1L], col[2L]))
  labs  <- if (any(mixed)) c(lev, "both groups") else lev
  if (identical(legend_pos, "below")) {
    op <- .bottom_margin(length(labs), .legend_ncol(length(labs)))
    on.exit(par(op), add = TRUE)
  }

  plot(ev$t, ev$e_factor, type = "h",
       col = cols, lwd = lwd,
       xlab = xlab, ylab = ylab, main = main, ...)
  .add_legend(legend_pos, labs, col = c(col, "grey40")[seq_along(labs)], lwd = 2,
              ncol = .legend_ncol(length(labs)))
}


# ---------------------------------------------------------------------------
# Predictable weight W(t) trajectory.
# ---------------------------------------------------------------------------
.plot_weight <- function(x,
                         col  = "darkorange",
                         lwd  = 2,
                         xlab = "time",
                         ylab = expression(W(t)),
                         main = paste0("Predictable weight: ",
                                       x$weight_label),
                         ...) {
  plot(x$events$t, x$events$W, type = "s",
       col = col, lwd = lwd,
       xlab = xlab, ylab = ylab, main = main, ...)
}


# ---------------------------------------------------------------------------
# Plug-in estimate trajectory (prequential av_logrank or drj).
# Errors if the fit has no plug-in estimate.
# ---------------------------------------------------------------------------
.plot_theta_hat <- function(x,
                            col  = "darkgreen",
                            lwd  = 2,
                            xlab = "time",
                            ylab = expression(hat(theta)),
                            main = expression("Plug-in " *
                                              hat(theta) * " trajectory"),
                            ...) {
  if (is.null(x$events$theta_hat)) {
    stop("`theta_hat` is only available for plug-in fits (prequential ",
         "`av_logrank` with theta omitted or NULL, `drj`) and oracle weights.")
  }
  plot(x$events$t, x$events$theta_hat, type = "s",
       col = col, lwd = lwd,
       xlab = xlab, ylab = ylab, main = main, ...)
}


# ---------------------------------------------------------------------------
# Internal helpers for per-group step paths.
# ---------------------------------------------------------------------------

# Pull the event times with events in one group from the events frame and
# apply `fn(d, Y)` to the group's event counts and risk-set sizes to get
# the y-path. Returns list(t, y).
.group_path <- function(ev, d_col, y_col, fn) {
  is_g <- ev[[d_col]] > 0L
  if (!any(is_g)) return(list(t = numeric(0), y = numeric(0)))
  list(t = ev$t[is_g], y = fn(ev[[d_col]][is_g], ev[[y_col]][is_g]))
}

# Draw a per-group step path starting at (0, start_y) and extending the
# last value out to t_max so that groups visually agree on the x-axis
# even when one finished its observation early.
.add_step_path <- function(ev, d_col, y_col, t_max, fn, start_y,
                           col, lwd) {
  p <- .group_path(ev, d_col, y_col, fn)
  if (length(p$t) == 0L) {
    lines(c(0, t_max), c(start_y, start_y),
          type = "s", col = col, lwd = lwd)
    return(invisible(NULL))
  }
  xs <- c(0, p$t)
  ys <- c(start_y, p$y)
  if (t_max > tail(p$t, 1L)) {
    xs <- c(xs, t_max)
    ys <- c(ys, tail(p$y, 1L))
  }
  lines(xs, ys, type = "s", col = col, lwd = lwd)
}


# ---------------------------------------------------------------------------
# Component test martingales of a mixture, with the mixture on top.
# ---------------------------------------------------------------------------
.plot_components <- function(x,
                             col            = "grey60",
                             lwd            = 1,
                             xlab           = "time",
                             ylab           = "Test martingale",
                             main           = paste0("Components: ", x$weight_label),
                             show_threshold = NULL,
                             alpha          = NULL,
                             legend_pos     = "below",
                             ...) {
  a <- .plot_alpha(x, alpha, show_threshold)
  comp <- x$components
  if (is.null(comp)) {
    stop("The component test martingales are stored for mixtures from weight_mixture() ",
         "and for oracle mixtures with at most 200 components.")
  }
  E    <- comp$e_value
  t    <- x$events$t
  many <- ncol(E) > 8L
  cols <- if (many) rep(col, ncol(E)) else grDevices::hcl.colors(ncol(E), "Dark 3")
  labs <- c(comp$labels, "mixture")
  if (!many && identical(legend_pos, "below")) {
    op <- .bottom_margin(length(labs), .legend_ncol(length(labs)))
    on.exit(par(op), add = TRUE)
  }
  matplot(t, E, type = "s", lty = 1, lwd = lwd, col = cols, log = "y",
          ylim = .log_ylim(E, x$events$e_value, if (!is.null(a)) 1 / a),
          xlab = xlab, ylab = ylab, main = main, ...)
  lines(t, x$events$e_value, type = "s", lwd = 2.5, col = "black")
  if (!is.null(a)) abline(h = 1 / a, lty = 2, col = "red")
  if (!many) {
    .add_legend(legend_pos, labs, col = c(cols, "black"), lwd = c(rep(lwd, ncol(E)), 2.5),
                ncol = .legend_ncol(length(labs)), cex = 0.8)
  }
}


#' @rdname plot.esurvdiff
#' @param col,lwd,lty The colour, width and type of the line of `lines()`.
#' @export
lines.esurvdiff <- function(x,
                            type = c("testmartingale", "pvalue", "weight", "theta_hat",
                                     "hazard_diff"),
                            col = "black", lwd = 2, lty = 1, ...) {
  type <- match.arg(type)
  ev   <- x$events
  y <- switch(type,
    testmartingale = ev$e_value,
    pvalue      = 1 / pmax(1, cummax(ev$e_value)),
    weight      = ev$W,
    theta_hat   = {
      if (is.null(ev$theta_hat)) stop("This fit has no `theta_hat`.")
      ev$theta_hat
    },
    hazard_diff = cumsum(ifelse(ev$Y1 > 0, ev$d1 / ev$Y1, 0) -
                         ifelse(ev$Y2 > 0, ev$d2 / ev$Y2, 0))
  )
  lines(ev$t, y, type = "s", col = col, lwd = lwd, lty = lty, ...)
  invisible(x)
}


# ---------------------------------------------------------------------------
# Internal helpers for legends below the panel.
# ---------------------------------------------------------------------------

# Columns of a legend with n entries: one row up to three entries.
.legend_ncol <- function(n) if (n <= 3L) n else 2L

# Widen the bottom margin for the axis and a legend with n entries in ncol
# columns. Returns the old settings for par().
.bottom_margin <- function(n, ncol) {
  mar    <- par("mar")
  mar[1] <- max(mar[1], 4.5 + 1.2 * ceiling(n / ncol))
  par(mar = mar)
}

# Legend below the panel (legend_pos = "below") or inside it at a keyword.
.add_legend <- function(legend_pos, legend, ncol, ...) {
  if (identical(legend_pos, "below")) {
    line_in <- par("mai")[1] / par("mar")[1]           # inches per margin line
    inset   <- 1 + 3.3 * line_in / par("pin")[2]       # below the axis title
    graphics::legend("top", legend = legend, ncol = ncol, inset = c(0, inset),
                     xpd = NA, bty = "n", ...)
  } else {
    graphics::legend(legend_pos, legend = legend, ncol = ncol, bty = "n", ...)
  }
}


#' Plot the test martingales of several fits
#'
#' Draws the test martingales of several fits in one figure, on a log scale.
#' The line \eqn{1/\alpha} is drawn when a level is given. Unlike `plot()`
#' followed by `lines()`, the y-axis covers all test martingales.
#'
#' @param ... Fits from [esurvdiff()], or a single list of fits. Names are
#'   used as labels in the legend; unnamed fits are labelled by their weight.
#' @param col Colours, one per fit. By default a qualitative palette.
#' @param lwd,lty Line width and line types.
#' @param alpha Level for the rejection threshold `1/alpha` (red dashed
#'   line). By default the level of the first fit for which `alpha` was given
#'   to [esurvdiff()]; without such a fit no threshold is drawn.
#' @param ylim Range of the y-axis; by default the range of all test martingales,
#'   1 and `1/alpha`.
#' @param xlab,ylab,main Axis and title labels.
#' @param legend_pos `"below"` (default) for a legend under the panel, a
#'   keyword of [graphics::legend()] such as `"topleft"`, or `NULL` for no
#'   legend.
#'
#' @return The fits, invisibly.
#'
#' @examples
#' set.seed(1)
#' n  <- 150
#' e  <- rexp(n)
#' tt <- c(rexp(n), ifelse(e < 0.5, e, 0.5 + (e - 0.5) / 0.4))
#' cc <- runif(2 * n, 1, 3)
#' trial <- data.frame(time = pmin(tt, cc), status = as.integer(tt <= cc),
#'                     arm = factor(rep(c("control", "treatment"), each = n)))
#'
#' plot_testmartingales(
#'   "De Roos–Jacobs" = esurvdiff(Surv(time, status) ~ arm, data = trial, L = 3),
#'   "delayed effect" = esurvdiff(Surv(time, status) ~ arm, data = trial,
#'                                weight = weight_delayed(t0 = c(0.25, 0.5, 0.75))),
#'   "log-rank"       = esurvdiff(Surv(time, status) ~ arm, data = trial, weight = "logrank")
#' )
#'
#' @seealso [plot.esurvdiff()]
#' @export
plot_testmartingales <- function(..., col = NULL, lwd = 2, lty = 1, alpha = NULL, ylim = NULL,
                            xlab = "time", ylab = "Test martingale", main = "",
                            legend_pos = "below") {
  fits <- list(...)
  if (length(fits) == 1L && is.list(fits[[1L]]) && !inherits(fits[[1L]], "esurvdiff")) {
    fits <- fits[[1L]]
  }
  if (length(fits) == 0L || !all(vapply(fits, inherits, logical(1), "esurvdiff"))) {
    stop("Give one or more fits from esurvdiff(), or a list of them.")
  }
  k      <- length(fits)
  labels <- names(fits)
  if (is.null(labels)) labels <- rep("", k)
  labels <- ifelse(nzchar(labels), labels, vapply(fits, function(f) f$weight_label, ""))
  if (is.null(alpha)) {
    given <- vapply(fits, function(f) isTRUE(f$alpha_specified), logical(1))
    if (any(given)) alpha <- fits[[which(given)[1L]]]$alpha
  }
  if (is.null(col)) col <- if (k == 1L) "black" else grDevices::hcl.colors(k, "Dark 3")
  col <- rep_len(col, k)
  lty <- rep_len(lty, k)
  if (is.null(ylim)) {
    ylim <- .log_ylim(unlist(lapply(fits, function(f) f$events$e_value)),
                      if (!is.null(alpha)) 1 / alpha)
  }
  xlim <- range(0, unlist(lapply(fits, function(f) f$events$t)))

  ncol <- .legend_ncol(k)
  if (identical(legend_pos, "below")) {
    op <- .bottom_margin(k, ncol)
    on.exit(par(op), add = TRUE)
  }
  plot(NA, xlim = xlim, ylim = ylim, log = "y", xlab = xlab, ylab = ylab, main = main)
  if (!is.null(alpha)) abline(h = 1 / alpha, lty = 2, col = "red")
  for (j in seq_len(k)) lines(fits[[j]], col = col[j], lwd = lwd, lty = lty[j])
  if (!is.null(legend_pos)) {
    .add_legend(legend_pos, labels, col = col, lwd = lwd, lty = lty, ncol = ncol)
  }
  invisible(fits)
}


# Level for the threshold lines of a plot: `alpha` given to the plot, or the
# level of the fit if it was given to esurvdiff(); NULL draws no line.
# `show` = TRUE or FALSE forces the line on or off.
.plot_alpha <- function(x, alpha, show = NULL) {
  if (isFALSE(show)) return(NULL)
  if (!is.null(alpha)) return(alpha)
  if (isTRUE(show) || isTRUE(x$alpha_specified)) return(x$alpha)
  NULL
}


# Range of a log-scale y-axis for test martingales: the values, 1, and at
# least the interval [1/2, 2], so that a flat test martingale gives a usable axis.
.log_ylim <- function(...) {
  r <- range(..., 1, finite = TRUE)
  c(min(r[1], 0.5), max(r[2], 2))
}
