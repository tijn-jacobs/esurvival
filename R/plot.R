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
#' * `"causes"`: for competing risks, the running product of the factors of
#'   each cause, and the test martingale, their product, in black.
#'
#' For a fit with competing risks (see [esurvdiff()]), `"na"`,
#' `"hazard_diff"`, `"weight"` and `"theta_hat"` show the cause-specific
#' quantities, with one line type per tested cause. `"km"` is not available,
#' because one minus the Kaplan–Meier estimate of one cause is not its
#' cumulative incidence.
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
                                    "components", "causes"),
                           ...) {
  type <- match.arg(type)
  switch(type,
    components  = .plot_components(x, ...),
    causes      = .plot_causes(x, ...),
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
  if (!is.null(x$cause)) {
    stop("`type = \"km\"` is not available with competing risks: one minus the ",
         "Kaplan-Meier estimate of one cause is not its cumulative incidence. ",
         "Use `type = \"na\"` for the cause-specific cumulative hazards, or ",
         "survival::survfit() for the cumulative incidences.")
  }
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
                     main       = if (is.null(x$cause)) "Nelson-Aalen cumulative hazards"
                                  else "Cause-specific cumulative hazards",
                     legend_pos = "below",
                     ...) {
  lev   <- x$group_levels
  evs   <- .cause_events(x)
  nc    <- length(evs)
  t_max <- max(x$events$t)
  # One line type per cause, one colour per group.
  labs  <- if (nc == 1L) lev else paste0(rep(names(evs), each = 2L), ", ", lev)
  if (identical(legend_pos, "below")) {
    op <- .bottom_margin(2L * nc, 2L)
    on.exit(par(op), add = TRUE)
  }

  # Compute upper y limit from the terminal A of every group and cause.
  na     <- function(d, Y) cumsum(d / Y)
  na_max <- max(0, unlist(lapply(evs, function(ev) {
    c(.group_path(ev, "d1", "Y1", na)$y, .group_path(ev, "d2", "Y2", na)$y)
  })))

  plot(NA, type = "n", xlim = c(0, t_max), ylim = c(0, na_max * 1.05),
       xlab = xlab, ylab = ylab, main = main, ...)
  for (i in seq_len(nc)) {
    .add_step_path(evs[[i]], "d1", "Y1", t_max, fn = na, start_y = 0,
                   col = col[1L], lwd = lwd, lty = i)
    .add_step_path(evs[[i]], "d2", "Y2", t_max, fn = na, start_y = 0,
                   col = col[2L], lwd = lwd, lty = i)
  }
  .add_legend(legend_pos, labs, col = rep(col, nc), lwd = lwd,
              lty = rep(seq_len(nc), each = 2L), ncol = 2L)
}


# The event table of each tested cause, as a named list. One unnamed table
# for a fit without competing risks.
.cause_events <- function(x) {
  ev <- x$events
  if (is.null(x$cause)) return(list(ev))
  lapply(stats::setNames(x$cause, x$cause), function(k) ev[ev$cause == k, , drop = FALSE])
}

# Step paths of one quantity, one per tested cause, with a line type and a
# legend entry per cause when there are several. `yfun(ev)` gives the path
# from the event table of a cause; `origin` is its value at time 0, or NULL
# if the path starts at the first event.
.plot_paths <- function(x, yfun, origin = NULL, col, lwd, legend_pos = "below",
                        xlim = NULL, ylim = NULL, ...) {
  evs <- .cause_events(x)
  nc  <- length(evs)
  P   <- lapply(evs, function(ev) {
    list(t = c(if (!is.null(origin)) 0, ev$t), y = c(origin, yfun(ev)))
  })
  if (is.null(xlim)) xlim <- range(unlist(lapply(P, `[[`, "t")))
  if (is.null(ylim)) ylim <- range(unlist(lapply(P, `[[`, "y")), finite = TRUE)
  if (nc > 1L && identical(legend_pos, "below")) {
    op <- .bottom_margin(nc, .legend_ncol(nc))
    on.exit(par(op), add = TRUE)
  }
  plot(P[[1L]]$t, P[[1L]]$y, type = "s", col = col, lwd = lwd,
       xlim = xlim, ylim = ylim, ...)
  for (i in seq_len(nc)[-1L]) {
    lines(P[[i]]$t, P[[i]]$y, type = "s", col = col, lwd = lwd, lty = i)
  }
  if (nc > 1L) {
    .add_legend(legend_pos, names(evs), col = col, lwd = lwd, lty = seq_len(nc),
                ncol = .legend_ncol(nc))
  }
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
  .plot_paths(x, .hazard_diff, origin = 0, col = col, lwd = lwd,
              xlab = xlab, ylab = ylab, main = main, ...)
}

# Difference of the Nelson-Aalen estimates, group 1 minus group 2, at the
# event times.
.hazard_diff <- function(ev) {
  cumsum(ifelse(ev$Y1 > 0, ev$d1 / ev$Y1, 0) - ifelse(ev$Y2 > 0, ev$d2 / ev$Y2, 0))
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
  p <- 1 / .running_sup(x$events$e_value)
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
  .plot_paths(x, function(ev) ev$W, col = col, lwd = lwd,
              xlab = xlab, ylab = ylab, main = main, ...)
}


# ---------------------------------------------------------------------------
# Plug-in estimate trajectory (prequential av_logrank or tvp).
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
         "`av_logrank` with theta omitted or NULL, `tvp`), oracle weights ",
         "and mixtures of these.")
  }
  .plot_paths(x, function(ev) ev$theta_hat, col = col, lwd = lwd,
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
                           col, lwd, lty = 1) {
  p <- .group_path(ev, d_col, y_col, fn)
  if (length(p$t) == 0L) {
    lines(c(0, t_max), c(start_y, start_y),
          type = "s", col = col, lwd = lwd, lty = lty)
    return(invisible(NULL))
  }
  xs <- c(0, p$t)
  ys <- c(start_y, p$y)
  if (t_max > tail(p$t, 1L)) {
    xs <- c(xs, t_max)
    ys <- c(ys, tail(p$y, 1L))
  }
  lines(xs, ys, type = "s", col = col, lwd = lwd, lty = lty)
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
  if (length(x$cause) > 1L) {
    stop("With several causes, the components of a mixture are not stored. Fit one ",
         "cause with `cause`, or use `type = \"causes\"` for the test martingale ",
         "of each cause.")
  }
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


# ---------------------------------------------------------------------------
# Competing risks: the running product of the factors of each cause, with
# their product, the test martingale, on top.
# ---------------------------------------------------------------------------
.plot_causes <- function(x,
                         col            = NULL,
                         lwd            = 1.5,
                         xlab           = "time",
                         ylab           = "Test martingale",
                         main           = "Test martingale per cause",
                         show_threshold = NULL,
                         alpha          = NULL,
                         legend_pos     = "below",
                         ...) {
  if (is.null(x$per_cause)) {
    stop("`type = \"causes\"` needs a fit with competing risks: a factor status ",
         "in Surv(), see the argument `cause` of esurvdiff().")
  }
  a    <- .plot_alpha(x, alpha, show_threshold)
  E    <- x$per_cause$e_value
  t    <- x$events$t
  if (is.null(col)) col <- grDevices::hcl.colors(max(ncol(E), 2L), "Dark 3")[seq_len(ncol(E))]
  labs <- c(colnames(E), "product")
  if (identical(legend_pos, "below")) {
    op <- .bottom_margin(length(labs), .legend_ncol(length(labs)))
    on.exit(par(op), add = TRUE)
  }
  matplot(t, E, type = "s", lty = 1, lwd = lwd, col = col, log = "y",
          ylim = .log_ylim(E, x$events$e_value, if (!is.null(a)) 1 / a),
          xlab = xlab, ylab = ylab, main = main, ...)
  lines(t, x$events$e_value, type = "s", lwd = 2.5, col = "black")
  if (!is.null(a)) abline(h = 1 / a, lty = 2, col = "red")
  .add_legend(legend_pos, labs, col = c(col, "black"), lwd = c(rep(lwd, ncol(E)), 2.5),
              ncol = .legend_ncol(length(labs)), cex = 0.8)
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
  if (length(x$cause) > 1L && type %in% c("weight", "theta_hat", "hazard_diff")) {
    stop("For a fit with several causes, `lines()` draws the test martingale and ",
         "the p-value only. Use `plot()` for the other views.")
  }
  y <- switch(type,
    testmartingale = ev$e_value,
    pvalue      = 1 / .running_sup(ev$e_value),
    weight      = ev$W,
    theta_hat   = {
      if (is.null(ev$theta_hat)) stop("This fit has no `theta_hat`.")
      ev$theta_hat
    },
    hazard_diff = .hazard_diff(ev)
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
#'   "TVP" = esurvdiff(Surv(time, status) ~ arm, data = trial, L = 3),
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
