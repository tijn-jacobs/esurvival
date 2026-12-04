#' Summary of an `esurvdiff` fit
#'
#' Summarises the test martingale at chosen times, as
#' [survival::summary.survfit()] does for survival curves. Each row gives, at
#' time \eqn{t}, the numbers at risk, the numbers of events so far,
#' \eqn{E(t)}, its largest value \eqn{\max_{s \le t} E(s)} so far, the
#' p-value \eqn{1 / \max_{s \le t} E(s)} and whether the test has rejected.
#' Each row is a valid analysis of the data up to \eqn{t}, for example at a
#' planned interim analysis. Without `alpha` in [esurvdiff()], the level is
#' 0.05.
#'
#' @param object An object of class `"esurvdiff"`.
#' @param times The times for the rows. By default the event times.
#' @inheritParams print.esurvdiff
#'
#' @return An object of class `"summary.esurvdiff"`: a list with the
#'   components `call`, `n`, `events` (events per group), `group_levels`,
#'   `weight_label`, `alpha`, `alpha_specified`, `e_supremum`, `e_supremum_time`, `p_value`,
#'   `e_final`, `reject`, `first_rejection_time`, `admissible` and `table`,
#'   a data frame with the columns `time`, `at_risk1`, `at_risk2`, `events1`,
#'   `events2`, `e_value`, `e_sup`, `p_value` and `reject`. With competing
#'   risks, the events are those of the tested causes, and the list has the
#'   component `cause`. With several tested causes, `table` has a column
#'   `e_<cause>` for each: the running product of the factors of that cause.
#'   Their product is `e_value`.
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
#' fit <- esurvdiff(Surv(time, status) ~ arm, data = trial, L = 3)
#' summary(fit, times = c(0.5, 1, 1.5, 2))
#'
#' @seealso [esurvdiff()], [as.data.frame.esurvdiff()]
#' @export
summary.esurvdiff <- function(object, times = NULL, ...) {
  ev <- object$events
  if (is.null(times)) times <- ev$t
  if (!is.numeric(times) || anyNA(times)) stop("`times` must be numeric without missing values.")
  times <- sort(unique(times))

  # Number of event times at or before each time; E is constant in between.
  idx   <- findInterval(times, ev$t)
  e_val <- c(1, ev$e_value)[idx + 1L]
  e_sup <- c(1, .running_sup(ev$e_value))[idx + 1L]

  # At risk at t: subjects with follow-up time >= t.
  # With competing risks, the events of the causes that are not tested also
  # end the follow-up.
  cens <- rbind(object$censored[c("t", "group")], object$competing[c("t", "group")])
  n    <- unname(object$n)
  at_risk <- function(j, d) {
    n_ev   <- c(0, cumsum(d))[findInterval(times, ev$t, left.open = TRUE) + 1L]
    n_cens <- findInterval(times, sort(cens$t[cens$group == j]), left.open = TRUE)
    as.integer(n[j] - n_ev - n_cens)
  }

  table <- data.frame(
    time     = times,
    at_risk1 = at_risk(1L, ev$d1),
    at_risk2 = at_risk(2L, ev$d2),
    events1  = as.integer(c(0, cumsum(ev$d1))[idx + 1L]),
    events2  = as.integer(c(0, cumsum(ev$d2))[idx + 1L]),
    e_value  = e_val,
    e_sup    = e_sup,
    p_value  = 1 / e_sup,
    reject   = e_sup >= 1 / object$alpha
  )
  # With several causes: the running product of the factors of each cause.
  if (length(object$cause) > 1L) {
    pc <- rbind(1, object$per_cause$e_value)[idx + 1L, , drop = FALSE]
    colnames(pc) <- paste0("e_", make.names(object$cause))
    at <- match("e_value", names(table))
    table <- cbind(table[seq_len(at - 1L)], pc, table[at:ncol(table)])
  }

  structure(
    list(
      call                 = object$call,
      n                    = object$n,
      events               = stats::setNames(c(sum(ev$d1), sum(ev$d2)), object$group_levels),
      group_levels         = object$group_levels,
      weight_label         = object$weight_label,
      cause                = object$cause,
      alpha                = object$alpha,
      alpha_specified      = isTRUE(object$alpha_specified),
      e_supremum           = object$e_supremum,
      e_supremum_time      = object$e_supremum_time,
      p_value              = object$p_value,
      e_final              = object$e_final,
      reject               = object$reject,
      first_rejection_time = object$first_rejection_time,
      admissible           = object$admissible,
      table                = table
    ),
    class = "summary.esurvdiff"
  )
}


#' @rdname summary.esurvdiff
#' @param x An object of class `"summary.esurvdiff"`.
#' @param digits Number of significant digits.
#' @export
print.summary.esurvdiff <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("Call: ", paste(deparse(x$call), collapse = "\n      "), "\n\n", sep = "")
  if (!is.null(x$cause)) {
    cat("Null hypothesis: equal cause-specific hazards for ",
        paste(x$cause, collapse = ", "), "\n", sep = "")
  }
  cat("Weight: ", x$weight_label, "\n", sep = "")
  lev <- x$group_levels
  cat(sprintf("Group 1: %s (n = %d, %d events)   Group 2: %s (n = %d, %d events)\n\n",
              lev[1L], x$n[[1L]], x$events[[1L]], lev[2L], x$n[[2L]], x$events[[2L]]))

  tab <- x$table
  num <- setdiff(names(tab), c("time", "at_risk1", "at_risk2", "events1", "events2", "reject"))
  tab[num] <- lapply(tab[num], signif, digits = digits)
  print(tab, row.names = FALSE)

  cat(sprintf("\nSupremum of the test martingale: %s at t = %s, p-value %s\n",
              format(x$e_supremum, digits = digits),
              format(x$e_supremum_time, digits = digits),
              format(x$p_value, digits = digits)))
  cat(sprintf("Final value of the test martingale: %s\n", format(x$e_final, digits = digits)))
  cat(sprintf("Reject H0 at alpha = %s%s: %s\n", format(x$alpha),
              if (isTRUE(x$alpha_specified)) "" else " (default; set `alpha` in esurvdiff())",
              if (x$reject) sprintf("yes, first at t = %s",
                                    format(x$first_rejection_time, digits = digits))
              else "no"))
  if (!x$admissible) {
    cat("Warning: the weight was not admissible; the process is not a test martingale.\n")
  }
  invisible(x)
}


#' Event table of an `esurvdiff` fit as a data frame
#'
#' Returns the table `events` of the fit, one row per event time, or per
#' event time and tested cause with competing risks (see [esurvdiff()]). Two columns are added: `e_sup`, the largest value of
#' \eqn{E(t)} so far, and the p-value `p_value`, equal to `1 / e_sup`.
#'
#' @inheritParams print.esurvdiff
#' @param row.names,optional Passed to [as.data.frame()].
#'
#' @return A data frame with the columns of `x$events` (`t`, `Y1`, `Y2`,
#'   `d1`, `d2`, `W`, `e_factor`, `e_value` and, when available,
#'   `theta_hat` and `cause`), followed by `e_sup` and `p_value`.
#'
#' @seealso [esurvdiff()], [summary.esurvdiff()]
#' @export
as.data.frame.esurvdiff <- function(x, row.names = NULL, optional = FALSE, ...) {
  out <- x$events
  out$e_sup   <- .running_sup(out$e_value)
  out$p_value <- 1 / out$e_sup
  as.data.frame(out, row.names = row.names, optional = optional)
}


# Running supremum of the test martingale, including E(0) = 1.
.running_sup <- function(e_value) pmax(1, cummax(e_value))
