#' Two-sample test with a test martingale
#'
#' Tests whether two groups of right-censored survival times have the same
#' hazard. With competing risks, it tests whether they have the same
#' cause-specific hazards, for one cause, several causes or all causes. The
#' test martingale \eqn{E(t)} starts at one and changes at every
#' event. The test rejects at level \eqn{\alpha} as soon as \eqn{E(t)}
#' reaches \eqn{1/\alpha}. The type I error is at most \eqn{\alpha} at every
#' sample size, also when the data are inspected after every event.
#'
#' @param formula `Surv(time, status) ~ group`, with a grouping variable that
#'   takes exactly two values. The first sorted value is group 1 and the
#'   second is group 2. For competing risks, `status` is a factor whose first
#'   level is censoring and whose other levels are the causes (see the
#'   section Competing risks).
#' @param data Optional data frame in which to evaluate `formula`.
#' @param subset Optional expression selecting the rows of `data` to use,
#'   as in [survival::survdiff()].
#' @param na.action Function for missing values in the variables of
#'   `formula`, as in [survival::survdiff()]. The default, from
#'   `getOption("na.action")`, is usually [stats::na.omit()].
#' @param weight The weight of the test martingale (see Details). The default
#'   `"tvp"` is the time-varying prequential (TVP) test.
#'   It needs the planned length of follow-up `L` in `...`.
#'   Other choices: the shortcuts `"logrank"` and `"av_logrank"`, a weight from
#'   [weights], [settings] or [weight_oracle()], or a function of `state`.
#'   For competing risks, a single weight is used for every tested cause, each
#'   with its own estimates. A list of weights, named by the causes, gives
#'   each cause its own weight.
#' @param cause For competing risks: the causes to test, as names or as
#'   positions among the causes. The default, also written `"all"`, tests all
#'   causes. It comes after `...` and must be named in full.
#' @param alpha Significance level. Default `0.05`. It comes after `...` and
#'   must be named in full.
#' @param ... Arguments of a shortcut weight:
#' \itemize{
#'   \item `theta` for `"av_logrank"`: the hazard ratio under the
#'     alternative. Without `theta`, it is estimated from the earlier events.
#'   \item `L`, `h` and `a` for `"tvp"`: the planned length of follow-up,
#'     the window widths and the shrinkage constant.
#'   \item `t0` and `theta_range` for both: an onset and a range for the
#'     estimated hazard ratio.
#' }
#' See [weight_av_logrank()] and [weight_tvp()] for details.
#'
#' @details
#' Notation: \eqn{\alpha_j(t)} is the hazard of group \eqn{j}, and
#' \eqn{\theta(t) = \alpha_2(t) / \alpha_1(t)} is the hazard ratio of group 2
#' to group 1. \eqn{Y_j(t)} is the number at risk in group \eqn{j} just
#' before \eqn{t}, \eqn{Y = Y_1 + Y_2}, and \eqn{d_j(t)} is the number of
#' events in group \eqn{j} at \eqn{t}.
#'
#' At an event in group 1, \eqn{E(t)} is multiplied by \eqn{1 + W(t)/Y_1(t)}.
#' At an event in group 2, it is multiplied by \eqn{1 - W(t)/Y_2(t)}. The
#' weight \eqn{W(t)} may use only the data before \eqn{t}. It must satisfy
#' \eqn{-Y_1 \le W \le Y_2}, so that every factor is nonnegative. The oracle
#' weight at the hazard ratio \eqn{\theta} is
#' \deqn{W = \frac{(1 - \theta) Y_1 Y_2}{Y_1 + \theta Y_2}.}
#' It makes \eqn{E(t)} grow fastest when \eqn{\theta} is the true hazard
#' ratio. For \eqn{\theta < 1} it is positive, and \eqn{E(t)} grows at
#' events in group 1.
#'
#' The `"tvp"` weight is the oracle weight at an estimate of \eqn{\theta(t)}
#' from the events before \eqn{t}. For a window width \eqn{h \in (0, \infty]}
#' the estimate is
#' \deqn{\widehat\theta_h(t) =
#'   \frac{a + \sum_{u < t} e^{-(t-u)/h}\, d_2(u)\,(Y_1(u) - d_1(u)) / Y(u)}
#'        {a + \sum_{u < t} e^{-(t-u)/h}\, d_1(u)\,(Y_2(u) - d_2(u)) / Y(u)},}
#' where \eqn{u} runs over the earlier event times. The factor
#' \eqn{e^{-(t-u)/h}} gives the recent events the most weight. The shrinkage
#' constant \eqn{a} (default \eqn{1/2}) pulls the estimate toward one when the
#' window holds few events. For \eqn{h = \infty} and \eqn{a = 0} this is the
#' Mantel–Haenszel estimate of a constant hazard ratio. By default,
#' \eqn{E(t)} is the average of the test martingales over the widths
#' [tvp_widths()].
#'
#' A weight from [weight_mixture()], or from [weight_oracle()] with a prior,
#' averages several test martingales. The average is again a test
#' martingale.
#'
#' At a tied event time, the tied events are processed one at a time, and the
#' result is averaged over all their orders. A recursion computes this average
#' exactly. The test stays valid, and the result does not depend on the row
#' order of the data. Subjects censored at a tied time stay in the risk set,
#' as in the `survival` package.
#'
#' @section Competing risks:
#' With several causes of failure, give the status as a factor whose first
#' level is censoring, as in [survival::survfit()]. The cause-specific hazard
#' \eqn{\alpha_{j,k}(t)} is the rate of events of cause \eqn{k} in group
#' \eqn{j} among the subjects still at risk. For a set \eqn{S} of causes,
#' chosen with `cause`, the null hypothesis is
#' \deqn{H_{0,S}: \alpha_{1,k}(t) = \alpha_{2,k}(t)
#'   \quad \textrm{for all } t \textrm{ and all } k \in S.}
#' One cause gives the test of that cause, with the hazards of the other
#' causes left free. All causes, the default, give the global test: the time
#' and the cause of the event have the same distribution in both groups.
#'
#' Each cause \eqn{k} in \eqn{S} has its own weight \eqn{W_k}. At an event of
#' cause \eqn{k}, \eqn{E(t)} is multiplied by \eqn{1 + W_k(t)/Y_1(t)} or
#' \eqn{1 - W_k(t)/Y_2(t)}. An event of a cause outside \eqn{S} only removes
#' the subject from the risk set. \eqn{E(t)} is therefore the product over
#' \eqn{k \in S} of the test martingales of the causes. It is a test
#' martingale for \eqn{H_{0,S}} (De Roos and Jacobs, 2026). The oracle weight
#' of cause \eqn{k} uses the cause-specific hazard ratio
#' \eqn{\theta_k = \alpha_{2,k} / \alpha_{1,k}}, so the estimates and priors
#' of a weight refer to \eqn{\theta_k}.
#'
#' Three remarks on the use:
#' \itemize{
#'   \item `cause = k` gives exactly the test of
#'     `Surv(time, status == k)`, in which the events of the other causes are
#'     censored.
#'   \item The same weight \eqn{W} for all causes gives the test of the
#'     all-cause hazards: `Surv(time, status != censoring level)`. Separate
#'     weights can gain when the causes respond differently to treatment. If
#'     treatment lowers one cause-specific hazard and raises another, the
#'     effects cancel in the all-cause test and add up in the global test.
#'     The price is that every cause is estimated from its own events.
#'   \item A rejection concerns the cause-specific hazards. It says nothing
#'     by itself about the cumulative incidence of a cause, which depends on
#'     the hazards of all causes.
#' }
#'
#' Tied times: events of one cause at the same time are averaged over their
#' orders, as above. Subjects who are censored, or who fail from a cause
#' outside \eqn{S}, at an event time stay in the risk set at that time. If
#' events of two causes in \eqn{S} fall on the same time, the causes are
#' processed in the order of `cause` (by default the order of the factor
#' levels): the events of the first cause have left the risk set of the
#' second. The test is valid for every order. The result depends on the order
#' only through such times. For this reason the part of one cause in a fit
#' with several causes can differ slightly from the fit of that cause alone.
#' To test one cause, fit it alone.
#'
#' @section Your own weight:
#' A function of one argument `state` returns the weight. `state` is a list
#' with the history before the current event:
#' \describe{
#'   \item{`t`}{The current event time.}
#'   \item{`Y1`, `Y2`, `Y`}{The numbers at risk in group 1, group 2 and in
#'     total.}
#'   \item{`n1`, `n2`}{The group sizes at the start.}
#'   \item{`A1_hat`, `A2_hat`}{The Nelson–Aalen estimates of the cumulative
#'     hazards.}
#'   \item{`S1_hat`, `S2_hat`, `S_hat`}{The Kaplan–Meier estimates of the
#'     survival functions of group 1, group 2 and the pooled sample.}
#'   \item{`E`}{The test martingale just before \eqn{t}.}
#'   \item{`past`}{A data frame with one row per earlier event time and the
#'     columns `t`, `Y1`, `Y2`, `d1` and `d2`.}
#'   \item{`censored`}{A data frame with one row per earlier censoring and
#'     the columns `t` and `group`.}
#'   \item{`d1_tie`, `d2_tie`}{The numbers of tied events at \eqn{t} already
#'     processed in group 1 and group 2. Zero without ties.}
#'   \item{`k`}{The number of the current step, counting tied events
#'     separately.}
#'   \item{`cause`}{For competing risks: the cause of the current event.
#'     `NULL` otherwise.}
#' }
#' At a tied time the function is called once for each combination of
#' `d1_tie` and `d2_tie`. The risk sets, the estimates and `k` include the
#' tied events already processed. `past`, `censored` and `E` refer to the
#' start of the tied time.
#'
#' With competing risks the function is called for the events of each tested
#' cause. The counts and estimates in `state` are those of the cause-specific
#' counting process of `state$cause`: `past`, `A1_hat`, `A2_hat`, `d1_tie`,
#' `d2_tie` and `k` count the events of that cause only, and `censored` holds
#' every earlier end of follow-up without such an event. `S1_hat`, `S2_hat`
#' and `S_hat` are then not survival probabilities.
#'
#' Three rules keep the test valid:
#' \itemize{
#'   \item Use the data only through `state`. A closure over the data set,
#'     or over the last follow-up time, breaks the type I error guarantee.
#'     Constants fixed in advance are fine.
#'   \item Keep no information between calls. At tied times the calls come
#'     in reverse order.
#'   \item Return a weight with \eqn{-Y_1 \le W \le Y_2}. Outside this range
#'     the factor is set to machine epsilon, the fit is flagged with
#'     `admissible = FALSE`, and the guarantee is lost.
#' }
#' Every test martingale for equal hazards comes from some weight (De Roos
#' and Jacobs, 2026). A function of `state` can therefore express any such
#' test.
#'
#' Built-in weights, oracle weights and their mixtures run in C++. A
#' function of `state` runs in an R loop. This is fast enough for one trial,
#' but slow for large simulation studies. A function that does not use
#' `past`, `censored` or `E` can run in C++ through
#' `weight_function(fun, vectorised = TRUE)`.
#'
#' @return An object of class `"esurvdiff"`, a list with the components:
#' \describe{
#'   \item{`call`, `formula`}{The matched call and the formula.}
#'   \item{`n`, `group_levels`}{The group sizes and the two values of the
#'     grouping variable.}
#'   \item{`events`}{A data frame with one row per event time and the
#'     columns `t`, `Y1`, `Y2`, `d1`, `d2`, `W` (the weight just before
#'     `t`), `e_factor` (the factor at `t`) and `e_value` (\eqn{E(t)}). For an
#'     oracle weight, with a fixed or an estimated hazard ratio, the column
#'     `theta_hat` holds the hazard ratio of the weight. With competing risks
#'     there is one row per event time and tested cause, in the order of
#'     processing, and a column `cause`; the other columns refer to that
#'     cause.}
#'   \item{`e_supremum`, `e_supremum_time`}{The largest value of \eqn{E(t)},
#'     including \eqn{E(0) = 1}, and the first time at which it is reached.}
#'   \item{`p_value`}{The p-value \eqn{1 \wedge 1 / \sup_t E(t)}, valid
#'     under continuous monitoring.}
#'   \item{`e_final`}{The final value of \eqn{E(t)}. Final values of
#'     independent trials may be multiplied.}
#'   \item{`alpha`, `reject`, `first_rejection_time`}{The level, whether
#'     \eqn{E(t)} reached \eqn{1/\alpha}, and the first time it did.}
#'   \item{`alpha_specified`}{`TRUE` if `alpha` was given. Plots then draw
#'     the line \eqn{1/\alpha}.}
#'   \item{`admissible`}{`TRUE` if every factor was nonnegative.}
#'   \item{`weight`, `weight_label`}{The weight and its description. With
#'     several causes, a list of weights named by the causes.}
#'   \item{`censored`}{A data frame with the censoring times `t` and their
#'     `group`.}
#'   \item{`components`}{For a mixture with at most 200 components: the
#'     test martingales of the components (`e_value`, one column each), their
#'     `labels` and their `prior` weights. `NULL` otherwise, and with several
#'     causes.}
#'   \item{`cause`, `causes`}{With competing risks: the tested causes, in
#'     the order of processing, and all causes. `NULL` otherwise.}
#'   \item{`per_cause`}{With competing risks: `e_value`, a matrix with one
#'     column per tested cause and the rows of `events`, holding the running
#'     product of the factors of that cause, and `weight_label`, the
#'     description of the weight of each cause. The product of the columns is
#'     \eqn{E(t)}.}
#'   \item{`competing`}{With competing risks: a data frame with the times
#'     `t`, the `group` and the `cause` of the events of the causes that are
#'     not tested.}
#'   \item{`na.action`}{The rows removed for missing values, if any.}
#' }
#'
#' @references
#' De Roos, D. and Jacobs, T. (2026). Test martingales for right-censored
#'   data. Manuscript in preparation.
#'   <https://tijn-jacobs.github.io/test-martingales-survival/>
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
#' # Default: the TVP test, with planned
#' # follow-up L = 3
#' fit <- esurvdiff(Surv(time, status) ~ arm, data = trial, L = 3)
#' fit
#' summary(fit, times = c(0.5, 1, 2))
#' head(as.data.frame(fit))
#'
#' # Log-rank weight, and the anytime-valid log-rank test at hazard ratio 0.5
#' esurvdiff(Surv(time, status) ~ arm, data = trial, weight = "logrank")
#' esurvdiff(Surv(time, status) ~ arm, data = trial, weight = "av_logrank", theta = 0.5)
#'
#' # Delayed effect: plug-in after each of three onsets, one-sided for a benefit
#' esurvdiff(Surv(time, status) ~ arm, data = trial,
#'           weight = weight_delayed(t0 = c(0.25, 0.5, 0.75), theta_range = c(0, 1)))
#'
#' # Oracle mixture over the onsets and a log-normal prior on the hazard ratio
#' w <- weight_oracle(hr_delayed, params = list(t0 = c(0.25, 0.5, 0.75),
#'                                              theta = prior_lognormal(0, 0.5, n = 10)))
#' esurvdiff(Surv(time, status) ~ arm, data = trial, weight = w)
#'
#' # User-supplied weights
#' # (a) Fleming-Harrington type weight, vectorised so that it runs in C++
#' fh01 <- function(s) (1 - s$S_hat) * s$Y1 * s$Y2 / s$Y
#' esurvdiff(Surv(time, status) ~ arm, data = trial,
#'           weight = weight_function(fh01, vectorised = TRUE))
#'
#' # (b) Plug-in estimate from the events after an onset, from `state$past`
#' after_onset <- function(t0) function(s) {
#'   if (s$t < t0) return(0)
#'   p  <- s$past[s$past$t >= t0, ]
#'   th <- (0.5 + sum(p$d2 * (p$Y1 - p$d1) / (p$Y1 + p$Y2))) /
#'         (0.5 + sum(p$d1 * (p$Y2 - p$d2) / (p$Y1 + p$Y2)))
#'   (1 - th) * s$Y1 * s$Y2 / (s$Y1 + th * s$Y2)
#' }
#' esurvdiff(Surv(time, status) ~ arm, data = trial, weight = after_onset(0.5))
#'
#' # Competing risks: death from cancer and death from other causes
#' vd <- vitaminD
#' vd$event <- factor(vd$status, 0:2, c("censored", "cancer", "other"))
#'
#' # One cause: equal hazards of death from cancer
#' esurvdiff(Surv(time, event) ~ arm, data = vd, cause = "cancer",
#'           weight = weight_delayed(t0 = c(2, 3, 4)))
#'
#' # All causes, each with its own weight
#' fit <- esurvdiff(Surv(time, event) ~ arm, data = vd,
#'                  weight = list(cancer = weight_delayed(t0 = c(2, 3, 4)),
#'                                other  = weight_ph()))
#' fit
#' plot(fit, type = "causes")
#'
#' @seealso [weights], [weight_oracle()], [weight_mixture()], [tvp_widths()]
#' @importFrom stats model.frame model.response setNames
#' @importFrom survival Surv
#' @export
esurvdiff <- function(formula, data, subset, na.action, weight = "tvp", ...,
                      cause = NULL, alpha = 0.05) {
  cl <- match.call()
  alpha_specified <- !missing(alpha)

  # ---- 1. Build the model frame from the formula -------------------------
  mf_call <- match.call(expand.dots = FALSE)
  m <- match(c("formula", "data", "subset", "na.action"), names(mf_call), 0L)
  mf_call <- mf_call[c(1L, m)]
  mf_call$drop.unused.levels <- TRUE
  mf_call[[1L]] <- quote(stats::model.frame)
  # Surv() turns a numeric status with more than two values into NA with a
  # warning, and the rows are then dropped. Stop instead.
  mf <- withCallingHandlers(
    eval(mf_call, parent.frame()),
    warning = function(w) {
      if (grepl("Invalid status value", conditionMessage(w), fixed = TRUE)) {
        stop("The status in Surv() has more than two values. For competing risks, ",
             "give the status as a factor whose first level is censoring, e.g. ",
             "`factor(status, 0:2, c(\"censored\", \"cause 1\", \"cause 2\"))`, ",
             "and choose the causes with `cause`.", call. = FALSE)
      }
    }
  )

  y <- stats::model.response(mf)
  if (!inherits(y, "Surv")) {
    stop("Left-hand side of `formula` must be a Surv() object.")
  }
  if (!attr(y, "type") %in% c("right", "mright")) {
    stop("Only right-censored survival outcomes are supported.")
  }

  rhs <- attr(attr(mf, "terms"), "term.labels")
  if (length(rhs) != 1L) {
    stop("Right-hand side of `formula` must be a single grouping variable.")
  }

  group_f <- factor(mf[[rhs]])
  if (nlevels(group_f) != 2L) {
    stop("Grouping variable must have exactly two distinct values; found ",
         nlevels(group_f), ".")
  }

  times  <- y[, "time"]
  status <- y[, "status"]
  g      <- as.integer(group_f) - 1L

  # ---- 2. Causes and event tables ---------------------------------------
  # A factor status gives a multi-state Surv: status 0 is censoring and
  # status k is the k-th cause in `states`. `sel` holds the causes to test,
  # in the order in which they are processed at a tied time.
  states <- attr(y, "states")
  if (is.null(states)) {
    if (!is.null(cause)) {
      stop("`cause` needs a status with several causes: a factor whose first ",
           "level is censoring.")
    }
    tabs <- list(.build_events(times, status, g))
    if (nrow(tabs[[1L]]) == 0L) {
      stop("No observed events in the data.")
    }
    cause_names <- NULL
  } else {
    sel         <- .match_cause(cause, states, status)
    cause_names <- states[sel]
    tabs    <- vector("list", length(sel))
    earlier <- rep(FALSE, length(times))
    for (i in seq_along(sel)) {
      ev_i      <- status == sel[i]
      tabs[[i]] <- .build_events(times, ev_i, g, earlier = earlier)
      attr(tabs[[i]], "cause") <- cause_names[i]
      earlier   <- earlier | ev_i
    }
  }

  # ---- 3. Weight and test martingale -----------------------------------------
  # Built-in and oracle weights run inside C++; user-supplied functions go
  # through the R reference loop; mixtures combine their components. With
  # several causes, each cause has its own weight and its own run, and the
  # test martingale is the product over the causes.
  ws    <- .cause_weights(weight, cause_names, ...)
  parts <- Map(function(w, ev) .weight_eprocess(w, ev, n = length(times)), ws, tabs)

  # ---- 4. Assemble the result -------------------------------------------
  single <- length(parts) == 1L
  if (single) {
    events <- tabs[[1L]]
    res    <- parts[[1L]]
    K      <- nrow(events)
    e_vals <- exp(res$log_e)
    events_df <- data.frame(
      t        = events$t,
      Y1       = events$Y1,
      Y2       = events$Y2,
      d1       = events$d1,
      d2       = events$d2,
      W        = res$W,
      e_factor = if (is.null(res$factor)) exp(res$log_e - c(0, res$log_e[-K])) else res$factor,
      e_value  = e_vals
    )
    # `theta_hat` exists for weights that are oracle weights at some hazard
    # ratio (plug-ins, oracle weights and their mixtures).
    if (!is.null(res$theta_hat) && !all(is.na(res$theta_hat))) {
      events_df$theta_hat <- res$theta_hat
    }
    per_cause <- NULL
    if (!is.null(cause_names)) {
      events_df <- cbind(events_df["t"], cause = factor(cause_names, levels = cause_names),
                         events_df[-1L])
      per_cause <- matrix(e_vals, ncol = 1L, dimnames = list(NULL, cause_names))
    }
  } else {
    merged    <- .merge_causes(tabs, parts, cause_names)
    events_df <- merged$events
    per_cause <- merged$per_cause
    e_vals    <- events_df$e_value
  }

  reject    <- e_vals >= 1 / alpha
  sup_idx   <- which.max(e_vals)
  first_rej <- if (any(reject)) which(reject)[1L] else NA_integer_
  # The supremum includes E(0) = 1, so the p-value 1 / sup is at most one.
  grows     <- e_vals[sup_idx] > 1
  e_sup     <- if (grows) e_vals[sup_idx] else 1

  # Censorings, and the events of the causes that are not tested.
  if (is.null(cause_names)) {
    censored  <- attr(tabs[[1L]], "censored")
    competing <- NULL
  } else {
    side <- function(keep) {
      o <- order(times[keep])
      data.frame(t = times[keep][o], group = g[keep][o] + 1L)
    }
    censored  <- side(status == 0)
    other     <- status > 0 & !status %in% sel
    competing <- side(other)
    competing$cause <- states[status[other][order(times[other])]]
  }

  labels <- vapply(parts, function(p) p$label, "")
  structure(
    list(
      call            = cl,
      formula         = formula,
      n               = setNames(as.integer(table(group_f)), levels(group_f)),
      group_levels    = levels(group_f),
      events          = events_df,
      e_supremum           = e_sup,
      e_supremum_time      = if (grows) events_df$t[sup_idx] else 0,
      p_value              = 1 / e_sup,
      e_final              = e_vals[length(e_vals)],
      alpha                = alpha,
      alpha_specified      = alpha_specified,
      reject               = !is.na(first_rej),
      first_rejection_time = if (is.na(first_rej)) NA_real_ else events_df$t[first_rej],
      admissible           = all(vapply(parts, function(p) isTRUE(p$admissible), logical(1))),
      weight               = if (single) ws[[1L]] else ws,
      weight_label         = if (single) labels[[1L]]
                             else paste0(cause_names, ": ", labels, collapse = "; "),
      censored             = censored,
      components           = if (single && !is.null(parts[[1L]]$components)) {
        cp <- parts[[1L]]$components
        list(e_value = exp(cp$log_e), labels = cp$labels, prior = cp$prior)
      },
      cause                = cause_names,
      causes               = states,
      per_cause            = if (!is.null(cause_names)) {
        list(e_value = per_cause, weight_label = setNames(labels, cause_names))
      },
      competing            = competing,
      na.action            = attr(mf, "na.action")
    ),
    class = "esurvdiff"
  )
}


# ---------------------------------------------------------------------------
# Internal: the causes to test, as positions in `states`, in the order given.
# Without `cause`, or with "all": every cause with at least one event.
# ---------------------------------------------------------------------------
.match_cause <- function(cause, states, status) {
  n_ev <- tabulate(as.integer(status), nbins = length(states))
  if (is.null(cause) || identical(cause, "all")) {
    sel <- which(n_ev > 0L)
    if (length(sel) == 0L) stop("No observed events in the data.")
    return(sel)
  }
  known <- paste0("\"", states, "\"", collapse = ", ")
  if (is.character(cause)) {
    sel <- match(cause, states)
    if (anyNA(sel)) {
      stop("Unknown cause: ", paste0("\"", cause[is.na(sel)], "\"", collapse = ", "),
           ". The causes are ", known, ".")
    }
  } else if (is.numeric(cause) && all(cause %in% seq_along(states))) {
    sel <- as.integer(cause)
  } else {
    stop("`cause` must be \"all\", names of causes or their positions. The causes are ",
         known, ".")
  }
  if (length(sel) == 0L || anyDuplicated(sel)) {
    stop("`cause` must name each cause once.")
  }
  if (any(n_ev[sel] == 0L)) {
    stop("No observed events of cause ",
         paste0("\"", states[sel][n_ev[sel] == 0L], "\"", collapse = ", "), ".")
  }
  sel
}


# ---------------------------------------------------------------------------
# Internal: one weight object per cause. `weight` is a single weight, used
# for every cause, or a list of weights named by the causes. `causes` is
# NULL for a status without causes.
# ---------------------------------------------------------------------------
.cause_weights <- function(weight, causes, ...) {
  if (!is.list(weight) || inherits(weight, "esurv_weight")) {
    w <- .as_weight(weight, ...)
    return(rep(list(w), max(1L, length(causes))))
  }
  if (is.null(causes)) {
    stop("A list of weights needs a status with several causes. Use weight_mixture() ",
         "to average weights.")
  }
  nm <- names(weight)
  if (is.null(nm) || !setequal(nm, causes) || anyDuplicated(nm)) {
    stop("A list of weights must have one weight per tested cause, named by the cause: ",
         paste0("\"", causes, "\"", collapse = ", "), ".")
  }
  lapply(weight[causes], .as_weight, ...)
}


# ---------------------------------------------------------------------------
# Internal: combine the runs of several causes into one test martingale.
#
# Each cause has its own event table and factors. The rows are put in the
# order of time and, at the same time, of the causes; this is the order in
# which .build_events() reduced the risk sets. The test martingale is the
# running product of the factors in that order. `per_cause` holds the running
# product of the factors of each cause separately.
# ---------------------------------------------------------------------------
.merge_causes <- function(tabs, parts, causes) {
  rows <- Map(function(ev, res, i) {
    K  <- nrow(ev)
    lf <- res$log_e - c(0, res$log_e[-K])
    th <- res$theta_hat
    data.frame(
      t         = ev$t,
      cause     = factor(causes[i], levels = causes),
      Y1        = ev$Y1,
      Y2        = ev$Y2,
      d1        = ev$d1,
      d2        = ev$d2,
      W         = res$W,
      e_factor  = if (is.null(res$factor)) exp(lf) else res$factor,
      log_f     = lf,
      theta_hat = if (is.null(th)) rep(NA_real_, K) else th
    )
  }, tabs, parts, seq_along(tabs))
  long <- do.call(rbind, rows)
  long <- long[order(long$t, as.integer(long$cause)), , drop = FALSE]
  rownames(long) <- NULL

  per_cause <- vapply(causes, function(cs) {
    exp(cumsum(ifelse(long$cause == cs, long$log_f, 0)))
  }, numeric(nrow(long)))
  per_cause <- matrix(per_cause, ncol = length(causes), dimnames = list(NULL, causes))

  long$e_value <- exp(cumsum(long$log_f))
  theta_hat    <- long$theta_hat
  long$log_f   <- NULL
  long$theta_hat <- NULL
  if (!all(is.na(theta_hat))) long$theta_hat <- theta_hat
  list(events = long, per_cause = per_cause)
}


# ---------------------------------------------------------------------------
# Internal: collapse raw vectors into one row per distinct event time.
#
# Returns a data frame with columns:
#   t   distinct event time
#   Y1  number at risk in group 1 just before t (includes subjects failing
#       or censored at t)
#   Y2  number at risk in group 2 just before t
#   d1  number of events at t in group 1
#   d2  number of events at t in group 2
# and the attributes `censored` (data frame of the censoring times t, sorted,
# with their group 1 or 2) and `n_group` (the two group sizes), which the
# `state` of user-supplied weight functions needs.
#
# With competing risks, `status` marks the events of one cause. Every other
# subject counts as censored here, also one with an event of another cause.
# `earlier` marks the subjects with an event of a cause that is processed
# before this one. At their own event time they have left the risk set.
# ---------------------------------------------------------------------------
.build_events <- function(times, status, g, earlier = NULL) {
  ev   <- status == 1L
  t_ev <- sort(unique(times[ev]))
  t1   <- sort(times[g == 0L])
  t2   <- sort(times[g == 1L])

  # findInterval(x, v, left.open = TRUE) counts the elements of v below x,
  # so the difference counts the subjects with follow-up time >= t.
  events <- data.frame(
    t  = t_ev,
    Y1 = length(t1) - findInterval(t_ev, t1, left.open = TRUE),
    Y2 = length(t2) - findInterval(t_ev, t2, left.open = TRUE),
    d1 = tabulate(match(times[ev & g == 0L], t_ev), nbins = length(t_ev)),
    d2 = tabulate(match(times[ev & g == 1L], t_ev), nbins = length(t_ev))
  )
  if (!is.null(earlier) && any(earlier)) {
    gone <- function(j) tabulate(match(times[earlier & g == j], t_ev), nbins = length(t_ev))
    events$Y1 <- events$Y1 - gone(0L)
    events$Y2 <- events$Y2 - gone(1L)
  }
  o <- order(times[!ev])
  attr(events, "censored") <- data.frame(t = times[!ev][o], group = g[!ev][o] + 1L)
  attr(events, "n_group")  <- c(length(t1), length(t2))
  events
}


# ---------------------------------------------------------------------------
# Internal: averaged factor of one block of tied events.
#
# The d1 + d2 tied events are processed in a uniformly random order with
# the risk set reduced after each event, and the product of the one-event
# factors is averaged over all orders. U[k1 + 1, k2 + 1] is that average
# over the orders of the events still to be processed when k1 group-1 and
# k2 group-2 events are done; the recursion walks the lattice backwards
# with the draw-without-replacement probabilities of the next label.
#
# `base` is the `state` at the start of the block (see .compute_eprocess_R);
# the fields that change within the block are set at each lattice point.
#
# Returns list(factor, W, admissible) with W the weight at the start of
# the block (lattice point (0, 0)).
# ---------------------------------------------------------------------------
.block_factor <- function(t, Y1, Y2, d1, d2, A1, A2, k0, wfun, base = NULL) {
  d    <- d1 + d2
  U    <- matrix(1, nrow = d1 + 1L, ncol = d2 + 1L)
  inc1 <- c(0, cumsum(1 / (Y1 - seq_len(d1) + 1)))   # inc1[k1 + 1] = sum_{i < k1} 1 / (Y1 - i)
  inc2 <- c(0, cumsum(1 / (Y2 - seq_len(d2) + 1)))
  W0   <- 0
  adm  <- TRUE

  for (k1 in d1:0) {
    for (k2 in d2:0) {
      if (k1 == d1 && k2 == d2) next
      y1 <- Y1 - k1
      y2 <- Y2 - k2
      if (y1 == 0L || y2 == 0L) next   # one arm exhausted: remaining factors are 1

      state <- if (is.null(base)) list(t = t) else base
      state$Y1     <- y1
      state$Y2     <- y2
      state$Y      <- y1 + y2
      state$A1_hat <- A1 + inc1[k1 + 1L]
      state$A2_hat <- A2 + inc2[k2 + 1L]
      state$k      <- k0 + k1 + k2 + 1L
      state$d1_tie <- k1
      state$d2_tie <- k2
      if (!is.null(base)) {
        # Kaplan-Meier of the tie-broken sequence: the tied events already
        # processed multiply the estimate by (Y - k) / Y.
        state$S1_hat <- base$S1_hat * y1 / Y1
        state$S2_hat <- base$S2_hat * y2 / Y2
        state$S_hat  <- base$S_hat * (y1 + y2) / (Y1 + Y2)
      }
      W <- as.numeric(wfun(state))
      if (length(W) != 1L || !is.finite(W)) {
        stop("Weight function must return a single finite numeric value.")
      }

      tot <- 0
      if (k1 < d1) {
        f <- 1 + W / y1
        if (f <= 0) {
          adm <- FALSE
          f <- .Machine$double.eps
        }
        tot <- tot + (d1 - k1) * f * U[k1 + 2L, k2 + 1L]
      }
      if (k2 < d2) {
        f <- 1 - W / y2
        if (f <= 0) {
          adm <- FALSE
          f <- .Machine$double.eps
        }
        tot <- tot + (d2 - k2) * f * U[k1 + 1L, k2 + 2L]
      }
      U[k1 + 1L, k2 + 1L] <- tot / (d - k1 - k2)
      if (k1 == 0L && k2 == 0L) W0 <- W
    }
  }

  list(factor = U[1L, 1L], W = W0, admissible = adm)
}


# ---------------------------------------------------------------------------
# Internal: test martingale recursion, reference R implementation.
#
# Used (a) as the path for weight functions supplied in R, and (b) as the
# ground truth for parity tests against the C++ kernel in src/eprocess.cpp.
# Keep the two in algorithmic lockstep.
#
# The `state` passed to the weight function holds the whole history before
# the current step: the earlier distinct event times (`past`), the earlier
# censorings (`censored`), the test martingale at the start of the current time
# (`E`), the Nelson-Aalen and Kaplan-Meier estimates and the risk sets. The
# censorings and group sizes come from the attributes of `events` set by
# .build_events().
# ---------------------------------------------------------------------------
.compute_eprocess_R <- function(events, wfun) {
  K   <- nrow(events)
  W   <- numeric(K)
  fac <- numeric(K)
  ev  <- numeric(K)
  le  <- numeric(K)

  censored <- attr(events, "censored")
  n_group  <- attr(events, "n_group")
  past_all <- data.frame(t = events$t, Y1 = events$Y1, Y2 = events$Y2,
                         d1 = events$d1, d2 = events$d2)

  log_running <- 0
  A1_hat      <- 0
  A2_hat      <- 0
  S1_hat      <- 1
  S2_hat      <- 1
  S_hat       <- 1
  admissible  <- TRUE
  k0          <- 0L

  for (k in seq_len(K)) {
    t  <- events$t[k]
    Y1 <- events$Y1[k]
    Y2 <- events$Y2[k]
    d1 <- events$d1[k]
    d2 <- events$d2[k]

    n_cens <- findInterval(t, censored$t, left.open = TRUE)   # censorings before t
    base <- list(
      t        = t,
      Y1       = Y1,
      Y2       = Y2,
      Y        = Y1 + Y2,
      n1       = n_group[1L],
      n2       = n_group[2L],
      A1_hat   = A1_hat,
      A2_hat   = A2_hat,
      S1_hat   = S1_hat,
      S2_hat   = S2_hat,
      S_hat    = S_hat,
      E        = exp(log_running),
      past     = past_all[seq_len(k - 1L), , drop = FALSE],
      censored = censored[seq_len(n_cens), , drop = FALSE],
      d1_tie   = 0L,
      d2_tie   = 0L,
      k        = k0 + 1L,
      cause    = attr(events, "cause")
    )
    b <- .block_factor(t, Y1, Y2, d1, d2, A1_hat, A2_hat, k0, wfun, base = base)
    if (!b$admissible) admissible <- FALSE

    W[k]   <- b$W
    fac[k] <- b$factor
    log_running <- log_running + log(b$factor)
    ev[k]  <- exp(log_running)
    le[k]  <- log_running

    # Kaplan-Meier: the factor 1 - d / Y of this time.
    if (Y1 > 0L) S1_hat <- S1_hat * (1 - d1 / Y1)
    if (Y2 > 0L) S2_hat <- S2_hat * (1 - d2 / Y2)
    S_hat <- S_hat * (1 - (d1 + d2) / (Y1 + Y2))

    # Nelson-Aalen of the tie-broken sequence: 1 / Y per event with the
    # risk set reduced after each tied event.
    A1_hat <- A1_hat + sum(1 / (Y1 - seq_len(d1) + 1))
    A2_hat <- A2_hat + sum(1 / (Y2 - seq_len(d2) + 1))
    k0     <- k0 + d1 + d2
  }

  list(W = W, factor = fac, e_value = ev, log_e = le, admissible = admissible)
}


# ---------------------------------------------------------------------------
# Internal: test martingale of a vectorised user weight.
#
# The weight function is called once with every field of `state` a vector
# over the lattice points (k1, k2) of all event times, and the recursion runs
# in C++ (node_eprocess_cpp). The fields are those of the R loop without
# `past`, `censored` and `E`; the Nelson-Aalen and Kaplan-Meier estimates
# follow the tie-broken sequence as there.
# ---------------------------------------------------------------------------
.vectorised_eprocess <- function(events, wfun) {
  K  <- nrow(events)
  Y1 <- as.integer(events$Y1)
  Y2 <- as.integer(events$Y2)
  d1 <- as.integer(events$d1)
  d2 <- as.integer(events$d2)
  n_group <- attr(events, "n_group")

  # Lattice points in the layout of node_eprocess_cpp().
  size <- (d1 + 1L) * (d2 + 1L)
  blk  <- rep(seq_len(K), size)
  pos  <- sequence(size) - 1L
  k1   <- pos %/% (d2[blk] + 1L)
  k2   <- pos %% (d2[blk] + 1L)
  used <- !(k1 == d1[blk] & k2 == d2[blk]) & Y1[blk] - k1 > 0L & Y2[blk] - k2 > 0L

  # sum_{i < k} 1 / (Y - i) through harmonic numbers.
  H    <- c(0, cumsum(1 / seq_len(max(Y1, Y2, 1L))))
  harm <- function(Y, k) H[Y + 1L] - H[Y - k + 1L]
  lag  <- function(x, first) c(first, x)[seq_len(K)]
  A1_0 <- lag(cumsum(harm(Y1, d1)), 0)
  A2_0 <- lag(cumsum(harm(Y2, d2)), 0)
  S1_0 <- lag(cumprod(ifelse(Y1 > 0L, 1 - d1 / Y1, 1)), 1)
  S2_0 <- lag(cumprod(ifelse(Y2 > 0L, 1 - d2 / Y2, 1)), 1)
  S_0  <- lag(cumprod(1 - (d1 + d2) / (Y1 + Y2)), 1)
  k0   <- lag(cumsum(d1 + d2), 0L)

  b  <- blk[used]
  j1 <- k1[used]
  j2 <- k2[used]
  y1 <- Y1[b] - j1
  y2 <- Y2[b] - j2
  state <- structure(list(
    t      = events$t[b],
    Y1     = y1,
    Y2     = y2,
    Y      = y1 + y2,
    n1     = n_group[1L],
    n2     = n_group[2L],
    A1_hat = A1_0[b] + harm(Y1[b], j1),
    A2_hat = A2_0[b] + harm(Y2[b], j2),
    S1_hat = S1_0[b] * y1 / Y1[b],
    S2_hat = S2_0[b] * y2 / Y2[b],
    S_hat  = S_0[b] * (y1 + y2) / (Y1[b] + Y2[b]),
    d1_tie = j1,
    d2_tie = j2,
    k      = as.integer(k0[b] + j1 + j2 + 1L),
    cause  = attr(events, "cause")
  ), class = "esurv_vstate")

  n <- length(b)
  W <- numeric(0)
  if (n > 0L) {
    W <- tryCatch(as.numeric(wfun(state)), error = function(e) {
      stop("The vectorised weight function failed on vectors: ", conditionMessage(e),
           " Use vectorised operations such as pmin() and ifelse() instead of min() and if, ",
           "or use vectorised = FALSE.", call. = FALSE)
    })
    if (length(W) == 1L) W <- rep(W, n)
    if (length(W) != n) {
      stop("A vectorised weight function must return one weight per step (", n,
           "), not ", length(W), ". Use vectorised operations such as pmin() and ",
           "ifelse() instead of min() and if.", call. = FALSE)
    }
    if (any(!is.finite(W))) stop("The weight function returned non-finite weights.", call. = FALSE)
    # A few steps evaluated one at a time must give the same weights.
    for (i in unique(round(seq(1, n, length.out = min(n, 5L))))) {
      si <- structure(lapply(unclass(state), function(v) if (length(v) == 1L) v else v[i]),
                      class = "esurv_vstate")
      wi <- as.numeric(wfun(si))
      if (length(wi) != 1L || !isTRUE(all.equal(wi, W[i]))) {
        stop("The weight function gives different weights on vectors than step by step: ",
             "it is not vectorised. Use pmin(), pmax() and ifelse() instead of min(), ",
             "max() and if, or use vectorised = FALSE.", call. = FALSE)
      }
    }
  }

  W_nodes <- numeric(length(blk))
  W_nodes[used] <- W
  r <- node_eprocess_cpp(Y1, Y2, d1, d2, W_nodes)
  list(W = r$W, factor = r$factor, log_e = r$log_e,
       admissible = as.logical(r$admissible))
}


#' @export
`$.esurv_vstate` <- function(x, name) {
  if (name %in% c("past", "censored", "E")) {
    stop(sprintf(paste0("`state$%s` is not available to a vectorised weight function, ",
                        "because it depends on the history step by step. Use ",
                        "weight_function(fun, vectorised = FALSE)."), name), call. = FALSE)
  }
  if (!name %in% names(x)) {
    stop(sprintf("`state` has no field `%s`.", name), call. = FALSE)
  }
  .subset2(x, name)
}
