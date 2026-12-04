# Competing risks: tests of equal cause-specific hazards for one cause, for
# several causes and for all causes. The status is a factor whose first level
# is censoring, and `cause` selects the causes.

cr_weights <- function() list(
  logrank    = "logrank",
  av_preq    = weight_av_logrank(),
  av_fixed   = weight_av_logrank(0.5),
  tvp        = weight_tvp(L = 5),
  oracle     = weight_oracle(hr_delayed, params = list(t0 = c(0.5, 1), theta = c(0.5, 2))),
  delayed    = weight_delayed(t0 = c(0.5, 1)),
  user       = function(s) 0.5 * s$Y1 * s$Y2 / s$Y,
  vectorised = weight_function(function(s) 0.5 * s$Y1 * s$Y2 / s$Y, vectorised = TRUE),
  mixture    = weight_mixture("logrank", weight_tvp(h = 2))
)

fit_cr <- function(dat, ...) esurvdiff(survival::Surv(time, event) ~ arm, data = dat, ...)

# Move every subject without an event of cause `first` slightly later, so
# that at a tied time the events of `first` come before everything else.
shift_after <- function(dat, first, eps = 1e-3) {
  dat$time <- dat$time + eps * (dat$event != first)
  dat
}


test_that("one cause gives the test with the other causes censored", {
  for (dat in list(cr_test_data(), cr_test_data_ties())) {
    for (k in c("a", "b")) {
      for (w in cr_weights()) {
        fit <- fit_cr(dat, weight = w, cause = k)
        ref <- esurvdiff(survival::Surv(time, event == k) ~ arm, data = dat, weight = w)
        expect_equal(fit$events[names(ref$events)], ref$events)
        expect_equal(as.character(unique(fit$events$cause)), k)
        expect_equal(fit$p_value, ref$p_value)
        expect_equal(fit$e_final, ref$e_final)
        expect_equal(fit$weight_label, ref$weight_label)
      }
    }
  }
})

test_that("censorings and events of other causes are kept apart", {
  dat <- cr_test_data_ties()
  fit <- fit_cr(dat, weight = "logrank", cause = "a")
  expect_equal(fit$cause, "a")
  expect_equal(fit$causes, c("a", "b"))
  expect_equal(nrow(fit$censored), sum(dat$event == "censored"))
  expect_equal(nrow(fit$competing), sum(dat$event == "b"))
  expect_equal(unique(fit$competing$cause), "b")
  expect_equal(fit$competing$t, sort(dat$time[dat$event == "b"]))

  all_causes <- fit_cr(dat, weight = "logrank")
  expect_equal(nrow(all_causes$competing), 0L)

  binary <- esurvdiff(survival::Surv(time, event == "a") ~ arm, data = dat, weight = "logrank")
  expect_null(binary$cause)
  expect_null(binary$competing)
  expect_null(binary$per_cause)
})

test_that("without ties between causes the test martingale is the product over the causes", {
  dat <- cr_test_data()
  for (w in cr_weights()) {
    fit <- fit_cr(dat, weight = w)
    a   <- fit_cr(dat, weight = w, cause = "a")
    b   <- fit_cr(dat, weight = w, cause = "b")
    expect_equal(fit$cause, c("a", "b"))
    expect_equal(fit$e_final, a$e_final * b$e_final)
    expect_equal(fit$events$e_value, cumprod(fit$events$e_factor))
    expect_equal(unname(fit$per_cause$e_value[nrow(fit$events), ]), c(a$e_final, b$e_final))
    expect_equal(fit$events$e_value, unname(apply(fit$per_cause$e_value, 1L, prod)))

    # The rows of each cause are the rows of the fit of that cause.
    rows <- fit$events[fit$events$cause == "a", ]
    expect_equal(rows$t, a$events$t)
    expect_equal(rows$e_factor, a$events$e_factor)
    expect_equal(rows$W, a$events$W)

    # The order of the causes does not matter.
    rev <- fit_cr(dat, weight = w, cause = c("b", "a"))
    expect_equal(rev$events$e_value, fit$events$e_value)
  }
})

test_that("each cause can have its own weight", {
  dat <- cr_test_data()
  fit <- fit_cr(dat, weight = list(b = weight_av_logrank(2), a = "logrank"))
  a   <- fit_cr(dat, weight = "logrank", cause = "a")
  b   <- fit_cr(dat, weight = weight_av_logrank(2), cause = "b")
  expect_equal(fit$e_final, a$e_final * b$e_final)
  expect_named(fit$weight, c("a", "b"))
  expect_equal(unname(fit$per_cause$weight_label), c(a$weight_label, b$weight_label))
  expect_match(fit$weight_label, "^a: .*; b: ")

  # Arguments of a shortcut weight go to every cause.
  fit <- fit_cr(dat, weight = "av_logrank", theta = 0.5)
  a   <- fit_cr(dat, weight = weight_av_logrank(0.5), cause = "a")
  expect_equal(fit$events$W[fit$events$cause == "a"], a$events$W)
})

test_that("at a tied time the causes are processed in the order of `cause`", {
  dat <- cr_test_data_ties()
  # Weights that do not depend on the time, so that a small shift of the
  # times changes only the order of the events.
  ws <- list("logrank", weight_av_logrank(0.5), weight_av_logrank(),
             function(s) tanh(s$A1_hat - s$A2_hat) * s$Y1 * s$Y2 / s$Y)
  for (w in ws) {
    for (ord in list(c("a", "b"), c("b", "a"))) {
      fit <- fit_cr(dat, weight = w, cause = ord)
      # Reference: the first cause strictly before the second, and the two
      # causes fitted separately.
      shifted <- shift_after(dat, ord[1L])
      first   <- fit_cr(shifted, weight = w, cause = ord[1L])
      second  <- fit_cr(shifted, weight = w, cause = ord[2L])
      expect_equal(fit$e_final, first$e_final * second$e_final)
      expect_equal(fit$events$e_factor[fit$events$cause == ord[1L]], first$events$e_factor)
      expect_equal(fit$events$e_factor[fit$events$cause == ord[2L]], second$events$e_factor)
      expect_equal(fit$events$Y1[fit$events$cause == ord[2L]], second$events$Y1)
      expect_equal(fit$events$Y2[fit$events$cause == ord[2L]], second$events$Y2)
      expect_equal(fit$events$e_value, cumprod(fit$events$e_factor))
    }
  }
  # The order matters at a time with events of both causes.
  expect_false(isTRUE(all.equal(fit_cr(dat, weight = "logrank")$e_final,
                                fit_cr(dat, weight = "logrank", cause = c("b", "a"))$e_final)))
})

test_that("the expectation is one under the null at a time with events of two causes", {
  # Five subjects at risk at time 1, three in arm A and two in arm B. One
  # fails from cause a and one from cause b. Under the global null every
  # ordered pair of subjects is equally likely.
  arm <- factor(c("A", "A", "A", "B", "B"))
  ws  <- list(a = weight_av_logrank(0.4), b = weight_av_logrank(3))
  e   <- numeric(0)
  for (i in 1:5) for (j in setdiff(1:5, i)) {
    st <- rep("censored", 5)
    st[i] <- "a"
    st[j] <- "b"
    dat <- data.frame(time = 1, event = factor(st, levels = c("censored", "a", "b")), arm = arm)
    e <- c(e, fit_cr(dat, weight = ws)$e_final)
  }
  expect_length(e, 20L)
  expect_false(isTRUE(all.equal(e, rep(1, 20))))
  expect_equal(mean(e), 1)

  # Three events of cause a and two of cause b among 4 + 3 subjects.
  arm <- factor(rep(c("A", "B"), c(4, 3)))
  e   <- numeric(0)
  sets_a <- combn(7, 3)
  for (i in seq_len(ncol(sets_a))) {
    rest   <- setdiff(1:7, sets_a[, i])
    sets_b <- combn(rest, 2)
    for (j in seq_len(ncol(sets_b))) {
      st <- rep("censored", 7)
      st[sets_a[, i]] <- "a"
      st[sets_b[, j]] <- "b"
      dat <- data.frame(time = 1, event = factor(st, levels = c("censored", "a", "b")), arm = arm)
      e <- c(e, fit_cr(dat, weight = ws, cause = c("b", "a"))$e_final)
    }
  }
  expect_equal(mean(e), 1)
})

test_that("`cause` takes names, positions and \"all\"", {
  dat <- cr_test_data_ties()
  ref <- fit_cr(dat, weight = "logrank")
  expect_equal(fit_cr(dat, weight = "logrank", cause = "all")$events, ref$events)
  expect_equal(fit_cr(dat, weight = "logrank", cause = c("a", "b"))$events, ref$events)
  expect_equal(fit_cr(dat, weight = "logrank", cause = 1:2)$events, ref$events)
  expect_equal(fit_cr(dat, weight = "logrank", cause = 2)$events,
               fit_cr(dat, weight = "logrank", cause = "b")$events)

  # Other labels and another censoring label give the same test.
  other <- dat
  levels(other$event) <- c("alive", "relapse", "death")
  fit <- fit_cr(other, weight = "logrank")
  expect_equal(fit$events$e_value, ref$events$e_value)
  expect_equal(fit$cause, c("relapse", "death"))

  # A cause without events is left out by default, and an error if named.
  extra <- dat
  extra$event <- factor(extra$event, levels = c("censored", "a", "b", "c"))
  expect_equal(fit_cr(extra, weight = "logrank")$events$e_value, ref$events$e_value)
  expect_error(fit_cr(extra, weight = "logrank", cause = "c"), "No observed events of cause \"c\"")
})

test_that("invalid input is rejected", {
  dat <- cr_test_data()
  expect_error(fit_cr(dat, weight = "logrank", cause = "x"), "Unknown cause: \"x\"")
  expect_error(fit_cr(dat, weight = "logrank", cause = 3), "`cause` must be")
  expect_error(fit_cr(dat, weight = "logrank", cause = TRUE), "`cause` must be")
  expect_error(fit_cr(dat, weight = "logrank", cause = c("a", "a")), "each cause once")
  expect_error(fit_cr(dat, weight = list("logrank", "logrank")), "named by the cause")
  expect_error(fit_cr(dat, weight = list(a = "logrank")), "named by the cause")
  expect_error(fit_cr(dat, weight = list(a = "logrank", b = "logrank"), cause = "a"),
               "named by the cause")

  dat$status <- as.integer(dat$event) - 1L
  expect_error(esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = "logrank"),
               "more than two values")
  expect_error(esurvdiff(survival::Surv(time, status == 1) ~ arm, data = dat,
                         weight = "logrank", cause = "a"),
               "`cause` needs a status with several causes")
  expect_error(esurvdiff(survival::Surv(time, status == 1) ~ arm, data = dat,
                         weight = list(a = "logrank")),
               "needs a status with several causes")

  none <- cr_test_data()
  none$event[] <- "censored"
  expect_error(fit_cr(none, weight = "logrank"), "No observed events")
})

test_that("a user weight sees the cause in `state`", {
  dat  <- cr_test_data()
  seen <- character(0)
  w <- function(s) {
    seen <<- c(seen, s$cause)
    (if (s$cause == "a") 0.5 else -0.5) * s$Y1 * s$Y2 / s$Y
  }
  fit <- fit_cr(dat, weight = w)
  expect_setequal(seen, c("a", "b"))
  a <- fit_cr(dat, weight = function(s) 0.5 * s$Y1 * s$Y2 / s$Y, cause = "a")
  b <- fit_cr(dat, weight = function(s) -0.5 * s$Y1 * s$Y2 / s$Y, cause = "b")
  expect_equal(fit$e_final, a$e_final * b$e_final)

  vec <- weight_function(function(s) ifelse(s$cause == "a", 0.5, -0.5) * s$Y1 * s$Y2 / s$Y,
                         vectorised = TRUE)
  expect_equal(fit_cr(dat, weight = vec)$events$e_value, fit$events$e_value)

  # Without competing risks there is no cause.
  got <- "unset"
  esurvdiff(survival::Surv(time, event == "a") ~ arm, data = dat,
            weight = function(s) { got <<- s$cause; 0 })
  expect_null(got)
})

test_that("print and summary state the null hypothesis and count the events", {
  dat <- cr_test_data_ties()
  fit <- fit_cr(dat, weight = "logrank")
  expect_output(print(fit), "Null hypothesis: equal cause-specific hazards for a, b \\(all causes\\)")
  expect_output(print(fit), "Total events: 13 at 6 distinct times")
  expect_output(print(fit), "Weights:")

  one <- fit_cr(dat, weight = "logrank", cause = "a")
  expect_output(print(one), "Null hypothesis: equal cause-specific hazards for a\n")
  expect_output(print(one), "Not tested:   b \\(6 events\\)")
  expect_output(print(one), "Total events: 7 at 4 distinct times")

  # Numbers at risk: subjects with follow-up time at or after t.
  times <- c(0, 1, 2, 3.5, 5, 6, 7)
  for (f in list(fit, one)) {
    s <- summary(f, times = times)
    expect_equal(s$table$at_risk1,
                 vapply(times, function(t) sum(dat$time[dat$arm == "A"] >= t), 0L))
    expect_equal(s$table$at_risk2,
                 vapply(times, function(t) sum(dat$time[dat$arm == "B"] >= t), 0L))
    expect_output(print(s), "Null hypothesis: equal cause-specific hazards")
  }
  s <- summary(fit, times = times)
  expect_true(all(c("e_a", "e_b") %in% names(s$table)))
  expect_equal(s$table$e_a * s$table$e_b, s$table$e_value)
  expect_equal(s$table$events1 + s$table$events2,
               vapply(times, function(t) sum(dat$time <= t & dat$event != "censored"), 0L))
  expect_false("e_a" %in% names(summary(one)$table))

  df <- as.data.frame(fit)
  expect_true(all(c("cause", "e_sup", "p_value") %in% names(df)))
})

test_that("the plots work with competing risks", {
  pdf(file = NULL)
  on.exit(dev.off(), add = TRUE)
  dat <- cr_test_data_ties()
  fit <- fit_cr(dat, weight = weight_tvp(L = 6), alpha = 0.05)
  one <- fit_cr(dat, weight = weight_delayed(t0 = c(1, 2)), cause = "a")
  for (f in list(fit, one)) {
    for (tp in c("testmartingale", "na", "hazard_diff", "pvalue", "factor", "weight",
                 "theta_hat", "causes")) {
      expect_silent(plot(f, type = tp))
    }
    expect_error(plot(f, type = "km"), "not available with competing risks")
    expect_silent(lines(f))
    expect_silent(lines(f, type = "pvalue"))
  }
  expect_silent(plot(one, type = "components"))
  expect_silent(lines(one, type = "hazard_diff"))
  expect_error(plot(fit, type = "components"), "several causes")
  expect_error(lines(fit, type = "weight"), "several causes")
  expect_silent(plot_testmartingales(global = fit, a = one))

  binary <- esurvdiff(survival::Surv(time, event == "a") ~ arm, data = dat, weight = "logrank")
  expect_error(plot(binary, type = "causes"), "competing risks")
})
