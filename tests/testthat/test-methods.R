# Tests for the survival-style interface: subset, na.action, alpha after the
# dots, and the summary() and as.data.frame() methods.

test_that("subset and na.action work as in survdiff", {
  dat <- safe_test_data_ties()
  f1 <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat, subset = time < 5,
                  weight = "tvp", h = 2)
  f2 <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat[dat$time < 5, ],
                  weight = "tvp", h = 2)
  expect_equal(f1$events, f2$events)
  expect_equal(f1$n, f2$n)
  expect_null(f1$na.action)

  dat_na <- rbind(dat, data.frame(time = c(NA, 2), status = c(1L, NA),
                                  arm = factor(c("A", "B"))))
  f3 <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat_na, weight = "tvp", h = 2)
  f4 <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = "tvp", h = 2)
  expect_equal(f3$events, f4$events)
  expect_equal(as.integer(f3$na.action), c(15L, 16L))
  expect_error(esurvdiff(survival::Surv(time, status) ~ arm, data = dat_na,
                         na.action = na.fail), "missing")
})


test_that("weight arguments are not matched to alpha", {
  dat <- safe_test_data()
  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = "tvp", h = 2, a = 2)
  expect_equal(fit$alpha, 0.05)
  expect_match(fit$weight_label, "a = 2")
  expect_equal(esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = "logrank",
                         alpha = 0.1)$alpha, 0.1)
})


test_that("summary reports the test martingale and the risk sets at chosen times", {
  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = safe_test_data(), weight = "logrank")
  ev  <- fit$events
  tab <- summary(fit, times = c(20, 0.5, 2, 4.5))$table

  # Event times 1 (B), 2 (A), 4 (A), 5 (B), ...; censored B at 3, A at 6.
  expect_equal(tab$time,     c(0.5, 2, 4.5, 20))
  expect_equal(tab$at_risk1, c(5L, 5L, 3L, 0L))
  expect_equal(tab$at_risk2, c(5L, 4L, 3L, 0L))
  expect_equal(tab$events1,  c(0L, 1L, 2L, 4L))
  expect_equal(tab$events2,  c(0L, 1L, 1L, 4L))
  expect_equal(tab$e_value,  c(1, ev$e_value[c(2, 3, 8)]))
  expect_equal(tab$e_sup,    cummax(c(1, ev$e_value))[c(1, 3, 4, 9)])
  expect_equal(tab$p_value,  1 / tab$e_sup)
})


test_that("summary at the event times agrees with the fit", {
  for (dat in list(safe_test_data(), safe_test_data_ties())) {
    fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = "tvp", h = 2)
    s   <- summary(fit)
    expect_s3_class(s, "summary.esurvdiff")
    expect_equal(s$table$time,     fit$events$t)
    expect_equal(s$table$at_risk1, fit$events$Y1)
    expect_equal(s$table$at_risk2, fit$events$Y2)
    expect_equal(s$table$events1,  cumsum(fit$events$d1))
    expect_equal(s$table$e_value,  fit$events$e_value)
    expect_equal(max(s$table$e_sup), fit$e_supremum)
    expect_equal(any(s$table$reject), fit$reject)
  }
})


test_that("print.summary shows the groups, the table and the decision", {
  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = safe_test_data(), weight = "logrank")
  s   <- summary(fit, times = c(2, 5))
  expect_output(print(s), "Group 1: A \\(n = 5, 4 events\\)")
  expect_output(print(s), "at_risk1")
  expect_output(print(s), "Reject H0 at alpha = 0.05 \\(default; set `alpha` in esurvdiff\\(\\)\\): no")

  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = safe_test_data(), weight = "logrank",
                   alpha = 0.1)
  expect_output(print(summary(fit)), "Reject H0 at alpha = 0.1: no")
})


test_that("as.data.frame returns the events table with the running p-value", {
  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = safe_test_data_ties(),
                   weight = "av_logrank")
  df  <- as.data.frame(fit)
  expect_s3_class(df, "data.frame")
  expect_equal(df[names(fit$events)], fit$events)
  expect_equal(df$e_sup, cummax(pmax(1, fit$events$e_value)))
  expect_equal(df$p_value, 1 / df$e_sup)
  expect_equal(min(df$p_value), fit$p_value)
})


test_that("the default weight is the time-varying prequential (TVP) test", {
  dat <- safe_test_data_ties()
  expect_equal(esurvdiff(survival::Surv(time, status) ~ arm, data = dat, L = 10)$events,
               esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = "tvp", L = 10)$events)
  expect_error(esurvdiff(survival::Surv(time, status) ~ arm, data = dat), "`L`")
  expect_error(esurvdiff(survival::Surv(time, status) ~ arm, data = dat), "logrank")
})
