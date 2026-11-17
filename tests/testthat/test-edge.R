# Edge cases: no events in one group, no events at all, events at time 0, very
# small groups, one group running out, everyone failing at once, and the
# coding of the input.

all_weights <- function() list(
  logrank    = "logrank",
  av_preq    = weight_av_logrank(),
  av_fixed   = weight_av_logrank(0.5),
  tvp_h      = weight_tvp(h = c(1, Inf)),
  tvp_L      = weight_tvp(L = 5),
  tvp_onset  = weight_tvp(h = Inf, t0 = 1, theta_range = c(0, 1)),
  oracle     = weight_oracle(hr_delayed, params = list(t0 = c(0.5, 1), theta = c(0.5, 2))),
  delayed    = weight_delayed(t0 = c(0.5, 1)),
  waning     = weight_waning(L = 3),
  user       = function(s) 0.5 * s$Y1 * s$Y2 / s$Y,
  vectorised = weight_function(function(s) 0.5 * s$Y1 * s$Y2 / s$Y, vectorised = TRUE),
  mixture    = weight_mixture("logrank", weight_tvp(h = 2))
)

# Fit every weight and check that the result is a valid test martingale.
expect_valid_fits <- function(dat) {
  pdf(file = NULL)
  on.exit(dev.off(), add = TRUE)
  fits <- lapply(all_weights(), function(w) {
    esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = w)
  })
  for (fit in fits) {
    ev <- fit$events
    expect_true(all(is.finite(ev$e_value)) && all(ev$e_value > 0))
    expect_true(all(is.finite(ev$W)))
    expect_equal(ev$e_value, cumprod(ev$e_factor), tolerance = 1e-10)
    expect_true(fit$p_value > 0 && fit$p_value <= 1)
    expect_true(fit$admissible)
    expect_s3_class(summary(fit, times = c(0, 1, 10)), "summary.esurvdiff")
    expect_output(print(fit), "test martingale")
    for (tp in c("testmartingale", "km", "na", "hazard_diff", "pvalue")) {
      expect_silent(plot(fit, type = tp))
    }
  }
  invisible(fits)
}


test_that("no events in one group", {
  only_A <- data.frame(time   = c(1, 2, 3, 4, 5, 1.5, 2.5, 3.5, 4.5, 5.5),
                       status = rep(c(1L, 0L), each = 5),
                       arm    = factor(rep(c("A", "B"), each = 5)))
  fits <- expect_valid_fits(only_A)
  expect_equal(sum(fits$logrank$events$d2), 0L)

  only_B <- transform(only_A, arm = factor(rep(c("B", "A"), each = 5)))
  expect_valid_fits(only_B)
})


test_that("no events at all", {
  dat <- data.frame(time = 1:6, status = 0L, arm = factor(rep(c("A", "B"), 3)))
  expect_error(esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = "logrank"),
               "No observed events")
})


test_that("events at time 0", {
  dat <- data.frame(time   = c(0, 0, 1, 2, 3, 0, 1.5, 3, 4, 5),
                    status = c(1L, 1L, 1L, 0L, 1L, 1L, 1L, 1L, 0L, 1L),
                    arm    = factor(rep(c("A", "B"), each = 5)))
  fits <- expect_valid_fits(dat)
  expect_equal(fits$logrank$events$t[1], 0)
  expect_equal(fits$logrank$events$d1[1], 2L)
  expect_equal(fits$logrank$events$d2[1], 1L)

  # The crossing family is 0 or infinite at t = 0, which the error names.
  expect_error(esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                         weight = weight_crossing(L = 5)),
               "events at time 0")
})


test_that("one subject per group", {
  dat <- data.frame(time = c(1, 2), status = 1L, arm = factor(c("A", "B")))
  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = "logrank")
  # t = 1: W = 1 * 1 / 2 and the group-1 factor 1 + W / 1; t = 2: group 1 is empty.
  expect_equal(fit$events$W, c(0.5, 0))
  expect_equal(fit$events$e_value, c(1.5, 1.5))
  expect_valid_fits(dat)
})


test_that("when everyone fails at the same time the factor is one", {
  # With d = Y the numbers of events per group are fixed, so the averaged
  # factor of every weight has conditional mean, hence value, one.
  for (n in c(1, 3, 30)) {
    dat <- data.frame(time = 1, status = 1L, arm = factor(rep(c("A", "B"), c(n, n + 1))))
    for (w in all_weights()) {
      fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = w)
      expect_equal(fit$events$e_factor, 1, tolerance = 1e-10)
    }
  }
})


test_that("after one group runs out the test martingale does not move", {
  dat  <- data.frame(time = c(1, 2, 3, 4, 5, 6), status = 1L,
                     arm  = factor(c("A", "A", "B", "B", "B", "B")))
  fits <- expect_valid_fits(dat)
  for (fit in fits) {
    ev    <- fit$events
    empty <- ev$Y1 == 0L | ev$Y2 == 0L
    expect_equal(ev$W[empty], rep(0, sum(empty)))
    expect_equal(ev$e_factor[empty], rep(1, sum(empty)))
  }
})


test_that("the coding of status and group does not matter", {
  dat <- safe_test_data_ties()
  ref <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = "tvp", h = 2)$events
  fit <- function(d) esurvdiff(survival::Surv(time, status) ~ arm, data = d, weight = "tvp", h = 2)$events

  expect_equal(fit(transform(dat, status = status + 1L)), ref)        # 1 = censored, 2 = event
  expect_equal(fit(transform(dat, status = status == 1L)), ref)       # logical
  expect_equal(fit(transform(dat, arm = as.character(arm))), ref)     # character
  expect_equal(fit(transform(dat, arm = as.integer(arm == "B"))), ref) # 0/1
  expect_equal(fit(transform(dat, arm = factor(arm, levels = c("A", "B", "C")))), ref)  # unused level
})


test_that("invalid designs are rejected", {
  dat <- safe_test_data()
  expect_error(esurvdiff(survival::Surv(time, status) ~ arm, data = transform(dat, arm = "A"),
                         weight = "logrank"), "exactly two")
  expect_error(esurvdiff(survival::Surv(time, status) ~ arm,
                         data = transform(dat, arm = factor(rep(c("A", "B", "C"), length.out = 10))),
                         weight = "logrank"), "exactly two")
  expect_error(esurvdiff(survival::Surv(time - 0.5, time, status) ~ arm, data = dat,
                         weight = "logrank"), "right-censored")
  expect_error(esurvdiff(survival::Surv(time, status) ~ arm + time, data = dat,
                         weight = "logrank"), "single grouping variable")
})
