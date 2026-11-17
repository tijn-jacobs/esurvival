test_that("esurvdiff runs and matches the Doleans-Dade identity by hand", {
  dat <- safe_test_data()

  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                   weight = "logrank")

  expect_s3_class(fit, "esurvdiff")
  expect_named(fit$events,
               c("t", "Y1", "Y2", "d1", "d2", "W", "e_factor", "e_value"))
  expect_true(fit$admissible)
  expect_true(all(fit$events$e_factor >= 0))

  # Running product matches cumulative factor product.
  expect_equal(fit$events$e_value, cumprod(fit$events$e_factor))

  # Logrank weight: 0 <= W <= min(Y1, Y2).
  expect_true(all(fit$events$W >= 0))
  expect_true(all(fit$events$W <= pmin(fit$events$Y1, fit$events$Y2)))
})


test_that("user-supplied weight is accepted and evaluated predictably", {
  dat <- safe_test_data()

  # Constant zero weight: test martingale must stay flat at 1.
  zero_w <- function(state) 0
  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                   weight = zero_w)
  expect_equal(unique(fit$events$e_value), 1)
  expect_false(fit$reject)
})


test_that("av_logrank weight reduces to the constant-1 test martingale at theta = 1", {
  dat <- safe_test_data()

  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                   weight = "av_logrank", theta = 1)
  expect_equal(unique(fit$events$W), 0)
  expect_equal(unique(fit$events$e_value), 1)
})


test_that("input validation catches the obvious mistakes", {
  dat <- safe_test_data()

  expect_error(
    esurvdiff(time ~ arm, data = dat),
    "Surv\\(\\) object"
  )
  expect_error(
    esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
              weight = "not_a_weight"),
    "Unknown built-in weight"
  )
})


test_that("theta is the hazard ratio of group 2 to group 1", {
  dat <- safe_test_data()
  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                   weight = "av_logrank", theta = 0.5)
  ev  <- fit$events
  expect_equal(ev$W, 0.5 * ev$Y1 * ev$Y2 / (ev$Y1 + 0.5 * ev$Y2))

  # Treatment (group 2) has a quarter of the control hazard.
  set.seed(2)
  n   <- 300L
  dat <- data.frame(
    time   = c(rexp(n, 1), rexp(n, 0.25)),
    status = 1L,
    arm    = factor(rep(c("control", "treatment"), each = n))
  )
  for (w in list(list(weight = "av_logrank"),
                 list(weight = "tvp", h = Inf))) {
    fit <- do.call(esurvdiff,
                   c(list(survival::Surv(time, status) ~ arm, data = dat), w))
    expect_lt(fit$events$theta_hat[n], 0.6)
    expect_gt(fit$events$theta_hat[n], 0.1)
  }
  bet <- function(theta) {
    esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
              weight = "av_logrank", theta = theta)$e_final
  }
  expect_gt(bet(0.25), 20)
  expect_lt(bet(4), 1)
})


test_that("the supremum includes E(0) = 1 and the p-value is at most one", {
  # Every event is in group 1 and theta = 2 bets on group 2, so every
  # factor is below one.
  dat <- data.frame(
    time   = 1:8,
    status = rep(c(1L, 0L), each = 4),
    arm    = factor(rep(c("A", "B"), each = 4))
  )
  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                   weight = "av_logrank", theta = 2)
  expect_true(all(fit$events$e_value < 1))
  expect_equal(fit$e_supremum, 1)
  expect_equal(fit$e_supremum_time, 0)
  expect_equal(fit$p_value, 1)
  expect_output(print(fit), "1/sup_t E\\(t\\) = 1$")

  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = safe_test_data(),
                   weight = "logrank")
  expect_equal(fit$e_supremum, max(1, fit$events$e_value))
  expect_equal(fit$p_value, min(1, 1 / max(fit$events$e_value)))
})
