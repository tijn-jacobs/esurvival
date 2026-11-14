# Tests for the prequential AV-logrank variant: triggered by passing
# theta = NULL or omitting theta entirely.

test_that("both `theta = NULL` and a missing theta trigger prequential", {
  dat <- safe_test_data()

  fit_null    <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                           weight = "av_logrank", theta = NULL)
  fit_missing <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                           weight = "av_logrank")

  expect_equal(fit_null$weight_label, "av_logrank (prequential)")
  expect_equal(fit_missing$weight_label, "av_logrank (prequential)")
  expect_equal(fit_null$events, fit_missing$events)
  expect_true("theta_hat" %in% names(fit_null$events))
})


test_that("fixed-theta path is unchanged when theta is supplied", {
  dat <- safe_test_data()
  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                   weight = "av_logrank", theta = 1.5)
  expect_equal(fit$weight_label, "av_logrank (theta = 1.5)")
  expect_false("theta_hat" %in% names(fit$events))
})


test_that("prequential C++ kernel matches the R reference", {
  for (dat in list(safe_test_data(), safe_test_data_ties())) {
    fit_cpp <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                         weight = "av_logrank", theta = NULL)

    events <- safesurvival:::.build_events(
      times  = dat$time,
      status = as.integer(dat$status),
      g      = as.integer(factor(dat$arm)) - 1L
    )
    ref <- .preq_eprocess_reference(events)

    # Tolerance accommodates the gap between R's Brent (`optimize` default
    # tol ~ 1.2e-4) and the C++ golden section (tol = 1e-6). Both are
    # solving the same concave objective; differences are bounded by the
    # looser of the two stopping criteria.
    expect_equal(fit_cpp$events$theta_hat, ref$theta_hat, tolerance = 1e-3)
    expect_equal(fit_cpp$events$W,         ref$W,         tolerance = 1e-3)
    expect_equal(fit_cpp$events$e_factor,  ref$factor,    tolerance = 1e-3)
    expect_equal(fit_cpp$events$e_value,   ref$e_value,   tolerance = 1e-3)
    expect_equal(fit_cpp$admissible,       ref$admissible)
  }
})


test_that("first theta_hat is determined by the smoothing prior alone", {
  dat <- safe_test_data()

  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                   weight = "av_logrank", theta = NULL)

  # With no past events, theta_hat at event 1 maximises the smoothing
  # prior alone. Compute the expected value via R's `optimize` and check
  # that the C++ golden section lands on it.
  yA0 <- 5L
  yB0 <- 5L
  expected <- .preq_smoothed_mle_tS(integer(0), integer(0),
                                    integer(0), integer(0),
                                    yA0, yB0)

  expect_equal(fit$events$theta_hat[1L], expected, tolerance = 1e-3)
  expect_true(is.finite(fit$events$theta_hat[1L]))
  expect_gt(fit$events$theta_hat[1L], 0)
})
