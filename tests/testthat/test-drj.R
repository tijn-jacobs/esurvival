# Tests for the De Roos–Jacobs weight: time-varying prequential estimate of the
# hazard ratio with window width h and shrinkage constant 1/2, one test martingale
# per width and their average over the default or a user-given grid.

fit_drj <- function(dat, ...) {
  esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
            weight = "drj", ...)
}

build_events <- function(dat) {
  safesurvival:::.build_events(
    times  = dat$time,
    status = as.integer(dat$status),
    g      = as.integer(factor(dat$arm)) - 1L
  )
}


test_that("drj requires L or h and validates them", {
  dat <- safe_test_data()
  expect_error(fit_drj(dat), "`L`")
  expect_error(fit_drj(dat, L = -1), "`L`")
  expect_error(fit_drj(dat, L = c(1, 2)), "`L`")
  expect_error(fit_drj(dat, h = -1), "positive")
  expect_error(fit_drj(dat, h = c(2, NA)), "positive")
  expect_error(fit_drj(dat, h = "a"), "positive")

  fit <- fit_drj(dat, h = 2)
  expect_equal(fit$alpha, 0.05)
  expect_equal(fit$weight_label, "De Roos\u2013Jacobs (h = 2)")
  expect_equal(fit_drj(dat, h = 1 / 12)$weight_label, "De Roos\u2013Jacobs (h = 0.08333)")
})


test_that("first estimates on the untied fixture match the hand computation", {
  # Events at t = 1 (arm B, Y1 = Y2 = 5) and t = 2 (arm A, Y1 = 5, Y2 = 4).
  # With a = 0.5 and h = Inf the estimate of alpha_2 / alpha_1 is 1, then
  # (0.5 + 5/10) / 0.5 = 2, then (0.5 + 1/2) / (0.5 + 4/9) = 18/17.
  dat <- safe_test_data()
  fit <- fit_drj(dat, h = Inf)

  expect_equal(fit$weight_label, "De Roos\u2013Jacobs (h = Inf)")
  expect_true("theta_hat" %in% names(fit$events))
  expect_equal(fit$events$theta_hat[1:3], c(1, 2, 18 / 17))

  # Event 2 is in arm A with theta = 2: W = (1 - 2) * 20 / (5 + 8) and the
  # factor 1 + W / Y1 = 9 / 13 equals p_W / p_0 = (5/13) / (5/9).
  expect_equal(fit$events$W[1], 0)
  expect_equal(fit$events$e_factor[1], 1)
  expect_equal(fit$events$W[2], -20 / 13)
  expect_equal(fit$events$e_factor[2], 9 / 13)
  expect_equal(fit$events$e_value, cumprod(fit$events$e_factor))
  expect_true(fit$admissible)
})


test_that("drj C++ kernel matches the R reference", {
  for (dat in list(safe_test_data(), safe_test_data_ties())) {
    events <- build_events(dat)
    for (h in list(Inf, 3, c(2, 5, Inf))) {
      fit <- fit_drj(dat, h = h)
      ref <- .drj_reference(events, h, a = 0.5)
      expect_equal(fit$events$W,         ref$W,         tolerance = 1e-10)
      expect_equal(fit$events$e_factor,  ref$factor,    tolerance = 1e-10)
      expect_equal(fit$events$e_value,   ref$e_value,   tolerance = 1e-10)
      expect_equal(fit$events$theta_hat, ref$theta_hat, tolerance = 1e-10)
      expect_true(fit$admissible)
    }
  }
})


test_that("the mixture over widths is the average of the single-width test martingales", {
  for (dat in list(safe_test_data(), safe_test_data_ties())) {
    h_grid  <- c(2, 5, Inf)
    fit_mix <- fit_drj(dat, h = h_grid)
    singles <- sapply(h_grid, function(h) fit_drj(dat, h = h)$events$e_value)
    expect_equal(fit_mix$events$e_value, rowMeans(singles), tolerance = 1e-12)
    expect_equal(fit_mix$weight_label, "De Roos\u2013Jacobs (mixture over h = 2, 5, Inf)")
  }
})


test_that("the estimate at an event uses only the events before it", {
  # Censoring every subject with time > 6 leaves the risk sets at earlier
  # times unchanged, so every quantity at t < 6 must be identical.
  dat  <- safe_test_data()
  dat2 <- dat
  dat2$status[dat2$time > 6] <- 0L

  for (h in list(Inf, 3, c(2, 5, Inf))) {
    fit  <- fit_drj(dat,  h = h)
    fit2 <- fit_drj(dat2, h = h)
    keep <- fit$events$t < 6
    expect_equal(fit$events$theta_hat[keep], fit2$events$theta_hat)
    expect_equal(fit$events$W[keep],         fit2$events$W)
    expect_equal(fit$events$e_value[keep],   fit2$events$e_value)
  }
})


test_that("h = Inf tracks the prequential av_logrank estimate", {
  set.seed(1)
  n   <- 150L
  dat <- data.frame(
    time   = c(rexp(n, 1), rexp(n, 1)),
    status = 1L,
    arm    = factor(rep(c("A", "B"), each = n))
  )
  fit_inf <- fit_drj(dat, h = Inf)
  fit_cox <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                       weight = "av_logrank")
  # last event with both arms at risk (drj reports NA afterwards)
  K <- max(which(fit_inf$events$Y1 > 0L & fit_inf$events$Y2 > 0L))
  expect_lt(abs(log(fit_inf$events$theta_hat[K]) - log(fit_cox$events$theta_hat[K])), 0.2)
})


test_that("plot type theta_hat works for drj fits", {
  dat <- safe_test_data()
  fit <- fit_drj(dat, h = c(2, 5, Inf))

  pdf(file = NULL)
  on.exit(dev.off(), add = TRUE)

  expect_silent(plot(fit, type = "theta_hat"))
  expect_silent(plot(fit, type = "weight"))
  expect_silent(plot(fit))
})


test_that("drj_widths gives the grid of the paper", {
  expect_equal(drj_widths(L = 5, n = 1000), 5 * c(1 / 10, 1 / 12, 1 / 6, 1 / 3, Inf))
  expect_error(drj_widths(L = 0, n = 10), "`L`")
  expect_error(drj_widths(L = Inf, n = 10), "`L`")
  expect_error(drj_widths(L = 5, n = 0), "`n`")
})


test_that("drj defaults to the mixture over drj_widths(L, n) and h overrides it", {
  for (dat in list(safe_test_data(), safe_test_data_ties())) {
    n       <- nrow(dat)
    fit_def <- fit_drj(dat, L = 10)
    fit_h   <- fit_drj(dat, h = drj_widths(10, n))
    expect_equal(fit_def$events, fit_h$events)
    expect_equal(fit_def$weight_label, fit_h$weight_label)
    expect_match(fit_def$weight_label, "mixture over h = .*, 0.8333, 1.667, 3.333, Inf")

    fit_own <- fit_drj(dat, L = 10, h = c(2, 5))
    expect_equal(fit_own$events, fit_drj(dat, h = c(2, 5))$events)
  }
})


test_that("the shrinkage constant a can be set", {
  for (dat in list(safe_test_data(), safe_test_data_ties())) {
    events <- build_events(dat)
    for (a in c(0.1, 2)) {
      fit <- fit_drj(dat, h = c(2, Inf), a = a)
      ref <- .drj_reference(events, c(2, Inf), a = a)
      expect_equal(fit$events$W,         ref$W,         tolerance = 1e-10)
      expect_equal(fit$events$e_value,   ref$e_value,   tolerance = 1e-10)
      expect_equal(fit$events$theta_hat, ref$theta_hat, tolerance = 1e-10)
    }
  }
  expect_equal(fit_drj(safe_test_data(), h = 2, a = 1)$weight_label,
               "De Roos\u2013Jacobs (h = 2; a = 1)")
  expect_error(fit_drj(safe_test_data(), h = 2, a = 0), "`a`")
  expect_error(weight_drj(h = 2, a = c(1, 2)), "`a`")
})
