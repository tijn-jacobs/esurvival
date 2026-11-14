# Tests for the onset t0 and the range theta_range of the plug-in weights:
# no bet before t0, estimates from the events from t0 on, clipped estimates.

fit_w <- function(dat, w, ...) {
  esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = w, ...)
}

# The De Roos–Jacobs weight after an onset, written on state$past.
drj_onset_user <- function(h, t0, lo = 0, hi = Inf, a = 0.5) {
  function(s) {
    if (s$t < t0) return(0)
    p  <- s$past[s$past$t >= t0, ]
    dw <- exp(-(s$t - p$t) / h)
    th <- (a + sum(dw * p$d2 * (p$Y1 - p$d1) / (p$Y1 + p$Y2))) /
          (a + sum(dw * p$d1 * (p$Y2 - p$d2) / (p$Y1 + p$Y2)))
    th <- min(max(th, lo), hi)
    (1 - th) * s$Y1 * s$Y2 / (s$Y1 + th * s$Y2)
  }
}


test_that("weight_drj with an onset and a range matches the user-function reference", {
  cases <- list(list(h = Inf, t0 = 3, lo = 0, hi = Inf),
                list(h = 2,   t0 = 2, lo = 0, hi = 1),
                list(h = 3,   t0 = 0, lo = 0.5, hi = 2),
                list(h = Inf, t0 = 4, lo = 0, hi = 1, a = 1))
  for (dat in list(safe_test_data(), safe_test_data_ties())) {
    for (cs in cases) {
      a  <- if (is.null(cs$a)) 0.5 else cs$a
      fc <- fit_w(dat, weight_drj(h = cs$h, a = a, t0 = cs$t0, theta_range = c(cs$lo, cs$hi)))
      fu <- fit_w(dat, drj_onset_user(cs$h, cs$t0, cs$lo, cs$hi, a))
      expect_equal(fc$events$W,       fu$events$W,       tolerance = 1e-10)
      expect_equal(fc$events$e_value, fu$events$e_value, tolerance = 1e-10)
    }
  }
})


test_that("before the onset the plug-in weights do not bet", {
  dat <- safe_test_data_ties()
  for (w in list(weight_drj(h = c(2, Inf), t0 = 3),
                 weight_av_logrank(t0 = 3),
                 weight_av_logrank(theta = 0.5, t0 = 3))) {
    ev     <- fit_w(dat, w)$events
    before <- ev$t < 3
    expect_equal(ev$W[before], rep(0, sum(before)))
    expect_equal(ev$e_factor[before], rep(1, sum(before)))
    if (!is.null(ev$theta_hat)) expect_equal(ev$theta_hat[before], rep(1, sum(before)))
  }
})


test_that("the prequential AV log-rank after an onset uses only the later events", {
  for (dat in list(safe_test_data(), safe_test_data_ties())) {
    t0     <- 3
    fit    <- fit_w(dat, weight_av_logrank(t0 = t0))
    events <- safesurvival:::.build_events(dat$time, as.integer(dat$status),
                                           as.integer(factor(dat$arm)) - 1L)
    after  <- events$t >= t0
    ref    <- .preq_eprocess_reference(events[after, ])
    expect_equal(fit$events$theta_hat[after], ref$theta_hat, tolerance = 1e-3)
    expect_equal(fit$events$e_factor[after],  ref$factor,    tolerance = 1e-3)
    expect_equal(fit$events$e_value[after],   ref$e_value,   tolerance = 1e-3)
  }
})


test_that("theta_range clips the prequential estimate", {
  dat  <- safe_test_data_ties()
  free <- fit_w(dat, weight_av_logrank(t0 = 2))$events
  one  <- fit_w(dat, weight_av_logrank(t0 = 2, theta_range = c(0, 1)))$events
  expect_equal(one$theta_hat, pmin(free$theta_hat, 1))
  ok <- one$Y1 > 0 & one$Y2 > 0
  th <- one$theta_hat[ok]
  expect_equal(one$W[ok], (1 - th) * one$Y1[ok] * one$Y2[ok] / (one$Y1[ok] + th * one$Y2[ok]))
  expect_true(all(one$W >= 0))
})


test_that("a fixed theta with an onset is the delayed-effect oracle", {
  for (dat in list(safe_test_data(), safe_test_data_ties())) {
    fa <- fit_w(dat, weight_av_logrank(theta = 0.5, t0 = 3))
    fo <- fit_w(dat, weight_oracle(hr_delayed, params = list(t0 = 3, theta = 0.5)))
    expect_equal(fa$events$W,       fo$events$W,       tolerance = 1e-12)
    expect_equal(fa$events$e_value, fo$events$e_value, tolerance = 1e-12)
  }
})


test_that("onset and range work through the shortcuts, labels and mixtures", {
  dat <- safe_test_data_ties()
  expect_equal(fit_w(dat, "drj", h = 2, t0 = 2, theta_range = c(0, 1))$events,
               fit_w(dat, weight_drj(h = 2, t0 = 2, theta_range = c(0, 1)))$events)
  expect_equal(fit_w(dat, "av_logrank", t0 = 2)$events,
               fit_w(dat, weight_av_logrank(t0 = 2))$events)

  expect_equal(fit_w(dat, weight_drj(h = 2, t0 = 3, theta_range = c(0, 1)))$weight_label,
               "De Roos\u2013Jacobs (h = 2; t0 = 3; theta in [0, 1])")
  expect_equal(weight_av_logrank(t0 = 2)$label, "av_logrank (prequential; t0 = 2)")
  expect_equal(weight_av_logrank()$label, "av_logrank (prequential)")

  onsets <- c(1, 2, 3)
  ws     <- lapply(onsets, function(s) weight_drj(h = Inf, t0 = s, theta_range = c(0, 1)))
  fm     <- fit_w(dat, weight_mixture(ws))
  singles <- sapply(ws, function(w) fit_w(dat, w)$events$e_value)
  expect_equal(fm$events$e_value, rowMeans(singles), tolerance = 1e-12)
})


test_that("onset and range are validated", {
  expect_error(weight_drj(h = 2, t0 = c(1, 2)), "`t0`")
  expect_error(weight_drj(h = 2, t0 = NA), "`t0`")
  expect_error(weight_drj(h = 2, theta_range = 1), "`theta_range`")
  expect_error(weight_drj(h = 2, theta_range = c(2, 1)), "`theta_range`")
  expect_error(weight_av_logrank(theta_range = c(-1, 1)), "`theta_range`")
  expect_error(weight_av_logrank(theta_range = c(0, 0)), "`theta_range`")
})
