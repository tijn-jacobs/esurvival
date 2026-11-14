# Tests for the ready-made settings: weight_ph(), weight_delayed(),
# weight_waning() and weight_crossing(), with the De Roos–Jacobs plug-in as the
# default for the effect size.

fit_w <- function(dat, w) {
  esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = w)
}

expect_same_fit <- function(dat, w1, w2) {
  f1 <- fit_w(dat, w1)
  f2 <- fit_w(dat, w2)
  expect_equal(f1$events$e_value, f2$events$e_value, tolerance = 1e-12)
  expect_equal(f1$events$W,       f2$events$W,       tolerance = 1e-12)
}

fixtures <- list(safe_test_data(), safe_test_data_ties())


test_that("weight_ph handles the effect size in four ways", {
  pr <- prior_lognormal(0, 0.5, n = 5)
  for (dat in fixtures) {
    expect_same_fit(dat, weight_ph(), weight_drj(h = Inf))
    expect_same_fit(dat, weight_ph(theta_range = c(0, 1)), weight_drj(h = Inf, theta_range = c(0, 1)))
    expect_same_fit(dat, weight_ph("cox"), weight_av_logrank())
    expect_same_fit(dat, weight_ph(0.5), weight_av_logrank(0.5))
    expect_same_fit(dat, weight_ph(pr), weight_oracle(hr_ph, params = list(theta = pr)))
  }
})


test_that("weight_delayed mixes the plug-in over the onsets", {
  onsets <- c(1, 2, 3)
  drj_at <- function(s, ...) weight_drj(h = Inf, t0 = s, ...)
  for (dat in fixtures) {
    expect_same_fit(dat, weight_delayed(onsets), weight_mixture(lapply(onsets, drj_at)))
    expect_same_fit(dat, weight_delayed(2), drj_at(2))
    expect_same_fit(dat, weight_delayed(onsets, theta_range = c(0, 1)),
                    weight_mixture(lapply(onsets, drj_at, theta_range = c(0, 1))))
    expect_same_fit(dat, weight_delayed(prior_grid(onsets, c(1, 2, 1))),
                    weight_mixture(lapply(onsets, drj_at), prior = c(1, 2, 1)))
    expect_same_fit(dat, weight_delayed(onsets, "cox"),
                    weight_mixture(lapply(onsets, function(s) weight_av_logrank(t0 = s))))
    expect_same_fit(dat, weight_delayed(onsets, theta = prior_beta(5, 5, n = 5)),
                    weight_oracle(hr_delayed, params = list(t0 = onsets,
                                                            theta = prior_beta(5, 5, n = 5))))
    expect_same_fit(dat, weight_delayed(onsets, theta = 0.5),
                    weight_oracle(hr_delayed, params = list(t0 = onsets, theta = 0.5)))
  }
  expect_match(weight_delayed(onsets)$label, "delayed effect: De Roos\u2013Jacobs after 3 onsets")
  fit <- fit_w(safe_test_data(), weight_delayed(onsets))
  expect_equal(fit$weight_label, "delayed effect: De Roos\u2013Jacobs after 3 onsets in [1, 3]")
})


test_that("the waning plug-in learns the full effect before t1", {
  waning_user <- function(t1, t2, h = Inf, a = 0.5, lo = 0, hi = Inf) {
    function(s) {
      om <- if (t2 > t1) min(1, max(0, (t2 - s$t) / (t2 - t1))) else as.numeric(s$t < t1)
      if (om == 0) return(0)
      p  <- s$past[s$past$t < t1, ]
      dw <- exp(-(s$t - p$t) / h)
      th <- (a + sum(dw * p$d2 * (p$Y1 - p$d1) / (p$Y1 + p$Y2))) /
            (a + sum(dw * p$d1 * (p$Y2 - p$d2) / (p$Y1 + p$Y2)))
      th <- min(max(th, lo), hi)^om
      (1 - th) * s$Y1 * s$Y2 / (s$Y1 + th * s$Y2)
    }
  }
  cases <- list(list(t1 = 2, t2 = 4, h = Inf), list(t1 = 3, t2 = 3, h = Inf),
                list(t1 = 3, t2 = 5, h = 2, hi = 1))
  for (dat in fixtures) {
    for (cs in cases) {
      hi <- if (is.null(cs$hi)) Inf else cs$hi
      w  <- weight_waning(window = data.frame(t1 = cs$t1, t2 = cs$t2), h = cs$h,
                          theta_range = c(0, hi))
      fc <- fit_w(dat, w)
      fu <- fit_w(dat, waning_user(cs$t1, cs$t2, cs$h, hi = hi))
      expect_equal(fc$events$W,       fu$events$W,       tolerance = 1e-10)
      expect_equal(fc$events$e_value, fu$events$e_value, tolerance = 1e-10)
    }
    # A waning period that starts at 0 has no events to learn from: no bets.
    f0 <- fit_w(dat, weight_waning(window = data.frame(t1 = 0, t2 = 4)))
    expect_equal(unique(f0$events$e_value), 1)
  }
  expect_match(fit_w(safe_test_data(), weight_waning(window = data.frame(t1 = 2, t2 = 4)))$weight_label,
               "waning t1 = 2, t2 = 4")
})


test_that("weight_waning uses the 65 waning periods of the paper by default", {
  w <- weight_waning(L = 5)
  expect_s3_class(w, "esurv_weight_mixture")
  expect_length(w$components, 65L)
  expect_match(w$label, "65 waning periods")

  wp <- weight_waning(L = 5, theta = prior_lognormal(0, 0.5, n = 4))
  expect_s3_class(wp, "esurv_weight_oracle")
  expect_equal(nrow(wp$components), 65L * 4L)
  expect_named(wp$components, c("t1", "t2", "theta"))

  dat <- safe_test_data_ties()
  win <- data.frame(t1 = c(2, 3), t2 = c(4, 3))
  fm  <- fit_w(dat, weight_waning(window = win))
  singles <- sapply(seq_len(2), function(i) fit_w(dat, weight_waning(window = win[i, ]))$events$e_value)
  expect_equal(fm$events$e_value, rowMeans(singles), tolerance = 1e-12)
  expect_same_fit(dat, weight_waning(window = win, theta = prior_lognormal(0, 0.5, n = 3)),
                  weight_oracle(hr_waning, params = list(window = prior_joint(win),
                                                         theta = prior_lognormal(0, 0.5, n = 3))))
})


test_that("weight_crossing uses the grid of the paper by default", {
  w <- weight_crossing(L = 1)
  expect_equal(nrow(w$components), 10L * 17L)
  expect_equal(sort(unique(w$components$t_star)), seq(0.05, 0.95, by = 0.1))
  for (dat in fixtures) {
    expect_same_fit(dat, weight_crossing(L = 10),
                    weight_oracle(hr_crossing, params = list(t_star = 10 * seq(0.05, 0.95, 0.1),
                                                             gamma = seq(-2, 2, 0.25))))
  }
})


test_that("the settings validate their input", {
  expect_error(weight_delayed(), "`t0`")
  expect_error(weight_delayed(t0 = "a"), "`t0`")
  expect_error(weight_ph("abc"), "`theta`")
  expect_error(weight_ph(-1), "`theta`")
  expect_error(weight_waning(), "`L`")
  expect_error(weight_waning(L = 5, theta = "cox"), "not available")
  expect_error(weight_waning(window = data.frame(t1 = 3, t2 = 2)), "t1 <= t2")
  expect_error(weight_waning(window = data.frame(a = 1, b = 2)), "t1 and t2")
  expect_error(weight_crossing(), "`L`")
})
