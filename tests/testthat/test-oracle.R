# Tests for weight_oracle(): the oracle weight at a known hazard ratio theta(t)
# and mixtures over the parameters of theta(t), computed in C++.

fit_w <- function(dat, w) {
  esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = w)
}

oracle_fun <- function(hr) {
  function(s) {
    th <- hr(s$t)
    (1 - th) * s$Y1 * s$Y2 / (s$Y1 + th * s$Y2)
  }
}


test_that("a constant oracle weight equals the AV log-rank weight", {
  for (dat in list(safe_test_data(), safe_test_data_ties())) {
    for (th in c(0.4, 2)) {
      fo <- fit_w(dat, weight_oracle(th))
      fa <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                      weight = "av_logrank", theta = th)
      expect_equal(fo$events$W,        fa$events$W,        tolerance = 1e-12)
      expect_equal(fo$events$e_factor, fa$events$e_factor, tolerance = 1e-12)
      expect_equal(fo$events$e_value,  fa$events$e_value,  tolerance = 1e-12)
      ok <- fo$events$Y1 > 0 & fo$events$Y2 > 0
      expect_equal(fo$events$theta_hat[ok], rep(th, sum(ok)))
      expect_true(all(is.na(fo$events$theta_hat[!ok])))
      expect_equal(fo$weight_label, sprintf("oracle (theta = %s)", format(th)))
      expect_true(fo$admissible)
    }
  }
})


test_that("a hazard ratio of one gives the trivial test martingale", {
  fit <- fit_w(safe_test_data_ties(), weight_oracle(1))
  expect_equal(unique(fit$events$W), 0)
  expect_equal(unique(fit$events$e_value), 1)
  expect_equal(fit$p_value, 1)
})


test_that("time-varying oracle weights match the R reference loop", {
  cases <- list(
    list(w = weight_oracle(hr_delayed, params = list(t0 = 3, theta = 0.5)),
         hr = function(t) hr_delayed(t, 3, 0.5)),
    list(w = weight_oracle(hr_crossing, params = list(t_star = 4, gamma = 1)),
         hr = function(t) hr_crossing(t, 4, 1)),
    list(w = weight_oracle(hr_waning, params = list(t1 = 1, t2 = 4, theta = 0.3)),
         hr = function(t) hr_waning(t, 1, 4, 0.3)),
    list(w = weight_oracle(function(t) exp(sin(t))), hr = function(t) exp(sin(t)))
  )
  for (dat in list(safe_test_data(), safe_test_data_ties())) {
    for (cs in cases) {
      fo <- fit_w(dat, cs$w)
      fr <- fit_w(dat, oracle_fun(cs$hr))
      expect_equal(fo$events$W,        fr$events$W,        tolerance = 1e-12)
      expect_equal(fo$events$e_factor, fr$events$e_factor, tolerance = 1e-12)
      expect_equal(fo$events$e_value,  fr$events$e_value,  tolerance = 1e-12)
    }
  }
  expect_equal(cases[[1]]$w$label, "oracle, hr_delayed(t0 = 3, theta = 0.5)")
  expect_equal(cases[[4]]$w$label, "oracle, user hazard ratio")
})


test_that("a mixture is the prior-weighted average of its components", {
  w <- weight_oracle(hr_delayed,
                     params = list(t0 = prior_grid(c(2, 4), c(1, 3)), theta = c(0.5, 2)))
  expect_equal(nrow(w$components), 4L)
  expect_equal(w$components$t0,    c(2, 4, 2, 4))
  expect_equal(w$components$theta, c(0.5, 0.5, 2, 2))
  expect_equal(w$weights, c(1, 3, 1, 3) / 8)
  expect_match(w$label, "mixture over 4 components")

  for (dat in list(safe_test_data(), safe_test_data_ties())) {
    fm   <- fit_w(dat, w)
    fits <- lapply(seq_len(4), function(b) {
      fit_w(dat, weight_oracle(hr_delayed, params = as.list(w$components[b, ])))
    })
    E  <- sapply(fits, function(f) f$events$e_value)
    Ws <- sapply(fits, function(f) f$events$W)
    expect_equal(fm$events$e_value, drop(E %*% w$weights), tolerance = 1e-12)

    # W is the evidence-weighted average of the component weights at t-.
    prev <- rbind(1, E[-nrow(E), , drop = FALSE])
    pw   <- prev * rep(w$weights, each = nrow(prev))
    expect_equal(fm$events$W, rowSums(pw * Ws) / rowSums(pw), tolerance = 1e-12)
  }
})


test_that("chunks of components give the same result", {
  dat <- safe_test_data_ties()
  w   <- weight_oracle(hr_delayed,
                       params = list(t0 = c(1, 2, 3), theta = prior_lognormal(0, 1, n = 7)))
  f1  <- fit_w(dat, w)

  old <- options(safesurvival.chunk_size = 1)   # one component per chunk
  on.exit(options(old), add = TRUE)
  f2 <- fit_w(dat, w)
  options(safesurvival.chunk_size = 12)         # two components per chunk, uneven last chunk
  f3 <- fit_w(dat, w)

  expect_equal(f2$events, f1$events, tolerance = 1e-12)
  expect_equal(f3$events, f1$events, tolerance = 1e-12)
})


test_that("joint priors combine with marginal priors", {
  g <- expand.grid(t1 = c(0, 2), t2 = c(2, 4))
  w <- weight_oracle(hr_waning,
                     params = list(window = prior_joint(g),
                                   theta = prior_lognormal(0, 0.5, n = 3)))
  expect_equal(nrow(w$components), 12L)
  expect_named(w$components, c("t1", "t2", "theta"))
  expect_equal(sum(w$weights), 1)
  expect_equal(w$components$theta, rep(qlnorm((1:3 - 0.5) / 3, 0, 0.5), each = 4))
  expect_equal(w$components$t1, rep(g$t1, 3))

  w2 <- weight_oracle(hr_delayed, params = data.frame(t0 = c(1, 2), theta = c(0.5, 0.7)))
  expect_equal(nrow(w2$components), 2L)
  expect_equal(w2$weights, c(0.5, 0.5))

  fit <- fit_w(safe_test_data_ties(), w)
  expect_true(all(is.finite(fit$events$e_value)))
  expect_true(fit$admissible)
})


test_that("weight_oracle validates its input", {
  expect_error(weight_oracle(-1), "positive")
  expect_error(weight_oracle(0.5, params = list(a = 1)), "only used")
  expect_error(weight_oracle("a"), "number or a function")
  expect_error(weight_oracle(hr_delayed, params = list(t0 = 1)), "misses the argument `theta`")
  expect_error(weight_oracle(hr_delayed, params = list(t0 = 1, theta = 1, k = 2)),
               "no argument `k`")
  expect_error(weight_oracle(hr_delayed, params = list(t = 1, t0 = 1, theta = 1)),
               "time argument")
  expect_error(weight_oracle(hr_delayed, params = list(1, 2)), "needs a name")
  expect_error(weight_oracle(hr_delayed, params = list(t0 = "a", theta = 1)),
               "number, a numeric vector or a prior")
  expect_error(weight_oracle(hr_delayed, params = prior_beta(2, 2)), "named list")

  dat <- safe_test_data()
  expect_error(fit_w(dat, weight_oracle(function(t) -t)), "positive, finite")
  expect_error(fit_w(dat, weight_oracle(function(t) c(1, 2))), "vectorised")
  expect_error(fit_w(dat, weight_oracle(hr_delayed, params = list(t0 = 1, theta = c(0, 1)))),
               "positive, finite")
})


test_that("print shows the weight and its priors", {
  w <- weight_oracle(hr_delayed,
                     params = list(t0 = c(2, 3, 4), theta = prior_beta(5, 5, n = 10)))
  expect_output(print(w), "mixture over 30 components")
  expect_output(print(w), "t0     grid \\{2, 3, 4\\}")
  expect_output(print(w), "theta  Beta\\(5, 5\\), 10 quantile points")
  expect_output(print(weight_oracle(0.5)), "oracle \\(theta = 0.5\\)")

  fit <- fit_w(safe_test_data(), w)
  expect_output(print(fit), "mixture over 30 components")
  pdf(file = NULL)
  on.exit(dev.off(), add = TRUE)
  expect_silent(plot(fit, type = "theta_hat"))
})


test_that("hazard-ratio families", {
  expect_equal(hr_delayed(c(1, 2, 3), t0 = 2, theta = 0.5), c(1, 0.5, 0.5))
  expect_equal(hr_crossing(c(0.2, 0.4, 0.8), t_star = 0.4, gamma = 1), c(2, 1, 0.5))
  expect_equal(hr_waning(c(0, 0.25, 0.5, 1), t1 = 0, t2 = 0.5, theta = 0.3),
               c(0.3, sqrt(0.3), 1, 1))
  expect_equal(hr_waning(c(0.1, 0.2, 0.3), t1 = 0.2, t2 = 0.2, theta = 0.4), c(0.4, 1, 1))
  expect_equal(hr_waning(c(0.1, 0.3), t1 = c(0.2, 0), t2 = c(0.2, 0.5), theta = 0.4),
               c(0.4, 0.4^0.4))
  expect_equal(hr_ph(c(1, 2, 3), theta = 0.5), rep(0.5, 3))
  expect_equal(hr_loglinear(c(0, 1, 2), beta0 = 0.1, beta1 = -0.5), exp(0.1 - 0.5 * (0:2)))

  hr3 <- hr_piecewise(3)
  expect_named(formals(hr3), c("t", "cut1", "cut2", "theta1", "theta2", "theta3"))
  expect_equal(hr3(c(0.5, 1, 1.5, 3, 4), cut1 = 1, cut2 = 3,
                   theta1 = 1, theta2 = 0.5, theta3 = 0.75),
               c(1, 0.5, 0.5, 0.75, 0.75))
  expect_equal(hr3(c(0.5, 2), cut1 = c(1, 3), cut2 = 5, theta1 = 1, theta2 = 0.5, theta3 = 2),
               c(1, 1))
  expect_error(hr_piecewise(1), "`k`")
})


test_that("oracle weights with the new families match the R reference loop", {
  hr3 <- hr_piecewise(3)
  cases <- list(
    list(w  = weight_oracle(hr_loglinear, params = list(beta0 = -0.5, beta1 = 0.2)),
         hr = function(t) hr_loglinear(t, -0.5, 0.2)),
    list(w  = weight_oracle(hr3, params = list(cut1 = 2, cut2 = 4, theta1 = 1,
                                               theta2 = 0.5, theta3 = 0.8)),
         hr = function(t) hr3(t, 2, 4, 1, 0.5, 0.8))
  )
  for (dat in list(safe_test_data(), safe_test_data_ties())) {
    for (cs in cases) {
      fo <- fit_w(dat, cs$w)
      fr <- fit_w(dat, oracle_fun(cs$hr))
      expect_equal(fo$events$e_value, fr$events$e_value, tolerance = 1e-12)
    }
  }
  w <- weight_oracle(hr3, params = list(cut1 = c(1, 2), cut2 = 4, theta1 = 1,
                                        theta2 = prior_lognormal(0, 0.5, n = 3), theta3 = 1))
  expect_equal(nrow(w$components), 6L)
  expect_match(w$label, "hr_piecewise\\(3\\) \\(mixture over 6 components\\)")
})
