# Tests for weight objects and weight_mixture(): averages of the test martingales of
# arbitrary weights, with the evidence-weighted average weight.

fit_w <- function(dat, w, ...) {
  esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = w, ...)
}

# Prior-weighted average of separate fits, and the evidence-weighted weight.
mixture_reference <- function(fits, prior) {
  E    <- sapply(fits, function(f) f$events$e_value)
  Wc   <- sapply(fits, function(f) f$events$W)
  prev <- rbind(1, E[-nrow(E), , drop = FALSE]) * rep(prior, each = nrow(E))
  list(e_value = drop(E %*% prior), W = rowSums(prev * Wc) / rowSums(prev))
}


test_that("weight objects give the same fits as the shortcut strings", {
  for (dat in list(safe_test_data(), safe_test_data_ties())) {
    expect_equal(fit_w(dat, weight_logrank())$events, fit_w(dat, "logrank")$events)
    expect_equal(fit_w(dat, weight_av_logrank())$events, fit_w(dat, "av_logrank")$events)
    expect_equal(fit_w(dat, weight_av_logrank(0.5))$events,
                 fit_w(dat, "av_logrank", theta = 0.5)$events)
    expect_equal(fit_w(dat, weight_tvp(L = 10))$events, fit_w(dat, "tvp", L = 10)$events)
    expect_equal(fit_w(dat, weight_tvp(h = c(2, Inf), a = 1))$events,
                 fit_w(dat, "tvp", h = c(2, Inf), a = 1)$events)
    expect_equal(fit_w(dat, weight_function(.ref_logrank))$events,
                 fit_w(dat, .ref_logrank)$events)
  }
  fit <- fit_w(safe_test_data(), weight_logrank())
  expect_s3_class(fit$weight, "esurv_weight_logrank")
  expect_equal(fit$weight_label, "logrank")
  expect_equal(fit_w(safe_test_data(), weight_tvp(L = 10))$weight_label,
               fit_w(safe_test_data(), "tvp", L = 10)$weight_label)
  expect_equal(fit_w(safe_test_data(), weight_function(.ref_logrank, "mine"))$weight_label, "mine")
})


test_that("a mixture of arbitrary weights is the prior-weighted average", {
  comps <- list(
    oracle  = weight_oracle(hr_delayed, params = list(t0 = c(2, 4), theta = c(0.5, 2))),
    tvp     = weight_tvp(h = c(2, Inf)),
    logrank = weight_logrank(),
    user    = .weight_na_sign
  )
  prior <- c(0.4, 0.3, 0.2, 0.1)
  for (dat in list(safe_test_data(), safe_test_data_ties())) {
    fm  <- fit_w(dat, weight_mixture(comps, prior = prior))
    ref <- mixture_reference(lapply(comps, fit_w, dat = dat), prior)
    expect_equal(fm$events$e_value, ref$e_value, tolerance = 1e-12)
    expect_equal(fm$events$W, ref$W, tolerance = 1e-12)
    expect_equal(fm$events$e_value, cumprod(fm$events$e_factor), tolerance = 1e-12)
    expect_false("theta_hat" %in% names(fm$events))
    expect_true(fm$admissible)
  }
})


test_that("theta_hat is reported when every component is an oracle-type weight", {
  dat <- safe_test_data_ties()
  fit <- fit_w(dat, weight_mixture(weight_oracle(0.5), weight_tvp(h = 3), weight_av_logrank()))
  expect_true("theta_hat" %in% names(fit$events))
  ev <- fit$events
  ok <- ev$Y1 > 0 & ev$Y2 > 0
  th <- ev$theta_hat[ok]
  expect_equal((1 - th) * ev$Y1[ok] * ev$Y2[ok] / (ev$Y1[ok] + th * ev$Y2[ok]), ev$W[ok])
  expect_true(all(is.na(ev$theta_hat[!ok])))
})


test_that("a component with prior weight zero keeps its own path", {
  dat <- safe_test_data_ties()
  w1  <- weight_av_logrank(0.5)
  w2  <- weight_tvp(h = 2)
  fm  <- fit_w(dat, weight_mixture(w1, w2, prior = c(1, 0)))
  expect_equal(fm$events$e_value, fit_w(dat, w1)$events$e_value, tolerance = 1e-12)
  expect_equal(fm$components$e_value,
               cbind(fit_w(dat, w1)$events$e_value, fit_w(dat, w2)$events$e_value),
               tolerance = 1e-12, ignore_attr = TRUE)
})


test_that("nested mixtures flatten and a single component is the component", {
  dat <- safe_test_data_ties()
  w1  <- weight_oracle(0.5)
  w2  <- weight_tvp(h = 2)
  w3  <- weight_logrank()
  flat   <- fit_w(dat, weight_mixture(w1, w2, w3))
  nested <- fit_w(dat, weight_mixture(weight_mixture(w1, w2), w3, prior = c(2, 1)))
  expect_equal(nested$events$e_value, flat$events$e_value, tolerance = 1e-12)
  expect_equal(nested$events$W, flat$events$W, tolerance = 1e-12)

  one <- fit_w(dat, weight_mixture(weight_tvp(h = c(2, Inf))))
  expect_equal(one$events$e_value, fit_w(dat, weight_tvp(h = c(2, Inf)))$events$e_value,
               tolerance = 1e-12)
})


test_that("weight_mixture accepts strings and functions, and validates", {
  w <- weight_mixture("logrank", av = "av_logrank", .ref_logrank)
  expect_s3_class(w$components[[1]], "esurv_weight_logrank")
  expect_s3_class(w$components[[2]], "esurv_weight_av_logrank")
  expect_s3_class(w$components[[3]], "esurv_weight_function")
  expect_equal(w$component_names, c("", "av", ""))
  expect_equal(w$prior, rep(1 / 3, 3))

  expect_error(weight_mixture("tvp"), "`L`")
  expect_error(weight_mixture(), "at least one")
  expect_error(weight_mixture("logrank", "av_logrank", prior = c(1, -1)), "`prior`")
  expect_error(weight_mixture("logrank", prior = c(1, 2)), "`prior`")
  expect_error(weight_mixture(3), "weight")
})


test_that("print and labels show the components and their prior weights", {
  w <- weight_mixture(oracle = weight_oracle(0.5), "logrank", prior = c(3, 1))
  expect_output(print(w), "Weight: mixture of 2 weights")
  expect_output(print(w), "0.75   oracle: oracle \\(theta = 0.5\\)")
  expect_output(print(w), "0.25   logrank")
  fit <- fit_w(safe_test_data(), w)
  expect_equal(fit$weight_label, "mixture of oracle [0.75] + logrank [0.25]")
  expect_output(print(fit), "mixture of oracle \\[0.75\\] \\+ logrank \\[0.25\\]")
})
