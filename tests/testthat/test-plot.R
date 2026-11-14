# Smoke tests for plot.esurvdiff: every documented `type =` should run on
# the canonical deterministic dataset without erroring. We open a null
# PDF device so the calls don't try to spawn an interactive window.

test_that("plot.esurvdiff dispatches every type without erroring", {
  dat      <- safe_test_data()
  fit      <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                        weight = "logrank")
  fit_preq <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                        weight = "av_logrank", theta = NULL)

  pdf(file = NULL)
  on.exit(dev.off(), add = TRUE)

  for (tp in c("testmartingale", "km", "na", "hazard_diff",
               "pvalue", "factor", "weight")) {
    expect_silent(plot(fit, type = tp))
  }
  expect_silent(plot(fit_preq, type = "theta_hat"))
})


test_that("plot.esurvdiff handles tied event times in every panel", {
  dat <- safe_test_data_ties()
  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                   weight = "logrank")

  pdf(file = NULL)
  on.exit(dev.off(), add = TRUE)

  for (tp in c("testmartingale", "km", "na", "hazard_diff",
               "pvalue", "factor", "weight")) {
    expect_silent(plot(fit, type = tp))
  }
})


test_that("plot.esurvdiff errors when theta_hat is unavailable", {
  dat <- safe_test_data()
  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                   weight = "logrank")

  pdf(file = NULL)
  on.exit(dev.off(), add = TRUE)

  expect_error(plot(fit, type = "theta_hat"), "prequential")
})


test_that("partial matching of `type` works", {
  dat <- safe_test_data()
  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                   weight = "logrank")

  pdf(file = NULL)
  on.exit(dev.off(), add = TRUE)

  expect_silent(plot(fit, type = "testm"))  # testmartingale
  expect_silent(plot(fit, type = "k"))   # km
  expect_silent(plot(fit, type = "n"))   # na
})


test_that("lines() overlays further fits and plot(km) marks censoring times", {
  dat  <- safe_test_data_ties()
  fit1 <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = "drj", h = 2)
  fit2 <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = "logrank")

  pdf(file = NULL)
  on.exit(dev.off(), add = TRUE)

  expect_silent(plot(fit1, ylim = c(0.1, 10)))
  for (tp in c("testmartingale", "pvalue", "weight", "hazard_diff")) {
    expect_silent(lines(fit2, type = tp, col = "steelblue"))
  }
  expect_silent(lines(fit1, type = "theta_hat"))
  expect_error(lines(fit2, type = "theta_hat"), "theta_hat")
  expect_identical(lines(fit2), fit2)

  expect_silent(plot(fit1, type = "km"))
  expect_silent(plot(fit1, type = "km", mark_time = FALSE))
})


test_that("mixtures store their component test martingales for the components panel", {
  dat <- safe_test_data_ties()
  fit_w <- function(w) esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = w)

  w1  <- weight_drj(h = 2)
  w2  <- weight_logrank()
  fm  <- fit_w(weight_mixture(drj = w1, w2, prior = c(3, 1)))
  expect_equal(fm$components$e_value,
               cbind(fit_w(w1)$events$e_value, fit_w(w2)$events$e_value),
               tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(fm$components$labels, c("drj", "logrank"))
  expect_equal(fm$components$prior, c(0.75, 0.25))

  wo <- weight_oracle(hr_delayed, params = list(t0 = c(2, 4), theta = c(0.5, 2)))
  fo <- fit_w(wo)
  singles <- sapply(seq_len(4), function(b) {
    fit_w(weight_oracle(hr_delayed, params = as.list(wo$components[b, ])))$events$e_value
  })
  expect_equal(fo$components$e_value, singles, tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(fo$components$labels[1], "t0 = 2, theta = 0.5")

  big <- fit_w(weight_oracle(hr_delayed, params = list(t0 = 1:3, theta = prior_lognormal(0, 1, n = 100))))
  expect_null(big$components)
  expect_null(fit_w(weight_logrank())$components)

  pdf(file = NULL)
  on.exit(dev.off(), add = TRUE)
  expect_silent(plot(fm, type = "components"))
  expect_silent(plot(fo, type = "components"))
  expect_error(plot(big, type = "components"), "at most 200")
})


test_that("plot_testmartingales() draws several fits with the legend below or inside", {
  dat  <- safe_test_data_ties()
  fit1 <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = "drj", h = 2)
  fit2 <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = "logrank")
  fit3 <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = weight_av_logrank(0.5))

  pdf(file = NULL)
  on.exit(dev.off(), add = TRUE)
  mar <- par("mar")

  expect_silent(plot_testmartingales(a = fit1, b = fit2, c = fit3, d = fit1, e = fit2))
  expect_equal(par("mar"), mar)                     # the margins are restored
  expect_silent(plot_testmartingales(list(fit1, fit2), legend_pos = "topleft"))
  expect_silent(plot_testmartingales(fit1, legend_pos = NULL))
  expect_identical(plot_testmartingales(x = fit1, y = fit2), list(x = fit1, y = fit2))
  expect_error(plot_testmartingales(fit1, "a"), "fits from esurvdiff")

  for (tp in c("km", "na", "factor")) {
    expect_silent(plot(fit1, type = tp))
    expect_silent(plot(fit1, type = tp, legend_pos = "topright"))
    expect_equal(par("mar"), mar)
  }
})


test_that("the threshold is drawn only when alpha is specified", {
  dat <- safe_test_data()
  f0  <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = "logrank")
  f1  <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = "logrank",
                   alpha = 0.1)
  expect_false(f0$alpha_specified)
  expect_true(f1$alpha_specified)

  expect_null(safesurvival:::.plot_alpha(f0, NULL))
  expect_equal(safesurvival:::.plot_alpha(f1, NULL), 0.1)
  expect_equal(safesurvival:::.plot_alpha(f0, 0.01), 0.01)
  expect_equal(safesurvival:::.plot_alpha(f0, NULL, show = TRUE), 0.05)
  expect_null(safesurvival:::.plot_alpha(f1, NULL, show = FALSE))

  pdf(file = NULL)
  on.exit(dev.off(), add = TRUE)
  for (tp in c("testmartingale", "pvalue")) {
    expect_silent(plot(f0, type = tp))
    expect_silent(plot(f1, type = tp))
    expect_silent(plot(f0, type = tp, alpha = 0.05))
  }
  expect_silent(plot_testmartingales(f0, f1))
  expect_silent(plot_testmartingales(f0, alpha = 0.05))
})
