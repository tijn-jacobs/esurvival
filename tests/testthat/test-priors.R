# Tests for the priors of weight_oracle(): discretisation by midpoint
# quantiles or Monte Carlo draws, truncation, grids and joint priors.

test_that("quantile priors sit at the midpoint quantiles", {
  u <- (1:4 - 0.5) / 4
  expect_equal(prior_normal(1, 2, n = 4)$values, qnorm(u, 1, 2))
  expect_equal(prior_normal(1, 2, n = 4)$weights, rep(0.25, 4))
  expect_equal(prior_uniform(2, 6, n = 4)$values, c(2.5, 3.5, 4.5, 5.5))
  expect_equal(prior_loguniform(1, 16, n = 4)$values, 16^u)
  expect_equal(prior_lognormal(0, 0.5, n = 4)$values, qlnorm(u, 0, 0.5))
  expect_equal(prior_beta(5, 5, n = 4)$values, qbeta(u, 5, 5))
  expect_equal(prior_beta(2, 3, min = 1, max = 3, n = 4)$values, 1 + 2 * qbeta(u, 2, 3))
  expect_equal(prior_gamma(2, 3, n = 4)$values, qgamma(u, 2, 3))
  expect_equal(prior_exponential(2, n = 4)$values, qexp(u, 2))
  expect_equal(prior_dist("weibull", shape = 2, scale = 3, n = 4)$values, qweibull(u, 2, 3))
  expect_equal(prior_dist(quantile = function(p) qnorm(p, 5), n = 4)$values, qnorm(u, 5))
})


test_that("truncation restricts the prior", {
  u <- (1:10 - 0.5) / 10
  p <- prior_lognormal(0, 0.5, upper = 1, n = 10)
  expect_equal(p$values, qlnorm(plnorm(1, 0, 0.5) * u, 0, 0.5))
  expect_true(all(p$values <= 1))

  p <- prior_normal(0, 1, lower = -1, upper = 2, n = 10)
  expect_equal(p$values, qnorm(pnorm(-1) + (pnorm(2) - pnorm(-1)) * u))
  expect_match(p$label, "truncated to \\[-1, 2\\]")

  expect_error(prior_dist(quantile = qnorm, upper = 1), "cdf")
  expect_error(prior_beta(2, 2, lower = 2, upper = 3), "no probability")
  expect_error(prior_normal(0, 1, lower = 1, upper = 0), "lower < upper")
})


test_that("Monte Carlo priors are random draws", {
  set.seed(1)
  p <- prior_normal(0, 1, n = 5, method = "mc")
  set.seed(1)
  expect_equal(p$values, qnorm(runif(5)))
  expect_equal(p$weights, rep(0.2, 5))
  expect_match(p$label, "5 Monte Carlo draws")
})


test_that("prior_grid and prior_joint normalise their weights", {
  expect_equal(prior_grid(c(2, 3, 4), weights = c(1, 2, 1))$weights, c(0.25, 0.5, 0.25))
  expect_equal(prior_grid(1:4)$weights, rep(0.25, 4))
  j <- prior_joint(data.frame(a = 1:2, b = 3:4), weights = c(3, 1))
  expect_equal(j$weights, c(0.75, 0.25))
  expect_equal(j$data, data.frame(a = c(1, 2), b = c(3, 4)))

  expect_error(prior_grid(c(1, NA)), "finite")
  expect_error(prior_grid(1:3, weights = c(1, -1, 1)), "nonnegative")
  expect_error(prior_joint(data.frame(a = c("x", "y"))), "numeric")
})


test_that("priors validate their parameters", {
  expect_error(prior_normal(0, -1), "`sd` must be positive")
  expect_error(prior_beta(0, 1), "`shape1` must be positive")
  expect_error(prior_uniform(2, 1), "`min` must be smaller")
  expect_error(prior_loguniform(0, 1), "`min` must be positive")
  expect_error(prior_normal(n = 0), "`n`")
  expect_error(prior_dist("nonexistent_dist"), "No functions")
})


test_that("print shows the prior", {
  expect_output(print(prior_normal(0, 1, n = 5)), "Prior: Normal\\(0, 1\\), 5 quantile points")
  expect_output(print(prior_grid(c(2, 3, 4))), "Prior: grid \\{2, 3, 4\\}")
})
