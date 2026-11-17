# Tests for weight_function(vectorised = TRUE): the weight function is called
# once on vectors over all lattice points and the test martingale runs in C++. It
# must agree with the R loop for every weight that uses only the vector fields.

fit_w <- function(dat, w) {
  esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = w)
}

expect_same_as_loop <- function(dat, fun) {
  fv <- fit_w(dat, weight_function(fun, vectorised = TRUE))
  fl <- fit_w(dat, weight_function(fun))
  expect_equal(fv$events$W,        fl$events$W,        tolerance = 1e-10)
  expect_equal(fv$events$e_factor, fl$events$e_factor, tolerance = 1e-10)
  expect_equal(fv$events$e_value,  fl$events$e_value,  tolerance = 1e-10)
  expect_equal(fv$admissible, fl$admissible)
}


test_that("vectorised weights agree with the R loop, with and without ties", {
  funs <- list(
    logrank = function(s) s$Y1 * s$Y2 / s$Y,
    fh01    = function(s) (1 - s$S_hat) * s$Y1 * s$Y2 / s$Y,
    group   = function(s) (s$S1_hat - s$S2_hat) * s$Y1 * s$Y2 / s$Y,
    na_sign = function(s) tanh(s$A1_hat - s$A2_hat) * s$Y1 * s$Y2 / (s$Y1 + s$Y2),
    delayed = function(s) ifelse(s$t >= 3, 0.5 * s$Y1 * s$Y2 / (s$Y1 + 0.5 * s$Y2), 0),
    fields  = function(s) 0.1 * (s$d1_tie - s$d2_tie + s$k / (s$n1 + s$n2)) * pmin(s$Y1, s$Y2),
    zero    = function(s) 0
  )
  for (dat in list(safe_test_data(), safe_test_data_ties())) {
    for (f in funs) expect_same_as_loop(dat, f)
  }
})


test_that("vectorised weights work in mixtures and flag inadmissible weights", {
  dat <- safe_test_data_ties()
  fv  <- weight_function(function(s) (1 - s$S_hat) * s$Y1 * s$Y2 / s$Y, vectorised = TRUE)
  fl  <- weight_function(function(s) (1 - s$S_hat) * s$Y1 * s$Y2 / s$Y)
  expect_equal(fit_w(dat, weight_mixture(fv, weight_tvp(h = 2)))$events$e_value,
               fit_w(dat, weight_mixture(fl, weight_tvp(h = 2)))$events$e_value,
               tolerance = 1e-10)
  expect_same_as_loop(dat, function(s) 10 * s$Y2)
  expect_false(fit_w(dat, weight_function(function(s) 10 * s$Y2, vectorised = TRUE))$admissible)
})


test_that("functions that are not vectorised or use the history are caught", {
  dat <- safe_test_data_ties()
  not_vec <- weight_function(function(s) 0.5 * min(s$Y1, s$Y2), vectorised = TRUE)
  expect_error(fit_w(dat, not_vec), "not vectorised")

  uses_if <- weight_function(function(s) if (s$t < 3) 0 else s$Y1 * s$Y2 / s$Y, vectorised = TRUE)
  expect_error(fit_w(dat, uses_if), "vectorised")

  uses_past <- weight_function(function(s) nrow(s$past) * 0, vectorised = TRUE)
  expect_error(fit_w(dat, uses_past), "state\\$past")
  expect_error(fit_w(dat, weight_function(function(s) s$E, vectorised = TRUE)), "state\\$E")
  expect_error(fit_w(dat, weight_function(function(s) s$Y3, vectorised = TRUE)), "no field `Y3`")

  wrong_len <- weight_function(function(s) s$Y1[1:2], vectorised = TRUE)
  expect_error(fit_w(dat, wrong_len), "one weight per step")
  expect_error(weight_function(function(s) 0, vectorised = NA), "`vectorised`")
})
