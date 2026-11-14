# The C++ kernel in src/eprocess.cpp must match the R reference loop in
# .compute_eprocess_R() bit-for-bit (up to floating-point reordering). If
# this test fails, the two implementations have drifted and the package is
# unsafe to use.
#
# Test data comes from helper-data.R; no randomness anywhere in the file.

`%||%` <- function(a, b) if (is.null(a)) b else a


# Run esurvdiff with a built-in (C++) weight, then re-run the same input
# through the R reference loop, and compare every column event-by-event.
expect_cpp_matches_R <- function(dat, weight, ...) {
  fit_cpp <- esurvdiff(survival::Surv(time, status) ~ arm,
                       data = dat, weight = weight, ...)

  # Hand-construct the R weight function corresponding to the built-in.
  rfun <- switch(weight,
    "logrank"    = .ref_logrank,
    "av_logrank" = .ref_oracle(list(...)$theta %||% 0.5)
  )

  events <- safesurvival:::.build_events(
    times  = dat$time,
    status = as.integer(dat$status),
    g      = as.integer(factor(dat$arm)) - 1L
  )
  ref <- safesurvival:::.compute_eprocess_R(events, rfun)

  expect_equal(fit_cpp$events$W,        ref$W,       tolerance = 1e-12)
  expect_equal(fit_cpp$events$e_factor, ref$factor,  tolerance = 1e-12)
  expect_equal(fit_cpp$events$e_value,  ref$e_value, tolerance = 1e-12)
  expect_equal(fit_cpp$admissible,      ref$admissible)
}


test_that("C++ kernel matches R loop for every built-in weight", {
  # Both the untied and the tied fixture: the tied one exercises the
  # lattice recursion in both kernels.
  for (dat in list(safe_test_data(), safe_test_data_ties())) {
    expect_cpp_matches_R(dat, "logrank")
    for (th in c(0.25, 0.5, 0.8, 1.5, 3)) {
      expect_cpp_matches_R(dat, "av_logrank", theta = th)
    }
  }
})


test_that("the C++ kernel rejects unknown weight kinds", {
  expect_error(
    safesurvival:::compute_eprocess_cpp(1, 1L, 1L, 1L, 0L, 2L, list()),
    "unknown weight kind"
  )
})
