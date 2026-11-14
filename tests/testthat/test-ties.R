# Tied event times: the package processes the events at a tied time in a
# uniformly random order with the risk set reduced after each event, and
# averages the product of the one-event factors over all orders
# (Supplementary Appendix A of the paper). These tests pin down that construction.

test_that("the events table has one row per distinct event time", {
  dat <- safe_test_data_ties()
  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                   weight = "logrank")

  expect_named(fit$events,
               c("t", "Y1", "Y2", "d1", "d2", "W", "e_factor", "e_value"))
  expect_equal(fit$events$t,  c(1, 2, 3, 4, 5))
  expect_equal(fit$events$Y1, c(7L, 5L, 4L, 2L, 2L))
  expect_equal(fit$events$Y2, c(7L, 6L, 4L, 3L, 2L))
  expect_equal(fit$events$d1, c(2L, 1L, 1L, 0L, 1L))
  expect_equal(fit$events$d2, c(1L, 1L, 1L, 1L, 2L))
  expect_equal(fit$events$e_value, cumprod(fit$events$e_factor))
  expect_output(print(fit), "11 at 5 distinct times")
})


test_that("a block with one event per group matches the hand-computed average", {
  # At t = 1: Y1 = 3, Y2 = 4 and one event in each group, log-rank weight
  # W(y1, y2) = y1 y2 / (y1 + y2).
  #   order (1, 2): (1 + W(3,4)/3) (1 - W(2,4)/4) = (11/7) (2/3) = 22/21
  #   order (2, 1): (1 - W(3,4)/4) (1 + W(3,3)/3) = (4/7)  (3/2) = 18/21
  # Average: 20/21.
  dat <- data.frame(
    time   = c(1, 2, 3, 1, 2, 3, 4),
    status = 1L,
    arm    = factor(rep(c("A", "B"), c(3, 4)))
  )
  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                   weight = "logrank")

  expect_equal(fit$events$d1[1L], 1L)
  expect_equal(fit$events$d2[1L], 1L)
  expect_equal(fit$events$e_factor[1L], 20 / 21)
  expect_equal(fit$events$e_value[1L],  20 / 21)
})


test_that("the result does not depend on the row order of the data", {
  dat <- safe_test_data_ties()
  n   <- nrow(dat)
  layouts <- list(
    dat,
    dat[rev(seq_len(n)), ],
    dat[order(dat$arm, decreasing = TRUE), ],
    dat[c(seq(1, n, by = 2), seq(2, n, by = 2)), ]
  )

  for (w in list(list(weight = "logrank"),
                 list(weight = "av_logrank", theta = 2),
                 list(weight = "av_logrank"),
                 list(weight = "drj", h = c(2, Inf)))) {
    fits <- lapply(layouts, function(d) {
      do.call(esurvdiff,
              c(list(survival::Surv(time, status) ~ arm, data = d), w))
    })
    for (f in fits[-1L]) expect_equal(f$events, fits[[1L]]$events)
  }
})


test_that("the averaged factor has null expectation one under the hypergeometric law", {
  # Y1 = 5, Y2 = 7, d = 3: given the risk sets and d, the number of group-1
  # events is hypergeometric under H_0, and the averaged factor must have
  # mean one for every admissible weight.
  weights <- list(.ref_logrank,
                  .ref_oracle(3),
                  .ref_oracle(0.4),
                  .weight_na_sign)
  for (w in weights) {
    vals <- vapply(0:3, function(m) {
      safesurvival:::.block_factor(t = 1, Y1 = 5L, Y2 = 7L,
                                   d1 = m, d2 = 3L - m,
                                   A1 = 0.3, A2 = 0.1, k0 = 4L,
                                   wfun = w)$factor
    }, numeric(1))
    expect_equal(sum(dhyper(0:3, 5, 7, 3) * vals), 1)
  }
})


test_that("both kernels agree with brute-force enumeration over orders", {
  dat <- safe_test_data_ties()
  events <- safesurvival:::.build_events(
    times  = dat$time,
    status = as.integer(dat$status),
    g      = as.integer(factor(dat$arm)) - 1L
  )

  # Fixed-theta AV-logrank weight: C++ kernel against enumeration.
  for (theta in c(0.5, 2)) {
    fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                     weight = "av_logrank", theta = theta)
    wfun_at <- function(y1, y2, a1, a2) (1 - theta) * y1 * y2 / (y1 + theta * y2)
    expected <- .expected_by_enumeration(events, wfun_at)
    expect_equal(fit$events$e_factor, expected)
    expect_equal(fit$events$e_value,  cumprod(expected))
  }

  # Weight on the Nelson-Aalen values: exercises them at lattice points.
  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                   weight = .weight_na_sign)
  wfun_at <- function(y1, y2, a1, a2) {
    .weight_na_sign(list(Y1 = y1, Y2 = y2, A1_hat = a1, A2_hat = a2))
  }
  expected <- .expected_by_enumeration(events, wfun_at)
  expect_equal(fit$events$e_factor, expected)

  # User-supplied weight through the R loop.
  fit_r <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                     weight = function(state) 0.5 * min(state$Y1, state$Y2))
  wfun_at <- function(y1, y2, a1, a2) 0.5 * min(y1, y2)
  expected <- .expected_by_enumeration(events, wfun_at)
  expect_equal(fit_r$events$e_factor, expected)
})


test_that("a block that exhausts one arm leaves the remaining factors at one", {
  # Group A has a single subject who fails at t = 1 together with two
  # subjects of group B. After the group-A event, group A is empty and the
  # remaining tied events contribute factors of one.
  dat <- data.frame(
    time   = c(1, 1, 1, 2),
    status = c(1L, 1L, 1L, 1L),
    arm    = factor(c("A", "B", "B", "B"))
  )
  fit <- esurvdiff(survival::Surv(time, status) ~ arm, data = dat,
                   weight = "logrank")
  events <- safesurvival:::.build_events(dat$time, dat$status,
                                         as.integer(dat$arm) - 1L)
  expected <- .expected_by_enumeration(
    events, function(y1, y2, a1, a2) y1 * y2 / (y1 + y2))

  expect_equal(fit$events$e_factor, expected)
  expect_equal(fit$events$e_factor[2L], 1)   # t = 2: group A already empty
})
