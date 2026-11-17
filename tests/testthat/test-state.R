# Tests for the `state` of user-supplied weight functions: the whole history
# before the current step, so that any test martingale can be written.

fit_w <- function(dat, w) {
  esurvdiff(survival::Surv(time, status) ~ arm, data = dat, weight = w)
}

# Fit with a weight function and record every state it receives.
record_states <- function(dat, wfun = function(s) 0.5 * min(s$Y1, s$Y2)) {
  rec <- new.env()
  rec$states <- list()
  w <- function(s) {
    rec$states[[length(rec$states) + 1L]] <- s
    wfun(s)
  }
  list(fit = fit_w(dat, w), states = rec$states)
}

# Kaplan-Meier and Nelson-Aalen estimates just before t, from survfit().
km_before <- function(time, status, t) {
  km <- survival::survfit(survival::Surv(time, status) ~ 1)
  c(1, km$surv)[findInterval(t, km$time, left.open = TRUE) + 1L]
}
na_before <- function(time, status, t) {
  km <- survival::survfit(survival::Surv(time, status) ~ 1)
  c(0, km$cumhaz)[findInterval(t, km$time, left.open = TRUE) + 1L]
}


test_that("state carries the history before each event", {
  dat <- safe_test_data()
  r   <- record_states(dat)
  ev  <- r$fit$events
  inA <- dat$arm == "A"
  expect_length(r$states, sum(ev$Y1 > 0 & ev$Y2 > 0))

  for (s in r$states) {
    j <- match(s$t, ev$t)
    expect_equal(c(s$Y1, s$Y2, s$Y), c(ev$Y1[j], ev$Y2[j], ev$Y1[j] + ev$Y2[j]))
    expect_equal(c(s$n1, s$n2), c(5L, 5L))
    expect_equal(c(s$d1_tie, s$d2_tie, s$k), c(0L, 0L, j))
    expect_equal(s$E, c(1, ev$e_value)[j])

    expect_equal(nrow(s$past), j - 1L)
    expect_equal(s$past$t,  ev$t[seq_len(j - 1L)])
    expect_equal(s$past$d1, ev$d1[seq_len(j - 1L)])
    expect_equal(s$past$d2, ev$d2[seq_len(j - 1L)])

    cens <- data.frame(t = c(3, 6), group = c(2L, 1L))
    expect_equal(s$censored, cens[cens$t < s$t, , drop = FALSE], ignore_attr = TRUE)

    expect_equal(s$S1_hat, km_before(dat$time[inA],  dat$status[inA],  s$t))
    expect_equal(s$S2_hat, km_before(dat$time[!inA], dat$status[!inA], s$t))
    expect_equal(s$S_hat,  km_before(dat$time, dat$status, s$t))
    expect_equal(s$A1_hat, na_before(dat$time[inA],  dat$status[inA],  s$t))
    expect_equal(s$A2_hat, na_before(dat$time[!inA], dat$status[!inA], s$t))
  }
})


test_that("at tied times state follows the tie-broken sequence", {
  dat <- safe_test_data_ties()
  r   <- record_states(dat)
  ev  <- r$fit$events
  inA <- dat$arm == "A"

  # Tie-broken Nelson-Aalen at the start of each time.
  inc  <- function(Y, d) if (d > 0L) sum(1 / (Y - seq_len(d) + 1)) else 0
  A1_0 <- cumsum(c(0, mapply(inc, ev$Y1, ev$d1)))
  A2_0 <- cumsum(c(0, mapply(inc, ev$Y2, ev$d2)))

  for (s in r$states) {
    j  <- match(s$t, ev$t)
    k1 <- s$d1_tie
    k2 <- s$d2_tie
    expect_equal(c(s$Y1, s$Y2), c(ev$Y1[j] - k1, ev$Y2[j] - k2))
    expect_equal(s$k, sum(ev$d1[seq_len(j - 1L)] + ev$d2[seq_len(j - 1L)]) + k1 + k2 + 1L)
    expect_equal(nrow(s$past), j - 1L)
    expect_equal(s$E, c(1, ev$e_value)[j])
    expect_equal(s$A1_hat, A1_0[j] + inc(ev$Y1[j], k1))
    expect_equal(s$A2_hat, A2_0[j] + inc(ev$Y2[j], k2))
    expect_equal(s$S1_hat, km_before(dat$time[inA],  dat$status[inA],  s$t) * s$Y1 / ev$Y1[j])
    expect_equal(s$S2_hat, km_before(dat$time[!inA], dat$status[!inA], s$t) * s$Y2 / ev$Y2[j])
    expect_equal(s$S_hat,  km_before(dat$time, dat$status, s$t) * s$Y / (ev$Y1[j] + ev$Y2[j]))
  }

  # One call per lattice point with both groups still at risk.
  calls <- table(vapply(r$states, function(s) s$t, numeric(1)))
  nodes <- vapply(seq_len(nrow(ev)), function(j) {
    g <- expand.grid(k1 = 0:ev$d1[j], k2 = 0:ev$d2[j])
    g <- g[!(g$k1 == ev$d1[j] & g$k2 == ev$d2[j]), ]
    sum(ev$Y1[j] - g$k1 > 0 & ev$Y2[j] - g$k2 > 0)
  }, numeric(1))
  expect_equal(as.numeric(calls[as.character(ev$t)]), nodes)

  # A subject censored at an event time is not yet in `censored` at that time.
  at <- function(t) Filter(function(s) s$t == t, r$states)[[1L]]$censored
  expect_equal(at(2)$t, numeric(0))
  expect_equal(at(3)$t, 2)
  expect_equal(at(4), data.frame(t = c(2, 3), group = c(2L, 1L)), ignore_attr = TRUE)
})


test_that("the time-varying prequential plug-in written as a user function matches weight_tvp()", {
  tvp_user <- function(h, a = 0.5) {
    function(s) {
      p  <- s$past
      dw <- exp(-(s$t - p$t) / h)
      th <- (a + sum(dw * p$d2 * (p$Y1 - p$d1) / (p$Y1 + p$Y2))) /
            (a + sum(dw * p$d1 * (p$Y2 - p$d2) / (p$Y1 + p$Y2)))
      (1 - th) * s$Y1 * s$Y2 / (s$Y1 + th * s$Y2)
    }
  }
  for (dat in list(safe_test_data(), safe_test_data_ties())) {
    for (h in c(Inf, 3)) {
      fu <- fit_w(dat, tvp_user(h))
      fc <- fit_w(dat, weight_tvp(h = h))
      expect_equal(fu$events$W,       fc$events$W,       tolerance = 1e-10)
      expect_equal(fu$events$e_value, fc$events$e_value, tolerance = 1e-10)
    }
  }
})


test_that("a weight can use the test martingale E(t-)", {
  set.seed(3)
  n   <- 100L
  dat <- data.frame(time   = c(rexp(n, 3), rexp(n, 0.5)),
                    status = 1L,
                    arm    = factor(rep(c("A", "B"), each = n)))
  stop_at_2 <- function(s) if (s$E >= 2) 0 else 0.5 * s$Y1 * s$Y2 / s$Y
  ev   <- fit_w(dat, stop_at_2)$events
  prev <- c(1, head(ev$e_value, -1L))
  idx  <- which(prev >= 2)
  expect_true(length(idx) > 0L)
  expect_equal(ev$W[idx], rep(0, length(idx)))
  expect_equal(ev$e_factor[idx], rep(1, length(idx)))
})


test_that("the plug-in after an onset runs as a mixture of user functions", {
  after_onset <- function(t0) function(s) {
    if (s$t < t0) return(0)
    p  <- s$past[s$past$t >= t0, ]
    th <- (0.5 + sum(p$d2 * (p$Y1 - p$d1) / (p$Y1 + p$Y2))) /
          (0.5 + sum(p$d1 * (p$Y2 - p$d2) / (p$Y1 + p$Y2)))
    th <- min(th, 1)
    (1 - th) * s$Y1 * s$Y2 / (s$Y1 + th * s$Y2)
  }
  dat <- safe_test_data_ties()
  fit <- fit_w(dat, weight_mixture(lapply(c(1, 2, 3), after_onset)))
  expect_true(fit$admissible)
  expect_equal(fit$events$W[1L], 0)
  expect_true(all(fit$events$W >= 0))
})


test_that("an inadmissible weight is flagged in print", {
  fit <- fit_w(safe_test_data(), function(s) 10 * s$Y2)
  expect_false(fit$admissible)
  expect_output(print(fit), "not a test martingale")
})
