# Shared deterministic test fixtures, auto-loaded by testthat before any
# test file runs. No randomness, no external data sets: every row is
# spelled out so the tests are reproducible and self-contained.
#
# Layout: two arms of 5 subjects each. Times are all distinct (no ties)
# and interleaved across arms so the risk sets shrink in both groups
# throughout the follow-up. Eight events, two censorings.
#
#   t  status arm
#   1     1    B
#   2     1    A
#   3     0    B   <- censored
#   4     1    A
#   5     1    B
#   6     0    A   <- censored
#   7     1    B
#   8     1    A
#   9     1    B
#  10     1    A

safe_test_data <- function() {
  data.frame(
    time   = c(2, 4, 6, 8, 10,    # arm A
               1, 3, 5, 7, 9),    # arm B
    status = c(1L, 1L, 0L, 1L, 1L,  # arm A: 4 events, 1 censored
               1L, 0L, 1L, 1L, 1L), # arm B: 4 events, 1 censored
    arm    = factor(rep(c("A", "B"), each = 5))
  )
}


# Tied fixture: two arms of 7 subjects each with tied event times, among
# them times with events in both arms and censorings at a tied time. Rows
# are sorted by arm on purpose: that is the layout under which processing
# tied events in row order would be invalid.
#
#   t  status arm        t  status arm
#   1     1    A         1     1    B
#   1     1    A         2     1    B
#   2     1    A         2     0    B   <- censored
#   3     0    A         3     1    B
#   3     1    A         4     1    B
#   5     1    A         5     1    B
#   6     0    A         5     1    B
#
# Distinct event times 1, 2, 3, 4, 5 with (Y1, Y2, d1, d2):
#   t = 1: (7, 7, 2, 1)   t = 2: (5, 6, 1, 1)   t = 3: (4, 4, 1, 1)
#   t = 4: (2, 3, 0, 1)   t = 5: (2, 2, 1, 2)

safe_test_data_ties <- function() {
  data.frame(
    time   = c(1, 1, 2, 3, 3, 5, 6,     # arm A
               1, 2, 2, 3, 4, 5, 5),    # arm B
    status = c(1L, 1L, 1L, 0L, 1L, 1L, 0L,   # arm A: 5 events, 2 censored
               1L, 1L, 0L, 1L, 1L, 1L, 1L),  # arm B: 6 events, 1 censored
    arm    = factor(rep(c("A", "B"), each = 7))
  )
}


# Admissible user weight that uses the Nelson-Aalen values in `state`: the
# log-rank weight times tanh of the cumulative-hazard difference.
.weight_na_sign <- function(state) {
  tanh(state$A1_hat - state$A2_hat) * state$Y1 * state$Y2 / (state$Y1 + state$Y2)
}


# Reference weight functions of `state` for the R loop: the log-rank weight
# and the oracle weight at hazard ratio theta.
.ref_logrank <- function(state) state$Y1 * state$Y2 / (state$Y1 + state$Y2)

.ref_oracle <- function(theta) {
  force(theta)
  function(state) (1 - theta) * state$Y1 * state$Y2 / (state$Y1 + theta * state$Y2)
}
