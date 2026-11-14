# Reference R implementation of the prequential AV-logrank, ported from
# code/functions/av_logrank.R (ter Schure et al., 2024) and extended to
# tied event times. Lives in the testthat helpers so the production package
# depends only on the C++ kernel; this code is used solely to verify the
# C++ result.
#
# Convention: theta_tS = alpha_2 / alpha_1, the convention of ter Schure et
# al. and of the package.
#
# Ties: the plug-in is refit at every distinct event time from the past
# times only, with tied past events entering the partial likelihood in
# Breslow form, and it is held fixed within a tie block. The block factor
# is the brute-force average over orders from helper-ties-reference.R.

.preq_partial_loglik <- function(theta_tS, d1_past, d2_past, Y1_past, Y2_past) {
  if (length(d1_past) == 0L) return(0)
  sum(d2_past * log(theta_tS) -
        (d1_past + d2_past) * log(Y1_past + theta_tS * Y2_past))
}

.preq_log_smoothing_prior <- function(theta_tS, yA0, yB0) {
  log(theta_tS) -
    log(yA0 + 1 + theta_tS * (yB0 + 1)) -
    log(yA0 + theta_tS * (yB0 + 1))
}

.preq_smoothed_mle_tS <- function(d1_past, d2_past, Y1_past, Y2_past, yA0, yB0) {
  objective <- function(log_theta) {
    theta_tS <- exp(log_theta)
    .preq_log_smoothing_prior(theta_tS, yA0, yB0) +
      .preq_partial_loglik(theta_tS, d1_past, d2_past, Y1_past, Y2_past)
  }
  opt <- optimize(objective, interval = c(-6, 6), maximum = TRUE)
  exp(opt$maximum)
}

# Returns one row per distinct event time in the format the C++ kernel's
# output is converted to: $W, $factor, $e_value, $admissible, $theta_hat.
.preq_eprocess_reference <- function(events) {
  K   <- nrow(events)
  yA0 <- events$Y1[1L]
  yB0 <- events$Y2[1L]

  tS_theta_hat <- numeric(K)
  W            <- numeric(K)
  factor_v     <- numeric(K)
  e_value      <- numeric(K)

  log_running <- 0
  A1 <- 0
  A2 <- 0

  for (k in seq_len(K)) {
    past <- seq_len(k - 1L)
    tS <- .preq_smoothed_mle_tS(events$d1[past], events$d2[past],
                                events$Y1[past], events$Y2[past],
                                yA0, yB0)
    tS_theta_hat[k] <- tS

    y1 <- events$Y1[k]; y2 <- events$Y2[k]
    d1 <- events$d1[k]; d2 <- events$d2[k]
    wfun_at <- function(y1, y2, a1, a2) (1 - tS) * y1 * y2 / (y1 + tS * y2)

    if (y1 > 0L && y2 > 0L) {
      W[k]        <- wfun_at(y1, y2, A1, A2)
      factor_v[k] <- .enumerate_block_factor(y1, y2, d1, d2, A1, A2, wfun_at)
    } else {
      W[k]        <- 0
      factor_v[k] <- 1
    }
    log_running <- log_running + log(factor_v[k])
    e_value[k]  <- exp(log_running)

    A1 <- A1 + sum(1 / (y1 - seq_len(d1) + 1))
    A2 <- A2 + sum(1 / (y2 - seq_len(d2) + 1))
  }

  list(
    W          = W,
    factor     = factor_v,
    e_value    = e_value,
    admissible = TRUE,   # the AV-logrank weight is admissible by construction
    theta_hat  = tS_theta_hat
  )
}
