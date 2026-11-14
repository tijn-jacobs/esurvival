# Reference R implementation of the De Roos–Jacobs weight: time-varying
# prequential estimate of the hazard ratio with window width h and shrinkage
# constant a, one plug-in test martingale per width in h and their average. Used
# only to verify the C++ kernel. The block factor at a tied time is the
# brute-force average over orders from helper-ties-reference.R.
#
# Convention: theta = alpha_2 / alpha_1. For several widths the returned
# theta_hat is the value implied by the evidence-weighted average weight.

.drj_reference <- function(events, h, a = 0.5) {
  K <- nrow(events)
  J <- length(h)
  S1 <- S2 <- log_e <- numeric(J)

  W         <- numeric(K)
  factor_v  <- numeric(K)
  e_value   <- numeric(K)
  theta_hat <- rep(NA_real_, K)

  log_running <- 0
  A1 <- 0
  A2 <- 0

  for (k in seq_len(K)) {
    if (k > 1L) {
      f  <- exp(-(events$t[k] - events$t[k - 1L]) / h)
      S1 <- S1 * f
      S2 <- S2 * f
    }
    w  <- exp(log_e - max(log_e))
    w  <- w / sum(w)
    th <- (a + S2) / (a + S1)

    y1 <- events$Y1[k]; y2 <- events$Y2[k]
    d1 <- events$d1[k]; d2 <- events$d2[k]

    Wj <- fj <- numeric(J)
    for (j in seq_len(J)) {
      th_j <- th[j]
      wfun_at <- function(y1, y2, a1, a2) (1 - th_j) * y1 * y2 / (y1 + th_j * y2)
      if (y1 > 0L && y2 > 0L) {
        Wj[j] <- wfun_at(y1, y2, A1, A2)
        fj[j] <- .enumerate_block_factor(y1, y2, d1, d2, A1, A2, wfun_at)
      } else {
        Wj[j] <- 0
        fj[j] <- 1
      }
    }
    W[k]        <- sum(w * Wj)
    factor_v[k] <- sum(w * fj)
    log_e       <- log_e + log(fj)
    log_running <- log_running + log(factor_v[k])
    e_value[k]  <- exp(log_running)
    if (y1 > 0L && y2 > 0L) {
      theta_hat[k] <- y1 * (y2 - W[k]) / (y2 * (y1 + W[k]))
    }

    Y  <- y1 + y2
    S2 <- S2 + d2 * (y1 - d1) / Y
    S1 <- S1 + d1 * (y2 - d2) / Y
    A1 <- A1 + sum(1 / (y1 - seq_len(d1) + 1))
    A2 <- A2 + sum(1 / (y2 - seq_len(d2) + 1))
  }

  list(W = W, factor = factor_v, e_value = e_value, theta_hat = theta_hat)
}
