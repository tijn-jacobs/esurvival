# Brute-force reference for tied event times: the average, over every order
# of the tied events, of the product of the sequential one-event factors.
# Independent of the lattice recursion in the package, so it can check it.
#
# `wfun_at(y1, y2, a1, a2)` returns the weight at risk sets (y1, y2) and
# Nelson-Aalen values (a1, a2) of the tie-broken sequence.

.enumerate_block_factor <- function(Y1, Y2, d1, d2, A1, A2, wfun_at) {
  d <- d1 + d2
  if (d1 == 0L || d2 == 0L) {
    seqs <- list(c(rep(0L, d1), rep(1L, d2)))
  } else {
    pos  <- combn(d, d1)   # positions of the group-1 events among the d slots
    seqs <- lapply(seq_len(ncol(pos)), function(j) {
      s <- rep(1L, d)
      s[pos[, j]] <- 0L
      s
    })
  }

  vals <- vapply(seqs, function(s) {
    y1 <- Y1; y2 <- Y2; a1 <- A1; a2 <- A2
    prod <- 1
    for (lab in s) {
      if (y1 == 0L || y2 == 0L) break   # one arm exhausted: remaining factors are 1
      W <- wfun_at(y1, y2, a1, a2)
      if (lab == 0L) {
        prod <- prod * (1 + W / y1)
        a1   <- a1 + 1 / y1
        y1   <- y1 - 1L
      } else {
        prod <- prod * (1 - W / y2)
        a2   <- a2 + 1 / y2
        y2   <- y2 - 1L
      }
    }
    prod
  }, numeric(1))

  mean(vals)
}


# Factor per distinct event time for a whole events table, by enumeration.
.expected_by_enumeration <- function(events, wfun_at) {
  A1 <- 0; A2 <- 0
  out <- numeric(nrow(events))
  for (k in seq_len(nrow(events))) {
    Y1 <- events$Y1[k]; Y2 <- events$Y2[k]
    d1 <- events$d1[k]; d2 <- events$d2[k]
    out[k] <- if (Y1 > 0L && Y2 > 0L) {
      .enumerate_block_factor(Y1, Y2, d1, d2, A1, A2, wfun_at)
    } else {
      1
    }
    A1 <- A1 + sum(1 / (Y1 - seq_len(d1) + 1))
    A2 <- A2 + sum(1 / (Y2 - seq_len(d2) + 1))
  }
  out
}
