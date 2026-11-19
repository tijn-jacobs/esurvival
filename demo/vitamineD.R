## Delayed effect of vitamin D on cancer death, as in the data analysis of
## "Test martingales for right-censored data", on synthetic VITAL-like data.
## The real VITAL data (NCT01169259) are available from Project Data Sphere.

library(esurvival)
library(survival)

## ---- data: group 1 = placebo, group 2 = vitamin D; other deaths censored ----
d <- data.frame(time = vitamineD$time, status = as.integer(vitamineD$status == 1),
                arm = vitamineD$arm)

## ---- settings ----
onsets <- c(2, 3, 4)   # years, uniform mixture
B      <- 100000       # Monte Carlo draws of theta
alpha  <- 0.05
set.seed(2026)

## ---- test martingales ----
weights <- list(
  "AV log-rank, prequential"            = "av_logrank",
  "Delayed effect, mixture"             = weight_delayed(t0 = onsets,
                                            theta = prior_beta(5, 5, n = B, method = "mc")),
  "Delayed effect, plug-in after onset" = weight_delayed(t0 = onsets, theta = "cox",
                                            theta_range = c(0, 1))
)
fits <- lapply(weights, function(w) esurvdiff(Surv(time, status) ~ arm, d, weight = w,
                                              alpha = alpha))
ev <- fits[[1]]$events
P  <- sapply(fits, function(f) f$events$e_value)

## ---- classical weighted log-rank tests and MaxCombo, two-sided ----
wts <- list("Log-rank" = function(S, Y) S^0, "FH(1,0)" = function(S, Y) S,
            "FH(0,1)" = function(S, Y) 1 - S, "FH(1,1)" = function(S, Y) S * (1 - S),
            "Gehan-Breslow" = function(S, Y) Y, "Tarone-Ware" = function(S, Y) sqrt(Y))
Yt <- ev$Y1 + ev$Y2
Y1 <- ev$Y2
Dt <- ev$d1 + ev$d2
D1 <- ev$d2
v  <- Dt * (Y1 / Yt) * (1 - Y1 / Yt) * (Yt - Dt) / pmax(Yt - 1, 1)
S  <- c(1, head(cumprod(1 - Dt / Yt), -1))
Wm <- sapply(wts, function(f) f(S, Yt))
V  <- crossprod(Wm * sqrt(v))
Z  <- colSums(Wm * (D1 - Dt * Y1 / Yt)) / sqrt(diag(V))
p_classical <- 2 * pnorm(-abs(Z))

p_maxcombo <- NA
if (requireNamespace("mvtnorm", quietly = TRUE)) {
  mc_set <- c("Log-rank", "FH(1,0)", "FH(0,1)", "FH(1,1)")
  zmax <- max(abs(Z[mc_set]))
  p_maxcombo <- 1 - mvtnorm::pmvnorm(rep(-zmax, 4), rep(zmax, 4),
                                     corr = cov2cor(V[mc_set, mc_set]))[1]
}

## ---- p-values: classical tests and anytime-valid min(1, 1 / sup E) ----
pv <- data.frame(test = c(names(wts), "MaxCombo", names(fits)),
                 p = c(p_classical, p_maxcombo, sapply(fits, `[[`, "p_value")))
print(pv, digits = 2, row.names = FALSE)

mix <- fits[["Delayed effect, mixture"]]
if (mix$reject) {
  cat(sprintf("The mixture test martingale first reaches %g at %.2f years.\n",
              1 / alpha, mix$first_rejection_time))
} else {
  cat(sprintf("The mixture test martingale does not reach %g.\n", 1 / alpha))
}
cat(sprintf("It peaks at %.1f at %.2f years.\n", mix$e_supremum, mix$e_supremum_time))

## ---- figure: (a) Nelson-Aalen estimates, (b) test martingales ----
cols <- c("steelblue", "firebrick", "darkorange")
op <- par(mfrow = c(1, 2), mar = c(4, 4, 1, 1))
plot(survfit(Surv(time, status) ~ arm, d), fun = "cumhaz", col = c("grey40", "firebrick"),
     lwd = 2, mark.time = FALSE, xlab = "Years since randomization",
     ylab = "Cumulative hazard of cancer death")
legend("topleft", c("Placebo", "Vitamin D"), col = c("grey40", "firebrick"), lwd = 2,
       bty = "n", cex = 0.8)
mtext("(a)", side = 3, adj = 0, line = 0.1)
matplot(c(0, ev$t), rbind(1, P), type = "s", lty = 1, lwd = 1.5, col = cols,
        ylim = c(0, max(25, P)), xlab = "Years since randomization",
        ylab = "Test martingale")
abline(h = 1 / alpha, lty = 2)
abline(v = onsets, lty = 3, col = "grey70")
legend("topleft", c("AV log-rank", "Mixture", "Plug-in after onset"), col = cols,
       lwd = 1.5, bty = "n", cex = 0.8)
mtext("(b)", side = 3, adj = 0, line = 0.1)
par(op)
