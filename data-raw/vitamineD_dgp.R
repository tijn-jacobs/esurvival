# Data-generating process of vitamineD, sourced by data-raw/vitamineD.R.
# Simulated trial inspired by VITAL (Manson et al., 2019): vitamin D and death from cancer,
# with death from other causes as a competing risk. Uses published summary numbers only,
# not the individual trial data.

# ---- published numbers (Manson et al., 2019) ----
n_placebo     <- 12944
n_vitamin     <- 12927
deaths_cancer <- 187                  # placebo arm
deaths_other  <- (306 + 331) / 2      # all-cause minus cancer deaths, average per arm

# ---- follow-up ----
# Entry from November 2011 to March 2014, end of the trial in December 2017:
# 3.8 to 6.1 years of follow-up, median about 5.3 years
follow_up      <- function(n) 3.8 + 2.3 * rbeta(n, 1.6, 1)
mean_follow_up <- 3.8 + 2.3 * 1.6 / 2.6

# ---- hazards ----
rate_cancer <- deaths_cancer / (n_placebo * mean_follow_up)
rate_other  <- deaths_other / (mean(c(n_placebo, n_vitamin)) * mean_follow_up)

# Hazard ratio of cancer death, vitamin D over placebo: 1 up to year 3, 0.95 up to year 4,
# 0.6 afterwards. No effect on death from other causes.
breaks <- c(0, 3, 4)
hr     <- c(1, 0.95, 0.6)

# Event times with a piecewise constant hazard rate * hr on [breaks[j], breaks[j + 1])
r_piecewise <- function(n, rate, breaks, hr) {
  e     <- rexp(n)
  cum   <- c(0, cumsum(rate * hr[-length(hr)] * diff(breaks)))
  piece <- findInterval(e, cum)
  breaks[piece] + (e - cum[piece]) / (rate * hr[piece])
}

# ---- simulate ----
simulate_vitamineD <- function(seed) {
  set.seed(seed)
  n        <- n_placebo + n_vitamin
  arm      <- factor(rep(c("placebo", "vitamin D"), c(n_placebo, n_vitamin)),
                     levels = c("placebo", "vitamin D"))
  t_cancer <- c(rexp(n_placebo, rate_cancer), r_piecewise(n_vitamin, rate_cancer, breaks, hr))
  t_other  <- rexp(n, rate_other)
  t_cens   <- follow_up(n)

  time   <- pmin(t_cancer, t_other, t_cens)
  status <- ifelse(time == t_cancer, 1L, ifelse(time == t_other, 2L, 0L))
  time   <- ceiling(time * 365.25) / 365.25          # whole days, in years

  d <- data.frame(time = time, status = status, arm = arm)[sample(n), ]
  rownames(d) <- NULL
  d
}
