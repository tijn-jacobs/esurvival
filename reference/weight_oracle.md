# Oracle weight for a hazard-ratio function, with mixtures over its parameters

The oracle weight at a hazard ratio \\\theta(t)\\ of group 2 to group 1,
\$\$W(t) = \frac{(1 - \theta(t))\\ Y_1(t)\\ Y_2(t)}{Y_1(t) + \theta(t)\\
Y_2(t)},\$\$ with the notation of
[`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md).
This weight makes the test martingale grow fastest when \\\theta(t)\\ is
the true hazard ratio. The hazard ratio can be a number, a vectorised
function of time, or such a function with a prior on its parameters.
With a prior, the test martingale is the prior-weighted average of the
test martingales of the components.

## Usage

``` r
weight_oracle(hr, params = list())
```

## Arguments

- hr:

  The hazard ratio of group 2 to group 1: a positive number, or a
  vectorised function whose first argument is the time and whose other
  arguments are the parameters, such as
  [`hr_delayed()`](https://tijn-jacobs.github.io/esurvival/reference/hazard_ratios.md),
  [`hr_crossing()`](https://tijn-jacobs.github.io/esurvival/reference/hazard_ratios.md)
  or
  [`hr_waning()`](https://tijn-jacobs.github.io/esurvival/reference/hazard_ratios.md).
  It must return positive, finite values.

- params:

  The parameters of `hr`. A named list with one entry per parameter: a
  number (fixed), a numeric vector (grid with equal weights), or a prior
  such as
  [`prior_beta()`](https://tijn-jacobs.github.io/esurvival/reference/priors.md)
  or
  [`prior_grid()`](https://tijn-jacobs.github.io/esurvival/reference/priors.md).
  The mixture runs over all combinations, with the product of the prior
  weights. A
  [`prior_joint()`](https://tijn-jacobs.github.io/esurvival/reference/priors.md)
  entry, or a data frame, gives a joint prior on several parameters at
  once.

## Value

An object of class `c("esurv_weight_oracle", "esurv_weight")` with the
hazard-ratio function `hr`, the mixture `components` (a data frame with
one row per component), their prior `weights` and a `label`.

## Details

The function is evaluated once at all event times, and the test
martingales run in C++. Mixtures with many components, such as \\10^5\\
Monte Carlo draws, are therefore fast.

The test is valid for every hazard ratio and every prior that is fixed
before seeing the data. The choice affects only the power.

## See also

[`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md),
[hazard_ratios](https://tijn-jacobs.github.io/esurvival/reference/hazard_ratios.md),
[priors](https://tijn-jacobs.github.io/esurvival/reference/priors.md)

## Examples

``` r
# A simulated trial with a delayed effect: hazard 1 in both arms, and 0.4
# in the treatment arm from time 0.5 on; censoring between times 1 and 3
set.seed(1)
n  <- 150
e  <- rexp(n)
tt <- c(rexp(n), ifelse(e < 0.5, e, 0.5 + (e - 0.5) / 0.4))
cc <- runif(2 * n, 1, 3)
trial <- data.frame(time = pmin(tt, cc), status = as.integer(tt <= cc),
                    arm = factor(rep(c("control", "treatment"), each = n)))

# Constant hazard ratio: the anytime-valid log-rank test at theta = 0.5
esurvdiff(Surv(time, status) ~ arm, data = trial, weight = weight_oracle(0.5))
#> Two-sample test martingale for survival data
#> Call: esurvdiff(formula = Surv(time, status) ~ arm, data = trial, weight = weight_oracle(0.5))
#> 
#> Groups:
#>                            N Observed
#>   control                150      127
#>   treatment              150       99
#> Total events: 226 at 226 distinct times
#> Weight:       oracle (theta = 0.5)
#> 
#> Running supremum     sup_t E(t) = 247.5   at t = 1.797
#> Terminal e-value     E(infinity) = 132.5
#> p-value              1/sup_t E(t) = 0.004041

# One delayed alternative, as an anonymous function
esurvdiff(Surv(time, status) ~ arm, data = trial,
          weight = weight_oracle(function(t) ifelse(t < 0.5, 1, 0.4)))
#> Two-sample test martingale for survival data
#> Call: esurvdiff(formula = Surv(time, status) ~ arm, data = trial, weight = weight_oracle(function(t) ifelse(t < 
#>           0.5, 1, 0.4)))
#> 
#> Groups:
#>                            N Observed
#>   control                150      127
#>   treatment              150       99
#> Total events: 226 at 226 distinct times
#> Weight:       oracle, user hazard ratio
#> 
#> Running supremum     sup_t E(t) = 2131807   at t = 1.797
#> Terminal e-value     E(infinity) = 707739
#> p-value              1/sup_t E(t) = 4.691e-07

# Delayed effect: three onsets, log-normal prior on theta after the onset
w <- weight_oracle(hr_delayed,
                   params = list(t0 = c(0.25, 0.5, 0.75),
                                 theta = prior_lognormal(0, 0.5, n = 10)))
w
#> Weight: oracle, hr_delayed (mixture over 30 components)
#> Parameters:
#>   t0     grid {0.25, 0.50, 0.75}
#>   theta  LogNormal(0, 0.5), 10 quantile points
#> Components: 30
esurvdiff(Surv(time, status) ~ arm, data = trial, weight = w)
#> Two-sample test martingale for survival data
#> Call: esurvdiff(formula = Surv(time, status) ~ arm, data = trial, weight = w)
#> 
#> Groups:
#>                            N Observed
#>   control                150      127
#>   treatment              150       99
#> Total events: 226 at 226 distinct times
#> Weight:       oracle, hr_delayed (mixture over 30 components)
#> 
#> Running supremum     sup_t E(t) = 50158   at t = 1.797
#> Terminal e-value     E(infinity) = 21448
#> p-value              1/sup_t E(t) = 1.994e-05

# Monte Carlo draws from a beta prior that favours treatment
w <- weight_oracle(hr_delayed,
                   params = list(t0 = c(0.25, 0.5, 0.75),
                                 theta = prior_beta(5, 5, n = 1000, method = "mc")))
esurvdiff(Surv(time, status) ~ arm, data = trial, weight = w)
#> Two-sample test martingale for survival data
#> Call: esurvdiff(formula = Surv(time, status) ~ arm, data = trial, weight = w)
#> 
#> Groups:
#>                            N Observed
#>   control                150      127
#>   treatment              150       99
#> Total events: 226 at 226 distinct times
#> Weight:       oracle, hr_delayed (mixture over 3,000 components)
#> 
#> Running supremum     sup_t E(t) = 374759   at t = 1.797
#> Terminal e-value     E(infinity) = 101913
#> p-value              1/sup_t E(t) = 2.668e-06

# Crossing hazards on a grid
weight_oracle(hr_crossing, params = list(t_star = seq(0.25, 2.25, 0.5),
                                         gamma = seq(-2, 2, 1)))
#> Weight: oracle, hr_crossing (mixture over 25 components)
#> Parameters:
#>   t_star  grid {0.25, 0.75, 1.25, 1.75, 2.25}
#>   gamma   grid {-2, -1,  0,  1,  2}
#> Components: 25

# Waning effect: joint grid of waning periods, normal quantiles on log theta
g <- expand.grid(t1 = seq(0, 2, 0.5), t2 = seq(0, 2, 0.5))
weight_oracle(hr_waning,
              params = list(window = prior_joint(g[g$t1 <= g$t2 & g$t2 > 0, ]),
                            theta = prior_lognormal(0, 0.5, n = 5)))
#> Weight: oracle, hr_waning (mixture over 70 components)
#> Parameters:
#>   t1, t2  joint prior on (t1, t2), 14 rows
#>   theta   LogNormal(0, 0.5), 5 quantile points
#> Components: 70
```
