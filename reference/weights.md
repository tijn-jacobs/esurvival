# Weights for `esurvdiff`

Constructors for the weight of the test martingale in
[`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md).
The shortcuts `"logrank"`, `"av_logrank"` and `"tvp"` of
[`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md)
call them. The notation is that of
[`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md):
\\Y_j\\ is the number at risk in group \\j\\, and \\\theta\\ is the
hazard ratio of group 2 to group 1. A positive weight gains evidence at
events in group 1.

## Usage

``` r
weight_logrank()

weight_av_logrank(theta = NULL, t0 = 0, theta_range = c(0, Inf))

weight_tvp(L = NULL, h = NULL, a = 0.5, t0 = 0, theta_range = c(0, Inf))

weight_function(fun, label = "user-supplied", vectorised = FALSE)

weight_mixture(..., prior = NULL, label = NULL)

# S3 method for class 'esurv_weight'
print(x, ...)
```

## Arguments

- theta:

  The hazard ratio under the alternative, or `NULL` (default) for an
  estimate from the earlier events.

- t0:

  The onset of the effect. Default `0`, no onset.

- theta_range:

  The range `c(lower, upper)` of the estimated hazard ratio. Default
  `c(0, Inf)`. Use `c(0, 1)` for a one-sided test of a lower hazard in
  group 2.

- L:

  The planned length of follow-up, in the time unit of the data. It sets
  the default widths
  [`tvp_widths()`](https://tijn-jacobs.github.io/esurvival/reference/tvp_widths.md).
  Fix it in the design, not from the observed follow-up.

- h:

  Window widths that replace the default widths (`Inf` allowed).

- a:

  The shrinkage constant. Default `1/2`.

- fun:

  A function of one argument `state` that returns the weight.

- label:

  A short description for printed output.

- vectorised:

  Call `fun` once on vectors and run the test martingale in C++. Default
  `FALSE`.

- ...:

  The weights to mix: weight objects, the strings `"logrank"` or
  `"av_logrank"`, or functions of `state`, or one list of these. Names
  become labels.

- prior:

  Nonnegative prior weights of the components. Equal by default.

- x:

  A weight.

## Value

An object of class `"esurv_weight"`.

## Details

- `weight_logrank()`: the log-rank weight \\W = Y_1 Y_2 / (Y_1 + Y_2)\\.

- `weight_av_logrank()`: the anytime-valid log-rank test of ter Schure
  et al. (2024), the oracle weight \\W = (1 - \theta) Y_1 Y_2 / (Y_1 +
  \theta Y_2)\\. With `theta = NULL` (default), \\\theta\\ is a smoothed
  Cox estimate from the earlier events.

- `weight_tvp()`: the time-varying prequential (TVP) test, the oracle
  weight at a local estimate of \\\theta(t)\\, averaged over window
  widths. See Details of
  [`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md).

- `weight_function()`: your own weight, a function of the history
  `state` (see
  [`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md)).
  With `vectorised = TRUE` the function is called once, with every field
  of `state` a vector over all steps, and the test martingale runs in
  C++. The function must then use vectorised operations, such as
  [`pmin()`](https://rdrr.io/r/base/Extremes.html) and
  [`ifelse()`](https://rdrr.io/r/base/ifelse.html) instead of
  [`min()`](https://rdrr.io/r/base/Extremes.html) and `if`. It may not
  use `past`, `censored` or `E`.

- `weight_mixture()`: the average of the test martingales of several
  weights, with prior weights `prior`. The average is again a test
  martingale.

The weights `weight_av_logrank()` and `weight_tvp()` take an onset `t0`
and a range `theta_range`. Before `t0` the weight is zero, and the
estimate uses only the events from `t0` on. The estimate is clipped to
`theta_range`. Fix both before seeing the data.

For the oracle weight at a hazard ratio that is a function of time, see
[`weight_oracle()`](https://tijn-jacobs.github.io/esurvival/reference/weight_oracle.md).

## References

ter Schure, J., Perez-Ortiz, M. F., Ly, A., & Grunwald, P. (2024). The
Anytime-Valid Logrank Test: Error Control Under Continuous Monitoring
with Unlimited Horizon. *NEJSDS* 2(2):190-214.

## See also

[`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md),
[`weight_oracle()`](https://tijn-jacobs.github.io/esurvival/reference/weight_oracle.md)

## Examples

``` r
weight_av_logrank(0.6)
#> Weight: av_logrank (theta = 0.6)
weight_tvp(L = 5)
#> Weight: tvp (default widths for L = 5)
weight_tvp(h = c(0.5, 1, Inf), a = 1)
#> Weight: tvp (mixture over h = 0.5, 1, Inf; a = 1)

# Plug-in after a delayed onset, one-sided for a treatment benefit,
# mixed over three onsets
weight_mixture(lapply(c(1, 1.5, 2), function(s)
  weight_tvp(L = 5, t0 = s, theta_range = c(0, 1))))
#> Weight: mixture of 3 weights
#> Components (prior weight):
#>   0.333  tvp (default widths for L = 5; t0 = 1; theta in [0, 1])
#>   0.333  tvp (default widths for L = 5; t0 = 1.5; theta in [0, 1])
#>   0.333  tvp (default widths for L = 5; t0 = 2; theta in [0, 1])
weight_av_logrank(t0 = 2, theta_range = c(0, 1))
#> Weight: av_logrank (prequential; t0 = 2; theta in [0, 1])

# A delayed-effect mixture combined with the TVP test
w <- weight_mixture(
  delayed = weight_oracle(hr_delayed, params = list(t0 = c(1, 2),
                                                    theta = prior_lognormal(0, 0.5))),
  tvp     = weight_tvp(L = 5),
  prior   = c(0.7, 0.3)
)
w
#> Weight: mixture of 2 weights
#> Components (prior weight):
#>    0.7   delayed: oracle, hr_delayed (mixture over 50 components)
#>    0.3   tvp: tvp (default widths for L = 5)
```
