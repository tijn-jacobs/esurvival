# Hazard-ratio families for oracle weights

Hazard ratios \\\theta(t)\\ of group 2 to group 1 for use in
[`weight_oracle()`](https://tijn-jacobs.github.io/esurvival/reference/weight_oracle.md).
All functions are vectorised in every argument.

## Usage

``` r
hr_ph(t, theta)

hr_delayed(t, t0, theta)

hr_crossing(t, t_star, gamma)

hr_waning(t, t1, t2, theta)

hr_loglinear(t, beta0, beta1)

hr_piecewise(k = 2)
```

## Arguments

- t:

  Time.

- theta:

  Hazard ratio of group 2 to group 1 during the effect.

- t0:

  Onset of the effect.

- t_star:

  Crossing time, where \\\theta(t^\ast) = 1\\.

- gamma:

  Exponent: direction and speed of the crossing.

- t1, t2:

  Start and end of the waning period, \\t_1 \le t_2\\.

- beta0, beta1:

  Intercept and slope of the log hazard ratio.

- k:

  Number of pieces, at least two.

## Value

A numeric vector of hazard ratios; `hr_piecewise()` returns a
hazard-ratio function.

## Details

- `hr_ph()`: the constant hazard ratio \\\theta(t) = \theta\\.

- `hr_delayed()`: \\\theta(t) = 1\\ before the onset \\t_0\\ and
  \\\theta(t) = \theta\\ from \\t_0\\ on.

- `hr_crossing()`: \\\theta(t) = (t^\ast / t)^\gamma\\, the hazard ratio
  of two Weibull distributions. It crosses one at \\t^\ast\\. For
  \\\gamma \> 0\\ group 2 has the higher hazard before \\t^\ast\\ and
  the lower hazard afterwards. For \\\gamma \< 0\\ the order is
  reversed.

- `hr_waning()`: \\\theta(t) = \theta\\ before \\t_1\\ and \\\theta(t) =
  1\\ after \\t_2\\. In between, \\\log\theta(t)\\ falls linearly to
  zero. For \\t_1 = t_2\\ the effect stops abruptly.

- `hr_loglinear()`: \\\theta(t) = \exp(\beta_0 + \beta_1 t)\\.

- `hr_piecewise(k)`: returns the function
  `function(t, cut1, ..., cut<k-1>, theta1, ..., theta<k>)` of a hazard
  ratio that is constant on `k` pieces. It equals `theta1` before
  `cut1`, `theta<j>` between `cut<j-1>` and `cut<j>`, and `theta<k>`
  after `cut<k-1>`. The cut points must increase. A mixture can run over
  the cut points and the hazard ratios.

Any other vectorised function of time and parameters works in the same
way.

## See also

[`weight_oracle()`](https://tijn-jacobs.github.io/esurvival/reference/weight_oracle.md)

## Examples

``` r
hr_delayed(c(1, 2, 3), t0 = 2, theta = 0.5)
#> [1] 1.0 0.5 0.5
hr_crossing(c(0.2, 0.4, 0.8), t_star = 0.4, gamma = -0.5)
#> [1] 0.7071068 1.0000000 1.4142136
hr_waning(c(0, 0.25, 0.5, 1), t1 = 0, t2 = 0.5, theta = 0.3)
#> [1] 0.3000000 0.5477226 1.0000000 1.0000000
hr_loglinear(c(0, 1, 2), beta0 = 0, beta1 = -0.5)
#> [1] 1.0000000 0.6065307 0.3678794

# Three pieces: no effect, then an effect from a cut point in [1, 2], then
# half of it after time 3
hr3 <- hr_piecewise(3)
hr3(c(0.5, 1.5, 4), cut1 = 1, cut2 = 3, theta1 = 1, theta2 = 0.5, theta3 = 0.75)
#> [1] 1.00 0.50 0.75
weight_oracle(hr3, params = list(cut1 = prior_uniform(1, 2, n = 5), cut2 = 3,
                                 theta1 = 1, theta2 = prior_lognormal(0, 0.5),
                                 theta3 = 0.75))
#> Weight: oracle, hr_piecewise(3) (mixture over 125 components)
#> Parameters:
#>   cut1    Uniform(1, 2), 5 quantile points
#>   cut2    3
#>   theta1  1
#>   theta2  LogNormal(0, 0.5), 25 quantile points
#>   theta3  0.75
#> Components: 125
```
