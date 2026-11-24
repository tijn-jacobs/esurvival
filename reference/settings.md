# Ready-made weights for common alternatives

Weights for four common alternatives: proportional hazards, a delayed
effect, a waning effect and crossing hazards. Each describes the shape
of the hazard ratio \\\theta(t)\\ of group 2 to group 1. The defaults
are those of the paper.

## Usage

``` r
weight_ph(theta = "tvp", theta_range = c(0, Inf), h = Inf, a = 0.5)

weight_delayed(t0, theta = "tvp", theta_range = c(0, Inf), h = Inf, a = 0.5)

weight_waning(
  L = NULL,
  window = NULL,
  theta = "tvp",
  theta_range = c(0, Inf),
  h = Inf,
  a = 0.5
)

weight_crossing(L = NULL, t_star = NULL, gamma = seq(-2, 2, by = 0.25))
```

## Arguments

- theta:

  The effect size: `"tvp"` (default), `"cox"`, a number, a vector or a
  prior.

- theta_range:

  The range of an estimated hazard ratio. Default `c(0, Inf)`. Use
  `c(0, 1)` for a one-sided test of a lower hazard in group 2.

- h, a:

  The window widths and the shrinkage constant of the TVP estimate (see
  [`weight_tvp()`](https://tijn-jacobs.github.io/esurvival/reference/weights.md)).

- t0:

  The onset: a number, a vector of plausible onsets or a prior.

- L:

  The planned length of follow-up, which sets the default grids of
  `weight_waning()` and `weight_crossing()`.

- window:

  The waning periods: a data frame or
  [`prior_joint()`](https://tijn-jacobs.github.io/esurvival/reference/priors.md)
  with the columns `t1` and `t2`. Replaces the default grid.

- t_star, gamma:

  The crossing times and the exponents: numbers, vectors or priors.
  Replace the default grids.

## Value

A weight object of class `"esurv_weight"` for
[`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md).

## Details

- `weight_ph()`: proportional hazards, \\\theta(t) = \theta^\ast\\
  ([`hr_ph()`](https://tijn-jacobs.github.io/esurvival/reference/hazard_ratios.md)).

- `weight_delayed()`: no effect before the onset \\t_0\\ and the hazard
  ratio \\\theta^\ast\\ afterwards
  ([`hr_delayed()`](https://tijn-jacobs.github.io/esurvival/reference/hazard_ratios.md)).
  The onset has no default. Give one value, several plausible values
  (mixed with equal weights) or a prior.

- `weight_waning()`: the hazard ratio \\\theta^\ast\\ before \\t_1\\,
  which returns to one between \\t_1\\ and \\t_2\\
  ([`hr_waning()`](https://tijn-jacobs.github.io/esurvival/reference/hazard_ratios.md)).
  By default the weight mixes over the 65 pairs \\t_1 \le t_2\\ with
  \\t_2 \> 0\\ on the grid \\\\0, L/10, \ldots, L\\\\.

- `weight_crossing()`: the hazard ratio \\(t^\ast / t)^\gamma\\, which
  crosses one at \\t^\ast\\
  ([`hr_crossing()`](https://tijn-jacobs.github.io/esurvival/reference/hazard_ratios.md)).
  By default the weight mixes over \\t^\ast \in \\0.05, 0.15, \ldots,
  0.95\\ \times L\\ and \\\gamma \in \\-2, -1.75, \ldots, 2\\\\.

The effect size \\\theta^\ast\\ is set by `theta`:

- `"tvp"` (default): the time-varying prequential (TVP) estimate from
  the events at which the full effect acts. With the default `h = Inf`,
  all these events count equally. For a waning period with \\t_1 = 0\\
  there are no such events, and the weight is zero.

- `"cox"`: the smoothed Cox estimate of
  [`weight_av_logrank()`](https://tijn-jacobs.github.io/esurvival/reference/weights.md).
  Only for `weight_ph()` and `weight_delayed()`.

- a number: the oracle weight at this hazard ratio.

- a vector or a prior: a mixture over the hazard ratio, for example
  `prior_lognormal(0, 0.5)`. To restrict the hazard ratio, truncate the
  prior; `theta_range` does not apply.

Fix all choices before seeing the data. They affect the power, never the
validity.

## See also

[weights](https://tijn-jacobs.github.io/esurvival/reference/weights.md),
[`weight_oracle()`](https://tijn-jacobs.github.io/esurvival/reference/weight_oracle.md),
[hazard_ratios](https://tijn-jacobs.github.io/esurvival/reference/hazard_ratios.md),
[priors](https://tijn-jacobs.github.io/esurvival/reference/priors.md)

## Examples

``` r
weight_ph()                                       # TVP, all past events
#> Weight: tvp (h = Inf)
weight_ph(prior_lognormal(0, 0.5, n = 20))        # mixture over the effect size
#> Weight: oracle, hr_ph (mixture over 20 components)
#> Parameters:
#>   theta  LogNormal(0, 0.5), 20 quantile points
#> Components: 20
weight_delayed(t0 = c(1, 2, 3))                   # plug-in after each onset, mixed
#> Weight: delayed effect: tvp after 3 onsets in [1, 3]
#> Components (prior weight):
#>   0.333  tvp (h = Inf; t0 = 1)
#>   0.333  tvp (h = Inf; t0 = 2)
#>   0.333  tvp (h = Inf; t0 = 3)
weight_delayed(t0 = c(1, 2, 3), theta_range = c(0, 1))   # benefit only
#> Weight: delayed effect: tvp after 3 onsets in [1, 3]
#> Components (prior weight):
#>   0.333  tvp (h = Inf; t0 = 1; theta in [0, 1])
#>   0.333  tvp (h = Inf; t0 = 2; theta in [0, 1])
#>   0.333  tvp (h = Inf; t0 = 3; theta in [0, 1])
weight_delayed(t0 = prior_uniform(1, 3, n = 5), theta = prior_beta(5, 5))
#> Weight: oracle, hr_delayed (mixture over 125 components)
#> Parameters:
#>   t0     Uniform(1, 3), 5 quantile points
#>   theta  Beta(5, 5), 25 quantile points
#> Components: 125
weight_waning(L = 5)
#> Weight: waning effect: tvp over 65 waning periods
#> Components (prior weight):
#>   0.0154 tvp (h = Inf; waning t1 = 0, t2 = 0.5)
#>   0.0154 tvp (h = Inf; waning t1 = 0.5, t2 = 0.5)
#>   0.0154 tvp (h = Inf; waning t1 = 0, t2 = 1)
#>   0.0154 tvp (h = Inf; waning t1 = 0.5, t2 = 1)
#>   0.0154 tvp (h = Inf; waning t1 = 1, t2 = 1)
#>   0.0154 tvp (h = Inf; waning t1 = 0, t2 = 1.5)
#>   0.0154 tvp (h = Inf; waning t1 = 0.5, t2 = 1.5)
#>   0.0154 tvp (h = Inf; waning t1 = 1, t2 = 1.5)
#>   0.0154 tvp (h = Inf; waning t1 = 1.5, t2 = 1.5)
#>   0.0154 tvp (h = Inf; waning t1 = 0, t2 = 2)
#>   ... and 55 more
weight_waning(L = 5, theta = prior_lognormal(0, 0.5, n = 20))
#> Weight: oracle, hr_waning (mixture over 1,300 components)
#> Parameters:
#>   t1, t2  joint prior on (t1, t2), 65 rows
#>   theta   LogNormal(0, 0.5), 20 quantile points
#> Components: 1,300
weight_crossing(L = 5)
#> Weight: oracle, hr_crossing (mixture over 170 components)
#> Parameters:
#>   t_star  grid of 10 values in [0.25, 4.75]
#>   gamma   grid of 17 values in [-2, 2]
#> Components: 170
```
