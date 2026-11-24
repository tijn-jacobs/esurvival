# Priors for the parameters of an oracle weight

Priors for the parameters of a hazard ratio in
[`weight_oracle()`](https://tijn-jacobs.github.io/esurvival/reference/weight_oracle.md)
and
[settings](https://tijn-jacobs.github.io/esurvival/reference/settings.md).
Each prior is replaced by `n` equally weighted points when it is
created. With `method = "quantile"` (default), the points are the
quantiles at levels \\(i - 1/2)/n\\, \\i = 1, \ldots, n\\. With
`method = "mc"`, they are `n` random draws. Set the seed and draw before
seeing the data. The number of points affects the power, never the
validity.

## Usage

``` r
prior_grid(values, weights = NULL)

prior_joint(data, weights = NULL)

prior_uniform(
  min = 0,
  max = 1,
  lower = -Inf,
  upper = Inf,
  n = 25,
  method = c("quantile", "mc")
)

prior_loguniform(
  min,
  max,
  lower = -Inf,
  upper = Inf,
  n = 25,
  method = c("quantile", "mc")
)

prior_normal(
  mean = 0,
  sd = 1,
  lower = -Inf,
  upper = Inf,
  n = 25,
  method = c("quantile", "mc")
)

prior_lognormal(
  meanlog = 0,
  sdlog = 1,
  lower = -Inf,
  upper = Inf,
  n = 25,
  method = c("quantile", "mc")
)

prior_beta(
  shape1,
  shape2,
  min = 0,
  max = 1,
  lower = -Inf,
  upper = Inf,
  n = 25,
  method = c("quantile", "mc")
)

prior_gamma(
  shape,
  rate = 1,
  lower = -Inf,
  upper = Inf,
  n = 25,
  method = c("quantile", "mc")
)

prior_exponential(
  rate = 1,
  lower = -Inf,
  upper = Inf,
  n = 25,
  method = c("quantile", "mc")
)

prior_dist(
  name = NULL,
  ...,
  quantile = NULL,
  cdf = NULL,
  lower = -Inf,
  upper = Inf,
  n = 25,
  method = c("quantile", "mc")
)

# S3 method for class 'esurv_prior'
print(x, ...)

# S3 method for class 'esurv_prior_joint'
print(x, ...)
```

## Arguments

- values:

  The grid values.

- weights:

  Nonnegative weights, one per value or per row of `data`. Equal by
  default.

- data:

  A data frame with one column per parameter and one row per point.

- min, max:

  The range of the uniform, log-uniform or scaled beta prior.

- lower, upper:

  Truncation bounds. For example, `prior_lognormal(0, 0.5, upper = 1)`
  allows only a lower hazard in group 2.

- n:

  The number of points. Default 25.

- method:

  `"quantile"` (default) or `"mc"`.

- mean, sd:

  The mean and standard deviation of the normal prior.

- meanlog, sdlog:

  The mean and standard deviation of the logarithm, for the log-normal
  prior.

- shape1, shape2:

  The shape parameters of the beta prior.

- shape, rate:

  The shape and rate of the gamma prior, and the rate of the exponential
  prior.

- name:

  The name of an R distribution with the quantile function `q<name>` and
  the distribution function `p<name>`.

- ...:

  The parameters of the distribution `name`, such as `shape = 2`.

- quantile, cdf:

  The quantile function and, for truncation, the distribution function
  of a distribution without a name in R.

- x:

  A prior.

## Value

An object of class `"esurv_prior"` with the component `values`, their
`weights` and a `label`; `prior_joint()` returns an object of class
`"esurv_prior_joint"` with `data`, `weights` and `label`.

## Details

`prior_grid()` gives fixed values with optional weights. A number or a
vector in
[`weight_oracle()`](https://tijn-jacobs.github.io/esurvival/reference/weight_oracle.md)
is the same as `prior_grid()` with equal weights. `prior_joint()` gives
a joint prior on several parameters, one row of a data frame per point.
`prior_dist()` takes any distribution of R by name, such as `"weibull"`,
or by its quantile function.

## See also

[`weight_oracle()`](https://tijn-jacobs.github.io/esurvival/reference/weight_oracle.md)

## Examples

``` r
prior_normal(0, 1, n = 5)
#> Prior: Normal(0, 1), 5 quantile points
prior_lognormal(0, 0.5, upper = 1, n = 20)
#> Prior: LogNormal(0, 0.5) truncated to [-Inf, 1], 20 quantile points
prior_beta(5, 5, n = 100)
#> Prior: Beta(5, 5), 100 quantile points
prior_dist("weibull", shape = 2, scale = 3, n = 10)
#> Prior: weibull(shape = 2, scale = 3), 10 quantile points
prior_grid(c(2, 3, 4), weights = c(1, 2, 1))
#> Prior: grid {2, 3, 4}, unequal weights

# Waning periods (t1, t2) with t1 <= t2 on a grid: a joint prior
g <- expand.grid(t1 = seq(0, 1, 0.25), t2 = seq(0, 1, 0.25))
prior_joint(g[g$t1 <= g$t2 & g$t2 > 0, ])
#> Prior: joint prior on (t1, t2), 14 rows
```
