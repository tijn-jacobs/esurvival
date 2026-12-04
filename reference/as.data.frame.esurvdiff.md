# Event table of an `esurvdiff` fit as a data frame

Returns the table `events` of the fit, one row per event time, or per
event time and tested cause with competing risks (see
[`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md)).
Two columns are added: `e_sup`, the largest value of \\E(t)\\ so far,
and the p-value `p_value`, equal to `1 / e_sup`.

## Usage

``` r
# S3 method for class 'esurvdiff'
as.data.frame(x, row.names = NULL, optional = FALSE, ...)
```

## Arguments

- x:

  An object of class `"esurvdiff"`.

- row.names, optional:

  Passed to
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html).

- ...:

  Ignored.

## Value

A data frame with the columns of `x$events` (`t`, `Y1`, `Y2`, `d1`,
`d2`, `W`, `e_factor`, `e_value` and, when available, `theta_hat` and
`cause`), followed by `e_sup` and `p_value`.

## See also

[`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md),
[`summary.esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/summary.esurvdiff.md)
