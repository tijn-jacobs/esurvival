# Default window widths of the time-varying prequential estimator

The window widths over which the time-varying prequential (TVP) test
averages by default: \$\$\\L n^{-1/3},\\ L/12,\\ L/6,\\ L/3,\\
\infty\\.\$\$ The width \\L n^{-1/3}\\ shrinks with the sample size and
balances the variance and the bias of the estimate. The fixed widths
follow slow changes of the hazard ratio, and \\\infty\\ suits a constant
hazard ratio. To change the grid, start from it, for example
`h = c(tvp_widths(L, n), L / 24)`.

## Usage

``` r
tvp_widths(L, n)
```

## Arguments

- L:

  The planned length of follow-up, in the time unit of the data. Fix it
  in the design, not from the observed follow-up.

- n:

  The total sample size of the two groups.

## Value

A numeric vector of five window widths.

## See also

[`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md)

## Examples

``` r
tvp_widths(L = 5, n = 400)
#> [1] 0.6786044 0.4166667 0.8333333 1.6666667       Inf
```
