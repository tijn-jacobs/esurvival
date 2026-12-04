# Summary of an `esurvdiff` fit

Summarises the test martingale at chosen times, as
[`survival::summary.survfit()`](https://rdrr.io/pkg/survival/man/summary.survfit.html)
does for survival curves. Each row gives, at time \\t\\, the numbers at
risk, the numbers of events so far, \\E(t)\\, its largest value
\\\max\_{s \le t} E(s)\\ so far, the p-value \\1 / \max\_{s \le t}
E(s)\\ and whether the test has rejected. Each row is a valid analysis
of the data up to \\t\\, for example at a planned interim analysis.
Without `alpha` in
[`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md),
the level is 0.05.

## Usage

``` r
# S3 method for class 'esurvdiff'
summary(object, times = NULL, ...)

# S3 method for class 'summary.esurvdiff'
print(x, digits = max(3L, getOption("digits") - 3L), ...)
```

## Arguments

- object:

  An object of class `"esurvdiff"`.

- times:

  The times for the rows. By default the event times.

- ...:

  Ignored.

- x:

  An object of class `"summary.esurvdiff"`.

- digits:

  Number of significant digits.

## Value

An object of class `"summary.esurvdiff"`: a list with the components
`call`, `n`, `events` (events per group), `group_levels`,
`weight_label`, `alpha`, `alpha_specified`, `e_supremum`,
`e_supremum_time`, `p_value`, `e_final`, `reject`,
`first_rejection_time`, `admissible` and `table`, a data frame with the
columns `time`, `at_risk1`, `at_risk2`, `events1`, `events2`, `e_value`,
`e_sup`, `p_value` and `reject`. With competing risks, the events are
those of the tested causes, and the list has the component `cause`. With
several tested causes, `table` has a column `e_<cause>` for each: the
running product of the factors of that cause. Their product is
`e_value`.

## See also

[`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md),
[`as.data.frame.esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/as.data.frame.esurvdiff.md)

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

fit <- esurvdiff(Surv(time, status) ~ arm, data = trial, L = 3)
summary(fit, times = c(0.5, 1, 1.5, 2))
#> Call: esurvdiff(formula = Surv(time, status) ~ arm, data = trial, L = 3)
#> 
#> Weight: tvp (mixture over h = 0.4481, 0.25, 0.5, 1, Inf)
#> Group 1: control (n = 150, 127 events)   Group 2: treatment (n = 150, 99 events)
#> 
#>  time at_risk1 at_risk2 events1 events2  e_value    e_sup   p_value reject
#>   0.5       99       96      51      54   0.1253    2.006 0.4984000  FALSE
#>   1.0       58       81      92      69   3.6770    3.677 0.2720000  FALSE
#>   1.5       23       47     116      83 205.5000  205.500 0.0048650   TRUE
#>   2.0        8       21     126      95 641.8000 1948.000 0.0005134   TRUE
#> 
#> Supremum of the test martingale: 1948 at t = 1.63, p-value 0.0005134
#> Final value of the test martingale: 674.3
#> Reject H0 at alpha = 0.05 (default; set `alpha` in esurvdiff()): yes, first at t = 1.038
```
