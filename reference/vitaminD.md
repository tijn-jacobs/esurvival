# Vitamin D trial with death from cancer and from other causes

Synthetic data modelled on the VITAL trial, a randomised,
placebo-controlled trial of daily vitamin D and marine omega-3 fatty
acids in 25,871 adults in the United States (Manson et al., 2019). The
data match the trial in size, follow-up and number of deaths, but
contain no data of trial participants. In the synthetic data, vitamin D
lowers the hazard of death from cancer only after a few years.

## Usage

``` r
vitaminD
```

## Format

A data frame with 25,871 rows and 3 columns:

- `time`:

  Time from randomisation to death or the end of follow-up, in years.

- `status`:

  Event indicator: `0` alive at the end of follow-up, `1` death from
  cancer, `2` death from another cause.

- `arm`:

  Treatment arm, a factor with levels `"placebo"` and `"vitamin D"`.

## Details

Death from cancer and death from another cause are competing risks. To
test the hazard of death from cancer, censor the deaths from other
causes, `Surv(time, status == 1)`, or give the status as a factor and
choose the cause with `cause` in
[`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md).
Both give the same test. With the factor status,
[`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md)
can also test both causes together.

## References

Manson, J. E., Cook, N. R., Lee, I.-M., Christen, W., Bassuk, S. S.,
Mora, S., et al. (2019). Vitamin D supplements and prevention of cancer
and cardiovascular disease. *The New England Journal of Medicine*
380:33-44.
[doi:10.1056/NEJMoa1809944](https://doi.org/10.1056/NEJMoa1809944)

## See also

`demo("vitaminD", package = "esurvival")` for the data analysis of De
Roos and Jacobs (2026) on these data.

## Examples

``` r
table(vitaminD$arm, vitaminD$status)
#>            
#>                 0     1     2
#>   placebo   12452   190   302
#>   vitamin D 12463   161   303

fit <- esurvdiff(Surv(time, status == 1) ~ arm, data = vitaminD,
                 weight = weight_delayed(t0 = c(2, 3, 4)))
fit
#> Two-sample test martingale for survival data
#> Call: esurvdiff(formula = Surv(time, status == 1) ~ arm, data = vitaminD, 
#>           weight = weight_delayed(t0 = c(2, 3, 4)))
#> 
#> Groups:
#>                            N Observed
#>   placebo              12944      190
#>   vitamin D            12927      161
#> Total events: 351 at 325 distinct times
#> Weight:       delayed effect: tvp after 3 onsets in [2, 4]
#> 
#> Running supremum     sup_t E(t) = 38.16   at t = 4.26
#> Terminal e-value     E(infinity) = 2.637
#> p-value              1/sup_t E(t) = 0.02621

# Cumulative hazards of death from cancer
plot(fit, type = "na")


# The same test, with the status as a factor
vd <- vitaminD
vd$event <- factor(vd$status, 0:2, c("censored", "cancer", "other"))
esurvdiff(Surv(time, event) ~ arm, data = vd, cause = "cancer",
          weight = weight_delayed(t0 = c(2, 3, 4)))
#> Two-sample test martingale for survival data
#> Call: esurvdiff(formula = Surv(time, event) ~ arm, data = vd, weight = weight_delayed(t0 = c(2, 
#>           3, 4)), cause = "cancer")
#> 
#> Null hypothesis: equal cause-specific hazards for cancer
#> 
#> Groups:
#>                            N   cancer
#>   placebo              12944      190
#>   vitamin D            12927      161
#> Total events: 351 at 325 distinct times
#> Not tested:   other (605 events)
#> Weight:       delayed effect: tvp after 3 onsets in [2, 4]
#> 
#> Running supremum     sup_t E(t) = 38.16   at t = 4.26
#> Terminal e-value     E(infinity) = 2.637
#> p-value              1/sup_t E(t) = 0.02621
```
