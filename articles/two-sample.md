# Two-sample survival tests with esurvival

``` r

library(esurvival)
library(survival)
```

## Introduction

`esurvival` implements two-sample tests for right-censored data, as
developed in De Roos and Jacobs (2026). The tests are based on test
martingales, a special kind of e-process whose value at any stopping
time is an e-variable. They test the null hypothesis that the two groups
have the same hazard. With competing risks, they test the null
hypothesis that the two groups have the same cause-specific hazards. The
test martingales control the type I error at every sample size. This
guarantee also holds under continuous monitoring and optional stopping.

The function `esurvdiff(Surv(time, status) ~ group, data)` is called in
the same way as
[`survdiff()`](https://rdrr.io/pkg/survival/man/survdiff.html) from the
survival package. It accepts the arguments `subset` and `na.action`. The
fitted object has the methods
[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html),
[`lines()`](https://rdrr.io/r/graphics/lines.html) and
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html).

The evidence against the null hypothesis is measured by a test
martingale $`E(t)`$. The test martingale starts at one and jumps only at
event times. Under the null hypothesis, its expectation equals one at
every stopping time. The null hypothesis is rejected at level $`\alpha`$
as soon as $`E(t)`$ reaches $`1/\alpha`$. The p-value is
$`1 / \sup_t E(t)`$. Both remain valid regardless of how often the data
are inspected.

Each test is defined by a weight function. Its value at an event may
depend only on the data observed before that event. It determines the
power of the test, but not its validity. The optimal weight function
depends on the hazard ratio $`\theta(t) = \alpha_2(t) / \alpha_1(t)`$,
where $`\alpha_j`$ denotes the hazard of group $`j`$. Group 1
corresponds to the first level of the grouping variable and group 2 to
the second. A hazard ratio below one indicates a lower hazard in group
2, for example a benefit of the treatment. The weight function and its
settings must be specified before the data are seen.

Section 1 compares the main tests under proportional hazards. Section 2
tests for a delayed effect in a synthetic trial of vitamin D. Section 3
points to further settings and to weight functions of your own. Section
4 treats competing risks, where the tests compare cause-specific
hazards.

## 1. Proportional hazards

We simulate trials with two arms of 200 subjects. The control arm has a
constant hazard of one and the treatment arm a constant hazard
$`\theta`$. Follow-up ends at a uniform time between one and two years.
Subjects drop out earlier at a rate of 0.1 per year.

### 1a. Under the null hypothesis

We start with a treatment without effect: $`\theta = 1`$.

``` r

set.seed(2026)
n_per_arm  <- 200
event      <- c(rexp(n_per_arm, rate = 1), rexp(n_per_arm, rate = 1))   # control, treatment
censoring  <- pmin(runif(2 * n_per_arm, 1, 2),                         # end of follow-up
                   rexp(2 * n_per_arm, rate = 0.1))                    # dropout
null_trial <- data.frame(time   = pmin(event, censoring),
                         status = as.integer(event <= censoring),
                         arm    = factor(rep(c("control", "treatment"), each = n_per_arm)))
table(null_trial$arm, null_trial$status)
#>            
#>               0   1
#>   control    60 140
#>   treatment  54 146
```

The log-rank test from the survival package is our reference:

``` r

logrank <- survdiff(Surv(time, status) ~ arm, data = null_trial)
logrank
#> Call:
#> survdiff(formula = Surv(time, status) ~ arm, data = null_trial)
#> 
#>                 N Observed Expected (O-E)^2/E (O-E)^2/V
#> arm=control   200      140      146     0.268     0.549
#> arm=treatment 200      146      140     0.281     0.549
#> 
#>  Chisq= 0.5  on 1 degrees of freedom, p= 0.5
```

We compare five weight functions:

- The anytime-valid log-rank test of ter Schure et al. (2024) with a
  fixed hazard ratio $`\theta = 0.7`$. It gains evidence fastest when
  the true hazard ratio is near 0.7. It loses evidence when the true
  effect is in the opposite direction.
- The same test with a prequential estimate of $`\theta`$. A prequential
  estimate uses only the events before each event and is updated after
  it. This test needs no value for $`\theta`$ and is two-sided.
- The same test with a mixture: the average of the tests over a prior on
  $`\theta`$. The log-normal prior is centred at no effect. The mixture
  therefore detects a benefit as well as a harm.
- The time-varying prequential (TVP) test. It estimates $`\theta(t)`$
  from the recent events and averages over several window widths.
  Because it assumes no shape for $`\theta(t)`$, it follows a hazard
  ratio that changes over time. It needs the planned length of follow-up
  `L`, which sets the widths
  ([`?tvp_widths`](https://tijn-jacobs.github.io/esurvival/reference/tvp_widths.md)).
  Fix `L` in the design, here at two years.
- The TVP estimate with the single width $`h = \infty`$, through
  [`weight_ph()`](https://tijn-jacobs.github.io/esurvival/reference/settings.md).
  All past events then count equally, and the estimate targets a
  constant hazard ratio.

The argument `weight` chooses the test. The default, `weight = "tvp"`,
is the TVP test:

``` r

L <- 2   # planned length of follow-up

null_anytime_fixed <- esurvdiff(Surv(time, status) ~ arm, data = null_trial,
                                weight = weight_av_logrank(0.7))
null_anytime_prequential <- esurvdiff(Surv(time, status) ~ arm, data = null_trial,
                                      weight = weight_av_logrank())
null_anytime_mixture <- esurvdiff(Surv(time, status) ~ arm, data = null_trial,
                                  weight = weight_ph(prior_lognormal(0, 0.5)))
null_tvp_infinite <- esurvdiff(Surv(time, status) ~ arm, data = null_trial,
                               weight = weight_ph())
null_tvp <- esurvdiff(Surv(time, status) ~ arm, data = null_trial, L = L)

null_tvp
#> Two-sample test martingale for survival data
#> Call: esurvdiff(formula = Surv(time, status) ~ arm, data = null_trial, 
#>           L = L)
#> 
#> Groups:
#>                            N Observed
#>   control                200      140
#>   treatment              200      146
#> Total events: 286 at 286 distinct times
#> Weight:       tvp (mixture over h = 0.2714, 0.1667, 0.3333, 0.6667, Inf)
#> 
#> Running supremum     sup_t E(t) = 5.429   at t = 0.04932
#> Terminal e-value     E(infinity) = 0.0626
#> p-value              1/sup_t E(t) = 0.1842
```

The print method reports the largest value of $`E(t)`$, its final value
and the p-value. We collect the results of all five tests:

``` r

labels <- c("Anytime-valid log-rank, theta = 0.7", "Anytime-valid log-rank, prequential",
            "Anytime-valid log-rank, mixture", "TVP, h = Inf",
            "TVP, default")
null_tests <- setNames(list(null_anytime_fixed, null_anytime_prequential,
                            null_anytime_mixture, null_tvp_infinite,
                            null_tvp),
                       labels)

summarise_tests <- function(tests) {
  data.frame(test     = names(tests),
             sup_E    = sapply(tests, function(test) test$e_supremum),
             final_E  = sapply(tests, function(test) test$e_final),
             p_value  = sapply(tests, function(test) test$p_value),
             rejected = sapply(tests, function(test) test$reject),
             row.names = NULL)
}
knitr::kable(summarise_tests(null_tests), digits = 3)
```

| test                                | sup_E | final_E | p_value | rejected |
|:------------------------------------|------:|--------:|--------:|:---------|
| Anytime-valid log-rank, theta = 0.7 | 1.298 |   0.001 |   0.770 | FALSE    |
| Anytime-valid log-rank, prequential | 5.106 |   0.098 |   0.196 | FALSE    |
| Anytime-valid log-rank, mixture     | 3.980 |   0.299 |   0.251 | FALSE    |
| TVP, h = Inf                        | 5.089 |   0.097 |   0.196 | FALSE    |
| TVP, default                        | 5.429 |   0.063 |   0.184 | FALSE    |

[`plot_testmartingales()`](https://tijn-jacobs.github.io/esurvival/reference/plot_testmartingales.md)
draws several test martingales in one figure. With `alpha = 0.05` it
adds the threshold 20 as a dashed line:

``` r

plot_testmartingales(null_tests, alpha = 0.05)
```

![](two-sample_files/figure-html/null-plot-1.png)

Under the null hypothesis the test martingales do not drift upward. Each
stays below 20 with probability at least 95%. In this trial the largest
value of any test martingale is 5.4. The test with $`\theta = 0.7`$ ends
at 0.001, because the data contradict the alternative it targets.

### 1b. Under a proportional effect

We now give the treatment the hazard ratio $`\theta = 0.6`$:

``` r

set.seed(2027)
event     <- c(rexp(n_per_arm, rate = 1), rexp(n_per_arm, rate = 0.6))   # hazard ratio 0.6
censoring <- pmin(runif(2 * n_per_arm, 1, 2), rexp(2 * n_per_arm, rate = 0.1))
proportional_trial <- data.frame(time   = pmin(event, censoring),
                                 status = as.integer(event <= censoring),
                                 arm    = factor(rep(c("control", "treatment"), each = n_per_arm)))

proportional_anytime_fixed <-
  esurvdiff(Surv(time, status) ~ arm, data = proportional_trial,
            weight = weight_av_logrank(0.7))
proportional_anytime_prequential <-
  esurvdiff(Surv(time, status) ~ arm, data = proportional_trial,
            weight = weight_av_logrank())
proportional_anytime_mixture <-
  esurvdiff(Surv(time, status) ~ arm, data = proportional_trial,
            weight = weight_ph(prior_lognormal(0, 0.5)))
proportional_tvp_infinite <-
  esurvdiff(Surv(time, status) ~ arm, data = proportional_trial,
            weight = weight_ph())
proportional_tvp <-
  esurvdiff(Surv(time, status) ~ arm, data = proportional_trial, L = L)

proportional_tests <- setNames(list(proportional_anytime_fixed,
                                    proportional_anytime_prequential,
                                    proportional_anytime_mixture,
                                    proportional_tvp_infinite,
                                    proportional_tvp),
                               labels)
knitr::kable(summarise_tests(proportional_tests), digits = 3)
```

| test                                |    sup_E |  final_E | p_value | rejected |
|:------------------------------------|---------:|---------:|--------:|:---------|
| Anytime-valid log-rank, theta = 0.7 | 6316.680 | 5995.493 |   0.000 | TRUE     |
| Anytime-valid log-rank, prequential | 1694.531 | 1550.735 |   0.001 | TRUE     |
| Anytime-valid log-rank, mixture     | 3162.426 | 2907.424 |   0.000 | TRUE     |
| TVP, h = Inf                        | 1688.157 | 1546.188 |   0.001 | TRUE     |
| TVP, default                        | 1519.417 | 1354.788 |   0.001 | TRUE     |

``` r

plot_testmartingales(proportional_tests, alpha = 0.05)
```

![](two-sample_files/figure-html/ph-data-1.png)

The test martingales now grow, and they grow faster when the weight
function matches the effect better. The test with $`\theta = 0.7`$ grows
fastest, because 0.7 is close to the true hazard ratio. The other tests
need no value for $`\theta`$.
[`summary()`](https://rdrr.io/r/base/summary.html) shows a test at
chosen times, for example at planned interim analyses:

``` r

summary(proportional_tvp, times = c(0.5, 1, 1.5, 2))
#> Call: esurvdiff(formula = Surv(time, status) ~ arm, data = proportional_trial, 
#>           L = L)
#> 
#> Weight: tvp (mixture over h = 0.2714, 0.1667, 0.3333, 0.6667, Inf)
#> Group 1: control (n = 200, 152 events)   Group 2: treatment (n = 200, 111 events)
#> 
#>  time at_risk1 at_risk2 events1 events2   e_value    e_sup   p_value reject
#>   0.5      112      136      78      59    0.8973    2.681 0.3730000  FALSE
#>   1.0       59       94     130      95   46.8000  110.900 0.0090210   TRUE
#>   1.5       17       35     149     109  617.2000  904.100 0.0011060   TRUE
#>   2.0        0        0     152     111 1355.0000 1519.000 0.0006581   TRUE
#> 
#> Supremum of the test martingale: 1519 at t = 1.646, p-value 0.0006581
#> Final value of the test martingale: 1355
#> Reject H0 at alpha = 0.05 (default; set `alpha` in esurvdiff()): yes, first at t = 0.8909
```

Each row is a valid analysis of the data up to that time. The TVP test
reaches 20 after 0.89 years. A trial monitored with this test could have
stopped then.

## 2. Delayed effects

Some treatments act only after some time. A treatment that prevents
death from cancer, for example, may need years to change the course of a
tumour. Before the onset of the effect, the hazards of the two arms are
equal. The events in that period carry no information about the effect.
A test that weights all events equally dilutes the evidence of the later
events.

### 2a. The data

The package includes `vitaminD`, a synthetic trial modelled on the VITAL
trial of vitamin D supplements (Manson et al., 2019). It has 25,871
participants with up to six years of follow-up. The column `status` is 1
for death from cancer, 2 for death from another cause and 0 at the end
of follow-up. We test the effect on death from cancer and censor the
deaths from other causes:

``` r

table(vitaminD$arm, vitaminD$status)
#>            
#>                 0     1     2
#>   placebo   12452   190   302
#>   vitamin D 12463   161   303
```

The Nelson–Aalen estimates show the cumulative hazard of death from
cancer in each arm:

``` r

vitamin_nelson_aalen <- survfit(Surv(time, status == 1) ~ arm, data = vitaminD)
plot(vitamin_nelson_aalen, fun = "cumhaz", col = c("grey40", "firebrick"), lwd = 2,
     conf.int = FALSE, mark.time = FALSE, xlab = "Time (years)", ylab = "Cumulative hazard")
legend("topleft", levels(vitaminD$arm), col = c("grey40", "firebrick"), lwd = 2, bty = "n")
```

![](two-sample_files/figure-html/vd-na-1.png)

The curves are close during the first years and separate afterwards. The
log-rank test does not detect this difference:

``` r

vitamin_logrank <- survdiff(Surv(time, status == 1) ~ arm, data = vitaminD)
vitamin_logrank
#> Call:
#> survdiff(formula = Surv(time, status == 1) ~ arm, data = vitaminD)
#> 
#>                   N Observed Expected (O-E)^2/E (O-E)^2/V
#> arm=placebo   12944      190      176      1.19      2.39
#> arm=vitamin D 12927      161      175      1.19      2.39
#> 
#>  Chisq= 2.4  on 1 degrees of freedom, p= 0.1
```

Its p-value is 0.12. The log-rank test weights the early deaths as much
as the later ones, although the early deaths carry no information about
the effect.

### 2b. Tests for a delayed effect

[`weight_delayed()`](https://tijn-jacobs.github.io/esurvival/reference/settings.md)
assumes a hazard ratio of one before an onset $`t_0`$ and $`\theta`$
afterwards. The onset is clinical knowledge, fixed in the design, and
has no default. We take two, three and four years as plausible onsets.
`weight_delayed(t0 = c(2, 3, 4))` builds one test per onset and averages
the three test martingales. Each test estimates $`\theta`$ from the
events after its onset. The argument `theta_range = c(0, 1)` restricts
the estimate to a benefit. A prior on $`\theta`$ replaces the estimate
by a mixture. We use the Beta(5, 5) prior, which bets aggressively on a
substantial benefit. It lies between 0 and 1 and is centred at a hazard
ratio of 0.5.

We compare these three tests with two tests that assume no onset. The
anytime-valid log-rank test with a prequential estimate targets
proportional hazards. The TVP test follows any hazard ratio over time.
We set its planned length of follow-up at six years:

``` r

vitamin_anytime_prequential <-
  esurvdiff(Surv(time, status == 1) ~ arm, data = vitaminD,
            weight = weight_av_logrank())
vitamin_tvp <-
  esurvdiff(Surv(time, status == 1) ~ arm, data = vitaminD, L = 6)
vitamin_delayed <-
  esurvdiff(Surv(time, status == 1) ~ arm, data = vitaminD,
            weight = weight_delayed(t0 = c(2, 3, 4)))
vitamin_benefit <-
  esurvdiff(Surv(time, status == 1) ~ arm, data = vitaminD,
            weight = weight_delayed(t0 = c(2, 3, 4), theta_range = c(0, 1)))
vitamin_mixture <-
  esurvdiff(Surv(time, status == 1) ~ arm, data = vitaminD,
            weight = weight_delayed(t0 = c(2, 3, 4), theta = prior_beta(5, 5)))

vitamin_tests <- list("Anytime-valid log-rank, prequential" = vitamin_anytime_prequential,
                      "TVP, default"                        = vitamin_tvp,
                      "Delayed, estimate"                   = vitamin_delayed,
                      "Delayed, estimate, benefit"          = vitamin_benefit,
                      "Delayed, Beta(5, 5) mixture"         = vitamin_mixture)
knitr::kable(summarise_tests(vitamin_tests), digits = 3)
```

| test                                |  sup_E | final_E | p_value | rejected |
|:------------------------------------|-------:|--------:|--------:|:---------|
| Anytime-valid log-rank, prequential |  2.004 |   0.212 |   0.499 | FALSE    |
| TVP, default                        |  1.983 |   0.137 |   0.504 | FALSE    |
| Delayed, estimate                   | 38.160 |   2.637 |   0.026 | TRUE     |
| Delayed, estimate, benefit          | 38.216 |   2.736 |   0.026 | TRUE     |
| Delayed, Beta(5, 5) mixture         | 41.614 |  14.678 |   0.024 | TRUE     |

``` r

plot_testmartingales(vitamin_tests, alpha = 0.05)
```

![](two-sample_files/figure-html/vd-tests-1.png)

The delayed-effect tests stay at one until the earliest onset of two
years, because their weight function is zero before it. The
delayed-effect test with an estimate has the p-value 0.026, and the
mixture 0.024. The tests without an onset have the p-values 0.5 and 0.5.

The type `"components"` of
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the test
martingale of each onset in grey and their average in black. It shows
which onsets carry the evidence:

``` r

plot(vitamin_delayed, type = "components")
```

![](two-sample_files/figure-html/vd-components-1.png)

[`summary()`](https://rdrr.io/r/base/summary.html) gives the state of
the test at yearly looks:

``` r

summary(vitamin_delayed, times = 1:6)
#> Call: esurvdiff(formula = Surv(time, status == 1) ~ arm, data = vitaminD, 
#>           weight = weight_delayed(t0 = c(2, 3, 4)))
#> 
#> Weight: delayed effect: tvp after 3 onsets in [2, 4]
#> Group 1: placebo (n = 12944, 190 events)   Group 2: vitamin D (n = 12927, 161 events)
#> 
#>  time at_risk1 at_risk2 events1 events2 e_value  e_sup p_value reject
#>     1    12837    12836      38      33  1.0000  1.000 1.00000  FALSE
#>     2    12758    12738      69      64  1.0000  1.000 1.00000  FALSE
#>     3    12671    12642     101     102  0.7375  2.441 0.40960  FALSE
#>     4    12299    12287     138     134  0.4214  3.702 0.27020  FALSE
#>     5     8019     8059     171     150  1.1800 38.160 0.02621   TRUE
#>     6      857      891     190     161  2.6370 38.160 0.02621   TRUE
#> 
#> Supremum of the test martingale: 38.16 at t = 4.26, p-value 0.02621
#> Final value of the test martingale: 2.637
#> Reject H0 at alpha = 0.05 (default; set `alpha` in esurvdiff()): yes, first at t = 4.252
```

The test martingale first reaches 20 after 4.3 years. A trial monitored
with this test could have stopped then.

### 2c. Your own hazard-ratio function: a smooth onset

[`hr_delayed()`](https://tijn-jacobs.github.io/esurvival/reference/hazard_ratios.md)
assumes that the effect starts at once. A gradual onset is often more
plausible. We write it as an R function of the time and its parameters:

``` r

hr_smooth <- function(t, t0, s, theta) theta^plogis((t - t0) / s)
```

The log hazard ratio moves from zero to $`\log\theta`$ around the onset
$`t_0`$. The parameter $`s`$ sets the length of the transition. As
$`s \to 0`$, the function becomes the step of
[`hr_delayed()`](https://tijn-jacobs.github.io/esurvival/reference/hazard_ratios.md):

``` r

curve(hr_delayed(x, t0 = 3, theta = 0.6), from = 0, to = 6, n = 1001, lwd = 2,
      col = "grey40", ylim = c(0.5, 1.05), xlab = "Time (years)", ylab = "Hazard ratio")
curve(hr_smooth(x, t0 = 3, s = 0.5, theta = 0.6), add = TRUE, lwd = 2, col = "firebrick")
legend("bottomleft", c("hr_delayed(t0 = 3, theta = 0.6)", "hr_smooth(t0 = 3, s = 0.5, theta = 0.6)"),
       col = c("grey40", "firebrick"), lwd = 2, bty = "n")
```

![](two-sample_files/figure-html/hr-smooth-plot-1.png)

[`weight_oracle()`](https://tijn-jacobs.github.io/esurvival/reference/weight_oracle.md)
turns such a function into a test. Each parameter gets a value, a set of
values or a prior. The mixture runs over all combinations, here
$`3 \times 3 \times 10 = 90`$ components:

``` r

smooth_weight  <- weight_oracle(hr_smooth,
                                params = list(t0    = c(2, 3, 4),
                                              s     = c(0.25, 0.5, 1),
                                              theta = prior_beta(5, 5, n = 10)))
vitamin_smooth <- esurvdiff(Surv(time, status == 1) ~ arm, data = vitaminD,
                            weight = smooth_weight)
vitamin_smooth
#> Two-sample test martingale for survival data
#> Call: esurvdiff(formula = Surv(time, status == 1) ~ arm, data = vitaminD, 
#>           weight = smooth_weight)
#> 
#> Groups:
#>                            N Observed
#>   placebo              12944      190
#>   vitamin D            12927      161
#> Total events: 351 at 325 distinct times
#> Weight:       oracle, hr_smooth (mixture over 90 components)
#> 
#> Running supremum     sup_t E(t) = 5.809   at t = 5.708
#> Terminal e-value     E(infinity) = 4.886
#> p-value              1/sup_t E(t) = 0.1721
```

The test with a smooth onset has the p-value 0.17. Any vectorised
function of the time and its parameters works the same way. Because the
test martingales of the components run in C++, mixtures over thousands
of components stay fast.

## 3. Further settings and your own weight functions

Two more ready-made weight functions cover other shapes of the hazard
ratio:

- `weight_waning(L = )` for an effect that wanes over time;
- `weight_crossing(L = )` for hazards that cross.

[`weight_mixture()`](https://tijn-jacobs.github.io/esurvival/reference/weights.md)
combines tests, because an average of test martingales is again a test
martingale. With two components and equal weights, the combined test
martingale is at least half of each component. We combine the
delayed-effect test with the anytime-valid log-rank test:

``` r

combined_weight  <- weight_mixture(weight_delayed(t0 = c(2, 3, 4)), weight_av_logrank())
vitamin_combined <- esurvdiff(Surv(time, status == 1) ~ arm, data = vitaminD,
                              weight = combined_weight)
vitamin_combined$p_value
#> [1] 0.05223406
```

Because the combined test martingale is at least half of the
delayed-effect test martingale, its p-value is at most twice the p-value
0.026 of the delayed-effect test. Here the p-value is 0.052. The
combined test pays this price for its power under proportional hazards.
A combination is useful only when both components are plausible in
advance.

A weight function of your own takes the history `state` before each
event. `state` holds, among others, the time `t`, the numbers at risk
`Y1` and `Y2`, the Kaplan–Meier and Nelson–Aalen estimates and the past
events.
[`weight_function()`](https://tijn-jacobs.github.io/esurvival/reference/weights.md)
turns it into a weight function that
[`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md)
accepts. With `vectorised = TRUE` the function is called once for all
events, and the test martingale runs in C++. As an example, we write the
oracle weight function for an onset at three years and a hazard ratio of
0.75 afterwards. It gives the same test as
`weight_delayed(t0 = 3, theta = 0.75)`:

``` r

own_weight <- function(state) {
  ifelse(state$t < 3, 0, 0.25 * state$Y1 * state$Y2 / (state$Y1 + 0.75 * state$Y2))
}
vitamin_own <- esurvdiff(Surv(time, status == 1) ~ arm, data = vitaminD,
                         weight = weight_function(own_weight, label = "onset 3, theta 0.75",
                                                  vectorised = TRUE))
vitamin_fixed <- esurvdiff(Surv(time, status == 1) ~ arm, data = vitaminD,
                           weight = weight_delayed(t0 = 3, theta = 0.75))
all.equal(vitamin_own$events$e_value, vitamin_fixed$events$e_value)
#> [1] TRUE
```

A weight function must return a value between $`-Y_1`$ and $`Y_2`$ at
every event.
[`?esurvdiff`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md)
gives the rules and the full contents of `state`.

## 4. Competing risks

In `vitaminD` a participant can die from cancer or from another cause.
These are competing risks: a death from one cause prevents the death
from the other. The cause-specific hazard of a cause is the rate of
deaths from that cause among the participants who are still alive. For a
set of causes, the null hypothesis is that the cause-specific hazards of
these causes are equal in the two groups.
[`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md)
tests this null hypothesis for one cause, for several causes or for all
causes (De Roos and Jacobs, 2026).

- One cause: the hazards of the other causes are left free. Section 2
  tested this null hypothesis for death from cancer.
- All causes, the global null hypothesis: the time and the cause of
  death have the same distribution in both groups.

Each tested cause $`k`$ has its own weight function $`W_k`$, which is
applied at the events of that cause. An event of a cause that is not
tested only removes the participant from the risk set. The test
martingale is the product of the test martingales of the tested causes.
The optimal $`W_k`$ depends on the cause-specific hazard ratio
$`\theta_k(t)`$, so every weight function of the earlier sections can be
used for a cause.

A rejection is evidence of a difference in cause-specific hazards. It is
not by itself evidence about the cumulative incidence of a cause, which
depends on the hazards of all causes.

### 4a. One cause and all causes

The status is given as a factor whose first level is censoring, as in
[`survfit()`](https://rdrr.io/pkg/survival/man/survfit.html). The
argument `cause` selects the causes to test:

``` r

vitamin <- vitaminD
vitamin$event <- factor(vitamin$status, levels = 0:2,
                        labels = c("censored", "cancer", "other"))

vitamin_cancer <- esurvdiff(Surv(time, event) ~ arm, data = vitamin, cause = "cancer",
                            weight = weight_delayed(t0 = c(2, 3, 4)), alpha = 0.05)
all.equal(vitamin_cancer$events$e_value, vitamin_delayed$events$e_value)
#> [1] TRUE
```

With `cause = "cancer"` the test is the test of Section 2, in which the
deaths from other causes are censored.

Without `cause`, all causes are tested. A single weight function is then
used for every cause, each with its own estimates. A list named by the
causes gives each cause its own weight function. We keep the
delayed-effect test for death from cancer. For death from other causes
we have no reason to expect a delay, and we use the plug-in test for
proportional hazards:

``` r

vitamin_global <- esurvdiff(Surv(time, event) ~ arm, data = vitamin,
                            weight = list(cancer = weight_delayed(t0 = c(2, 3, 4)),
                                          other  = weight_ph()),
                            alpha = 0.05)
vitamin_global
#> Two-sample test martingale for survival data
#> Call: esurvdiff(formula = Surv(time, event) ~ arm, data = vitamin, 
#>           weight = list(cancer = weight_delayed(t0 = c(2, 3, 4)), other = weight_ph()), 
#>           alpha = 0.05)
#> 
#> Null hypothesis: equal cause-specific hazards for cancer, other (all causes)
#> 
#> Groups:
#>                            N   cancer    other
#>   placebo              12944      190      302
#>   vitamin D            12927      161      303
#> Total events: 956 at 775 distinct times
#> Weights:
#>   cancer  delayed effect: tvp after 3 onsets in [2, 4]
#>   other   tvp (h = Inf)
#> 
#> Running supremum     sup_t E(t) = 3.038   at t = 4.26
#> Terminal e-value     E(infinity) = 0.1541
#> p-value              1/sup_t E(t) = 0.3291
```

`plot(type = "causes")` shows the contribution of each cause and their
product, the test martingale:

``` r

plot(vitamin_global, type = "causes")
```

![](two-sample_files/figure-html/cr-causes-1.png)

The global test does not reject, although the test for death from cancer
does. In these data vitamin D has no effect on death from other causes.
The test martingale of that cause therefore tends to decrease, and it
pulls the product down: it ends at 0.058. Testing more causes costs
power when some of them carry no effect. Which causes to test is a
choice for the protocol.

At a time with deaths from both causes, the causes are processed in the
order of `cause`, by default the order of the factor levels. The test is
valid for every order.
[`?esurvdiff`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md)
gives the details.

### 4b. Opposite effects

The global test gains when the causes respond differently to treatment.
Suppose a treatment lowers the hazard of death from cancer and raises
the hazard of death from other causes. We simulate such a trial with 400
participants per arm. The hazard ratio is 0.7 for death from cancer and
1.5 for death from other causes, and the all-cause hazards of the two
arms are equal:

``` r

set.seed(2028)
arm_size <- 400
arm      <- rep(c("control", "treatment"), each = arm_size)
cancer_time <- rexp(2 * arm_size, rate = ifelse(arm == "control", 0.50, 0.35))
other_time  <- rexp(2 * arm_size, rate = ifelse(arm == "control", 0.30, 0.45))
censor_time <- runif(2 * arm_size, 2, 4)
event_time  <- pmin(cancer_time, other_time)

opposite <- data.frame(
  time  = pmin(event_time, censor_time),
  event = factor(ifelse(censor_time < event_time, "censored",
                        ifelse(cancer_time < other_time, "cancer", "other")),
                 levels = c("censored", "cancer", "other")),
  arm   = arm
)
table(opposite$arm, opposite$event)
#>            
#>             censored cancer other
#>   control         56    225   119
#>   treatment       53    160   187
```

The test of the all-cause hazards uses the same weight function for the
deaths from both causes. It is the test of the earlier sections with all
deaths as events. The global test estimates a hazard ratio for each
cause:

``` r

opposite_tests <- list(
  "all-cause"         = esurvdiff(Surv(time, event != "censored") ~ arm, data = opposite,
                                  weight = weight_ph(), alpha = 0.05),
  "global"            = esurvdiff(Surv(time, event) ~ arm, data = opposite,
                                  weight = weight_ph(), alpha = 0.05),
  "cancer only"       = esurvdiff(Surv(time, event) ~ arm, data = opposite, cause = "cancer",
                                  weight = weight_ph(), alpha = 0.05),
  "other causes only" = esurvdiff(Surv(time, event) ~ arm, data = opposite, cause = "other",
                                  weight = weight_ph(), alpha = 0.05)
)
knitr::kable(summarise_tests(opposite_tests), digits = 3)
```

| test              |    sup_E |  final_E | p_value | rejected |
|:------------------|---------:|---------:|--------:|:---------|
| all-cause         |    1.000 |    0.048 |   1.000 | FALSE    |
| global            | 4976.173 | 2264.027 |   0.000 | TRUE     |
| cancer only       |  216.759 |   27.007 |   0.005 | TRUE     |
| other causes only |  101.212 |   83.833 |   0.010 | TRUE     |

``` r

plot_testmartingales(opposite_tests, alpha = 0.05)
```

![](two-sample_files/figure-html/cr-opposite-1.png)

In the all-cause test the two effects cancel, and its test martingale
does not grow. The global test collects the evidence of both causes: its
test martingale is the product of those of the two causes. The
cause-specific cumulative hazards show the opposite effects:

``` r

plot(opposite_tests[["global"]], type = "na")
```

![](two-sample_files/figure-html/cr-na-1.png)

## In practice

- Take the weight function and its settings from the protocol: the
  planned length of follow-up `L`, the plausible onsets and the priors.
- Fix these choices before seeing the data.
- Monitor $`E(t)`$ after every event or at interim analyses, and stop
  when it reaches $`1/\alpha`$.
- Report the p-value $`1 / \sup_t E(t)`$.

## References

De Roos, D. and Jacobs, T. (2026). Test martingales for right-censored
data. Manuscript in preparation.
<https://tijn-jacobs.github.io/test-martingales-survival/>

Manson, J. E., Cook, N. R., Lee, I.-M., Christen, W., Bassuk, S. S.,
Mora, S., et al. (2019). Vitamin D supplements and prevention of cancer
and cardiovascular disease. *The New England Journal of Medicine*
380:33-44. <https://doi.org/10.1056/NEJMoa1809944>

ter Schure, J., Pérez-Ortiz, M. F., Ly, A. and Grünwald, P. (2024). The
anytime-valid logrank test: error control under continuous monitoring
with unlimited horizon. *The New England Journal of Statistics in Data
Science* 2(2):190-214.
