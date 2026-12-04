# Two-sample test with a test martingale

Tests whether two groups of right-censored survival times have the same
hazard. With competing risks, it tests whether they have the same
cause-specific hazards, for one cause, several causes or all causes. The
test martingale \\E(t)\\ starts at one and changes at every event. The
test rejects at level \\\alpha\\ as soon as \\E(t)\\ reaches
\\1/\alpha\\. The type I error is at most \\\alpha\\ at every sample
size, also when the data are inspected after every event.

## Usage

``` r
esurvdiff(
  formula,
  data,
  subset,
  na.action,
  weight = "tvp",
  ...,
  cause = NULL,
  alpha = 0.05
)
```

## Arguments

- formula:

  `Surv(time, status) ~ group`, with a grouping variable that takes
  exactly two values. The first sorted value is group 1 and the second
  is group 2. For competing risks, `status` is a factor whose first
  level is censoring and whose other levels are the causes (see the
  section Competing risks).

- data:

  Optional data frame in which to evaluate `formula`.

- subset:

  Optional expression selecting the rows of `data` to use, as in
  [`survival::survdiff()`](https://rdrr.io/pkg/survival/man/survdiff.html).

- na.action:

  Function for missing values in the variables of `formula`, as in
  [`survival::survdiff()`](https://rdrr.io/pkg/survival/man/survdiff.html).
  The default, from `getOption("na.action")`, is usually
  [`stats::na.omit()`](https://rdrr.io/r/stats/na.fail.html).

- weight:

  The weight of the test martingale (see Details). The default `"tvp"`
  is the time-varying prequential (TVP) test. It needs the planned
  length of follow-up `L` in `...`. Other choices: the shortcuts
  `"logrank"` and `"av_logrank"`, a weight from
  [weights](https://tijn-jacobs.github.io/esurvival/reference/weights.md),
  [settings](https://tijn-jacobs.github.io/esurvival/reference/settings.md)
  or
  [`weight_oracle()`](https://tijn-jacobs.github.io/esurvival/reference/weight_oracle.md),
  or a function of `state`. For competing risks, a single weight is used
  for every tested cause, each with its own estimates. A list of
  weights, named by the causes, gives each cause its own weight.

- ...:

  Arguments of a shortcut weight:

  - `theta` for `"av_logrank"`: the hazard ratio under the alternative.
    Without `theta`, it is estimated from the earlier events.

  - `L`, `h` and `a` for `"tvp"`: the planned length of follow-up, the
    window widths and the shrinkage constant.

  - `t0` and `theta_range` for both: an onset and a range for the
    estimated hazard ratio.

  See
  [`weight_av_logrank()`](https://tijn-jacobs.github.io/esurvival/reference/weights.md)
  and
  [`weight_tvp()`](https://tijn-jacobs.github.io/esurvival/reference/weights.md)
  for details.

- cause:

  For competing risks: the causes to test, as names or as positions
  among the causes. The default, also written `"all"`, tests all causes.
  It comes after `...` and must be named in full.

- alpha:

  Significance level. Default `0.05`. It comes after `...` and must be
  named in full.

## Value

An object of class `"esurvdiff"`, a list with the components:

- `call`, `formula`:

  The matched call and the formula.

- `n`, `group_levels`:

  The group sizes and the two values of the grouping variable.

- `events`:

  A data frame with one row per event time and the columns `t`, `Y1`,
  `Y2`, `d1`, `d2`, `W` (the weight just before `t`), `e_factor` (the
  factor at `t`) and `e_value` (\\E(t)\\). For an oracle weight, with a
  fixed or an estimated hazard ratio, the column `theta_hat` holds the
  hazard ratio of the weight. With competing risks there is one row per
  event time and tested cause, in the order of processing, and a column
  `cause`; the other columns refer to that cause.

- `e_supremum`, `e_supremum_time`:

  The largest value of \\E(t)\\, including \\E(0) = 1\\, and the first
  time at which it is reached.

- `p_value`:

  The p-value \\1 \wedge 1 / \sup_t E(t)\\, valid under continuous
  monitoring.

- `e_final`:

  The final value of \\E(t)\\. Final values of independent trials may be
  multiplied.

- `alpha`, `reject`, `first_rejection_time`:

  The level, whether \\E(t)\\ reached \\1/\alpha\\, and the first time
  it did.

- `alpha_specified`:

  `TRUE` if `alpha` was given. Plots then draw the line \\1/\alpha\\.

- `admissible`:

  `TRUE` if every factor was nonnegative.

- `weight`, `weight_label`:

  The weight and its description. With several causes, a list of weights
  named by the causes.

- `censored`:

  A data frame with the censoring times `t` and their `group`.

- `components`:

  For a mixture with at most 200 components: the test martingales of the
  components (`e_value`, one column each), their `labels` and their
  `prior` weights. `NULL` otherwise, and with several causes.

- `cause`, `causes`:

  With competing risks: the tested causes, in the order of processing,
  and all causes. `NULL` otherwise.

- `per_cause`:

  With competing risks: `e_value`, a matrix with one column per tested
  cause and the rows of `events`, holding the running product of the
  factors of that cause, and `weight_label`, the description of the
  weight of each cause. The product of the columns is \\E(t)\\.

- `competing`:

  With competing risks: a data frame with the times `t`, the `group` and
  the `cause` of the events of the causes that are not tested.

- `na.action`:

  The rows removed for missing values, if any.

## Details

Notation: \\\alpha_j(t)\\ is the hazard of group \\j\\, and \\\theta(t)
= \alpha_2(t) / \alpha_1(t)\\ is the hazard ratio of group 2 to group 1.
\\Y_j(t)\\ is the number at risk in group \\j\\ just before \\t\\, \\Y =
Y_1 + Y_2\\, and \\d_j(t)\\ is the number of events in group \\j\\ at
\\t\\.

At an event in group 1, \\E(t)\\ is multiplied by \\1 + W(t)/Y_1(t)\\.
At an event in group 2, it is multiplied by \\1 - W(t)/Y_2(t)\\. The
weight \\W(t)\\ may use only the data before \\t\\. It must satisfy
\\-Y_1 \le W \le Y_2\\, so that every factor is nonnegative. The oracle
weight at the hazard ratio \\\theta\\ is \$\$W = \frac{(1 - \theta) Y_1
Y_2}{Y_1 + \theta Y_2}.\$\$ It makes \\E(t)\\ grow fastest when
\\\theta\\ is the true hazard ratio. For \\\theta \< 1\\ it is positive,
and \\E(t)\\ grows at events in group 1.

The `"tvp"` weight is the oracle weight at an estimate of \\\theta(t)\\
from the events before \\t\\. For a window width \\h \in (0, \infty\]\\
the estimate is \$\$\widehat\theta_h(t) = \frac{a + \sum\_{u \< t}
e^{-(t-u)/h}\\ d_2(u)\\(Y_1(u) - d_1(u)) / Y(u)} {a + \sum\_{u \< t}
e^{-(t-u)/h}\\ d_1(u)\\(Y_2(u) - d_2(u)) / Y(u)},\$\$ where \\u\\ runs
over the earlier event times. The factor \\e^{-(t-u)/h}\\ gives the
recent events the most weight. The shrinkage constant \\a\\ (default
\\1/2\\) pulls the estimate toward one when the window holds few events.
For \\h = \infty\\ and \\a = 0\\ this is the Mantel–Haenszel estimate of
a constant hazard ratio. By default, \\E(t)\\ is the average of the test
martingales over the widths
[`tvp_widths()`](https://tijn-jacobs.github.io/esurvival/reference/tvp_widths.md).

A weight from
[`weight_mixture()`](https://tijn-jacobs.github.io/esurvival/reference/weights.md),
or from
[`weight_oracle()`](https://tijn-jacobs.github.io/esurvival/reference/weight_oracle.md)
with a prior, averages several test martingales. The average is again a
test martingale.

At a tied event time, the tied events are processed one at a time, and
the result is averaged over all their orders. A recursion computes this
average exactly. The test stays valid, and the result does not depend on
the row order of the data. Subjects censored at a tied time stay in the
risk set, as in the `survival` package.

## Competing risks

With several causes of failure, give the status as a factor whose first
level is censoring, as in
[`survival::survfit()`](https://rdrr.io/pkg/survival/man/survfit.html).
The cause-specific hazard \\\alpha\_{j,k}(t)\\ is the rate of events of
cause \\k\\ in group \\j\\ among the subjects still at risk. For a set
\\S\\ of causes, chosen with `cause`, the null hypothesis is
\$\$H\_{0,S}: \alpha\_{1,k}(t) = \alpha\_{2,k}(t) \quad \textrm{for all
} t \textrm{ and all } k \in S.\$\$ One cause gives the test of that
cause, with the hazards of the other causes left free. All causes, the
default, give the global test: the time and the cause of the event have
the same distribution in both groups.

Each cause \\k\\ in \\S\\ has its own weight \\W_k\\. At an event of
cause \\k\\, \\E(t)\\ is multiplied by \\1 + W_k(t)/Y_1(t)\\ or \\1 -
W_k(t)/Y_2(t)\\. An event of a cause outside \\S\\ only removes the
subject from the risk set. \\E(t)\\ is therefore the product over \\k
\in S\\ of the test martingales of the causes. It is a test martingale
for \\H\_{0,S}\\ (De Roos and Jacobs, 2026). The oracle weight of cause
\\k\\ uses the cause-specific hazard ratio \\\theta_k = \alpha\_{2,k} /
\alpha\_{1,k}\\, so the estimates and priors of a weight refer to
\\\theta_k\\.

Three remarks on the use:

- `cause = k` gives exactly the test of `Surv(time, status == k)`, in
  which the events of the other causes are censored.

- The same weight \\W\\ for all causes gives the test of the all-cause
  hazards: `Surv(time, status != censoring level)`. Separate weights can
  gain when the causes respond differently to treatment. If treatment
  lowers one cause-specific hazard and raises another, the effects
  cancel in the all-cause test and add up in the global test. The price
  is that every cause is estimated from its own events.

- A rejection concerns the cause-specific hazards. It says nothing by
  itself about the cumulative incidence of a cause, which depends on the
  hazards of all causes.

Tied times: events of one cause at the same time are averaged over their
orders, as above. Subjects who are censored, or who fail from a cause
outside \\S\\, at an event time stay in the risk set at that time. If
events of two causes in \\S\\ fall on the same time, the causes are
processed in the order of `cause` (by default the order of the factor
levels): the events of the first cause have left the risk set of the
second. The test is valid for every order. The result depends on the
order only through such times. For this reason the part of one cause in
a fit with several causes can differ slightly from the fit of that cause
alone. To test one cause, fit it alone.

## Your own weight

A function of one argument `state` returns the weight. `state` is a list
with the history before the current event:

- `t`:

  The current event time.

- `Y1`, `Y2`, `Y`:

  The numbers at risk in group 1, group 2 and in total.

- `n1`, `n2`:

  The group sizes at the start.

- `A1_hat`, `A2_hat`:

  The Nelson–Aalen estimates of the cumulative hazards.

- `S1_hat`, `S2_hat`, `S_hat`:

  The Kaplan–Meier estimates of the survival functions of group 1, group
  2 and the pooled sample.

- `E`:

  The test martingale just before \\t\\.

- `past`:

  A data frame with one row per earlier event time and the columns `t`,
  `Y1`, `Y2`, `d1` and `d2`.

- `censored`:

  A data frame with one row per earlier censoring and the columns `t`
  and `group`.

- `d1_tie`, `d2_tie`:

  The numbers of tied events at \\t\\ already processed in group 1 and
  group 2. Zero without ties.

- `k`:

  The number of the current step, counting tied events separately.

- `cause`:

  For competing risks: the cause of the current event. `NULL` otherwise.

At a tied time the function is called once for each combination of
`d1_tie` and `d2_tie`. The risk sets, the estimates and `k` include the
tied events already processed. `past`, `censored` and `E` refer to the
start of the tied time.

With competing risks the function is called for the events of each
tested cause. The counts and estimates in `state` are those of the
cause-specific counting process of `state$cause`: `past`, `A1_hat`,
`A2_hat`, `d1_tie`, `d2_tie` and `k` count the events of that cause
only, and `censored` holds every earlier end of follow-up without such
an event. `S1_hat`, `S2_hat` and `S_hat` are then not survival
probabilities.

Three rules keep the test valid:

- Use the data only through `state`. A closure over the data set, or
  over the last follow-up time, breaks the type I error guarantee.
  Constants fixed in advance are fine.

- Keep no information between calls. At tied times the calls come in
  reverse order.

- Return a weight with \\-Y_1 \le W \le Y_2\\. Outside this range the
  factor is set to machine epsilon, the fit is flagged with
  `admissible = FALSE`, and the guarantee is lost.

Every test martingale for equal hazards comes from some weight (De Roos
and Jacobs, 2026). A function of `state` can therefore express any such
test.

Built-in weights, oracle weights and their mixtures run in C++. A
function of `state` runs in an R loop. This is fast enough for one
trial, but slow for large simulation studies. A function that does not
use `past`, `censored` or `E` can run in C++ through
`weight_function(fun, vectorised = TRUE)`.

## References

De Roos, D. and Jacobs, T. (2026). Test martingales for right-censored
data. Manuscript in preparation.
<https://tijn-jacobs.github.io/test-martingales-survival/>

## See also

[weights](https://tijn-jacobs.github.io/esurvival/reference/weights.md),
[`weight_oracle()`](https://tijn-jacobs.github.io/esurvival/reference/weight_oracle.md),
[`weight_mixture()`](https://tijn-jacobs.github.io/esurvival/reference/weights.md),
[`tvp_widths()`](https://tijn-jacobs.github.io/esurvival/reference/tvp_widths.md)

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

# Default: the TVP test, with planned
# follow-up L = 3
fit <- esurvdiff(Surv(time, status) ~ arm, data = trial, L = 3)
fit
#> Two-sample test martingale for survival data
#> Call: esurvdiff(formula = Surv(time, status) ~ arm, data = trial, L = 3)
#> 
#> Groups:
#>                            N Observed
#>   control                150      127
#>   treatment              150       99
#> Total events: 226 at 226 distinct times
#> Weight:       tvp (mixture over h = 0.4481, 0.25, 0.5, 1, Inf)
#> 
#> Running supremum     sup_t E(t) = 1948   at t = 1.63
#> Terminal e-value     E(infinity) = 674.3
#> p-value              1/sup_t E(t) = 0.0005134
summary(fit, times = c(0.5, 1, 2))
#> Call: esurvdiff(formula = Surv(time, status) ~ arm, data = trial, L = 3)
#> 
#> Weight: tvp (mixture over h = 0.4481, 0.25, 0.5, 1, Inf)
#> Group 1: control (n = 150, 127 events)   Group 2: treatment (n = 150, 99 events)
#> 
#>  time at_risk1 at_risk2 events1 events2  e_value    e_sup   p_value reject
#>   0.5       99       96      51      54   0.1253    2.006 0.4984000  FALSE
#>   1.0       58       81      92      69   3.6770    3.677 0.2720000  FALSE
#>   2.0        8       21     126      95 641.8000 1948.000 0.0005134   TRUE
#> 
#> Supremum of the test martingale: 1948 at t = 1.63, p-value 0.0005134
#> Final value of the test martingale: 674.3
#> Reject H0 at alpha = 0.05 (default; set `alpha` in esurvdiff()): yes, first at t = 1.038
head(as.data.frame(fit))
#>             t  Y1  Y2 d1 d2        W  e_factor   e_value theta_hat    e_sup
#> 1 0.001700975 150 150  1  0  0.00000 1.0000000 1.0000000 1.0000000 1.000000
#> 2 0.004501631 149 150  1  0 49.71645 1.3336675 1.3336675 0.5012921 1.333667
#> 3 0.005634216 148 150  1  0 74.63520 1.5042919 2.0062251 0.3339990 2.006225
#> 4 0.020250413 147 150  0  1 88.66643 0.4088905 0.8203264 0.2550508 2.006225
#> 5 0.033242737 147 149  1  0 48.04523 1.3268383 1.0884405 0.5106491 2.006225
#> 6 0.037152275 146 149  0  1 62.63314 0.5796434 0.6309073 0.4056303 2.006225
#>     p_value
#> 1 1.0000000
#> 2 0.7498121
#> 3 0.4984485
#> 4 0.4984485
#> 5 0.4984485
#> 6 0.4984485

# Log-rank weight, and the anytime-valid log-rank test at hazard ratio 0.5
esurvdiff(Surv(time, status) ~ arm, data = trial, weight = "logrank")
#> Two-sample test martingale for survival data
#> Call: esurvdiff(formula = Surv(time, status) ~ arm, data = trial, weight = "logrank")
#> 
#> Groups:
#>                            N Observed
#>   control                150      127
#>   treatment              150       99
#> Total events: 226 at 226 distinct times
#> Weight:       logrank
#> 
#> Running supremum     sup_t E(t) = 3.386   at t = 0.005634
#> Terminal e-value     E(infinity) = 0.03144
#> p-value              1/sup_t E(t) = 0.2953
esurvdiff(Surv(time, status) ~ arm, data = trial, weight = "av_logrank", theta = 0.5)
#> Two-sample test martingale for survival data
#> Call: esurvdiff(formula = Surv(time, status) ~ arm, data = trial, weight = "av_logrank", 
#>           theta = 0.5)
#> 
#> Groups:
#>                            N Observed
#>   control                150      127
#>   treatment              150       99
#> Total events: 226 at 226 distinct times
#> Weight:       av_logrank (theta = 0.5)
#> 
#> Running supremum     sup_t E(t) = 247.5   at t = 1.797
#> Terminal e-value     E(infinity) = 132.5
#> p-value              1/sup_t E(t) = 0.004041

# Delayed effect: plug-in after each of three onsets, one-sided for a benefit
esurvdiff(Surv(time, status) ~ arm, data = trial,
          weight = weight_delayed(t0 = c(0.25, 0.5, 0.75), theta_range = c(0, 1)))
#> Two-sample test martingale for survival data
#> Call: esurvdiff(formula = Surv(time, status) ~ arm, data = trial, weight = weight_delayed(t0 = c(0.25, 
#>           0.5, 0.75), theta_range = c(0, 1)))
#> 
#> Groups:
#>                            N Observed
#>   control                150      127
#>   treatment              150       99
#> Total events: 226 at 226 distinct times
#> Weight:       delayed effect: tvp after 3 onsets in [0.25, 0.75]
#> 
#> Running supremum     sup_t E(t) = 130305   at t = 1.797
#> Terminal e-value     E(infinity) = 29561
#> p-value              1/sup_t E(t) = 7.674e-06

# Oracle mixture over the onsets and a log-normal prior on the hazard ratio
w <- weight_oracle(hr_delayed, params = list(t0 = c(0.25, 0.5, 0.75),
                                             theta = prior_lognormal(0, 0.5, n = 10)))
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

# User-supplied weights
# (a) Fleming-Harrington type weight, vectorised so that it runs in C++
fh01 <- function(s) (1 - s$S_hat) * s$Y1 * s$Y2 / s$Y
esurvdiff(Surv(time, status) ~ arm, data = trial,
          weight = weight_function(fh01, vectorised = TRUE))
#> Two-sample test martingale for survival data
#> Call: esurvdiff(formula = Surv(time, status) ~ arm, data = trial, weight = weight_function(fh01, 
#>           vectorised = TRUE))
#> 
#> Groups:
#>                            N Observed
#>   control                150      127
#>   treatment              150       99
#> Total events: 226 at 226 distinct times
#> Weight:       user-supplied
#> 
#> Running supremum     sup_t E(t) = 25583   at t = 1.797
#> Terminal e-value     E(infinity) = 15085
#> p-value              1/sup_t E(t) = 3.909e-05

# (b) Plug-in estimate from the events after an onset, from `state$past`
after_onset <- function(t0) function(s) {
  if (s$t < t0) return(0)
  p  <- s$past[s$past$t >= t0, ]
  th <- (0.5 + sum(p$d2 * (p$Y1 - p$d1) / (p$Y1 + p$Y2))) /
        (0.5 + sum(p$d1 * (p$Y2 - p$d2) / (p$Y1 + p$Y2)))
  (1 - th) * s$Y1 * s$Y2 / (s$Y1 + th * s$Y2)
}
esurvdiff(Surv(time, status) ~ arm, data = trial, weight = after_onset(0.5))
#> Two-sample test martingale for survival data
#> Call: esurvdiff(formula = Surv(time, status) ~ arm, data = trial, weight = after_onset(0.5))
#> 
#> Groups:
#>                            N Observed
#>   control                150      127
#>   treatment              150       99
#> Total events: 226 at 226 distinct times
#> Weight:       user-supplied
#> 
#> Running supremum     sup_t E(t) = 311933   at t = 1.797
#> Terminal e-value     E(infinity) = 75079
#> p-value              1/sup_t E(t) = 3.206e-06

# Competing risks: death from cancer and death from other causes
vd <- vitaminD
vd$event <- factor(vd$status, 0:2, c("censored", "cancer", "other"))

# One cause: equal hazards of death from cancer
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

# All causes, each with its own weight
fit <- esurvdiff(Surv(time, event) ~ arm, data = vd,
                 weight = list(cancer = weight_delayed(t0 = c(2, 3, 4)),
                               other  = weight_ph()))
fit
#> Two-sample test martingale for survival data
#> Call: esurvdiff(formula = Surv(time, event) ~ arm, data = vd, weight = list(cancer = weight_delayed(t0 = c(2, 
#>           3, 4)), other = weight_ph()))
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
plot(fit, type = "causes")

```
