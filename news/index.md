# Changelog

## esurvival 0.2.0

Competing risks (De Roos and Jacobs, 2026, supplement).

- [`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md)
  accepts a status with several causes, `Surv(time, event)` with `event`
  a factor whose first level is censoring. It tests the null hypothesis
  of equal cause-specific hazards for the causes in the new argument
  `cause`: one cause, several causes or, by default, all causes.
- Each tested cause has its own weight. A single `weight` is used for
  every cause, with separate estimates. A list named by the causes gives
  each cause its own weight. The test martingale is the product over the
  causes.
- `cause = k` gives exactly the test of `Surv(time, event == k)`.
- At a time with events of several tested causes, the causes are
  processed in the order of `cause`. The test is valid for every order.
- [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) state the null
  hypothesis and the events per cause.
  [`summary()`](https://rdrr.io/r/base/summary.html) adds one column per
  cause. [`plot()`](https://rdrr.io/r/graphics/plot.default.html) has
  the new view `"causes"`, and `"na"`, `"hazard_diff"`, `"weight"` and
  `"theta_hat"` show the cause-specific quantities. `"km"` is not
  available with competing risks.
- A user weight receives the cause of the current event in
  `state$cause`.
- The dataset and its demo are renamed from `vitamineD` to `vitaminD`.
- A numeric status with more than two values, such as 0/1/2, is now an
  error. Before, [`Surv()`](https://rdrr.io/pkg/survival/man/Surv.html)
  set the third value to missing with a warning and those rows were
  dropped.

## esurvival 0.1.0

First release. The package provides two-sample tests for right-censored
data built from test martingales (De Roos and Jacobs, 2026). The tests
control the type I error at every sample size and under continuous
monitoring.

- [`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md):
  the two-sample test, with the interface of
  [`survival::survdiff()`](https://rdrr.io/pkg/survival/man/survdiff.html)
  and the methods [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`lines()`](https://rdrr.io/r/graphics/lines.html) and
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html).
  [`plot_testmartingales()`](https://tijn-jacobs.github.io/esurvival/reference/plot_testmartingales.md)
  compares several tests in one figure.
- Weights: the time-varying prequential (TVP) test (the default), the
  anytime-valid log-rank test, oracle weights for any hazard-ratio
  function with mixtures over priors, mixtures of any weights, and
  weights of your own.
- Ready-made settings for proportional hazards and for delayed, waning
  and crossing effects.
- Exact handling of tied event times and a fast C++ core.
- The synthetic dataset `vitaminD` and the vignette
  [`vignette("two-sample", package = "esurvival")`](https://tijn-jacobs.github.io/esurvival/articles/two-sample.md).
