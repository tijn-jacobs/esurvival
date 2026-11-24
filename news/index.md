# Changelog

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
- The synthetic dataset `vitamineD` and the vignette
  [`vignette("two-sample", package = "esurvival")`](https://tijn-jacobs.github.io/esurvival/articles/two-sample.md).
