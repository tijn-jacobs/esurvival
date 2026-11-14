# safesurvival 0.1.0

First release. The package provides two-sample tests for right-censored data
built from test martingales (de Roos and Jacobs, 2026). The tests control the
type I error at every sample size and under continuous monitoring.

* `esurvdiff()`: the two-sample test, with the interface of
  `survival::survdiff()` and the methods `print()`, `summary()`, `plot()`,
  `lines()` and `as.data.frame()`. `plot_testmartingales()` compares several
  tests in one figure.
* Weights: the De Roos-Jacobs time-varying prequential test (the default), the
  anytime-valid log-rank test, oracle weights for any hazard-ratio function with
  mixtures over priors, mixtures of any weights, and weights of your own.
* Ready-made settings for proportional hazards and for delayed, waning and
  crossing effects.
* Exact handling of tied event times and a fast C++ core.
* The synthetic dataset `vitamineD` and the vignette
  `vignette("two-sample", package = "safesurvival")`.
