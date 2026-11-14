
<!-- README.md is generated from README.Rmd. Please edit that file. -->

# safesurvival <img src="man/figures/logo.svg" align="right" width="150" alt="safesurvival hex logo"/>

[![arXiv](https://img.shields.io/badge/arXiv-XXXX.XXXXX-b31b1b.svg)](https://arxiv.org/abs/XXXX.XXXXX)
![R \>= 4.1](https://img.shields.io/badge/R%3E%3D-4.1-blue) ![License:
MIT](https://img.shields.io/badge/license-MIT-green) ![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange)

`safesurvival` implements two-sample tests for right-censored data. The
tests are based on test martingales and test the null hypothesis that
the two groups have the same hazard. They control the type I error at
every sample size, without large-sample approximations. This guarantee
also holds under continuous monitoring: the data may be analysed after
every event, and a trial may be stopped as soon as the evidence is
sufficient.

The package implements the methods of

> *Test martingales for right-censored data* D. de Roos and T. Jacobs
> arXiv:XXXX.XXXXX (2026). <https://doi.org/10.48550/arXiv.XXXX.XXXXX>

## ⭐ The idea

The evidence against the null hypothesis is measured by a test
martingale E(t). The test martingale starts at one and changes only at
event times. Before each event, a weight predicts the group in which the
event will occur. This prediction may depend only on the data observed
before the event. At the event, E(t) is multiplied by the predicted
probability of the observed group, divided by the fraction of the
subjects at risk that belong to that group. Under the null hypothesis,
this fraction is the true probability of the observed group. No
prediction can then gain on average, and E(t) has expectation one at
every stopping time. Under an alternative, a prediction that is closer
to the true probability makes E(t) grow faster.

The test is defined by two rules:

- The null hypothesis is rejected at level α as soon as E(t) reaches
  1/α.
- The p-value at time t is 1 / max E(s), with the maximum over s ≤ t.

Both rules remain valid regardless of how often the data are inspected
and when the trial is stopped.

The weight determines the power of the test, but not its validity. Every
test martingale for this null hypothesis arises from some weight (de
Roos and Jacobs, 2026). The design of a test therefore reduces to the
choice of a weight. The optimal weight depends only on the hazard ratio
θ(t) between the groups. In practice, θ(t) is unknown, and the package
provides three approaches:

- estimate θ(t) from the earlier events (a plug-in);
- average over a prior distribution on θ(t) (a mixture);
- fix θ(t) in advance.

## 🧠 What is in the package

- The default is the De Roos–Jacobs test, called the time-varying
  prequential test in the paper. It estimates θ(t) from the recent
  events and averages over several window widths, so it follows a hazard
  ratio that changes over time. It needs the planned length of follow-up
  `L`.
- Ready-made settings cover proportional hazards, a delayed effect, a
  waning effect and crossing hazards: `weight_ph()`, `weight_delayed()`,
  `weight_waning()` and `weight_crossing()`. Each estimates the effect
  size by default, or takes a fixed value or a prior.
- `weight_oracle()` takes any hazard-ratio function of time, with priors
  `prior_*()` on its parameters. `weight_mixture()` averages any
  weights.
- `weight_function()` takes your own weight as a function of the
  observed history. With `vectorised = TRUE` the function is evaluated
  once and the test martingale runs in C++.
- `esurvdiff(Surv(time, status) ~ arm, data)` follows the interface of
  the `survival` package, with `print()`, `summary()`, `plot()`,
  `lines()`, `plot_testmartingales()` and `as.data.frame()`.
- Tied event times are handled by averaging over all orders of the tied
  events, so the test stays valid.

## 📦 Installation

``` r
# install.packages("remotes")
remotes::install_github("tijn-jacobs/safesurvival")
```

## 🚀 Example

The package includes `vitamineD`, a synthetic data set modelled on the
VITAL trial of vitamin D supplements. The paper analyses the real VITAL
data, so its numbers differ from those below. We test the effect of
vitamin D on death from cancer (`status == 1`) and censor deaths from
other causes.

Earlier trials suggest that vitamin D lowers cancer mortality only after
two to four years. We therefore fix the onsets 2, 3 and 4 years before
we look at the data. `weight_delayed()` sets the weight to zero before
each onset and estimates the hazard ratio from the events after it. It
then averages the three test martingales:

``` r
library(safesurvival)

fit <- esurvdiff(Surv(time, status == 1) ~ arm, data = vitamineD,
                 weight = weight_delayed(t0 = c(2, 3, 4)), alpha = 0.05)
fit
#> Two-sample test martingale for survival data
#> Call: esurvdiff(formula = Surv(time, status == 1) ~ arm, data = vitamineD, 
#>           weight = weight_delayed(t0 = c(2, 3, 4)), alpha = 0.05)
#> 
#> Groups:
#>                            N Observed
#>   placebo              12944      190
#>   vitamin D            12927      161
#> Total events: 351 at 325 distinct times
#> Weight:       delayed effect: De Roos–Jacobs after 3 onsets in [2, 4]
#> 
#> Running supremum     sup_t E(t) = 38.16   at t = 4.26
#> Terminal e-value     E(infinity) = 2.637
#> p-value              1/sup_t E(t) = 0.02621
```

The test martingale reaches 38.2 after 4.3 years. This exceeds 1/α = 20,
so the test rejects, with p-value 0.026. The log-rank test does not
reject:

``` r
logrank <- survival::survdiff(Surv(time, status == 1) ~ arm, data = vitamineD)
pchisq(logrank$chisq, df = 1, lower.tail = FALSE)
#> [1] 0.1222155
```

The Nelson–Aalen estimates show why. The cumulative hazards of the two
arms overlap in the first years and separate afterwards:

``` r
plot(fit, type = "na")
```

<img src="man/figures/README-nelson-aalen-1.png" alt="" width="100%" />

The test martingale equals one until the first onset, where the weight
is zero. It grows once the hazards separate:

``` r
plot(fit)
```

<img src="man/figures/README-testmartingale-1.png" alt="" width="100%" />

## 📄 Documentation

- `vignette("two-sample")`: a worked tour of the package, from the
  default test to your own weights
- `?esurvdiff`: the test, its output and the history available to your
  own weights
- `?settings`: proportional hazards, delayed, waning and crossing
  effects
- `?weights`, `?weight_oracle`, `?priors`, `?hazard_ratios`: weights,
  mixtures and priors
- `?plot.esurvdiff`, `?summary.esurvdiff`: plots and monitoring
  summaries

## 🤝 Contributing

Suggestions and code are welcome. Open an
[issue](https://github.com/tijn-jacobs/safesurvival/issues) to suggest a
weight or report a problem, or a pull request with new code. Fast C++
versions of further weights are particularly welcome.

## 📖 Citation

If you use `safesurvival`, please cite the paper
(`citation("safesurvival")`):

``` bibtex
@misc{deroosjacobs2026test,
  title         = {Test martingales for right-censored data},
  author        = {de Roos, Dante and Jacobs, Tijn},
  year          = {2026},
  eprint        = {XXXX.XXXXX},
  archivePrefix = {arXiv},
  primaryClass  = {stat.ME},
  doi           = {10.48550/arXiv.XXXX.XXXXX}
}
```

## 📜 License

This package is licensed under the [MIT
License](https://cran.r-project.org/web/licenses/MIT).

## 🇪🇺 Acknowledgments

This project has received funding from the European Research Council
(ERC) under the European Union’s Horizon Europe program under Grant
agreement No. 101074802 and No. 101142168. Views and opinions expressed
are however those of the author(s) only and do not necessarily reflect
those of the European Union or the European Research Council Executive
Agency. Neither the European Union nor the granting authority can be
held responsible for them.
