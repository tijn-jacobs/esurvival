
<!-- README.md is generated from README.Rmd. Please edit that file. -->

# esurvival <img src="man/figures/logo.svg" align="right" width="150" alt="esurvival hex logo"/>

![R \>= 4.1](https://img.shields.io/badge/R%3E%3D-4.1-blue) ![License:
MIT](https://img.shields.io/badge/license-MIT-green) ![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange)

`esurvival` implements two-sample tests for right-censored data. The
tests are based on test martingales and test the null hypothesis that
the two groups have the same hazard. Test martingales are a certain type
of e-process, or e-variables. They control the type I error at every
sample size. This guarantee also holds under continuous monitoring and
optional stopping.

The package implements the methods of:

> *Test martingales for right-censored data*, D. de Roos and T. Jacobs,
> Manuscript in preparation (2026). Available at
> <https://tijn-jacobs.github.io/test-martingales-survival/>.

## ⭐ The idea

The evidence against the null hypothesis is measured by a test
martingale E(t). The test martingale starts at one and changes only at
event times. Before each event, a weight function predicts the group in
which the event will occur. This prediction may depend only on the data
observed before the event. At the event, E(t) is multiplied by the
predicted probability of the observed group, divided by the fraction of
the subjects at risk that belong to that group. Under the null
hypothesis, this fraction is the true probability of the observed group.
Under an alternative, a prediction that is closer to the true
probability makes E(t) grow faster.

The test is defined by two rules:

- The null hypothesis is rejected at level α as soon as E(t) reaches
  1/α.
- The p-value at time t is 1 / max E(s), with the supremum over s ≤ t.

Both rules remain valid regardless of how often the data are inspected
and when the trial is stopped.

A weight function determines the power of the test, but not its
validity. Every test martingale for this null hypothesis arises from
some weight function (De Roos and Jacobs, 2026). The design of a test
therefore reduces to the choice of a weight function. The optimal weight
depends only on the hazard ratio θ(t) between the groups. In practice,
θ(t) is unknown, and the package provides three approaches:

- estimate θ(t) from the earlier events (a plug-in);
- average over a prior distribution on θ(t) (a mixture);
- fix θ(t) in advance and/or elicit using clinical knowledge.

## 🧠 What is in the package

- The default is the time-varying prequential (TVP) test. It estimates
  θ(t) from the recent events and averages over several window widths.
  It needs the planned length of follow-up `L`.
- Ready-made tests cover proportional hazards, a delayed effect, a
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
  events. This keeps the test valid.
- Competing risks: with a factor status,
  `esurvdiff(Surv(time, event) ~ arm, data, cause = )` tests equal
  cause-specific hazards for one cause, several causes or all causes.
  Each cause can have its own weight.

## 📦 Installation

``` r
# install.packages("remotes")
remotes::install_github("tijn-jacobs/esurvival", build_vignettes = TRUE)
```

The argument `build_vignettes = TRUE` builds the vignette, which you can
then open with `vignette("two-sample", package = "esurvival")`. You can
also [read the vignette
online](https://tijn-jacobs.github.io/esurvival/articles/two-sample.html).

## 🚀 Example

The package includes `vitaminD`, a synthetic data set modelled on the
VITAL trial of vitamin D supplements. The paper analyses the real VITAL
data. Its numbers therefore differ from the ones below. We test the
effect of vitamin D on death from cancer (`status == 1`) and censor
deaths from other causes.

Earlier trials suggest that vitamin D lowers cancer mortality only after
two to four years. We therefore fix the onsets 2, 3 and 4 years before
we look at the data. `weight_delayed()` sets the weight to zero before
each onset and estimates the hazard ratio from the events after it, with
the time-varying prequential (TVP) estimate (`"tvp"` in the output
below). It then averages the three test martingales:

``` r
library(esurvival)

vitamin_delayed <- esurvdiff(Surv(time, status == 1) ~ arm, data = vitaminD,
                             weight = weight_delayed(t0 = c(2, 3, 4)), alpha = 0.05)
vitamin_delayed
#> Two-sample test martingale for survival data
#> Call: esurvdiff(formula = Surv(time, status == 1) ~ arm, data = vitaminD, 
#>           weight = weight_delayed(t0 = c(2, 3, 4)), alpha = 0.05)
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
```

The test martingale reaches 38.2 after 4.3 years. This exceeds 1/α = 20.
The test therefore rejects, with p-value 0.026. The log-rank test does
not reject:

``` r
logrank <- survival::survdiff(Surv(time, status == 1) ~ arm, data = vitaminD)
pchisq(logrank$chisq, df = 1, lower.tail = FALSE)
#> [1] 0.1222155
```

The Nelson–Aalen estimates show why. The cumulative hazards of the two
arms overlap in the first years and separate afterwards:

``` r
plot(vitamin_delayed, type = "na")
```

<img src="man/figures/README-nelson-aalen-1.png" alt="" width="100%" />

The test martingale equals one until the first onset, where the weight
is zero. It grows once the hazards separate:

``` r
plot(vitamin_delayed)
```

<img src="man/figures/README-testmartingale-1.png" alt="" width="100%" />

The analysis of the VITAL data in the paper can be reproduced on these
synthetic data with `demo("vitaminD", package = "esurvival")`.

## 📄 Documentation

- [Package website](https://tijn-jacobs.github.io/esurvival/): all help
  pages, the vignette and the changelog
- [`vignette("two-sample")`](https://tijn-jacobs.github.io/esurvival/articles/two-sample.html):
  a worked tour of the package, from the default test to your own
  weights
- `?esurvdiff`: the test, its output and the history available to your
  own weights
- `?settings`: proportional hazards, delayed, waning and crossing
  effects
- `?weights`, `?weight_oracle`, `?priors`, `?hazard_ratios`: weights,
  mixtures and priors
- `?plot.esurvdiff`, `?summary.esurvdiff`: plots and monitoring
  summaries
- `demo("vitaminD", package = "esurvival")`: the data analysis of the
  paper on the synthetic `vitaminD` data

## 🤝 Contributing

Suggestions and code are welcome. Open an
[issue](https://github.com/tijn-jacobs/esurvival/issues) to suggest a
weight or report a problem, or a pull request with new code. Fast C++
versions of further weights are particularly welcome.

## 📖 Citation

If you use `esurvival`, please cite the paper (`citation("esurvival")`):

``` bibtex
@unpublished{deroosjacobs2026test,
  title  = {Test martingales for right-censored data},
  author = {de Roos, Dante and Jacobs, Tijn},
  year   = {2026},
  note   = {Manuscript in preparation},
  url    = {https://tijn-jacobs.github.io/test-martingales-survival/}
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
