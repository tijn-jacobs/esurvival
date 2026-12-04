# Plot an `esurvdiff` object

Plots one view of a fit.
[`lines()`](https://rdrr.io/r/graphics/lines.html) adds a view of
another fit to an existing plot. The views, chosen with `type`:

- `"testmartingale"` (default): \\E(t)\\ on a log scale, with the line
  \\1/\alpha\\.

- `"km"`: the Kaplan–Meier estimates of the two groups, with the
  censoring times marked.

- `"na"`: the Nelson–Aalen estimates of the cumulative hazards of the
  two groups.

- `"hazard_diff"`: the difference of the two Nelson–Aalen estimates,
  group 1 minus group 2.

- `"pvalue"`: the p-value \\1 / \max\_{s \le t} E(s)\\ over time.

- `"factor"`: the factor of \\E(t)\\ at each event time, coloured by the
  group of the events.

- `"weight"`: the weight \\W(t)\\.

- `"theta_hat"`: the hazard ratio of the weight, for oracle weights.

- `"components"`: the test martingales of the components of a mixture in
  grey, and the mixture in black. Only for mixtures with at most 200
  components.

- `"causes"`: for competing risks, the running product of the factors of
  each cause, and the test martingale, their product, in black.

## Usage

``` r
# S3 method for class 'esurvdiff'
plot(
  x,
  type = c("testmartingale", "km", "na", "hazard_diff", "pvalue", "factor", "weight",
    "theta_hat", "components", "causes"),
  ...
)

# S3 method for class 'esurvdiff'
lines(
  x,
  type = c("testmartingale", "pvalue", "weight", "theta_hat", "hazard_diff"),
  col = "black",
  lwd = 2,
  lty = 1,
  ...
)
```

## Arguments

- x:

  An object of class `"esurvdiff"`.

- type:

  The view (see Description). Partial matching is allowed.
  [`lines()`](https://rdrr.io/r/graphics/lines.html) takes
  `"testmartingale"`, `"pvalue"`, `"weight"`, `"theta_hat"` and
  `"hazard_diff"`.

- ...:

  Options of the view:

  `col`

  :   The colour. Two colours for `"km"`, `"na"` and `"factor"`.

  `lwd`, `xlab`, `ylab`, `main`

  :   Line width and labels.

  `alpha`

  :   The level for the line \\1/\alpha\\, or \\\alpha\\ in `"pvalue"`.
      The line is drawn when `alpha` is given here or to
      [`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md).

  `show_threshold`, `show_alpha`

  :   `TRUE` or `FALSE` to draw or omit this line anyway.

  `legend_pos`

  :   `"below"` (default) or a keyword of
      [`graphics::legend()`](https://rdrr.io/r/graphics/legend.html)
      such as `"topright"`.

  `mark_time`

  :   For `"km"`: mark the censoring times. Default `TRUE`.

  Other arguments, such as `xlim`, go to
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- col, lwd, lty:

  The colour, width and type of the line of
  [`lines()`](https://rdrr.io/r/graphics/lines.html).

## Value

`x`, invisibly.

## Details

For a fit with competing risks (see
[`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md)),
`"na"`, `"hazard_diff"`, `"weight"` and `"theta_hat"` show the
cause-specific quantities, with one line type per tested cause. `"km"`
is not available, because one minus the Kaplan–Meier estimate of one
cause is not its cumulative incidence.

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

fit  <- esurvdiff(Surv(time, status) ~ arm, data = trial,
                  weight = weight_delayed(t0 = c(0.25, 0.5, 0.75)))
fit2 <- esurvdiff(Surv(time, status) ~ arm, data = trial, weight = "logrank")

plot(fit)                       # running test martingale, log scale

plot(fit, type = "km")          # Kaplan-Meier curves, censoring times marked

plot(fit, type = "na")          # Nelson-Aalen cumulative hazards

plot(fit, type = "theta_hat")   # hazard ratio of the weight

plot(fit, type = "components")  # test martingales of the three onsets


# Several tests in one figure, see also plot_testmartingales()
plot(fit, main = "")
lines(fit2, col = "steelblue")

```
