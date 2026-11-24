# Plot the test martingales of several fits

Draws the test martingales of several fits in one figure, on a log
scale. The line \\1/\alpha\\ is drawn when a level is given. Unlike
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) followed by
[`lines()`](https://rdrr.io/r/graphics/lines.html), the y-axis covers
all test martingales.

## Usage

``` r
plot_testmartingales(
  ...,
  col = NULL,
  lwd = 2,
  lty = 1,
  alpha = NULL,
  ylim = NULL,
  xlab = "time",
  ylab = "Test martingale",
  main = "",
  legend_pos = "below"
)
```

## Arguments

- ...:

  Fits from
  [`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md),
  or a single list of fits. Names are used as labels in the legend;
  unnamed fits are labelled by their weight.

- col:

  Colours, one per fit. By default a qualitative palette.

- lwd, lty:

  Line width and line types.

- alpha:

  Level for the rejection threshold `1/alpha` (red dashed line). By
  default the level of the first fit for which `alpha` was given to
  [`esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/esurvdiff.md);
  without such a fit no threshold is drawn.

- ylim:

  Range of the y-axis; by default the range of all test martingales, 1
  and `1/alpha`.

- xlab, ylab, main:

  Axis and title labels.

- legend_pos:

  `"below"` (default) for a legend under the panel, a keyword of
  [`graphics::legend()`](https://rdrr.io/r/graphics/legend.html) such as
  `"topleft"`, or `NULL` for no legend.

## Value

The fits, invisibly.

## See also

[`plot.esurvdiff()`](https://tijn-jacobs.github.io/esurvival/reference/plot.esurvdiff.md)

## Examples

``` r
set.seed(1)
n  <- 150
e  <- rexp(n)
tt <- c(rexp(n), ifelse(e < 0.5, e, 0.5 + (e - 0.5) / 0.4))
cc <- runif(2 * n, 1, 3)
trial <- data.frame(time = pmin(tt, cc), status = as.integer(tt <= cc),
                    arm = factor(rep(c("control", "treatment"), each = n)))

plot_testmartingales(
  "TVP" = esurvdiff(Surv(time, status) ~ arm, data = trial, L = 3),
  "delayed effect" = esurvdiff(Surv(time, status) ~ arm, data = trial,
                               weight = weight_delayed(t0 = c(0.25, 0.5, 0.75))),
  "log-rank"       = esurvdiff(Surv(time, status) ~ arm, data = trial, weight = "logrank")
)

```
