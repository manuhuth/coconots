# Print, summary and plot methods of the result classes

The result classes `coco`, `cocoBoot`, `cocoPit`, `cocoResid`,
`cocoScore`, `cocoSoc`, `cocoForecast` and `cocoForecastCollection`
follow one convention.

- `print` writes a few lines of text (the kind of object, the model and
  the key numbers) and returns its argument invisibly. It never draws.

- `summary` returns an object of class `summary.<class>` with the full
  tables (coefficients, bin and lag tables, distributions of the scores,
  criteria of all models, forecasts of all steps); its `print` method
  formats them.

- `plot` draws a plot and returns its argument invisibly. `autoplot`
  returns the `ggplot` object (for `plot.coco(x)` and
  `autoplot(x, which = "all")` a `patchwork` object with the panels
  fitted values, Pearson residuals and their autocorrelation).

The text output uses the cli package and is plain text where colour is
not supported. All plots share one theme and a colour-blind-safe
palette. `cocoSim`, `dGP` and `pGP` return plain vectors.

## Arguments

- x, object:

  an object of one of the classes above.

- ...:

  further arguments passed on, for example `which` (`"fitted"`,
  `"residuals"`, `"acf"` or `"all"`) in `autoplot.coco`, or
  `score = TRUE` in `summary.coco` to add the scoring rules.

## Value

`print` and `plot`: the object, invisibly. `summary`: an object of class
`summary.<class>`. `autoplot`: a `ggplot` object.

## Examples

``` r
set.seed(12345)
data <- cocoSim(order = 1, type = "Poisson", par = c(1, 0.4), length = 100)
fit <- cocoReg(order = 1, type = "Poisson", data = data)
fit
#> ── coco fit PAR1 ───────────────────────────────────────────
#> Model:          PAR1 (Poisson, order 1)
#> Observations:   100
#> Parameters:     2
#> Log-likelihood: -160.50
#> AIC:            325.00
#> BIC:            330.21
#> Duration:       < 0.01 seconds
#> Use summary() for the coefficient table and plot() for diagnostics.
summary(fit)
#> ── Summary of the PAR1 fit ─────────────────────────────────
#> Model:        PAR1 (Poisson, order 1)
#> Observations: 100
#> Covariates:   none
#> 
#> Coefficients
#>        Estimate Std. Error t value
#> lambda   1.1733     0.1838    6.38
#> alpha    0.4033     0.0818    4.93
#> 
#> Log-likelihood: -160.50
#> AIC:            325.00
#> BIC:            330.21
plot(fit)
```
