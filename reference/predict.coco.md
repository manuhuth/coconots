# K-Step Ahead Forecast Distributions

Computes the k-step ahead forecast (distributions) using the models in
the coconots package.

## Usage

``` r
# S3 method for class 'coco'
predict(
  object,
  k = 1,
  number_simulations = 1000,
  alpha = 0.05,
  simulate_one_step_ahead = FALSE,
  max = NULL,
  epsilon = 1e-08,
  xcast = NULL,
  decimals = 4,
  julia = FALSE,
  ...
)
```

## Arguments

- object:

  An object that has been fitted previously, of class coco.

- k:

  The number of steps ahead for which the forecast should be computed
  (Default: 1).

- number_simulations:

  The number of simulation runs to compute (Default: 1000).

- alpha:

  Significance level used to construct the prediction intervals
  (Default: 0.05).

- simulate_one_step_ahead:

  If FALSE, the one-step ahead prediction is obtained using the
  analytical predictive distribution. If TRUE, bootstrapping is used.

- max:

  The maximum number of the forecast support for the plot. If NULL all
  values for which the cumulative distribution function is below 1-
  epsilon are used for the plot.

- epsilon:

  If max is NULL, epsilon determines the range of the support that is
  used by subsequent automatic plotting using R's plot() function.

- xcast:

  An optional matrix of covariate values for the forecasting, with one
  column per column of the `xreg` of the fit (no constant term is added;
  one row per step; a vector is read as one covariate over the steps, or
  as the covariates of one step if the model has several). If `NULL`,
  the function assumes no covariates.

- decimals:

  Number of decimal places for the forecast probabilities

- julia:

  if TRUE, the estimate is predicted with julia (Default: FALSE). All
  orders are available. For `k = 1` with
  `simulate_one_step_ahead = FALSE`, julia is used only if the fit
  contains the julia handle (fitted with `julia = TRUE` or
  `julia_installed = TRUE`), otherwise the R/C++ code is used. Whenever
  the k-step bootstrap is run (`k > 1` or
  `simulate_one_step_ahead = TRUE`), `julia = TRUE` calls julia on the
  handle of the fit without a check; for a fit without the handle this
  results in an error from julia.

- ...:

  Not used.

## Value

A `cocoForecastCollection` object (list of `cocoForecast` objects, one
per step ahead). Use [`summary()`](https://rdrr.io/r/base/summary.html)
to obtain a data frame of point forecasts (mean, median, mode) and
prediction intervals. Individual steps are accessible via
`forecast[[i]]`.

## Details

For `k > 1` the function simulates from the fitted model and stops with
an error, before simulating, if the autoregressive coefficients sum to
one or the model implies a mean count above the largest supported count
170 (see
[`cocoSim`](https://manuhuth.github.io/coconots/reference/cocoSim.md)).
The one-step forecast stops with an error if less than half of the
predictive probability lies on the supported counts 0, ..., 170 (an
innovation rate far above the count limit); with an explicit `max` no
such check is made. Returns forecasts for each mass point of the k-step
ahead distribution for the fitted model. The exact predictive
distributions for one-step ahead predictions for the models included
here are provided in Jung and Tremayne (2011), maximum likelihood
estimates replace the true model parameters. For k\>1 forecast
distributions are estimated using a parametric bootstrap. See Jung and
Tremayne (2006). Out-of-sample values for covariates can be provided, if
necessary. The paths of the bootstrap are simulated by the generic
simulator for a fit with `legacy = FALSE` and by the dedicated
simulators for a fit with `legacy = TRUE` (orders 1 and 2). With
`julia = TRUE` the k-step paths are simulated by Coconots.jl, which also
returns the exact one-step distribution as step 1 of a generic fit
(unless `simulate_one_step_ahead = TRUE`).

## References

Jung, R.C. and Tremayne, A. R. (2011) Convolution-closed models for
count time series with applications. *Journal of Time Series Analysis*,
**32**, 3, 268–280.

Jung, R.C. and Tremayne, A.R. (2006) Coherent forecasting in integer
time series models. *International Journal of Forecasting* **22**,
223–238

## Examples

``` r
length <- 500
pars <- c(1, 0.4)
set.seed(12345)
data <- cocoSim(order = 1, type = "Poisson", par = pars, length = length)
fit <- cocoReg(order = 1, type = "Poisson", data = data)
forecast <- predict(fit, k=1, simulate_one_step_ahead = FALSE)
plot(forecast[[1]]) #plot one-step ahead forecast distribution

```
