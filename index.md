# coconots

📖 **Documentation:** <https://manuhuth.github.io/coconots/>

Functions to analyse time series consisting of low counts are provided.
The focus in the current version is on practical models that can capture
first and higher-order dependence based on the work of Joe (1996). Both
equidispersed and overdispersed marginal distributions of data can be
modelled. Regression effects can be included. Fast and efficient
procedures for likelihood based inference and probabilistic forecasting
are provided as well as useful tools for model validation and
diagnostics.

![Overview of the functionality of
coconots](reference/figures/functionality.png)

## Details

[`cocoSim()`](https://manuhuth.github.io/coconots/reference/cocoSim.md)
simulates convolution-closed count time series models and
[`cocoReg()`](https://manuhuth.github.io/coconots/reference/cocoReg.md)
fits them. The S3 method
[`predict()`](https://rdrr.io/r/stats/predict.html) computes k-step
ahead forecasting distributions for a fitted model.
[`cocoBoot()`](https://manuhuth.github.io/coconots/reference/cocoBoot.md),
[`cocoPit()`](https://manuhuth.github.io/coconots/reference/cocoPit.md),
[`cocoScore()`](https://manuhuth.github.io/coconots/reference/cocoScore.md),
[`cocoSoc()`](https://manuhuth.github.io/coconots/reference/cocoSoc.md)
and
[`cocoResid()`](https://manuhuth.github.io/coconots/reference/cocoResid.md)
provide routines for model assessment. The main usage of the package is
illustrated in the help page of
[`cocoReg()`](https://manuhuth.github.io/coconots/reference/cocoReg.md).
Further examples are given in the help pages of the other functions.

By default, the functions use a C++ implementation via Rcpp. Users with
a Julia installation can instead run them in Julia by setting the
argument `julia = TRUE`. This is most useful for
[`cocoReg()`](https://manuhuth.github.io/coconots/reference/cocoReg.md),
where the likelihood is evaluated numerically: the Julia backend uses
automatic differentiation to obtain exact gradients, which can improve
numerical stability and speed of convergence for complex models.

[`cocoReg()`](https://manuhuth.github.io/coconots/reference/cocoReg.md)
and
[`cocoSim()`](https://manuhuth.github.io/coconots/reference/cocoSim.md)
support models of order 1 to 4; orders 3 and 4 are available on both
backends. By default,
[`cocoReg()`](https://manuhuth.github.io/coconots/reference/cocoReg.md)
fits all orders by the same generic implementation: box-constrained
L-BFGS-B followed by an active-set Newton method with the exact Hessian.
With `legacy = TRUE`, models of order 1 and 2 are fitted by the
dedicated code of earlier versions.
[`dGP()`](https://manuhuth.github.io/coconots/reference/dGP.md) and
[`pGP()`](https://manuhuth.github.io/coconots/reference/dGP.md) evaluate
the one-step transition probabilities and distribution function of the
models of order 1 to 4.

Both backends implement the same model and algorithm and agree to
numerical precision in estimates, standard errors, scoring rules, PIT
and forecasts; simulation based tools agree in distribution. Rcpp is the
default, so that the package works without Julia. The Julia session uses
`JULIA_NUM_THREADS` threads, by default the same number as the Rcpp
backend (if the variable is not set when the session starts).

## Model

![Definition of the model](reference/figures/dgp.png)

## Installation

The stable version of coconots is available from
[CRAN](https://cran.r-project.org/package=coconots):

``` r

install.packages("coconots")
```

The development version can be installed from GitHub:

``` r

devtools::install_github("manuhuth/coconots")
```

## Example using the Rcpp implementation

The Rcpp implementation is the default. The regression results can be
summarized using the [`summary()`](https://rdrr.io/r/base/summary.html)
function.

``` r

library(coconots)
length <- 500

pars <- c(1, 0.4, 0.2)
set.seed(12345)
data <- cocoSim(order = 1, type = "GP", par = pars,
                length = length)
coco <- cocoReg(order = 1, type = "GP", data = data)
summary(coco)
#> Coefficients:
#>          Estimate   Std..Error         t
#> lambda     1.1622       0.1060   10.9670
#> alpha      0.3578       0.0426    8.3913
#> eta        0.1849       0.0335    5.5115
#> 
#> Type: GP
#> Order: 1
#> 
#> Log-likelihood: -909.8025
#> AIC: 1825.6051
#> BIC: 1838.2489
```

## Example using the Julia implementation

The Julia functions require a working Julia installation.
[`installJuliaPackages()`](https://manuhuth.github.io/coconots/reference/installJuliaPackages.md)
installs the Julia package Coconots.jl (version 0.3.0 or higher) and
updates an older installed version. It needs to be run once.

``` r

coconots::installJuliaPackages()
#> Starting Julia ...
```

The Julia implementation is used by setting the argument `julia = TRUE`.
The seed of the Julia random number generator is set via `julia_seed`,
since [`set.seed()`](https://rdrr.io/r/base/Random.html) does not affect
Julia.

``` r

library(coconots)
length <- 500

pars <- c(1, 0.3, 0.01, 0.2)
data <- cocoSim(order = 2, type = "Poisson", par = pars, length = length,
                julia = TRUE, julia_seed = 123)
coco <- cocoReg(order = 2, type = "Poisson", data = data, julia = TRUE)
#> Warning: The estimate of alpha2 is close to the boundary. Standard errors are
#> those of the model restricted to the active boundary face (boundary
#> coefficients fixed) and are conditional on it.
```

## Model assessment

The package provides several tools for model assessment. A model fitted
with the Rcpp implementation can also be assessed with the Julia
implementation. For this, the fit must be created with
`julia_installed = TRUE`, which stores a Julia-compatible copy of the
fit. This is not necessary if the model was fitted with `julia = TRUE`.

``` r

library(coconots)
length <- 500

pars <- c(1, 0.4)
set.seed(12345)
data <- cocoSim(order = 1, type = "Poisson", par = pars, length = length)
coco <- cocoReg(order = 1, type = "Poisson", data = data,
                julia_installed=TRUE)
(scores <- cocoScore(coco, julia = TRUE))
#> $log.score
#> [1] 1.562459
#> 
#> $quad.score
#> [1] -0.2410164
#> 
#> $rps.score
#> [1] 0.6633317
#> 
#> $aic
#> [1] 1563.334
#> 
#> $bic
#> [1] 1571.764
pit <- cocoPit(coco, julia = TRUE)
plot(pit)
#> Warning: `aes_string()` was deprecated in ggplot2 3.0.0.
#> ℹ Please use tidy evaluation idioms with `aes()`.
#> ℹ See also `vignette("ggplot2-in-packages")` for more information.
#> ℹ The deprecated feature was likely used in the coconots package.
#>   Please report the issue at <https://github.com/manuhuth/coconots/issues>.
#> This warning is displayed once per session.
#> Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
#> generated.
```

![](reference/figures/README-example_assessment-1.png)

``` r

boot <- cocoBoot(coco, julia = TRUE)
plot(boot)
```

![](reference/figures/README-example_assessment-2.png)

``` r

forecast <- predict(coco, k=3, julia = TRUE)
plot(forecast) #plot all k forecasts
```

![](reference/figures/README-example_assessment-3.png)

``` r

plot(forecast[[1]]) #plot density of one-step ahead forecast
```

![](reference/figures/README-example_assessment-4.png)

``` r

resid <- cocoResid(coco)
plot(resid)
```

![](reference/figures/README-example_assessment-5.png)

## Compare models

[`cocoSoc()`](https://manuhuth.github.io/coconots/reference/cocoSoc.md)
fits the Poisson and generalized Poisson models of the orders given in
`order` (default 1 and 2, up to 4) to the same data and tabulates the
scoring rules for model selection.

``` r

library(coconots)
length <- 500

pars <- c(1.3, 0.25, 0.03, 0.2, 0.3)
set.seed(12345)
data <- cocoSim(order = 2, type = "GP", par = pars, length = length)
soc <- cocoSoc(data, julia = TRUE)
#> [1] "Computing PAR1 model."
#> [1] "Computing PAR2 model."
#> Warning: The estimate of alpha3 is close to the boundary. Standard errors are
#> those of the model restricted to the active boundary face (boundary
#> coefficients fixed) and are conditional on it.
#> [1] "Computing GP1 model."
#> [1] "Computing GP2 model."
summary(soc)
#>            Logarithmic Score   Quadratic Score   Ranked Probability Score
#> 1   PAR1            2.290670        -0.1232885                   1.330869
#> 2   PAR2            2.281239        -0.1255161                   1.319817
#> 3    GP1            2.198660        -0.1324198                   1.304024
#> 4    GP2            2.191422        -0.1340326                   1.293754
```
