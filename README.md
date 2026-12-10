
<!-- README.md is generated from README.Rmd. Please edit that file -->

# coconots

<!-- badges: start -->

[![R-CMD-check](https://github.com/manuhuth/coconots/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/manuhuth/coconots/actions/workflows/R-CMD-check.yaml)
[![julia-tests](https://github.com/manuhuth/coconots/actions/workflows/julia-tests.yaml/badge.svg)](https://github.com/manuhuth/coconots/actions/workflows/julia-tests.yaml)
[![pkgdown](https://github.com/manuhuth/coconots/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/manuhuth/coconots/actions/workflows/pkgdown.yaml)
[![CRAN
status](https://www.r-pkg.org/badges/version/coconots)](https://CRAN.R-project.org/package=coconots)
[![Codecov test
coverage](https://codecov.io/gh/manuhuth/coconots/branch/main/graph/badge.svg)](https://app.codecov.io/gh/manuhuth/coconots?branch=main)
<!-- badges: end -->

Simulation, estimation, validation and forecasting of convolution-closed
models for time series of low counts.

Documentation: <https://manuhuth.github.io/coconots/>

## Overview

coconots implements integer-valued autoregressive models with Poisson
and generalized Poisson marginals of orders 1 to 4 (Joe, 1996; Jung and
Tremayne, 2011). Both equidispersed and overdispersed counts can be
modelled, and covariates enter through a link function. The package
provides likelihood inference, tools for model assessment (probability
integral transform, scoring rules, bootstrap autocorrelation, residuals)
and probabilistic forecasts. Computations run on a C++ backend via Rcpp
or, optionally, on a Julia backend (Coconots.jl). The two backends agree
to numerical precision.

<img src="man/figures/functionality.svg" alt="Overview of the functions of coconots" width="100%" />

## Model

Let $\mathcal{F}_{t-1}$ denote the history of the series up to time
$t-1$. A model of order $p$ decomposes each count into a part carried
over from the past $p$ observations and an innovation,

$$X_t = R(\mathcal{F}_{t-1}) + I_t,$$

where $I_t$ is independent of $\mathcal{F}_{t-1}$ and follows a Poisson
distribution with mean $\lambda$ or a generalized Poisson distribution
with parameters $\lambda$ and $\eta$. The case $\eta = 0$ is the Poisson
model. Consecutive counts share independent Poisson or generalized
Poisson components; the carried-over part $R(\mathcal{F}_{t-1})$ is the
sum of the components that $X_t$ shares with the previous $p$ counts.
Its conditional distribution given the last $p$ counts depends on the
autoregressive parameters $\alpha$, one for each nonempty set of lags.

<img src="man/figures/dgp.svg" alt="Data generating process: each count is the sum of a carried-over part and an innovation" width="100%" />

## Installation

The stable version is available from
[CRAN](https://cran.r-project.org/package=coconots):

``` r
install.packages("coconots")
```

The development version can be installed from GitHub:

``` r
pak::pak("manuhuth/coconots")
# or: remotes::install_github("manuhuth/coconots")
```

## Example

A generalized Poisson model of order 2 is simulated, fitted and used for
forecasting. The parameter vector is
`(lambda, alpha1, alpha2, alpha3, eta)`.

``` r
library(coconots)
set.seed(12345)
data <- cocoSim(order = 2, type = "GP", par = c(1, 0.25, 0.15, 0.2, 0.2), length = 500)
fit <- cocoReg(order = 2, type = "GP", data = data)
fit
#> ── coco fit GP2 ────────────────────────────────────────────
#> Model:          GP2 (Generalized Poisson, order 2)
#> Observations:   500
#> Parameters:     5
#> Log-likelihood: -994.53
#> AIC:            1999.06
#> BIC:            2020.13
#> Duration:       < 0.01 seconds
#> Use summary() for the coefficient table and plot() for diagnostics.
summary(fit)
#> ── Summary of the GP2 fit ──────────────────────────────────
#> Model:        GP2 (Generalized Poisson, order 2)
#> Observations: 500
#> Covariates:   none
#> 
#> Coefficients
#>        Estimate Std. Error t value
#> lambda   0.9870     0.1643    6.01
#> alpha1   0.3027     0.0444    6.82
#> alpha2   0.2541     0.0571    4.45
#> alpha3   0.0960     0.0807    1.19
#> eta      0.1556     0.0406    3.84
#> 
#> Log-likelihood: -994.53
#> AIC:            1999.06
#> BIC:            2020.13
```

`plot()` shows the fitted values, the Pearson residuals and their
autocorrelation.

``` r
plot(fit)
```

<img src="man/figures/README-fit_plot-1.png" width="90%" style="display: block; margin: auto;" />

`predict()` returns the forecast distributions for the next `k`
observations.

``` r
fc <- predict(fit, k = 3)
summary(fc)
#> ── Summary of the forecasts ────────────────────────────────
#>          Mean Median Mode Interval
#> step 1 3.1420      3    3   [0, 7]
#> step 2 2.9440      3    2   [0, 7]
#> step 3 3.0840      3    2   [0, 7]
```

``` r
plot(fc)
```

<img src="man/figures/README-forecast_plot-1.png" width="80%" style="display: block; margin: auto;" />

## Model assessment

The probability integral transform, the scoring rules and a parametric
bootstrap envelope for the sample autocorrelation of the data check a
fitted model against the data.

``` r
pit <- cocoPit(fit)
boot <- cocoBoot(fit)
cocoScore(fit)
#> ── cocoScore: GP2 ──────────────────────────────────────────
#> Model:                    GP2 (Generalized Poisson, order 2)
#> Scored observations:      498
#> Logarithmic score:        1.9970
#> Quadratic score:          -0.1620
#> Ranked probability score: 1.0397
#> AIC:                      1999.06
#> BIC:                      2020.13
#> Use summary() for the distribution of the scores and plot() for the scores over time.
plot(pit)
```

<img src="man/figures/README-assessment-1.png" width="80%" style="display: block; margin: auto;" />

``` r
plot(boot)
```

<img src="man/figures/README-assessment-2.png" width="80%" style="display: block; margin: auto;" />

## Model comparison

`cocoSoc()` fits Poisson and generalized Poisson models of the given
orders to the same data and tabulates information criteria and scoring
rules. Warnings about estimates on the boundary of the parameter space,
which occur for the higher orders, are suppressed here.

``` r
soc <- cocoSoc(data, order = 1:3, print.progress = FALSE)
summary(soc)
#> ── Summary of the cocoSoc model comparison ─────────────────
#>      Log score Quad score     RPS      AIC      BIC
#> PAR1    2.0555    -0.1535  1.0777  2047.19  2055.61
#> PAR2    2.0176    -0.1597  1.0441  2013.51  2030.37
#> PAR3    2.0133    -0.1600  1.0408  2017.26  2050.98
#> GP1     2.0313    -0.1560  1.0727  2025.12  2037.75
#> GP2     1.9974    -0.1620  1.0405 1995.39* 2016.46*
#> GP3    1.9947*   -0.1622* 1.0370*  2000.76  2038.69
#> RPS: ranked probability score; * lowest value of the criterion
```

## Julia backend

The Julia backend requires a Julia installation.
`installJuliaPackages()` installs Coconots.jl and needs to be run once.
The backend is selected with `julia = TRUE`. The random number generator
of Julia is seeded with `julia_seed`, since `set.seed()` does not affect
it.

``` r
installJuliaPackages()
data <- cocoSim(order = 2, type = "GP", par = c(1, 0.25, 0.15, 0.2, 0.2),
                length = 500, julia = TRUE, julia_seed = 123)
fit <- cocoReg(order = 2, type = "GP", data = data, julia = TRUE)
```

## References

Joe, H. (1996). Time series models with univariate margins in the
convolution-closed infinitely divisible class. *Journal of Applied
Probability*, 33(3), 664-677.

Jung, R. C. and Tremayne, A. R. (2011). Useful models for time series of
counts or simply wrong ones? *AStA Advances in Statistical Analysis*,
95, 59-91.
