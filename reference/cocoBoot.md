# Bootstrap Based Model Assessment Procedure

Model checking procedure emphasising reproducibility in fitted models,
as proposed by Tsay (1992).

## Usage

``` r
cocoBoot(
  coco,
  numb.lags = 21,
  rep.Bootstrap = 1000,
  conf.alpha = 0.05,
  julia = FALSE,
  julia_seed = NULL
)
```

## Arguments

- coco:

  An object of class coco

- numb.lags:

  Number of lags for which to compute sample autocorrelations (default:
  21).

- rep.Bootstrap:

  Number of bootstrap replicates to use (default: 1000)

- conf.alpha:

  \\100(1-\code{conf.alpha})\\\\ probability interval for the acceptance
  envelopes (default: 0.05)

- julia:

  if TRUE, the bootstrap is run with julia (default: FALSE). All orders
  are available; the replicates are simulated by Coconots.jl (generic
  fits: stationary start, for covariates the first `order` observations
  as start values). It takes effect only if the fit contains the julia
  handle (fitted with `julia = TRUE` or `julia_installed = TRUE`);
  otherwise the R/C++ code is used.

- julia_seed:

  Seed for the julia implementation. Only used if julia equals TRUE

## Value

an object of class cocoBoot. It contains the bootstrapped confidence
intervals of the autocorrelations and information on the model
specifications.

## Details

If the fitted `alpha` sum to one or the fitted model implies a mean
count above the largest supported count 170, the function stops with an
error before simulating, see
[`cocoSim`](https://manuhuth.github.io/coconots/reference/cocoSim.md).

For orders 3 and 4 the replicates are simulated with the multi-path
simulator of
[`cocoSim`](https://manuhuth.github.io/coconots/reference/cocoSim.md),
whose memory behaviour applies: tables and caches stay within 2 GB, and
one window table of a rare history of large counts may need more (up to
8 GB, with a warning that names its size and history). Beyond that the
call stops with an error naming the history. Bootstrap-generated
acceptance envelopes for the autocorrelation function provides an
overall evaluation by comparing it with the sample autocorrelation
function in a joint plot. On the RCPP backend, the replicates of a fit
with `legacy = FALSE` (the default of
[`cocoReg`](https://manuhuth.github.io/coconots/reference/cocoReg.md);
all orders) are simulated by the generic simulator in one multi-path
call: without covariates each replicate starts from the exact stationary
law of the window and no burn-in is used, with covariates each replicate
starts from the first `order` observations. A fit with `legacy = TRUE`
(orders 1 and 2) uses the dedicated simulators of earlier versions
(burn-in of 200 observations without covariates).

## References

Tsay, R. S. (1992) Model checking via parametric bootstraps in time
series analysis. *Applied Statistics* **41**, 1–15.

## Examples

``` r
lambda <- 1
alpha <- 0.4
set.seed(12345)
data <- cocoSim(order = 1, type = "Poisson", par = c(lambda, alpha), length = 100)
fit <- cocoReg(order = 1, type = "Poisson", data = data)

# bootstrap model assessment - R implementation
boot_r <- cocoBoot(fit, rep.Bootstrap=400)
plot(boot_r)
#> Warning: `aes_string()` was deprecated in ggplot2 3.0.0.
#> ℹ Please use tidy evaluation idioms with `aes()`.
#> ℹ See also `vignette("ggplot2-in-packages")` for more information.
#> ℹ The deprecated feature was likely used in the coconots package.
#>   Please report the issue at <https://github.com/manuhuth/coconots/issues>.
```
