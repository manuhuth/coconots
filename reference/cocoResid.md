# Residual Based Model Assessment Procedure

Calculates the (Pearson) residuals of a fitted model for model
evaluation purposes.

## Usage

``` r
cocoResid(coco, val.num = 1e-10, julia = FALSE)
```

## Arguments

- coco:

  An object of class "coco".

- val.num:

  Not used any more and kept for compatibility. The conditional moments
  are exact (summed over the whole finite support of the part shared
  with the past).

- julia:

  if TRUE and the fit contains the julia handle, the conditional moments
  are computed in julia (default: FALSE).

## Value

an object of class `cocoResid`, a list with the elements `fitted`
(conditional expectations), `residuals`, `pe.resid` (Pearson residuals),
`cond.var` (conditional variances), `type`, `order`, `ts`, `par`,
`duration` and `xreg` (the covariates of the fit).

## Details

The Pearson residuals are computed as the scaled deviation of the
observed count from its conditional expectation given the relevant past
history, including covariates, if applicable. If a fitted model is
correctly specified, the Pearson residuals should exhibit mean zero,
variance one, and no significant serial correlation. The conditional
mean and variance are those of the one-step predictive distribution (all
orders, one code path). In versions up to and including 2.0.5 the
order-1 conditional variance of Generalized-Poisson models was
\\\alpha(1-\alpha)y+\lambda/(1-\eta)^3\\, which is too small for
\\\eta\>0\\. With `julia = TRUE` and a fit that contains the julia
handle (see
[`cocoReg`](https://manuhuth.github.io/coconots/reference/cocoReg.md))
the conditional moments are computed by Coconots.jl; otherwise by the
R/C++ code.

## Author

Manuel Huth

## Examples

``` r
set.seed(12345)
data <- cocoSim(order = 1, type = "Poisson", par = c(1, 0.4), length = 100)
fit <- cocoReg(order = 1, type = "Poisson", data = data)
resid <- cocoResid(fit)
```
