# Transition Probabilities and Distribution Function of the (Generalized) Poisson Models

Probability mass function `dGP()` and distribution function `pGP()` of
the one-step transition distribution of the (Generalized) Poisson
integer-autoregressive models of order 1 to 4, given the last `order`
observations.

## Usage

``` r
dGP(x, past, par)

pGP(q, past, par)
```

## Arguments

- x, q:

  Vectors of non-negative integer counts (at most 170).

- past:

  The last `order` observations, oldest first. The order of the model is
  `length(past)` (1 to 4). Covariates are not supported.

- par:

  Parameters in the layout of
  [`coef()`](https://rdrr.io/r/stats/coef.html) of a fit without
  covariates (models with covariates are not supported): `lambda`, the
  `alpha` coefficients, `eta`. For order 1 these are
  `lambda, alpha, eta`; for order 2
  `lambda, alpha1, alpha2, alpha3, eta`; for orders 3 and 4 the
  coefficients of the lag sets by size, then lexicographically, as in
  [`cocoReg()`](https://manuhuth.github.io/coconots/reference/cocoReg.md).
  `eta = 0` is the Poisson model. `eta` may be omitted (then `eta = 0`),
  so that [`coef()`](https://rdrr.io/r/stats/coef.html) of a Poisson fit
  can be passed directly.

## Value

`dGP()` returns the probabilities `P(X_t = x | past)`, `pGP()` the
probabilities `P(X_t <= q | past)`. `x` must be integer; non-integer `q`
is rounded down. Negative `x` and `q` give probability 0.

## Examples

``` r
par <- c(1, 0.2, 0.1, 0.1, 0.05, 0.05, 0.05, 0.05, 0)
dGP(0:3, past = c(2, 0, 1), par = par)
#> [1] 0.1590830 0.3181660 0.2843609 0.1557688
pGP(3, past = c(2, 0, 1), par = par)
#> [1] 0.9173786
dGP(0:3, past = c(2, 0, 1), par = par[-9]) # Poisson, eta omitted
#> [1] 0.1590830 0.3181660 0.2843609 0.1557688
```
