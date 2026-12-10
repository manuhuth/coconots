# Simulation of Count Time Series

The function generates a time series of low counts from the (G)PAR model
class for a specified innovation distribution, sample size, lag order,
and parameter values.

## Usage

``` r
cocoSim(
  type,
  order,
  par,
  length,
  xreg = NULL,
  init = NULL,
  julia = FALSE,
  julia_seed = NULL,
  link_function = "log",
  legacy = FALSE
)
```

## Arguments

- type:

  character, either "Poisson" or "GP" indicating the type of the
  innovation distribution

- order:

  integer, 1, 2, 3 or 4 indicating the order of the model. Orders 3 and
  4 are the general model with one coefficient per nonempty lag set (see
  [`cocoReg`](https://manuhuth.github.io/coconots/reference/cocoReg.md)).
  Without covariates and without `init` the first `order` values are
  drawn from the exact stationary law of the window, so no burn-in is
  used. With `init`, which must contain at least `order` values, the
  last `order` values of `init` start the series. With covariates and
  without `init`, no burn-in is used and a warning is issued, as for
  orders 1 and 2. With the generic simulator (all orders,
  `legacy = FALSE`) the parameters must lie in the admissible set of
  [`cocoReg`](https://manuhuth.github.io/coconots/reference/cocoReg.md),
  which is the one checked by every generic function (simulation,
  `cocoBoot`, `predict`, `cocoScore`, `cocoPit`, `cocoResid`, `dGP`,
  `pGP`) with the same messages: `lambda` (or `lambda_t`) positive, 0
  \<= alpha \<= 1, sum(alpha) \<= 1, nonnegative component rates (up to
  rounding, 1e-12) and 0 \<= eta \<= 1. On the boundary sum(alpha) = 1
  or eta = 1 the limit f

- par:

  numeric vector, the parameters of the model, the number of elements in
  the vector depends on the type and order specified. Without covariates
  the layout is `lambda, alpha[, eta]` (order 1) and
  `lambda, alpha1, alpha2, alpha3[, eta]` (order 2), with `eta` for type
  "GP" only. With covariates there is no `lambda`: the layout is
  `alpha[, eta], beta_1, ..., beta_k` (order 1) and
  `alpha1, alpha2, alpha3[, eta], beta_1, ..., beta_k` (order 2), with
  one coefficient per column of `xreg`. For orders 3 and 4: `lambda`,
  the coefficients
  `alpha_1, alpha_2, alpha_3, alpha_12, alpha_13, alpha_23, alpha_123, ...`
  (7 for order 3, 15 for order 4; ordered by the size of the lag set,
  then lexicographically), and `eta` for type "GP" (with covariates: the
  coefficients, `eta`, and the regression coefficients, without
  `lambda`).

- length:

  integer, the number of observations in the generated time series

- xreg:

  matrix or data frame of control variables, or a numeric vector for one
  covariate (default: NULL). No constant term is added; a column of ones
  must be included for an intercept.

- init:

  numeric vector, initial data to use (default: NULL). See details for
  more information on the usage.

- julia:

  If TRUE, the julia implementation is used. All orders are available
  (Coconots.jl, same parameter layout and model as the RCPP backend).
  The generic Julia simulator takes `init` like the RCPP one; with
  `legacy = TRUE` (orders 1 and 2) the old Julia simulator is used,
  which ignores `init` (default: FALSE).

- julia_seed:

  Seed for the julia implementation. Only used if julia equals TRUE.

- link_function:

  Specifies the link function for the conditional mean of the innovation
  (\\\lambda\\). The default is `log`, but other available options
  include `identity`, `relu`, and `softplus`. This parameter is
  applicable only when covariates are used. Note that using the
  `identity` link function may result in \\\lambda\\ becoming negative.
  To prevent this, ensure all covariates are positive and restrict the
  parameter \\\beta\\ to positive values.

- legacy:

  logical, only for orders 1 and 2 on the RCPP backend (with
  `julia = TRUE` it selects the old Julia simulator; orders 3 and 4
  always use a generic simulator). If FALSE (default), the series is
  simulated by the generic simulator that is used for all orders: the
  carried-over part of the past is drawn by inverse transform with one
  uniform per observation, the innovation is added; without covariates
  and without `init` the first `order` values are an exact draw from the
  stationary law and no burn-in is used. If TRUE, the dedicated
  simulator of versions up to 2.0.5 is used, which draws the start
  values from the innovation distribution and, without covariates and
  without `init`, discards a burn-in of 200 observations. The two give
  series with the same distribution but different draws for the same
  seed.

## Value

a vector of the simulated time series

## Details

The function checks for valid input of the type, order, parameters, and
initial data before generating the time series. Criterion for the
generic simulator: an upper bound of the mean count, m_t = sum(alpha) \*
max(m\_(t-1), ..., m\_(t-p)) + lambda_t / (1 - eta), is run forward over
the simulated steps from the mean of the start values (the values of
`init`, or lambda_t / (1 - eta) of the first `order` time points;
without covariates it is the stationary mean lambda / ((1 - sum(alpha))
(1 - eta))). The function stops with an error before any random number
is drawn if (i) 1 - sum(alpha) \<= 1e-7 (the autoregressive coefficients
sum to one: the stationary mean is not finite and the counts grow like a
random walk, which makes the recursions very slow long before the count
limit is reached), or (ii) the bound is not finite or exceeds the
largest supported count 170 at some simulated step (innovation rate too
large for the count limit, or a stationary mean above 170). Models whose
bound stays below 170 are simulated as before. The same check applies to
[`cocoBoot`](https://manuhuth.github.io/coconots/reference/cocoBoot.md)
and to `predict` with `k > 1` of a fit (which simulate from the fitted
model).

The init parameter allows users to set a custom burn-in period for the
simulation. By default, when simulating with covariates, no burn-in
period is specified since there is no clear choice on the covariates.
However, the init argument gives users the flexibility to select an
appropriate burn-in period for the covariate case. One way to do this is
to simulate a time series using `cocoSim` with appropriate covariates
and pass the resulting time series to the init argument of a new
`cocoSim` run so that the first time series is used as the burn-in
period. If init is not specified for the covariate case, a warning will
be returned to prompt the user to specify a custom burn-in period. This
helps ensure that the simulation accurately captures the dynamics of the
system being modeled.

## Memory (orders 3 and 4)

The simulator keeps its tables, the per-history cache and the box of
precomputed tables within 2 GB together and hands freed memory back
after large evaluations. A rare history of large counts needs one window
table whose size grows roughly with the fifth power of the counts (four
counts of 60 need about 2 GB, of 70 about 5 GB). Such a table is allowed
up to 8 GB; the simulation then releases the cache and the box, warns
with the size and the history, and frees the table after the draw. A
larger table stops with an error naming the history, the path and the
time; a table whose size a lower bound already exceeds is refused at
once ("needs at least"), before it is built (Poisson and Generalized
Poisson), and otherwise while it is built. If the next table of a step,
larger than the one before, would exceed the limit, the largest extent
that fits is tried first, so that an error occurs only if the draw lies
beyond that table too. The fill of a large window table is shared by the
threads that `cores` of the fit functions would use (all but one of the
physical cores by default). The draws do not depend on these limits or
on the number of threads.

## Author

Manuel Huth

## Examples

``` r
#First Order Model
lambda <- 1
alpha <- 0.4
set.seed(12345)

# Simulate using the RCPP implementation
data_rcpp <- cocoSim(order = 1, type = "Poisson", par = c(lambda, alpha), length = 100)

# Second Order Model
lambda <- 1
alpha_1 <- 0.3
alpha_2 <- 0.1
alpha_3 <- 0.2
eta <- 0.2
data_gp2 <- cocoSim(order = 2, type = "GP",
                    par = c(lambda, alpha_1, alpha_2,alpha_3,eta),
                    length = 100)
```
