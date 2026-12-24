# Fitting (G)PAR Models of Order 1 to 4

The function fits (Generalized) Poisson integer autoregressive `(G)PAR`
time series models of order 1 to 4 for count data as discussed in Jung
and Tremayne (2011). Autoregressive dependence on past counts is modeled
using a special random operator that preserves integer values and,
through closure under convolution, ensures that the marginal
distribution remains within the same family as the innovations.

These models can be viewed as stationary finite-order Markov chains,
where the innovation distribution can be either Poisson or Generalized
Poisson, the latter accounting for overdispersion. Estimation is
performed via maximum likelihood on the admissible parameter set. The
choice between constrained and unconstrained optimization
(`constrained.optim`) exists only with `legacy = TRUE` (orders 1 and 2);
without constraints the parameters may then fall outside the
theoretically feasible space, but optimization may be faster.

Starting values for the numerical optimization are computed from the
data (method of moments, for covariates a Poisson regression), and
custom starting values can be provided. If julia is installed, users can
opt to run the optimization in julia for potentially faster computation
and improved numerical stability via automatic differentiation. See
below for details on the julia implementation.

## Usage

``` r
cocoReg(
  type,
  order,
  data,
  xreg = NULL,
  constrained.optim = TRUE,
  b.beta = -10,
  start = NULL,
  start.val.adjust = TRUE,
  method_optim = "Nelder-Mead",
  replace.start.val = 1e-05,
  iteration.start.val = 0.6,
  method.hessian = NULL,
  cores = NULL,
  julia = FALSE,
  julia_installed = FALSE,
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
  4 are the general window model: independent (Generalized) Poisson
  components for every nonempty subset of the window of `order + 1`
  consecutive observations, with one coefficient `alpha_L` per nonempty
  lag set (7 coefficients for order 3 and 15 for order 4, named by their
  lags, e.g. `alpha_13`). The likelihood is maximised by Newton's method
  with the exact Hessian: every step goes towards the minimum of the
  quadratic model over the set of admissible parameters. The coordinates
  are those with the stationary mean `lambda / (1 - sum(alpha))`
  (Generalized Poisson: the mean times `1 - eta`) in place of `lambda`
  (with covariates: `beta / (1 - sum(alpha))` for the identity and relu
  link, and `beta` with `log(1 - sum(alpha))` moved into the constant
  for the log link if the covariates contain a constant), otherwise the
  natural parameters. An active-set Newton method in the natural
  parameters (the coefficients, lambda, eta and beta) then finishes the
  fit and checks optimality (multipliers of the active constraints,
  positive definite reduced Hessian, Newton decrement); if this check
  fails, a warning is issued. The Newton method ends without a
  certificate, with the reason in the warning, if it reaches a
  stationary point whose reduced Hessian is singular (the likelihood is
  flat in some direction, e.g. for a series with too little variation;
  standard errors are `NA` or very large), if the gradient grows to more
  than 1e6 times its value at the start of the run (the likelihood has
  no maximum in the interior of the parameter set, as for a nearly
  deterministic series), or after 40 iterations (15 in a first run in
  the natural parameters if the coordinates with the stationary mean are
  available). A run that ends without a certificate is repeated with
  box-constrained L-BFGS-B before the active-set method. The likelihood
  often has several local maxima: the fit is repeated from the centre of
  the parameter space and from a start with `sum(alpha)` close to 1,
  without a certificate also from up to two starts with smaller
  coefficients, and the best result is kept. These repetitions are left
  out if `start` is given and for series with large counts (mean of the
  product of `order` consecutive counts plus one above 5000); a message
  announces fits expected to take minutes. The Newton method continues
  next to the unit root (`sum(alpha)` close to 1), where the natural
  parameters are singular, in the coordinates with the stationary mean;
  with the identity and relu link the rows `X %*% beta >= 1e-9` are
  constraints (identity: all rows of the covariate matrix; relu: the
  rows after the first `order`, and a run that ends on such a constraint
  continues without them). If constraints of the admissible set are
  active at the estimate, the standard errors are those of the model
  restricted to the active face; coefficients fixed by the face get `NA`
  standard errors, and a warning is issued. With covariates, `b.beta` is
  used only for the starting values of the covariate coefficients; the
  coefficients are not bounded. The arguments `constrained.optim`,
  `method_optim`, `start.val.adjust`, `replace.start.val`,
  `iteration.start.val` and `method.hessian` are ignored for orders 3
  and 4, and `julia = TRUE` uses the same algorithm in Coconots.jl
  (version 0.3 or higher, all orders). The assessment functions
  (`predict`, `cocoPit`, `cocoScore`, `cocoResid`, `cocoBoot`,
  `cocoSoc`) work for orders 3 and 4 on both backends.

- data:

  time series data to be used in the analysis: a numeric vector (or
  one-column matrix or data frame) of finite, non-negative integer
  counts, with at least `order + 2` observations. Counts above 170 are
  not supported. A constant series (in particular an all-zero one) is
  rejected with an error: the likelihood of such data is largest at an
  innovation rate of zero with the autoregressive coefficients summing
  to one, so the model is not identified.

- xreg:

  optional matrix (or data frame, or numeric vector for one covariate)
  of finite explanatory variables for use in a regression model, with
  one row per observation. No constant term is added: the model has one
  coefficient per column of `xreg`, and a column of ones must be
  included for an intercept

- constrained.optim:

  logical indicating whether optimization should be constrained, used
  only with `legacy = TRUE` (orders 1 and 2)

- b.beta:

  numeric value indicating the lower bound for the parameters of the
  explanatory variables for the optimization, used as a bound only with
  `legacy = TRUE` (orders 1 and 2). With the generic implementation (the
  default, and orders 3 and 4) the covariate coefficients are not
  bounded and `b.beta` only enters the starting values

- start:

  optional numeric vector of starting values for the optimization, in
  the order of the fitted parameters: `lambda, alpha[, eta]` (order 1),
  `lambda, alpha1, alpha2, alpha3[, eta]` (order 2),
  `lambda, alpha_1, alpha_2, alpha_3, alpha_12, ...[, eta]` (orders 3
  and 4, natural parameters), or `alpha[s][, eta], beta1, ..., betak`
  with covariates. The generic implementation then makes a single fit
  from these values; by default it also tries other starting values and
  keeps the best result

- start.val.adjust:

  logical indicating whether starting values should be adjusted, used
  only with `legacy = TRUE`

- method_optim:

  character string indicating the optimization method to be used, used
  only with `legacy = TRUE` (the generic implementation always uses
  L-BFGS-B and Newton's method, see `legacy`). In the julia
  implementation this is by default the LBFGS algorithm

- replace.start.val:

  numeric value indicating the value to replace any invalid starting
  values, used only with `legacy = TRUE`

- iteration.start.val:

  numeric value indicating the proportion of the interval to use as the
  new starting value, used only with `legacy = TRUE`

- method.hessian:

  deprecated and ignored. On both backends the gradient and the Hessian
  of the log-likelihood are exact: from formulas in the generic
  implementation (at orders 1 and 2 the Hessian is the forward-mode
  automatic derivative of the gradient, except for Poisson models
  without covariates), by forward-mode automatic differentiation with
  `legacy = TRUE`.

- cores:

  numeric indicating the number of threads used to evaluate the
  likelihood of order-2, order-3 and order-4 models on the RCPP backend.
  Defaults to the number of physical cores minus one, at most the CPUs
  allocated to the process (`SLURM_CPUS_PER_TASK`, `NSLOTS`, affinity
  mask on Linux) (capped at 2 while `_R_CHECK_LIMIT_CORES_` is set, e.g.
  during CRAN checks). On the generic implementation (default) the value
  is passed to the likelihood evaluations of all orders, but threads are
  used only for tables of sufficient size, which in practice occur at
  orders 2 to 4. With `legacy = TRUE` only the order-2 kernels use it,
  and it has no effect on order-1 models. It has no effect on the Julia
  backend. Results are identical for any number of threads.

- julia:

  if TRUE, the model is estimated with julia. This can improve
  computational speed significantly since julia makes use of derivatives
  using autodiff. All orders are available (Coconots.jl 0.3 or higher,
  the same model, parameter layout, algorithm and results as the RCPP
  backend up to numerical precision, standard errors and warnings as
  there; the status of the optimality check is stored in `$status`).
  Only `type`, `order`, `data`, `xreg`, `start`, `link_function`,
  `b.beta` and `legacy` are used as other inputs (default: FALSE). The
  Julia session uses `JULIA_NUM_THREADS` threads; if the variable is not
  set when the session starts it is set to the default of `cores`.

- julia_installed:

  if TRUE, the model R output will contain a julia compatible output
  element.

- link_function:

  Specifies the link function for the conditional mean of the innovation
  (\\\lambda\\). The default is `log`, but other available options
  include `identity`, `relu`, and `softplus`. This parameter is
  applicable only when covariates are used. Note that using the
  `identity` link function may result in \\\lambda\\ becoming negative.
  With the default implementation (`legacy = FALSE`) the rows
  \\x_t'\beta \ge 10^{-9}\\ are constraints of the fit for the identity
  and the relu link, and `b.beta` only enters the starting values. With
  `legacy = TRUE`, the positivity of \\\lambda\\ can be supported by
  ensuring that all covariates are positive and by setting `b.beta` to a
  small positive value, which restricts \\\beta\\ to positive values.

- legacy:

  logical. If FALSE (default), models of all orders are fitted by the
  generic implementation: an active-set Newton method with the exact
  Hessian, after box-constrained L-BFGS-B with the exact gradient at
  orders 1 and 2, while orders 3 and 4 use L-BFGS-B only to repeat a run
  that fails the optimality check. If TRUE, models of order 1 and 2 are
  fitted by the dedicated implementation of earlier versions
  (Nelder-Mead or BFGS via `constrOptim`/`optim`, controlled by
  `method_optim`, `constrained.optim`, `start.val.adjust`,
  `replace.start.val` and `iteration.start.val`). `legacy = TRUE` is an
  error for orders 3 and 4. With `julia = TRUE` it selects the frozen
  order 1 and 2 code of Coconots.jl. The fitted object stores the value
  in `$legacy`; `cocoScore`, `cocoPit` and `predict` use the dedicated
  density code for a legacy fit and the generic code otherwise (a fit
  without this field is treated as a legacy fit at orders 1 and 2). The
  simulations of `cocoBoot` and of the k-step forecasts use the generic
  simulator for a non-legacy fit and the dedicated simulators (orders 1
  and 2) for a legacy fit; `cocoSim` has its own argument `legacy`.

## Value

an object of class coco. It contains the parameter estimates, standard
errors, the log-likelihood, and information on the model specifications.
If julia is used for parameter estimation or the julia installation
parameter is set to TRUE, the results contain an additional Julia
element that is called from the model julia assessment tools if they are
run with the julia implementation.

## Details

Memory at orders 3 and 4: the likelihood evaluations of the fit are
limited to 8 GB or 40 percent of the physical memory, whichever is
smaller, for all tables together, and use fewer threads when the tables
of several threads would exceed it; a window that needs more stops with
an error before the optimisation starts. The assessment functions keep
the limit of 2 GB; simulation (also in
[`cocoBoot`](https://manuhuth.github.io/coconots/reference/cocoBoot.md))
may exceed it for one table, see
[`cocoSim`](https://manuhuth.github.io/coconots/reference/cocoSim.md).

A warning is issued if the fitted autoregressive coefficients sum to one
(1 - sum(alpha) \<= 1e-7, the slack with which the generic fit treats a
constraint as active): the implied stationary mean is then not finite
and
[`cocoSim`](https://manuhuth.github.io/coconots/reference/cocoSim.md),
[`cocoBoot`](https://manuhuth.github.io/coconots/reference/cocoBoot.md)
and `predict` with `k > 1` stop with an error for the fit. Let a time
series of counts be \\\\X_t\\\\ and be \\R(\cdot)\\ a random operator
that differs between model specifications. For more details on the
random operator, see Jung and Tremayne (2011) and Joe (1996). The
general first-order model is of the form \$\$X_t = R(X\_{t-1}) +
W_t,\$\$ and the general second-order model of the form \$\$X_t =
R(X\_{t-1}, X\_{t-2}) + W_t,\$\$ where \\W_t\\ are i.i.d Poisson (\\W_t
\sim Po(\lambda_t)\\) or Generalized Poisson (\\W_t \sim GP(\lambda_t,
\eta)\\) innovations. Through closure under convolution the marginal
distributions of \\\\X_t\\\\ are therefore Poisson or Generalized
Poisson distributions, respectively.

If no covariates are used \\\lambda_t = \lambda\\ and if covariates are
used \$\$g(\lambda_t) = \sum\_{j = 1}^k \beta_j \cdot z\_{t,j},\$\$
whereby \\z\_{t,j}\\ is the \\j\\-th covariate at time \\t\\ and \\g\\
is a link function. No intercept is added; a constant term requires a
column of ones in `xreg`. Currently supported link functions are: the
identity \\g(x) = x\\, the logarithmic link \\g(x) = \ln x\\, relu
\\g(x) = \max(x, \epsilon)\\ for small \\\epsilon \> 0\\, and softplus
\\g(x) = \log(\exp(x) - 1)\\. To ensure positivity of \\\lambda\\ if the
identity function is used, the default implementation constrains
\\\sum_j \beta_j z\_{t,j} \ge 10^{-9}\\ for all \\t\\; with
`legacy = TRUE` or `julia = TRUE`, \\\beta_j, z\_{t,j} \> 0\\ can be
enforced via `b.beta`. Alternatively, computational values of \\\lambda
\leq 0\\ can be set to a small positive value. This option is named
'relu', due to its similarity to a ReLU function commonly used in
machine learning. The softplus link uses a numerically stable
implementation of its inverse \\\log(1 + \exp(x))\\, ensuring \\\lambda
\> 0\\ and smooth gradients everywhere.

Standard errors are computed by the square root of the diagonal elements
of the inverse Hessian. With the default generic implementation, the
parameters of the order-2 model are the coefficients of the lag sets
\\\\1\\\\, \\\\2\\\\ and \\\\1,2\\\\, in the same order and with the
same names (`alpha1`, `alpha2`, `alpha3`) as before, and the admissible
region is the same (\\\alpha_i \ge 0\\, \\\alpha_1 + \alpha_2 + \alpha_3
\le 1\\, \\2\alpha_1 + \alpha_3 \le 1\\). Estimates for orders 1 and 2
can differ from those of earlier versions (or of `legacy = TRUE`) by
about 1e-7, and by more where the Nelder-Mead fit had not converged. If
the estimate lies on the boundary of the admissible region, the standard
errors are those of the model restricted to the active face, `NA` for
the coefficients fixed by the face, and a warning is issued.

This function is implemented in two versions. The default runs on RCPP.
An alternative version uses a julia implementation which can be chosen
by setting the argument julia to TRUE. In order to use this feature, a
running julia installation is required on the system. The RCPP
implementation uses by default an active-set Newton method with exact
derivatives (orders 1 and 2: after box-constrained L-BFGS-B); with
`legacy = TRUE` (orders 1 and 2) it uses the derivative-free Nelder-Mead
optimizer to obtain parameter estimates. The julia implementation
(default, `legacy = FALSE`) runs the same algorithm as the generic RCPP
implementation; with `legacy = TRUE` it uses julia's automatic
differentiation in order to obtain gradients such that it can use the
LBFGS algorithm for optimization. This enhances the numeric stability of
the optimization and yields an internal validation if both methods yield
qualitatively same parameter estimates. Furthermore, the julia
implementation can increase the computational speed significantly,
especially for large models.

The model assessment tools
[`cocoBoot`](https://manuhuth.github.io/coconots/reference/cocoBoot.md),
[`cocoPit`](https://manuhuth.github.io/coconots/reference/cocoPit.md),
and
[`cocoScore`](https://manuhuth.github.io/coconots/reference/cocoScore.md)
will use a julia implementation as well if they are called with
`julia = TRUE` and the fit contains the julia handle, i.e. if `cocoReg`
was run with julia or with `julia_installed = TRUE`. Otherwise the R/C++
code is used. Additionally, one can make the RCPP output of `cocoReg`
compatible with the julia model assessments by setting `julia_installed`
to true. In this case, the user can choose between the RCPP and the
julia implementation for model assessment.

## References

Jung, R. C. and Tremayne, A. R. (2011) Convolution-closed models for
count time series with applications. *Journal of Time Series Analysis*,
**32**, 268–280.

Joe, H. (1996) Time series models with univariate margins in the
convolution-closed infinitely divisible class. *Journal of Applied
Probability*, **33**, 664–677.

## Author

Manuel Huth

## Examples

``` r
## GP2 model without covariates
length <- 1000
par <- c(0.5,0.2,0.05,0.3,0.3)
data <- cocoSim(order = 2, type = "GP", par = par, length = length)
fit <- cocoReg(order = 2, type = "GP", data = data)

##Poisson1 model with covariates
length <- 1000
period <- 12
sin <- sin(2*pi/period*(1:length))
cos <- cos(2*pi/period*(1:length))
cov <- cbind(sin, cos)
par <- c(0.2, 0.2, -0.2)
data <- cocoSim(order = 1, type = "Poisson", par = par, xreg = cov, length = length,
                init = 1)
fit <- cocoReg(order = 1, type = "Poisson", data = data, xreg = cov)
```
