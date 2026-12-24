# Changelog

## coconots (development version)

### S3 methods of the result classes

- The result classes `coco`, `cocoBoot`, `cocoPit`, `cocoResid`,
  `cocoScore`, `cocoSoc`, `cocoForecast` and `cocoForecastCollection`
  have distinct `print`, `summary` and `plot` methods (see
  [`?"coconots-methods"`](https://manuhuth.github.io/coconots/reference/coconots-methods.md)).
  `print` writes a few lines of text and returns its argument invisibly
  (`print` of `cocoPit`, `cocoResid` and `cocoForecastCollection` no
  longer draws), `summary` returns an object of class `summary.<class>`
  with the full tables (new elements `coefficients`, `aic`, `bic` of
  `summary.coco` and `table` of the others), `plot` draws and `autoplot`
  returns the `ggplot` object. New methods: `print`, `summary`, `plot`
  and `autoplot` of `cocoScore` and `cocoSoc`, `print` of
  `cocoForecast`. The duplicated definitions of `print.cocoPit` and
  `print.cocoResid` are removed.

- `cocoScore` returns an object of class `cocoScore` with the additional
  element `obs.scores` (data frame of the logarithmic, quadratic and
  ranked probability score of each scored observation; `NULL` for
  `julia = TRUE`). The other elements are unchanged.

- The text output uses the `cli` package (plain text where colour is not
  supported); all plots share one theme and a colour-blind-safe palette.
  `plot.coco` draws the fitted values, the Pearson residuals and their
  autocorrelation in one figure (`patchwork`) and no longer waits for
  input; its argument `interactive` is deprecated and ignored.
  `autoplot.coco` accepts `which = "all"`.

- The deprecated
  [`ggplot2::aes_string`](https://ggplot2.tidyverse.org/reference/aes_.html)
  is no longer used, and the package computes autocorrelations with
  [`stats::acf`](https://rdrr.io/r/stats/acf.html) instead of
  [`forecast::Acf`](https://pkg.robjhyndman.com/forecast/reference/Acf.html)/[`forecast::ggAcf`](https://pkg.robjhyndman.com/forecast/reference/autoplot.acf.html)
  (same values); `forecast` is removed from the imports, `cli` and
  `patchwork` are added. \## Julia backend for orders 1 to 4

- `julia = TRUE` is available for all orders (Coconots.jl 0.3.0 or
  higher): `cocoReg`, `cocoSim`, `cocoScore`, `cocoPit`, `cocoResid`
  (new argument `julia`), `cocoBoot`, `predict` and `cocoSoc`. The
  generic Julia implementation runs the same algorithm as the default
  RCPP implementation (box-constrained L-BFGS-B at orders 1 and 2,
  Newton’s method from the start values at orders 3 and 4, then an
  active-set Newton method with certificate, unit-root continuation,
  standard errors on the active face with `NA`, extra runs) and agrees
  with it to numerical precision (cross-backend tests in
  `test-julia-parity.R`).

- `cocoReg(julia = TRUE, legacy = )` passes `legacy` to Coconots.jl
  (`legacy = TRUE`: the frozen order 1 and 2 code); `$legacy` of the fit
  reflects it. A Julia fit now stores `$status` (terminal state of the
  optimality check), also stored by RCPP fits, and raises the warnings
  of the Julia fit as R warnings with the same texts as the RCPP path.

- The parameter layout is `lambda` first on both backends; the rotation
  of the parameter vector between R and Julia is removed
  (`cocoSim(julia = TRUE)`, the Julia fit, `julia_installed = TRUE`).
  `julia_installed = TRUE` builds the Julia handle for fits of any
  order.

- `cocoScore`, `cocoPit`, `cocoBoot` and `predict` take the defaults of
  the RCPP backend on Julia too (`max_x` is the lower limit of a growing
  summation range, `J` bins, 1000 bootstrap replicates, the exact
  one-step distribution as step 1 of the k-step forecast unless
  `simulate_one_step_ahead = TRUE`). `cocoBoot` reads the replicates
  `acfs` of Coconots.jl; the envelope is computed in R on both backends.

- [`installJuliaPackages()`](https://manuhuth.github.io/coconots/reference/installJuliaPackages.md)
  installs Coconots.jl 0.3 (minimum version 0.3.0). `JULIA_NUM_THREADS`
  is set to `coco_default_cores()` (physical cores minus one, bounded by
  the allocated CPUs) when the Julia session starts, if the variable is
  not set.

- The workflow `julia-tests.yaml` installs the registered Coconots.jl;
  the repository variable `COCONOTS_JL_REF` or the input of a manual run
  selects a branch or tag of the GitHub repository instead.

- Generic fit of order 2: the extra run from the start with 0.3 on the
  lag set {1, 2} when the fitted `alpha3` is at most 1e-8 is made for
  the Poisson model too (before: Generalized Poisson only), as in
  Coconots.jl.

### Speed of orders 1 and 2 and of models with covariates

- The likelihood of the generic fit at orders 1 and 2, its gradient and
  its Hessian are computed by direct sums (`src/order12.h`) instead of
  the tables of the recursion: for Generalized Poisson models, and for
  Poisson models with covariates (Poisson models without covariates keep
  the shared table, which is faster there). The number of operations per
  window grows with the third power of the counts (Generalized Poisson)
  or the second (Poisson) instead of the fourth and third at order 2,
  and time points with the same covariate values up to rounding
  (e.g. seasonal dummies, or sine and cosine terms with an integer
  period) share their work. The results agree with those of the tables
  up to rounding.
- With covariates the exact Hessian at orders 1 and 2 needs 2^p
  (Poisson) or 2^p + 1 (Generalized Poisson) tangents of the gradient at
  order p, whatever the number of covariates (before: one per
  parameter).
- Order 2: the scores, the PIT, the residuals,
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`dGP()`](https://manuhuth.github.io/coconots/reference/dGP.md)/[`pGP()`](https://manuhuth.github.io/coconots/reference/dGP.md)
  and the simulation with covariates use a direct form of the law of the
  part of the count that is carried over from the past instead of the
  tables (many paths: outside the table that the paths share). Seeded
  simulations give the same series as before.
- The Hessian of the generic fit was `NaN` when the probability of some
  window was below about 1e-154 (e.g. two counts of 170 in a series with
  mean 12); it is now finite.

### Speed of orders 3 and 4

- The gradient and the exact Hessian of the likelihood are read off the
  table of the value: the derivative of a window probability with
  respect to a component rate is a weighted sum of the probabilities of
  smaller windows, and the second derivatives apply the same formula
  twice. Before, the gradient needed a second pass through the table and
  every column of the Hessian two passes with dual numbers. With
  covariates the gradient now costs about as much as the value and the
  Hessian one to three times as much (before: 3 to 5 and 10 to 75 times,
  depending on the compiler); the results agree with the previous ones
  up to rounding, and an evaluation holds no tables besides those of the
  value.
- The fit uses Newton’s method from the start values instead of L-BFGS-B
  followed by Newton’s method, in the coordinates of the stationary mean
  where they exist (new: also for the log link with a constant among the
  covariates). A run that ends without a certificate is repeated with
  L-BFGS-B. In simulated series with means up to 7 a fit, with all its
  runs, took at the median 35 evaluations of the likelihood at order 3
  and 41 (100 to 400 counts) or 73 (50 to 120 counts) at order 4;
  before, about 40 and 110.
- Every fit with moderate counts and without `start` makes two more
  runs, from the centre of the parameter space and from a start next to
  the unit root (before: only the latter, and only if the fitted
  autoregressive coefficients summed to 0.75 or more). The likelihood
  often has several local maxima, and the best end point of the runs is
  kept, so estimates can change.
- Nearly deterministic series could end the fit with an error (“The
  alpha parameters imply a negative component rate”, “The estimate has
  an innovation rate lambda_t = link(x_t’ beta) that is not positive at
  some t”). The end point of every run is now moved to an admissible
  estimate, a run that has none is dropped, and the fit stops only if no
  run is left. With the identity link the constraint on `x_t' beta` also
  includes the first `order` rows of `xreg`.

### Fit with the relu link and next to the unit root, all orders

- Relu link: a fit with some `lambda_t` at the floor of the link could
  pass the optimality check at a point that is not a maximum. The
  coordinates of the stationary mean, in which the fit runs next to the
  unit root and after a failed check, scale `x_t' beta` but not the
  floor, so that the run maximised another likelihood. Such a run is now
  finished in the natural parameters, and the estimate can change.
- The estimate is projected onto the active constraints at the end of
  the fit. Next to the unit root this step could cost likelihood (48
  units in one simulated series); the point before the projection is now
  kept if its likelihood is higher.
- Component rates that are 0 in exact arithmetic but came out as about
  1e-17 are treated as 0 in the likelihood. Windows that are impossible
  there had an arbitrary probability before.
- Orders 1 and 2: the run from a persistent start is finished in any
  case (before: dropped if its first stage ended above the value of the
  fit), so that the RCPP and the Julia backend find the same maximum
  more often. One more run starts from the centre of the parameter space
  if the first one ends without a certificate, with a coefficient of 0
  or with coefficients that sum to 0.75 or more: series that grow
  steadily or repeat a pattern often have several local maxima there.
- A run of the Newton method that ends below the likelihood of its start
  is not taken.
- Orders 1 and 2: the sums of the likelihood are evaluated with scaled
  tables if they leave the range of double precision (means far above
  the counts next to the unit root, innovation rates close to 0). Fits
  of steadily growing series with large counts no longer stop there.
- Softplus link: `log(1 + exp(x))` is evaluated with `log1p`; it was 0
  for `x` below about -36.7.

## coconots 2.0.6

### Fit of orders 3 and 4 (degenerate series and memory, [\#25](https://github.com/manuhuth/coconots/issues/25))

- The tables of one likelihood evaluation of a fit (the Hessian pass has
  dual numbers and twice the size of the gradient’s) are now allowed up
  to 8 GB or 40 percent of the physical memory, as in the simulators
  (`ho_mem_limit()` is raised for the call and restored); before they
  were limited to 2 GB, so that an order-3 Generalized Poisson fit with
  counts around 120 stopped with “needs about 2.3 GB for one evaluation,
  above the cap of 2 GB”. The check of the Hessian pass still runs once
  at the start, so a fit above the limit ends in seconds. The number of
  threads of a fit with covariates is bounded by the same limit (before:
  by 2 GB). Test run, 14 threads: a series of 100 counts (Poisson with
  mean 100, six counts of 124) at order 3, Generalized Poisson, no
  covariates: before the error after 0.25 s; now the Hessian pass runs
  (peak resident memory 2.6 GB, 20 minutes for one Hessian at 14
  threads). Such a fit takes hours; the message about expected fit time
  applies.
- The Newton method of the generic fit has two further terminal states
  without a certificate, both named in the warning: a stationary point
  whose reduced Hessian is singular (first-order conditions hold, no
  direction of negative curvature; the likelihood is flat in some
  direction, e.g. for deterministic series; before reported as “reduced
  Hessian not positive definite” or “iteration limit”), and a run whose
  gradient grows to more than 1e6 times its value at the start (the
  iterates run to the boundary at infinity, the likelihood has no
  interior maximum, e.g. for a nearly deterministic series with
  covariates; before 40 iterations, in which the gradient doubled each
  time). Certified fits are unaffected: the largest growth of the
  gradient in the 124 simulated fits tried (orders 1 to 4, also at
  sum(alpha) 0.9 and 0.99) was 4.6. Fits on such series took 28 to 40
  percent less time (four test series, 1.4 to 49 s before).
- An uncertified estimate with a coefficient at -1e-15 (rounding) ended
  with the error “alpha and eta must be between or equal to zero and
  one” instead of the fit with its warning (order 4 with a covariate
  column, nearly deterministic series); the coefficients are now clamped
  to \[0, 1\] at rounding level.

### Fit of orders 3 and 4 (evaluations)

- The generic fit no longer repeats an evaluation at a point it has
  evaluated with at least the derivatives asked for (the value at the
  start was computed three times, the value at the end of the Newton
  method once more, and L-BFGS-B returns to the same boundary point in a
  line search), and the Newton method returns the derivatives of the
  point it ends at also without a certificate, so that the estimate
  needs no second Hessian when that point is the estimate. The results
  are bit-identical to those of the previous version (300 simulated
  series, orders 1 to 4, with and without covariates, boundary and
  near-unit-root series included: likelihood and parameters equal to
  1e-17). In the five slow fits of a robustness study (orders 3 and 4
  with large or trending counts) the gradient evaluations fall by 0 to
  16 percent and the Hessians by 0 to 2 of 2 to 4; time at 14 threads by
  6 to 20 percent.
- For series with a table cost `mean(prod(window + 1))` above 5000 the
  active-set Newton method starts on the face of the constraints that
  are active at the L-BFGS-B point (the move that its first step makes
  in any case); the derivatives of its last point are then those of the
  estimate, and the Hessian that was evaluated once more after the final
  projection is saved.
- A fit whose Hessian tables are above the memory limit (twice the size
  of those of the gradient) now ends at once with the error that the
  Hessian gave after the L-BFGS-B stage (an order-3 fit with counts
  around 100: the error came after 25 minutes, now after one
  evaluation); see the first section for the limit.
- Documented and not changed: an earlier hand-over to the Newton method
  (after 60 L-BFGS-B iterations), a looser `factr`, the memory of
  L-BFGS-B, a scaling of the box coordinates from the Hessian at the
  start and L-BFGS-B in the coordinates of the stationary mean needed as
  many or more evaluations (the Newton method then needs 34 to 42
  Hessians to find the active set).

### Window tables of orders 3 and 4 (simulators)

- The early size bound of a window table (error “needs at least …”) now
  also exists for Poisson models (before only for Generalized Poisson),
  and it is tighter for unequal counts under both rules: the states
  reached while the leader is reduced, together with the states reached
  after it, with the closure of the next leader counted as well. All
  bounds are lower bounds of the size counted after the closure is
  built, so what was accepted before is accepted now. The size counted
  no longer includes the length of the prefix index left by an earlier
  build in a reused workspace; it is now the same for every history,
  never larger than before, and so some tables refused before at the
  limit are accepted.
- A simulation step whose next table exceeds the limit first tries the
  largest extent that fits (the bytes of the size check are linear in
  the extent, slope 8 times the number of prefixes of the closure) and
  stops only if the draw lies beyond that table too; before, the error
  came as soon as the next table, larger by half, did not fit although
  the draw was within the largest table that did. The values drawn do
  not depend on the extent of a table.
- The fill of a window table in the simulators (`cocoSim`, `cocoBoot`
  and the k-step forecast at orders 3 and 4; the runs of one level of
  the recursion are independent) uses several threads for tables of at
  least 20000 cells and enough work (`cores` of
  `simHOmulti`/`simHOcovmulti`, set to `coco_default_cores()`). Four
  counts of 60 at order 4, Generalized Poisson, took about 15 s on one
  core and about 4 s on 8; four counts of 70 about 210 s and 35 s. Draws
  are identical for every number of threads and to those of the previous
  version.

### Bug fixes

- [`cocoBoot()`](https://manuhuth.github.io/coconots/reference/cocoBoot.md)
  with `numb.lags = 1` no longer fails with a names error (the one-row
  matrix of the confidence bands was reduced to a vector).

- Generic fit of the Generalized Poisson model of order 2
  (`legacy = FALSE`): when the fitted coefficient of the lag set {1, 2}
  (`alpha3`) is 0, the fit takes one more run from a start with 0.3 on
  that set and `eta` 0.2 and keeps the result if the likelihood is
  higher. The likelihood can have a second local maximum with `alpha3`
  and `eta` positive next to the boundary maximum where the default
  start ends (found in 2 of 448 Generalized Poisson order-2 fits of a
  smoke experiment, log-likelihood higher by 0.28 and 1.67; the
  dedicated fit had reached it). The experiment found no other change;
  the extra run applies to 102 of the 448 fits and the fits take 33
  percent longer on average (0.16 to 0.22 s). No further local maximum
  was found by 25 random starts per series.

- Generic fit of orders 3 and 4 (`legacy = FALSE`): the active-set
  Newton method could cycle at a degenerate vertex until its iteration
  limit, so that the optimality check failed and the estimate was not a
  maximum (mostly order 4 near the unit root). In a smoke sample of 110
  simulated series on which an earlier version failed the check, 23
  still failed before this change and 3 fail now (Generalized Poisson
  fits with `eta` 0.9, and one boundary vertex with a singular Hessian);
  the likelihood of the fits that now pass is higher than before. Cause:
  a row of the active set was released by its multiplier at the
  minimiser of the quadratic model, which contains the term `H s` of the
  move onto the face (curvature of order 1e13 near the unit root) and
  need not have the sign of the multiplier at the current point; the
  step then did not leave the released row and was blocked by it at
  length zero, the row was activated again and released again. Now,
  after a step of length zero, a row is released only if its multiplier
  at the current point is negative too, the multipliers at the current
  point are used when the reduced Hessian is indefinite, a damped step
  that does not leave the released row is replaced by the projected
  gradient, and a row violated by rounding blocks at length zero instead
  of at a negative step length. Fits that were certified before are
  unchanged, and so is the speed (smoke sample of 100 regular series,
  orders 1 to 4, with and without covariates: likelihood and parameters
  unchanged to 1e-8 except one fit whose likelihood is higher by 2e-7).

- Orders 3 and 4: a window table that exceeds the memory limit is
  refused before its closure is built when a lower bound of its size
  (the states reached by the leader steps alone, exact for equal counts)
  already exceeds the limit (error “needs at least …”, after minutes
  before: four counts of 100 took about 80 s), and while the closure is
  built as soon as the prefixes and cells counted so far exceed it. The
  closure takes only the steps of size 1 (the larger steps are repeated
  ones), which gives the same sets and run lengths and builds them 2 to
  8 times faster. A simulation step whose table does not contain the
  draw extends the next table by the probability mass still missing
  instead of by half, so that a history far above the mean needs fewer,
  not ever larger, tables
  ([\#24](https://github.com/manuhuth/coconots/issues/24)). Draws,
  densities, likelihoods and assessment columns are unchanged.

- Dedicated (legacy) order-1/2 fits: a numerically singular Hessian at
  the estimate (unit root) gives `NA` standard errors and a warning
  instead of an error from
  [`solve()`](https://rdrr.io/r/base/solve.html).

- Orders 3 and 4: the simulators (`cocoSim`, `cocoBoot`, k-step
  forecasts) keep tables, cache and box within one budget of 2 GB,
  release them before and after a window table that exceeds it, hand the
  freed memory back to the system, warn with the size and the history of
  such a table, and name the history, path and time in the error of a
  table above the limit
  ([\#24](https://github.com/manuhuth/coconots/issues/24)). Draws are
  unchanged. The memory behaviour is documented in `cocoReg`, `cocoSim`
  and `cocoBoot`.

- Dedicated order-1 and order-2 code (`legacy = TRUE`,
  [`cocoScore()`](https://manuhuth.github.io/coconots/reference/cocoScore.md),
  [`cocoPit()`](https://manuhuth.github.io/coconots/reference/cocoPit.md),
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`cocoBoot()`](https://manuhuth.github.io/coconots/reference/cocoBoot.md)
  for such fits, and the internal `dGP1`, `dGP2`, `pGP2`, `dR2`): the
  densities, likelihoods (with and without covariates, also their
  gradients and Hessians) and simulators returned `NaN`, `Inf` or 0
  where the order-2 normaliser `P(y, z)` falls below the smallest double
  (alpha sum close to 1, so that the mean count is some hundred) or
  where the pow/exp tables overflow (large counts at large rates, and
  order 1 with `eta` near 1 at counts near 170). Where the plain
  evaluation is not usable (normaliser zero, subnormal or not finite, or
  a non-finite result) the same quantities are now evaluated as sums of
  logarithms; all other values are bit-identical to before. Reported as
  [\#23](https://github.com/manuhuth/coconots/issues/23).

- `legacy = TRUE` with covariates and the identity link: a point with
  `lambda_t <= 0` is no longer evaluated as a probability (the
  expression exceeded 1 there and produced log-likelihoods above 0,
  e.g. +613, with every `lambda_t` negative); such an observation now
  contributes the penalty `log(1e-12)` like the existing guard for a
  non-positive likelihood. Fits whose `lambda_t` stay positive are
  unchanged.

- Generic fit (`legacy = FALSE`) near the unit root and at the kinks of
  the identity and relu link ended below the likelihood of the dedicated
  fit in 0.2 percent of the comparisons of a simulation study (almost
  always with `sum(alpha)` near 1; issue 22). Causes and changes: (1)
  the natural parameters `(lambda, alpha)` are singular at
  `sum(alpha) = 1` (the curvature in the direction of `lambda` is of
  order 1e17 and the damped Newton step of that scale did not move); the
  Newton method continues, after a failed certificate, in coordinates
  with the stationary mean `lambda / (1 - sum(alpha))` in place of
  `lambda` (`beta / (1 - sum(alpha))` for covariates with the identity
  and relu link), in which the likelihood is smooth up to the unit
  root; (2) an indefinite or singular reduced Hessian is handled by the
  step with the absolute values of its eigenvalues and, at a stationary
  point, a step along the direction of most negative curvature (instead
  of a shift of the order of the largest curvature); (3) with the
  identity and relu link the rows `x_t' beta >= 0` are constraints of
  the Newton method (relu: the optimiser could stop on the plateau where
  `lambda_t` is at its floor for all `t`); (4) the fit is repeated once
  from a start with the mass on the single-lag sets and
  `sum(alpha) = 0.98` when the fit has `sum(alpha) >= 0.75`, because the
  likelihood can have a second local maximum next to the unit root, and
  the restarts after a failed certificate continue in the new
  coordinates. The likelihood of fits that already reached a certified
  maximum is unchanged. The identity-link fits of the dedicated code can
  have `lambda_t <= 0` (the dedicated kernels do not reject it and the
  Generalized Poisson expression is then not a probability), and thus
  log-likelihoods above 0.

- Models at the unit root no longer make
  [`cocoBoot()`](https://manuhuth.github.io/coconots/reference/cocoBoot.md),
  [`cocoSim()`](https://manuhuth.github.io/coconots/reference/cocoSim.md)
  and [`predict()`](https://rdrr.io/r/stats/predict.html) with `k > 1`
  run for hours. The generic simulator (all orders, with and without
  covariates; also used by
  [`cocoBoot()`](https://manuhuth.github.io/coconots/reference/cocoBoot.md)
  and the k-step forecast) runs an upper bound of the mean count,
  `m_t = sum(alpha) * max(m_{t-1}, ..., m_{t-p}) + lambda_t / (1 - eta)`,
  forward from the start values and stops with an error naming the
  cause, before drawing any random number, if `1 - sum(alpha) <= 1e-7`
  (unit root: the stationary mean is not finite, whatever the horizon)
  or if the bound is not finite or exceeds the largest supported count
  170 at some simulated step (without covariates: the stationary mean
  `lambda / ((1 - sum(alpha)) (1 - eta))` is above 170). A huge
  innovation rate (for example `beta` of 340 with the log link) is
  reported in the same way instead of as “negative or missing counts in
  the simulation history”. Draws of models that pass the check are
  unchanged.
  [`cocoReg()`](https://manuhuth.github.io/coconots/reference/cocoReg.md)
  warns when the fitted alpha sum is at 1 (`1 - sum(alpha) <= 1e-7`).

- [`predict()`](https://rdrr.io/r/stats/predict.html) with `k = 1`
  (without explicit `max`) stops with an error if less than half of the
  predictive probability lies on the counts 0 to 170 (it used to return
  a density of zeros or `NaN` without a message when `lambda_t` is far
  above the count limit).

- [`cocoReg()`](https://manuhuth.github.io/coconots/reference/cocoReg.md)
  rejects a constant series (an all-zero series included) at entry on
  all paths (generic, `legacy = TRUE`, Julia, with and without `xreg`)
  with the message that the model is not identified for such data. All
  such fits ended at an innovation rate of zero with the autoregressive
  coefficients summing to one (a unit root); all-zero series previously
  failed late with “lambda must be finite and positive”.

- [`cocoResid()`](https://manuhuth.github.io/coconots/reference/cocoResid.md)
  and the assessment of models with covariates (and of histories whose
  box is too large to share) no longer stop with a memory error on
  machines with many cores: the number of threads is bounded by the
  memory budget (each thread holds one table), at least one thread
  always works. `coco_default_cores()` (default of `cores`) also
  respects the CPUs allocated to the process (`SLURM_CPUS_PER_TASK`,
  `NSLOTS`, the affinity mask on Linux); `OMP_NUM_THREADS` and
  `OMP_THREAD_LIMIT` are ignored (they limit OpenMP, not the CPUs
  allocated, and GNU `nproc` would otherwise follow them). Results do
  not depend on the number of threads.

- [`dGP()`](https://manuhuth.github.io/coconots/reference/dGP.md),
  [`pGP()`](https://manuhuth.github.io/coconots/reference/dGP.md) and
  the assessment functions of the generic implementation returned `Inf`
  or `NaN` for large past counts at small rates (the recursion tables
  underflow in double precision). The tables are now recomputed in an
  extended exponent range when they leave the range of double; results
  inside the range are unchanged.

- [`cocoReg()`](https://manuhuth.github.io/coconots/reference/cocoReg.md)
  validates `data` (numeric, finite, non-negative integers) and `xreg`
  (numeric, finite, one row per observation) at entry on all paths, with
  messages. A plain vector as `xreg` (also `xcast` of
  [`predict()`](https://rdrr.io/r/stats/predict.html) and `xreg` of
  [`cocoSim()`](https://manuhuth.github.io/coconots/reference/cocoSim.md))
  is a one-column matrix, so
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`cocoBoot()`](https://manuhuth.github.io/coconots/reference/cocoBoot.md)
  work on such fits.

- Series with a count of 170 can be scored, resolved and forecast at
  orders 2 to 4: the carried-over part of a history is limited to the
  count cap (counts above it are outside the model) instead of raising a
  count error from a history sum above 170. The predictive pmf is then
  truncated, with the existing warning.

- Identity link: the generic likelihood is infinite where some
  `lambda_t = x_t' beta` is not positive, so the optimiser can no longer
  leave the admissible region (a fit with `beta` of order 1e15 and
  negative `lambda_t` is no longer returned);
  [`cocoReg()`](https://manuhuth.github.io/coconots/reference/cocoReg.md)
  stops with a message if `lambda_t` is not positive at the starting
  values.

- Generic fit near the unit root: the projection onto the active face
  moved estimates by O(1) in the likelihood; the Newton step handles an
  indefinite reduced Hessian by a damped step, and after a failed
  certificate the fit restarts at most twice from starting values with
  shrunk alphas and keeps the better result.

- A failed optimality check in the generic fit states the reason
  (iteration limit, indefinite Hessian, no decrease). The restarts after
  a failed check are made only when the tables are small (mean over t of
  prod(window + 1) at most 5000).

- [`cocoSim()`](https://manuhuth.github.io/coconots/reference/cocoSim.md)
  at order 4 stops at once with the memory message when the stationary
  mean alone needs a window table above 8 GB (for example the degenerate
  fit of a constant series with mean about 100), instead of building
  larger and larger tables for minutes. Fits whose alphas sum to 1 up to
  rounding are not changed.

### Changes in behaviour

- One admissible parameter set for all generic computations (orders 1 to
  4, default `legacy = FALSE`): the set of the regression (`lambda > 0`,
  `0 <= alpha <= 1`, `sum(alpha) <= 1`, component rates nonnegative up
  to rounding, `0 <= eta <= 1`), checked by one function with one set of
  messages in `cocoReg` (estimate and `start`), `cocoSim`, `cocoBoot`,
  `predict`, `cocoScore`, `cocoPit`, `cocoResid`, `dGP` and `pGP`. Every
  estimate of a generic fit, including fits on the boundary, passes all
  of them. Formerly the simulation required `alpha < 1`,
  `sum(alpha) < 1`, `eta < 1` and unit rates `>= -1e-12`, with messages
  differing from those of the assessment functions. `legacy = TRUE`
  keeps its checks.

- [`cocoReg()`](https://manuhuth.github.io/coconots/reference/cocoReg.md)
  fits models of all orders (1 to 4) by the generic implementation by
  default (new argument `legacy = FALSE`): box-constrained L-BFGS-B with
  the exact gradient, followed by an active-set Newton method with the
  exact Hessian. The estimates for orders 1 and 2 can differ from
  earlier versions by about 1e-7, and by more where the former
  Nelder-Mead / `constrOptim` fit had not converged. The parameter
  layout and names of [`coef()`](https://rdrr.io/r/stats/coef.html) are
  unchanged (order 2: the lag sets {1}, {2}, {1,2} are `alpha1`,
  `alpha2`, `alpha3`), and the admissible region is the same. If the
  estimate lies on the boundary of the admissible region (for example
  `alpha = 0`), the standard errors are those of the model restricted to
  the active face, `NA` for the coefficients fixed by the face, and a
  warning is issued.

- `cocoReg(..., legacy = TRUE)` restores the previous behaviour for
  orders 1 and 2 (dedicated kernels, `method_optim`,
  `constrained.optim`, start-value arguments, numerical Hessian). It is
  an error for orders 3 and 4 and is ignored with `julia = TRUE`. The
  arguments `method_optim`, `constrained.optim`, `start.val.adjust`,
  `replace.start.val` and `iteration.start.val` have an effect only with
  `legacy = TRUE`; `method.hessian` is ignored on all paths (with a
  warning, since the derivatives are computed by automatic
  differentiation); `b.beta` only sets the starting values of the
  covariate coefficients on the generic path.

- [`cocoSim()`](https://manuhuth.github.io/coconots/reference/cocoSim.md)
  for orders 1 and 2 (RCPP backend) uses the generic simulator of orders
  3 and 4 by default (new argument `legacy = FALSE`). Seeded simulations
  at orders 1 and 2 give different draws than in versions up to and
  including 2.0.5 (the distribution is the same): without covariates and
  without `init` the first `order` values are an exact draw from the
  stationary law and no burn-in of 200 observations is used, and the
  start values are no longer drawn from the innovation distribution.
  `legacy = TRUE` restores the dedicated simulator with its former
  draws. The argument is ignored with `julia = TRUE`.

- [`cocoBoot()`](https://manuhuth.github.io/coconots/reference/cocoBoot.md)
  and the k-step forecast of
  [`predict()`](https://rdrr.io/r/stats/predict.html) simulate all
  replicates or paths of a fit with `legacy = FALSE` (the default of
  [`cocoReg()`](https://manuhuth.github.io/coconots/reference/cocoReg.md))
  in one multi-path call of the generic simulator, also at orders 1 and
  2; seeded results differ from earlier versions. Without covariates the
  bootstrap replicates start from the exact stationary law, with
  covariates from the first `order` observations. Fits with
  `legacy = TRUE`, Julia fits and fit objects without the field `legacy`
  keep the dedicated simulators.

- The fitted object has a field `legacy`.
  [`cocoScore()`](https://manuhuth.github.io/coconots/reference/cocoScore.md),
  [`cocoPit()`](https://manuhuth.github.io/coconots/reference/cocoPit.md)
  and [`predict()`](https://rdrr.io/r/stats/predict.html) (one-step
  forecast) use the dedicated density code for a legacy fit and the
  generic code otherwise; a fit without the field (older version, julia)
  is treated as legacy.
  [`cocoBoot()`](https://manuhuth.github.io/coconots/reference/cocoBoot.md)
  and the simulation of the k-step forecast use the generic simulator
  for a fit with `legacy = FALSE` and the dedicated simulators (orders 1
  and 2) only for a legacy fit, a julia fit or a fit object without the
  field.

- [`cocoSoc()`](https://manuhuth.github.io/coconots/reference/cocoSoc.md)
  has an argument `legacy`, passed to
  [`cocoReg()`](https://manuhuth.github.io/coconots/reference/cocoReg.md).

- [`cocoResid()`](https://manuhuth.github.io/coconots/reference/cocoResid.md)
  (affecting `cond.var`, Pearson residuals,
  [`rstandard()`](https://rdrr.io/r/stats/influence.measures.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)):
  the conditional variance of order-1 Generalized-Poisson models used
  the binomial-thinning formula, which is too small for `eta > 0` (in
  versions up to and including 2.0.5). The conditional mean and variance
  of all orders now come from the one-step predictive distribution (the
  same exact computation as for orders 3 and 4); the order-2 moments are
  summed over the whole finite support instead of up to a mass of
  `1 - val.num`. `val.num` is no longer used. Poisson order 1 is
  unchanged.

- [`cocoSim()`](https://manuhuth.github.io/coconots/reference/cocoSim.md),
  [`cocoBoot()`](https://manuhuth.github.io/coconots/reference/cocoBoot.md)
  and [`predict()`](https://rdrr.io/r/stats/predict.html) (k \> 1) at
  orders 3 and 4 no longer stop with “above the cap of 2 GB” when a rare
  history of large counts needs a larger table for one draw: the
  simulators allow up to 8 GB or 40 percent of the physical memory
  (whichever is smaller) for one evaluation. The draws are the same as
  with an unlimited cap. The likelihood evaluations of a fit have the
  same limit (see the first section); the assessment functions
  (`ho_assess`) keep the cap of 2 GB.

- The simulators for orders 1 and 2 accept `alpha = 0` and `eta = 0`
  without covariates (previously the check required values strictly
  above zero), so that
  [`cocoBoot()`](https://manuhuth.github.io/coconots/reference/cocoBoot.md)
  and [`predict()`](https://rdrr.io/r/stats/predict.html) work for fits
  on the boundary.

### New features

- [`cocoReg()`](https://manuhuth.github.io/coconots/reference/cocoReg.md)
  and
  [`cocoSim()`](https://manuhuth.github.io/coconots/reference/cocoSim.md)
  accept `order = 3` and `order = 4` (RCPP backend only; `julia = TRUE`
  is an error). The model has one coefficient per nonempty subset of the
  lag window (7 coefficients for order 3, 15 for order 4), named
  `alpha_1, alpha_2, ..., alpha_12, ...` and ordered by the size of the
  subset, then lexicographically. The parameter layout is
  `lambda, alphas[, eta]`, and with covariates `alphas[, eta], betas`.
- [`cocoScore()`](https://manuhuth.github.io/coconots/reference/cocoScore.md),
  [`cocoPit()`](https://manuhuth.github.io/coconots/reference/cocoPit.md),
  [`cocoResid()`](https://manuhuth.github.io/coconots/reference/cocoResid.md),
  [`cocoBoot()`](https://manuhuth.github.io/coconots/reference/cocoBoot.md),
  [`predict()`](https://rdrr.io/r/stats/predict.html) and the `coco`
  methods that use them
  ([`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`rstandard()`](https://rdrr.io/r/stats/influence.measures.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
  `summary(score = TRUE)`) work for fitted models of order 3 and 4 (RCPP
  backend; with and without covariates). One C++ pass evaluates the
  one-step predictive pmfs (one per distinct history without covariates,
  threaded); the summation range is extended until the pmf carries a
  mass of at least 1 - 1e-10 (`max_x` of
  [`cocoScore()`](https://manuhuth.github.io/coconots/reference/cocoScore.md)
  is its lower limit, `epsilon` of
  [`predict()`](https://rdrr.io/r/stats/predict.html) sets the mass left
  out); the conditional moments of
  [`cocoResid()`](https://manuhuth.github.io/coconots/reference/cocoResid.md)
  are exact (summed over the finite support of the part shared with the
  past, `val.num` is not used).
  [`cocoBoot()`](https://manuhuth.github.io/coconots/reference/cocoBoot.md)
  simulates the replicates with the order-3/4 simulator.
- [`cocoSoc()`](https://manuhuth.github.io/coconots/reference/cocoSoc.md)
  has an argument `order` (default `1:2`); `order = 1:4` also fits
  orders 3 and 4.
- New exported functions
  [`dGP()`](https://manuhuth.github.io/coconots/reference/dGP.md) and
  [`pGP()`](https://manuhuth.github.io/coconots/reference/dGP.md):
  transition probability and distribution function of the models of
  order 1 to 4 given the last `order` observations. The parameter `eta`
  may be omitted (Poisson model), so that
  [`coef()`](https://rdrr.io/r/stats/coef.html) of a Poisson fit can be
  passed as `par`.

### Other changes

- Orders 3 and 4: the exact Hessian is computed with blocks of 4 or 8
  tangents per pass of the recursion instead of one (the block size
  follows the number of parameters and the memory of the tables; the
  children of a run are also taken in blocks in the backward pass of the
  tangent types). Values, gradients and Hessians are bit-identical to
  before, fits are unchanged. A Hessian takes about 1.6 to 2.3 times
  less time at orders 3 and 4 (peak memory of a Hessian pass up to 600
  MB for the tables), and fits that evaluate the Hessian a few times,
  e.g. at the optimality check, correspondingly less.
  [`cocoReg()`](https://manuhuth.github.io/coconots/reference/cocoReg.md)
  prints one message when the first evaluation shows that a fit is
  expected to take three minutes or more (estimate: 300 evaluations of
  value and gradient, each three times a value-only evaluation).
- [`print()`](https://rdrr.io/r/base/print.html) of a fit shows the line
  “Link Function” only for models with covariates (legacy fits without
  covariates printed an empty line).
- The `J` element of a `cocoPit` object is the number of bins plus one
  on every path (generic, legacy, julia), as used by
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html).
- [`installJuliaPackages()`](https://manuhuth.github.io/coconots/reference/installJuliaPackages.md)
  installs or updates Coconots.jl to version 0.2 or newer (an existing
  0.1.x installation was previously kept).
- Order 3 and 4 fits are projected onto the face of the active
  constraints, so that all component rates of the estimate are
  nonnegative (within 1e-12, as required by
  [`cocoSim()`](https://manuhuth.github.io/coconots/reference/cocoSim.md)).

### Performance

- Fits with covariates (all orders, generic path) start threads only for
  problems large enough to pay for them: one thread per 10000 table
  cells of the windows at least, instead of one per core whenever the
  series has enough observations. Small fits (order 1 and 2, series up
  to some hundred observations, low counts) were slower on 13 cores than
  on one; they now run on one thread (order 1 grid of 24 fits: 0.24 s
  before, 0.13 s now). Results are bit-identical for any number of
  threads, so nothing else changes.

- The autocorrelations of the bootstrap replicates of
  [`cocoBoot()`](https://manuhuth.github.io/coconots/reference/cocoBoot.md)
  (generic fits) are computed in C++ without the copies of shifted
  submatrices (1000 replicates of length 1000, 21 lags: 0.09 s before,
  0.008 s now). The values are bit-identical to those of the previous
  version.

## coconots 2.0.5

### Bug fixes

- `cocoReg(julia = TRUE)` without covariates passed a user-supplied
  `start` to Julia in R order (`lambda` first) although the Julia
  backend expects `lambda` last. `start` is now reordered before the
  call. The `start` documentation states the expected order.
- [`cocoSim()`](https://manuhuth.github.io/coconots/reference/cocoSim.md)
  with covariates takes `lambda_t` from row `t` of `xreg` (previously
  row `t - order`); GP2 start values account for `eta`.
- [`cocoPit()`](https://manuhuth.github.io/coconots/reference/cocoPit.md)
  evaluates the PIT over `t = order + 1, ..., T` on both backends, uses
  the upper-tail chi-square p-value, and draws the confidence bands at
  the level `conf.alpha` (order 1 previously used the model `alpha`).
- Densities, the order-2 normalizer `P(y, z)` and the order-1 thinning
  term return the exact limits at zero rates and at `alpha = 0` and
  `alpha = 1` instead of `0 * Inf = NaN`.
- Inverse-transform samplers terminate at the count limit 170.
- Input checks: counts above 170 (factorial overflow), rank-deficient
  `xreg`, series too short for the model order, and `lambda_t <= 0` now
  raise informative errors.

### Performance

- The default RCPP fit uses L-BFGS-B with gradient and Hessian from C++
  forward-mode automatic differentiation and an optimality check (KKT
  conditions, positive definite reduced Hessian, Newton decrement);
  `constrOptim` Nelder-Mead with a polishing step remains the fallback
  (since the development version, this is the `legacy = TRUE` path).
  Starting values for covariate coefficients come from a Poisson GLM.
- Faster likelihoods (sized pmf tables, recurrences, factored order-2
  convolution),
  [`cocoBoot()`](https://manuhuth.github.io/coconots/reference/cocoBoot.md),
  [`cocoSim()`](https://manuhuth.github.io/coconots/reference/cocoSim.md)
  with covariates and `predict(k > 1)` (all replicates or paths in one
  C++ call),
  [`cocoScore()`](https://manuhuth.github.io/coconots/reference/cocoScore.md)
  and
  [`cocoResid()`](https://manuhuth.github.io/coconots/reference/cocoResid.md)
  (one pmf per distinct history), and fewer R-Julia round trips in
  `cocoReg(julia = TRUE)` and `cocoScore(julia = TRUE)`.

### Other changes

- `method.hessian` is deprecated and ignored with a warning; the Hessian
  is computed by automatic differentiation on both backends. The
  `numDeriv` dependency is removed.

## coconots 2.0.4

CRAN release: 2026-08-23

### Bug fixes

- Fixed a heap buffer over-read reported by CRAN’s valgrind check. The
  post-hoc log-likelihood for Poisson models with covariates reused the
  Generalized-Poisson parameter slicing, which drops `eta`. Poisson
  models carry no `eta`, so the slicing also discarded the first
  covariate coefficient and passed a coefficient vector one element
  shorter than the number of covariate columns to `likelihoodGP1cov()` /
  `likelihoodGP2cov()`, which then read one `double` past the end of
  that vector on every observation. The stored `$likelihood` (and hence
  AIC/BIC) was wrong for these models; parameter estimates and standard
  errors were unaffected.
- `likelihoodGP2cov()` clamped an underflowing per-observation
  likelihood to `1/10^-12 = 1e+12`, rewarding the optimizer for entering
  the degenerate region. It now clamps to `1e-12`.
- The order-2 starting-value shrink loops assigned to a dead variable,
  so `alpha3` never shrank and the loop could fail to terminate.
- [`cocoReg()`](https://manuhuth.github.io/coconots/reference/cocoReg.md)
  with a `data.frame` `xreg` overwrote `data` instead of coercing
  `xreg`.
- [`cocoSoc()`](https://manuhuth.github.io/coconots/reference/cocoSoc.md)
  now forwards its `julia` argument to the internal
  [`cocoReg()`](https://manuhuth.github.io/coconots/reference/cocoReg.md)
  fits and to
  [`cocoScore()`](https://manuhuth.github.io/coconots/reference/cocoScore.md),
  instead of hardcoding `julia = TRUE` when scoring.
- Julia result dictionaries are now read by key name rather than by
  integer position, which depended on Julia’s hash iteration order and
  could shift silently across Julia versions.

### Performance

- [`cocoReg()`](https://manuhuth.github.io/coconots/reference/cocoReg.md)
  gained a live `cores` argument. The order-2 likelihood kernels of the
  RCPP backend are multithreaded via `std::thread`; accumulation stays
  serial in the original order, so results are bit-identical for any
  thread count. `cores` defaults to the number of physical cores minus
  one, capped at 2 while `_R_CHECK_LIMIT_CORES_` is set.
- Estimation kernels and the assessment tools
  ([`cocoScore()`](https://manuhuth.github.io/coconots/reference/cocoScore.md),
  [`cocoPit()`](https://manuhuth.github.io/coconots/reference/cocoPit.md),
  [`cocoResid()`](https://manuhuth.github.io/coconots/reference/cocoResid.md),
  [`cocoBoot()`](https://manuhuth.github.io/coconots/reference/cocoBoot.md),
  `rgenpois()`) were rewritten around batched density evaluations,
  lookup tables and memoization. Numerical results are unchanged
  (order-1 paths exactly, order-2 paths to ~1 ulp).
- `JULIA_NUM_THREADS` is now set to the number of physical cores minus
  one before the first `JuliaConnectoR` call, unless the user already
  set it. A Julia process otherwise starts single-threaded, leaving
  `Coconots.jl`’s threaded likelihood idle.

## coconots 2.0.3

CRAN release: 2026-06-14

- Added a `softplus` link function for the conditional mean of the
  innovation rate in
  [`cocoReg()`](https://manuhuth.github.io/coconots/reference/cocoReg.md)
  (covariate models). Uses a numerically stable formulation, is smooth
  everywhere, and guarantees a positive rate.
- Added S3 `summary` methods for forecast objects (`cocoForecast`,
  `cocoForecastCollection`) returning a data frame of point forecasts
  (mean, median, mode) and prediction intervals per forecast horizon.

## coconots 2.0.1

CRAN release: 2025-07-24

- Added a `NEWS.md` file to track changes to the package.
- Added new S3 methods for an object created with cocoReg.
