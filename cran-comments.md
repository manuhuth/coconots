## Submission

This is a minor release (2.0.6). The previously published version is 2.0.3.

Changes since 2.0.3 (details in NEWS.md):

* New: `cocoReg()`, `cocoSim()` and the assessment and forecasting functions accept
  models of order 3 and 4 (RCPP backend); new functions `dGP()` and `pGP()`.
* `cocoReg()` fits all orders by a generic implementation by default (box-constrained
  L-BFGS-B with the exact gradient, then an active-set Newton method with the exact
  Hessian). `legacy = TRUE` restores the dedicated implementation of earlier versions for
  orders 1 and 2.
* Bug fixes: the out-of-bounds read of the Poisson covariate likelihood reported by valgrind
  for 2.0.3 (fixed in 2.0.4), the conditional variance in `cocoResid()` for
  Generalized Poisson models of order 1, numerical underflow in the order-2 densities, input
  validation, and several fail-fast checks (constant series, unit-root models).
* Performance: faster likelihood, simulation and assessment code.

The multithreaded code uses `std::thread` (no new dependency). The default number of
threads is limited to 2 while `_R_CHECK_LIMIT_CORES_` is set (`coco_default_cores()`); the
tests and examples request at most 2 threads.

## Test environments

* local macOS (Apple silicon), R 4.5.2 (2025-10-31)
* GitHub Actions (`R-CMD-check.yaml`): macOS-latest (R release), windows-latest
  (R release), ubuntu-latest (R release and R oldrel-1). The optional Julia backend is not
  installed there; tests that need it are skipped. A separate workflow runs them with
  Julia 1.11 and 1.12 on Linux, Windows and macOS.

## R CMD check results

`R CMD check --as-cran` (without manual, built from a clean export of the repository):

0 errors | 0 warnings | 2 notes

Both notes come from the local machine and do not concern the package:

* "unable to verify current time" (no access to a time server from the check environment).
* "Files 'README.md' or 'NEWS.md' cannot be checked without 'pandoc' being installed."
  (pandoc is not installed locally.)
