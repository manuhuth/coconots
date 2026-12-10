# Terminal states of the fit of orders 3 and 4 on degenerate series and the memory limit of the fit (#25).

fit_warnings <- function(expr) {
  w <- character()
  fit <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x))
    invokeRestart("muffleWarning")
  })
  list(fit = fit, warnings = w)
}

test_that("a stationary point with a singular reduced Hessian is a named terminal state", {
  y <- as.integer(rep(c(0, 5), 50))   # deterministic series: the coefficients are not identified
  r <- fit_warnings(cocoReg("Poisson", 4, y, cores = 1))
  # the state reached on this flat likelihood (singular, iteration limit, ...) depends on the platform's rounding
  expect_true(any(grepl("optimality check", r$warnings)))
  expect_true(all(is.finite(r$fit$par)))
  expect_true(is.finite(r$fit$likelihood))
})

test_that("a run whose gradient grows without bound ends with that reason instead of 40 iterations", {
  y <- as.integer(rep(c(2, 3, 2, 4), 25))
  X <- cbind(1, seq_along(y) / 100)
  t0 <- proc.time()[["elapsed"]]
  r <- fit_warnings(cocoReg("Poisson", 3, y, xreg = X, cores = 1))
  expect_true(any(grepl("grows without bound", r$warnings)))
  expect_true(all(is.finite(r$fit$par)))
  # newton method alone: exponential growth of the gradient along a ray stops the run at status "diverged"
  fgh <- function(x) list(value = -x[1], gradient = c(-1, 0) * 2^(attr(fgh, "k") <<- attr(fgh, "k") + 1), hessian = diag(c(-1, 1)))
  attr(fgh, "k") <- 0
  res <- coconots:::coco_ho_newton(fgh, function(x) -x[1], c(1, 1), diag(2), c(0, 0), maxit = 40L)
  expect_equal(res$status, "diverged")
  expect_lt(attr(fgh, "k"), 30)
})

test_that("an uncertified estimate with a coefficient at -1e-15 is returned, not rejected", {
  skip_on_cran()
  y <- as.integer(rep(c(2, 3, 2, 4), 25))
  X <- cbind(1, seq_along(y) / 100)
  r <- fit_warnings(cocoReg("Poisson", 4, y, xreg = X, cores = 2))
  expect_s3_class(r$fit, "coco")
  expect_true(all(r$fit$par[1:15] >= 0 & r$fit$par[1:15] <= 1))
  expect_lte(sum(r$fit$par[1:15]), 1)
})

test_that("regular fits are certified without a warning of the new states", {
  set.seed(3)
  y <- as.integer(rpois(80, 2) + c(0, rpois(79, 1)))
  r <- fit_warnings(cocoReg("Poisson", 3, y, cores = 1))
  expect_false(any(grepl("singular reduced Hessian|grows without bound", r$warnings)))
})

test_that("the fit raises the table limit for the call and restores it", {
  old <- ho_mem_limit(0)
  on.exit(ho_mem_limit(-old), add = TRUE)
  ho_mem_limit(-2e9)
  set.seed(1)
  suppressWarnings(cocoReg("Poisson", 3, as.integer(rpois(60, 3)), cores = 1))
  expect_equal(ho_mem_limit(-2e9), 2e9)
})

test_that("a Hessian pass of order 3 at counts around 120 needs more than 2 GB and passes with the raised limit", {
  set.seed(1)
  y <- as.integer(rpois(100, 100))
  y[c(10, 11, 12, 50, 51, 52)] <- 140L
  pr <- ho_new(y, 3L)
  q <- c(20, rep(0.1, 7), 0.1)
  old <- ho_mem_limit(-2e9)
  on.exit(ho_mem_limit(-old), add = TRUE)
  expect_error(ho_eval(pr, q, FALSE, TRUE, grad = "hessian_check", box = TRUE), "above the cap of 2\\.0")
  ho_mem_limit(-8e9)   # exact value: the limit set by 8e9 is also bounded by 40 percent of the RAM (3 GB on small runners)
  expect_true(ho_eval(pr, q, FALSE, TRUE, grad = "hessian_check", box = TRUE)$checked)
})
