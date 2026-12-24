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
  # f(x) = x1^2 is flat in x2: stationary at the start, Hessian diag(2, 0), no direction of negative curvature
  fgh <- function(x) list(value = x[1]^2, gradient = c(2 * x[1], 0), hessian = diag(c(2, 0)))
  r <- coconots:::coco_ho_newton(fgh, function(x) x[1]^2, c(0, 0), matrix(0, 0, 2), numeric(0))
  expect_identical(r$status, "singular")
  expect_equal(r$par, c(0, 0))
})

test_that("a deterministic series gives a finite fit on every platform (the terminal state reached depends on rounding)", {
  y <- as.integer(rep(c(0, 5), 50))
  r <- fit_warnings(cocoReg("Poisson", 4, y, cores = 1))
  expect_true(all(is.finite(r$fit$par)))
  expect_true(is.finite(r$fit$likelihood))
})

test_that("a run whose gradient grows without bound ends with that reason instead of 40 iterations", {
  y <- as.integer(rep(c(2, 3, 2, 4), 25))
  X <- cbind(1, seq_along(y) / 100)
  t0 <- proc.time()[["elapsed"]]
  r <- fit_warnings(cocoReg("Poisson", 3, y, xreg = X, link_function = "softplus", cores = 1))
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

test_that("the Hessian needs no more memory than the value; tables above the limit are refused before they are filled", {
  set.seed(1)
  old <- ho_mem_limit(0)
  on.exit(ho_mem_limit(-old), add = TRUE)
  y <- as.integer(rpois(60, 12))
  q <- c(4, rep(0.1, 7), 0.1)
  need <- function(grad) {   # smallest limit (doubling steps) at which the evaluation passes
    for (lim in 1e5 * 2^(0:12)) {
      ho_mem_limit(-lim)
      r <- tryCatch(ho_eval(ho_new(y, 3L), q, FALSE, TRUE, grad = grad, box = TRUE)$value, error = conditionMessage)
      if (is.numeric(r)) return(lim)
      expect_match(r, "cap")
    }
    Inf
  }
  expect_lt(need("hessian"), 1e8)
  expect_equal(need("hessian"), need("none"))
  y <- as.integer(rpois(100, 100))   # counts around 120: about 3 GB
  y[c(10, 11, 12, 50, 51, 52)] <- 140L
  ho_mem_limit(-1e9)
  expect_error(ho_eval(ho_new(y, 3L), q, FALSE, TRUE, grad = "hessian", box = TRUE), "above the cap of 1\\.0")
})

test_that("nearly deterministic series with an estimate at the unit root give a fit, not an error", {
  skip_on_cran()
  x <- function(y) cbind(1, seq_along(y) / 100)
  # the active rows contradict each other at the level of the margin 1e-8: an estimate with a component rate of -1.7e-9
  y1 <- as.integer(rep(c(0, 5), 40))
  y2 <- as.integer(5 + (1:80 %% 2))
  expect_s3_class(suppressWarnings(cocoReg("GP", 3, y1, xreg = x(y1), cores = 1)), "coco")
  expect_s3_class(suppressWarnings(cocoReg("Poisson", 4, y2, xreg = x(y2), link_function = "identity", cores = 1)), "coco")
  # identity link: lambda_t > 0 is a constraint at every t, also at t <= order
  y3 <- as.integer(rep(c(2, 3, 2, 4), 25))
  f <- suppressWarnings(cocoReg("Poisson", 4, y3, xreg = x(y3), link_function = "identity", cores = 1))
  expect_true(all(x(y3) %*% f$par[16:17] > 0))
})

test_that("log link at the unit root: the covariance is that in the coordinates of the stationary mean", {
  # on the face sum(alpha) = 1 - 1e-8 the coordinates differ by a constant; the delta method with 1 / (1 - sum(alpha))
  # multiplied the rounding errors by 1e16
  set.seed(17)
  n <- 80
  y <- integer(n)
  y[1:3] <- rpois(3, 2)
  for (t in 4:n) y[t] <- rbinom(1, y[t - sample(1:3, 1)], 0.97) + rpois(1, 0.06)
  V <- NULL
  orig <- coconots:::coco_ho_face_vcov
  testthat::local_mocked_bindings(coco_ho_face_vcov = function(...) { r <- orig(...); V <<- r$vcov; r }, .package = "coconots")
  f <- suppressWarnings(cocoReg("Poisson", 3, y, xreg = cbind(1, sin(2 * pi * seq_len(n) / 12)), cores = 1))
  expect_equal(sum(f$par[1:7]), 1 - 1e-8, tolerance = 1e-12)
  expect_equal(unname(f$"inv hessian"), unname(V), tolerance = 1e-12)
})

test_that("the covariance by way of the coordinates of the stationary mean is that of the natural parameters", {
  n <- 200
  X <- cbind(1, sin(seq_len(n) / 5))
  alpha <- c(0.2, 0.15, 0.1, 0.06, 0.05, 0.05, 0.05)
  orig <- coconots:::coco_ho_newton
  used <- 0
  # the runs in the natural parameters (15 iterations) lose their certificate: the fit goes on in the other coordinates
  other <- function(..., maxit = 40L) {
    r <- orig(..., maxit = maxit)
    if (maxit == 15L) r$status <- "maxit"
    used <<- used + (maxit == 40L)
    r
  }
  for (link in c("none", "log", "identity")) {
    set.seed(8)
    y <- suppressWarnings(if (link == "none") cocoSim("Poisson", 3, c(1, alpha), n) else
      cocoSim("Poisson", 3, c(alpha, 0.6, 0.2), n, xreg = X, link_function = link))
    fit <- function() suppressWarnings(cocoReg("Poisson", 3, y, xreg = if (link != "none") X,
                                               link_function = if (link == "none") "log" else link, cores = 1))
    a <- fit()
    testthat::with_mocked_bindings(b <- fit(), coco_ho_newton = other, .package = "coconots")
    expect_gt(used, 0)
    used <- 0
    expect_equal(b$par, a$par, tolerance = 1e-6)
    expect_equal(b$"inv hessian", a$"inv hessian", tolerance = 1e-5)
  }
})
