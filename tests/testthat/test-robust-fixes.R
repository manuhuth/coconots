# Regression tests for defects found by a robustness study of the generic kernel

test_that("dGP/pGP at tiny rates and large pasts match the dedicated order-1/2 densities", {
  for (y in c(100, 170)) for (lam in c(0.025, 1e-8)) {
    g <- dGP(0:4, y, c(lam, 0.05))
    d <- coconots:::dGP1h_vec(4, y, lam, 0.05, 0)
    expect_true(all(is.finite(g)))
    expect_equal(g, d, tolerance = 1e-8)
  }
  g <- dGP(0:3, c(120, 100), c(0.5, 0.1, 0.1, 0.1))
  expect_equal(g, coconots:::dGP2h_vec(3, 100, 120, 0.5, 0.1, 0.1, 0.1, 0), tolerance = 1e-8)
  g <- dGP(0:3, c(170, 170), c(1, 0.1, 0.1, 0.1, 0.2))
  expect_equal(g, coconots:::dGP2h_vec(3, 170, 170, 1, 0.1, 0.1, 0.1, 0.2), tolerance = 1e-8)
  # beyond the dedicated code: finite, nonnegative, cdf consistent
  g <- dGP(0:3, c(170, 170), c(1, 0.1, 0.1, 0.1))
  expect_true(all(is.finite(g) & g >= 0))
  expect_equal(pGP(3, c(170, 170), c(1, 0.1, 0.1, 0.1)), sum(g), tolerance = 1e-8)
  g <- dGP(0:3, c(60, 60, 60, 60), c(0.01, rep(0.01, 15)))
  expect_true(all(is.finite(g) & g >= 0 & g <= 1))
})

rb_series <- function(n = 80, seed = 5) { set.seed(seed); as.integer(rpois(n, 2)) }

test_that("cocoReg validates data and xreg at entry (all paths)", {
  y <- rb_series()
  x <- sin(seq_along(y) / 7)
  for (lg in c(FALSE, TRUE)) {
    expect_error(cocoReg("Poisson", 1, as.character(y), legacy = lg), "numeric")
    expect_error(cocoReg("Poisson", 1, as.list(y), legacy = lg), "numeric")
    expect_error(cocoReg("Poisson", 1, replace(y, 3, NA), legacy = lg), "NA")
    expect_error(cocoReg("Poisson", 1, replace(y, 3, -1L), legacy = lg), "non-negative")
    expect_error(cocoReg("Poisson", 1, replace(y, 3, 1.5), legacy = lg), "integer")
    expect_error(cocoReg("Poisson", 1, y, xreg = as.character(x), legacy = lg), "numeric")
    expect_error(cocoReg("Poisson", 1, y, xreg = x[-1], legacy = lg), "rows")
    expect_error(cocoReg("Poisson", 1, y, xreg = replace(x, 2, Inf), legacy = lg), "infinite")
  }
  expect_error(cocoReg("Poisson", 2, y[1:3]), "at least 4")
})

test_that("a plain vector as xreg works like a one-column matrix", {
  y <- rb_series()
  x <- sin(seq_along(y) / 7)
  f <- suppressWarnings(cocoReg("Poisson", 1, y, xreg = x, cores = 1))
  g <- suppressWarnings(cocoReg("Poisson", 1, y, xreg = matrix(x, ncol = 1), cores = 1))
  expect_equal(unname(coef(f)), unname(coef(g)), tolerance = 1e-8)
  expect_equal(length(coef(f)), 2)
  expect_equal(dim(vcov(f)), c(2, 2))
  expect_s3_class(predict(f, xcast = 0.3), "cocoForecastCollection")
  expect_s3_class(predict(f, k = 2, xcast = c(0.3, 0.1), number_simulations = 20), "cocoForecastCollection")
  set.seed(1)
  s <- suppressWarnings(cocoSim("Poisson", 1, c(0.3, 0.5), 30, xreg = x[1:30], init = 1L))
  expect_length(s, 30)
  expect_s3_class(suppressWarnings(cocoBoot(f, rep.Bootstrap = 10)), "cocoBoot")
})

test_that("data with a count of 170 can be assessed (truncated pmf warning, no count error)", {
  set.seed(3)
  y <- rpois(100, 2); y[50] <- 170L
  f <- suppressWarnings(cocoReg("GP", 2, y, cores = 1))
  expect_no_error(suppressWarnings(cocoScore(f)))
  expect_no_error(suppressWarnings(cocoPit(f)))
  expect_no_error(suppressWarnings(cocoResid(f)))
  expect_error(cocoReg("GP", 1, replace(y, 50, 171L)), "170")
})

test_that("identity link: lambda_t <= 0 is outside the model", {
  set.seed(12)
  y <- rpois(100, 3)
  xm <- cbind(rnorm(100, 0, 50))
  expect_error(suppressWarnings(cocoReg("Poisson", 3, y, xm, link_function = "identity", cores = 1)), "lambda_t")
  prob <- coconots:::ho_new(as.integer(y), 1L)
  v <- coconots:::ho_eval(prob, c(0.3, -1), TRUE, FALSE, xm, "identity", "adjoint", 1L)
  expect_identical(v$value, Inf)
  expect_true(all(v$gradient == 0))
  x1 <- cbind(1 + 0.5 * sin(seq_along(y) / 5))
  f <- suppressWarnings(cocoReg("Poisson", 2, y, x1, link_function = "identity", cores = 1))
  expect_true(all(x1 %*% coef(f)[length(coef(f))] > 0))
  expect_no_error(suppressWarnings(cocoScore(f)))
})
