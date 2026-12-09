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

test_that("generic order-2 fit near the unit root is not worse than the dedicated fit", {
  y <- c(13L, 15L, 16L, 17L, 19L, 17L, 10L, 16L, 13L, 17L, 11L, 18L,  21L, 17L, 21L, 21L, 15L, 17L, 17L, 18L, 16L, 14L, 16L, 12L, 16L,  20L, 14L, 18L, 17L, 18L, 13L, 21L, 17L, 21L, 11L, 23L, 7L, 22L,  13L, 28L, 9L, 29L, 14L, 23L, 22L, 20L, 11L, 16L, 13L, 10L, 13L,  14L, 11L, 18L, 14L, 19L, 17L, 13L, 17L, 12L, 12L, 16L, 12L, 11L,  14L, 12L, 14L, 12L, 15L, 13L, 18L, 20L, 28L, 26L, 28L, 25L, 27L,  18L, 24L, 17L, 24L, 16L, 14L, 11L, 17L, 10L, 16L, 14L, 19L, 17L,  22L, 19L, 17L, 17L, 12L, 17L, 15L, 17L, 15L, 17L)
  g <- suppressWarnings(cocoReg("GP", 2, y, cores = 1))
  l <- suppressWarnings(cocoReg("GP", 2, y, cores = 1, legacy = TRUE))
  expect_gte(g$likelihood, l$likelihood - 1e-6)
  # the estimate returned is the optimiser's point, not one moved by the projection onto the face
  v <- coconots:::ho_eval(coconots:::ho_new(as.integer(y), 2L), g$par, TRUE, TRUE, NULL, "log", "none", 1L)$value
  expect_equal(g$likelihood, -v)
})

test_that("the simulators raise the memory limit of one evaluation and restore it", {
  expect_equal(coconots:::ho_mem_limit(2e9), 2e9)
  raised <- coconots:::ho_mem_limit(8e9)
  expect_equal(raised, 2e9)
  expect_gte(coconots:::ho_mem_limit(2e9), 2e9)
  set.seed(1)
  x <- cocoSim("GP", 3, c(0.5, rep(0.05, 7), 0.2), 50)
  expect_length(x, 50)
  expect_equal(coconots:::ho_mem_limit(2e9), 2e9)
})

test_that("a simulation whose stationary mean needs a huge window table fails at once with a clear error", {
  par <- c(1e-8, rep(1e-9, 14), 1 - 14e-9 - 1e-10, 0.02)
  expect_lt(system.time(expect_error(cocoSim("GP", 4, par, 50), "too large for this order"))[["elapsed"]], 5)
})

test_that("one-path covariate draws are correct where the tables leave the range of double", {
  # order 1: lambda = 0.025, alpha = 0.05, past 120 and 170 (normaliser below 1e-300); order 2: past (120, 100)
  chk <- function(order, par_cov, par_dgp, past, nsim = 400) {
    x <- matrix(1, nrow = 2, ncol = 1)
    set.seed(11)
    d <- vapply(seq_len(nsim), function(i)
      suppressWarnings(cocoSim("Poisson", order, par_cov, 1, xreg = x, init = past)), numeric(1))
    expect_true(all(is.finite(d)))
    pm <- dGP(0:60, past, par_dgp)
    m <- sum(0:60 * pm); v <- sum((0:60)^2 * pm) - m^2
    expect_lt(abs(mean(d) - m), 4 * sqrt(v / nsim))
    expect_lt(abs(var(d) / v - 1), 0.5)
  }
  chk(1, c(0.05, log(0.025)), c(0.025, 0.05), 120L)
  chk(1, c(0.05, log(0.025)), c(0.025, 0.05), 170L)
  chk(2, c(0.02, 0.02, 0.01, log(0.01)), c(0.01, 0.02, 0.02, 0.01), c(120L, 100L))
  # the dedicated order-1 pmf as reference
  g <- dGP(0:4, 100, c(0.025, 0.05))
  expect_equal(g, coconots:::dGP1h_vec(4, 100, 0.025, 0.05, 0), tolerance = 1e-8)
})

test_that("the tables of ho_cond are finite where the double range is left (order 2, tiny rates)", {
  th <- c(0, 0.002, 0.002, 0.004, 0, 0.0001, 0.0001, 0.0002)
  g <- ho_g2(th, 0, FALSE, c(80L, 60L), FALSE)
  expect_true(all(is.finite(g)))
  expect_equal(sum(g), 1, tolerance = 1e-10)
})
