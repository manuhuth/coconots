# Early, clear errors: constant series, unit root and counts beyond the cap in simulations.

test_that("cocoReg rejects a constant series (all-zero included) at entry on every path", {
  xr <- cbind(1, sin(1:40))
  for (x in list(rep(0L, 40), rep(1L, 40), rep(3, 40))) {
    for (p in 1:4) for (ty in c("Poisson", "GP")) {
      expect_error(cocoReg(ty, p, x), "constant.*not identified")
      expect_error(cocoReg(ty, p, x, xreg = xr), "constant.*not identified")
      if (p <= 2) expect_error(cocoReg(ty, p, x, legacy = TRUE), "constant.*not identified")
    }
  }
  expect_error(cocoReg("GP", 1, rep(0, 40), julia = TRUE), "constant.*not identified")
  # a series with two different values is still accepted
  expect_s3_class(suppressWarnings(cocoReg("Poisson", 1, c(rep(1, 39), 2))), "coco")
})

# A fit with alpha sum at 1 (here a series with a single step), and fits from regular data whose
# parameters are replaced by unit-root values
collect_warnings <- function(expr) {
  w <- character()
  v <- withCallingHandlers(expr, warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  list(value = v, warnings = w)
}

test_that("cocoReg warns when the fitted alpha sum is at 1; simulation-based tools stop at once", {
  y <- c(rep(2L, 39), 3L)
  for (leg in c(FALSE, TRUE)) {
    r <- collect_warnings(cocoReg("Poisson", 1, y, legacy = leg))
    expect_true(any(grepl("sum to one.*unit root", r$warnings)), info = paste("legacy", leg))
  }
  r <- collect_warnings(cocoReg("Poisson", 1, y))
  fit <- r$value
  expect_lt(1 - sum(fit$par[-1]), 1e-7)
  t0 <- Sys.time()
  expect_error(cocoSim("Poisson", 1, fit$par, 50), "stationary mean")
  expect_error(cocoBoot(fit, rep.Bootstrap = 20, numb.lags = 2), "stationary mean")
  expect_error(predict(fit, k = 3, number_simulations = 20), "stationary mean")
  expect_lt(as.numeric(Sys.time() - t0, units = "secs"), 5)
})

test_that("simulation, bootstrap and k-step forecast fail at once for unit-root models of orders 1 to 4", {
  set.seed(1)
  for (p in 1:4) {
    nU <- 2^p - 1
    a1 <- rep(1 / nU, nU) * (1 - 1e-13)
    t0 <- Sys.time()
    # without covariates
    expect_error(cocoSim("Poisson", p, c(1, a1), 100), "stationary mean")
    expect_error(cocoSim("GP", p, c(1, a1, 0.2), 100, init = rep(3, p)), "stationary mean")
    # with covariates (identity-free log link), lambda_t = exp(2 + 0.1 x_t)
    X <- cbind(1, sin(1:100 / 7))
    expect_error(cocoSim("Poisson", p, c(a1, 2, 0.1), 100, xreg = X, init = rep(3, p)), "mean count")
    expect_error(cocoSim("GP", p, c(a1, 0.2, 2, 0.1), 100, xreg = X), "mean count")
    expect_lt(as.numeric(Sys.time() - t0, units = "secs"), 10)
  }
  # fits whose parameters are set to a unit root
  y <- c(2, 3, 1, 4, 2, 3, 2, 5, 3, 2, 4, 3, 1, 2, 3, 4, 2, 3, 3, 2, 1, 4, 3, 2, 2, 3, 4, 3, 2, 1)
  for (p in 1:3) {
    fit <- suppressWarnings(cocoReg("Poisson", p, y, cores = 1))
    nU <- 2^p - 1
    ia <- 1 + seq_len(nU)
    fit$par[ia] <- rep(1 / nU, nU) * (1 - 1e-13)
    t0 <- Sys.time()
    expect_error(cocoBoot(fit, rep.Bootstrap = 10, numb.lags = 2), "stationary mean")
    expect_error(predict(fit, k = 3, number_simulations = 10), "stationary mean")
    expect_lt(as.numeric(Sys.time() - t0, units = "secs"), 5)
  }
  # with covariates
  X <- cbind(1, sin(seq_along(y) / 3))
  fit <- suppressWarnings(cocoReg("Poisson", 2, y, xreg = X, cores = 1))
  fit$par[1:4] <- c(rep(1 / 3, 3) * (1 - 1e-13), 3)   # lambda_t about 20: the mean reaches 170 within the 30 steps
  expect_error(cocoBoot(fit, rep.Bootstrap = 10, numb.lags = 2), "mean count")
  expect_error(predict(fit, k = 10, number_simulations = 10, xcast = X[1:10, ]), "mean count")
})

test_that("a huge innovation rate is reported as such (not as a negative count) and large finite means still simulate", {
  # beta = 340 with the log link: lambda_t about 1e147
  X <- matrix(1, 20, 1)
  expect_error(cocoSim("GP", 1, c(0.3, 0.1, 340), 20, xreg = X, init = 2), "lambda_t / \\(1 - eta\\)")
  expect_error(cocoSim("Poisson", 2, c(0.1, 0.1, 0.1, 340), 20, xreg = X), "mean count")
  # stationary mean 40 is allowed (as before)
  set.seed(2)
  x <- cocoSim("Poisson", 3, c(12, rep(0.1, 7)), 50)
  expect_true(all(x >= 0) && mean(x) > 20)
  X1 <- matrix(1, 60, 1)
  x <- suppressWarnings(cocoSim("GP", 2, c(0.2, 0.2, 0.1, 0.1, log(20)), 60, xreg = X1))
  expect_length(x, 60)
})

test_that("predict(k = 1) stops with an error if the predictive pmf has no mass below the count limit", {
  y <- c(3, 4, 2, 5, 3, 4, 6, 3, 2, 4, 5, 3, 4, 2, 3, 5, 4, 3, 2, 4)
  X <- cbind(1, sin(seq_along(y)))
  fit <- suppressWarnings(cocoReg("Poisson", 1, y, xreg = X, cores = 1))
  fc <- predict(fit, k = 1, xcast = c(1, 0.5))
  expect_true(sum(fc[[1]]$density) > 1 - 1e-6)
  for (x1 in c(5, 8, 300)) {   # lambda_t = 6e2, 4e4 (overflowing densities), Inf
    expect_error(predict(fit, k = 1, xcast = c(x1, 0)), "predictive pmf carries only|finite")
  }
})

test_that("a unit root is rejected whatever the horizon, also with covariates and a short path", {
  X <- cbind(0.3 + 0 * (1:5))
  # lambda_t = exp(0.3 x) about 1.35: the mean bound stays far below 170 over 5 steps
  expect_error(cocoSim("Poisson", 3, c(rep(1 / 7, 7) * (1 - 1e-9), 1), 5, xreg = X, init = c(1, 2, 3)), "sum to one")
  expect_error(cocoSim("GP", 2, c(1, 0.2, 0.2, 0.6 - 1e-9, 0.1), 5), "sum to one")
  # slack 1e-6 is no unit root and a short path is simulated
  expect_length(cocoSim("Poisson", 3, c(rep(1 / 7, 7) * (1 - 1e-6), 1), 5, xreg = X, init = c(1, 2, 3)), 5)
})
