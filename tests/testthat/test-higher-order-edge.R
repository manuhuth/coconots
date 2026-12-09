# Edge cases of the order-3/4 models (src/higher_order.cpp, R/cocoSim_ho.R).

test_that("an all-zero GP series gives the value N * lambda (with and without covariates)", {
  q <- c(2, 0.2, 0.1, 0.05, 0.02, 0.02, 0.02, 0.01, 0.3)
  pr <- ho_new(rep(0L, 40), 3L)
  expect_equal(ho_eval(pr, q, TRUE, TRUE, grad = "none")$value, 37 * 2)
  a <- ho_eval(pr, q, TRUE, TRUE, grad = "hessian")
  expect_equal(a$value, 74)
  expect_equal(a$gradient, c(37, rep(0, 8)))
  expect_true(all(is.finite(a$hessian)))
  X <- cbind(1, sin(1:40))
  b <- c(0.5, 0.1)
  v <- ho_eval(ho_new(rep(0L, 40), 3L), c(q[-1], b), TRUE, TRUE, xreg = X)
  expect_equal(v$value, sum(exp(X[4:40, ] %*% b)))
  res <- tryCatch(suppressWarnings(cocoReg("GP", 3, rep(0L, 40), xreg = X, cores = 1L)),
                  error = function(e) e)
  expect_true(inherits(res, c("coco", "error")))
})

test_that("the eta-derivative at eta = 0 is that of the GP model", {
  set.seed(3)
  q <- c(3, 0.2, 0.1, 0.05, 0.02, 0.02, 0.02, 0.01, 0)
  y <- cocoSim("GP", 3, replace(q, 9, 0.2), 120)
  pr <- ho_new(as.integer(y), 3L)
  h <- 1e-6
  f <- function(e) ho_eval(pr, replace(q, 9, e), TRUE, TRUE, grad = "none")$value
  expect_equal(ho_eval(pr, q, TRUE, TRUE)$gradient[9], (f(h) - f(0)) / h, tolerance = 1e-4)
})

test_that("an order-4 fit works with one count of 150 in a low-count series", {
  set.seed(1)
  y <- rpois(60, 3)
  y[30] <- 150L
  q <- c(1.5, rep(0.02, 15))
  pr <- ho_new(as.integer(y), 4L)
  e1 <- ho_eval(pr, q, TRUE, FALSE, grad = "hessian", cores = 1L)
  expect_identical(ho_eval(pr, q, TRUE, FALSE, grad = "hessian", cores = 2L), e1)
  expect_true(is.finite(e1$value))
  fit <- suppressWarnings(cocoReg("Poisson", 4, y, cores = 2L))
  expect_true(is.finite(fit$likelihood))
})

test_that("results are identical for any thread count (wavefront, Hessian columns, covariates)", {
  skip_on_cran()   # up to 8 threads
  a <- c(0.12, 0.12, 0.12, 0.03, 0.03, 0.03, 0.015)
  set.seed(6)
  y3 <- cocoSim("GP", 3, c(15 * (1 - sum(a)) * 0.9, a, 0.1), 300)   # levels shared by the threads
  set.seed(7)
  y4 <- rpois(200, 6)
  y4[100] <- 120L                                                   # order 4, hashed prefix index
  cases <- list(list(y3, 3L, c(15 * (1 - sum(a)) * 0.9, a, 0.1), TRUE, NULL),
                list(y4, 4L, c(2, rep(0.03, 15)), FALSE, NULL),
                list(y3[1:120], 3L, c(a, 0.1, 1.5), TRUE, cbind(1 + sin(1:120) / 4)))
  for (cs in cases) {
    pr <- ho_new(as.integer(cs[[1]]), cs[[2]])
    e <- lapply(c(1L, 2L, 3L, 8L), function(k)
      ho_eval(pr, cs[[3]], TRUE, cs[[4]], xreg = cs[[5]], grad = "hessian", cores = k))
    expect_true(all(is.finite(e[[1]]$hessian)))
    for (k in 2:4) expect_identical(e[[k]], e[[1]])
  }
})

test_that("summary of order-3 fits prints, with and without covariates", {
  set.seed(2)
  y <- cocoSim("Poisson", 3, c(1, 0.2, 0.1, 0.05, 0.02, 0.02, 0.02, 0.01), 80)
  f <- suppressWarnings(cocoReg("Poisson", 3, y, cores = 1L))
  expect_output(print(summary(f)), "alpha_123")
  fc <- suppressWarnings(cocoReg("Poisson", 3, y, xreg = cbind(x = sin(1:80)), cores = 1L))
  out <- capture.output(print(summary(fc)))
  expect_true(any(grepl("^x ", out)) && !any(grepl("^lambda", out)))
})

test_that("order-3/4 simulation: zero rates, large means, validation", {
  # components with rate zero in the stationary start
  set.seed(4)
  x <- cocoSim("GP", 3, c(2, 0.2, 0.1, 0.05, 0, 0, 0, 0, 0.2), 50)
  expect_length(x, 50)
  expect_true(all(is.finite(x)))
  # with init no start values are drawn: only innovations and uniforms
  par <- c(1, 0.2, 0.1, 0.05, rep(0.02, 4))
  set.seed(5); invisible(rpois(23, 1)); invisible(runif(23)); u1 <- runif(1)
  set.seed(5); y <- cocoSim("Poisson", 3, par, 20, init = c(1, 2, 3)); u2 <- runif(1)
  expect_identical(u1, u2)
  expect_length(y, 20)
  # order 4, GP at stationary mean 16 with eta = 0.5 (its dense table exceeded the memory cap)
  a <- c(0.15, 0.1, 0.05, 0.03, rep(0.01, 11))
  set.seed(3)
  s <- cocoSim("GP", 4, c(16 * (1 - sum(a)) * 0.5, a, 0.5), 10)
  expect_length(s, 10)
  expect_true(all(is.finite(s)))
  # validation
  expect_error(cocoSim("gp", 3, par, 20), "must be either Poisson or GP")
  expect_error(cocoSim("Poisson", 3, par, 20.5), "positive integer")
  expect_error(cocoSim("Poisson", 3, par, 0), "positive integer")
  expect_error(cocoSim("Poisson", 3, par, 20, init = c(1, 2)), "at least 3 values")
  expect_length(cocoSim("Poisson", 3, par, 2), 2)
})
