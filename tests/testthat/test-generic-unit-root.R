# Generic fit (legacy = FALSE) near the unit root and with the identity/relu kinks: the fit reaches at
# least the likelihood of the dedicated fit (legacy = TRUE) and passes its optimality check (issue 22).

cert_warned <- function(expr) {
  w <- character()
  withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, conditionMessage(c))
    invokeRestart("muffleWarning")
  })
  any(grepl("optimality check", w))
}

fit_pair <- function(type, order, y, xreg = NULL, link = "log") {
  gen <- NULL
  warned <- cert_warned(gen <- cocoReg(type, order, y, xreg = xreg, link_function = link))
  leg <- suppressWarnings(cocoReg(type, order, y, xreg = xreg, link_function = link, legacy = TRUE))
  list(gen = gen, leg = leg, warned = warned)
}

test_that("order 2 Poisson at the unit root: certified fit at least as good as the dedicated fit", {
  y <- c(14L, 10L, 13L, 6L, 15L, 5L, 13L, 6L, 15L, 11L, 12L, 10L, 11L, 9L, 11L, 13L, 13L, 11L, 13L, 12L, 12L,
         15L, 14L, 10L, 16L, 12L, 17L, 14L, 12L, 12L, 14L, 15L, 12L, 18L, 14L, 17L, 16L, 14L, 14L, 17L, 13L, 16L,
         12L, 17L, 16L, 17L, 12L, 17L, 12L, 19L, 16L, 16L, 19L, 14L, 14L, 13L, 14L, 9L, 11L, 8L, 10L, 10L, 10L,
         10L, 11L, 8L, 13L, 10L, 11L, 11L, 12L, 13L, 16L, 15L, 16L, 19L, 17L, 14L, 16L, 14L, 16L, 17L, 11L, 14L,
         13L, 15L, 14L, 19L, 19L, 26L, 19L, 22L, 18L, 23L, 17L, 19L, 15L, 20L, 15L, 18L)
  f <- fit_pair("Poisson", 2, y)
  expect_false(f$warned)
  expect_gte(f$gen$likelihood, f$leg$likelihood - 1e-6 * abs(f$leg$likelihood))
  expect_equal(f$gen$likelihood, -220.19273, tolerance = 1e-6)
})

test_that("order 2 GP: the second local maximum next to the unit root is found", {
  y <- c(34L, 33L, 26L, 33L, 36L, 28L, 29L, 29L, 24L, 29L, 32L, 46L, 44L, 44L, 32L, 42L, 37L, 41L, 46L, 43L,
         31L, 44L, 46L, 50L, 40L, 45L, 33L, 28L, 35L, 30L, 38L, 32L, 34L, 35L, 45L, 40L, 36L, 45L, 35L, 42L, 36L,
         34L, 43L, 36L, 47L, 45L, 38L, 38L, 40L, 35L, 37L, 35L, 38L, 33L, 31L, 32L, 27L, 26L, 33L, 36L, 29L, 31L,
         31L, 36L, 36L, 35L, 39L, 37L, 34L, 39L, 28L, 38L, 21L, 27L, 24L, 22L, 22L, 26L, 24L, 20L, 32L, 27L, 41L,
         41L, 39L, 40L, 35L, 35L, 30L, 41L, 35L, 38L, 41L, 38L, 37L, 35L, 33L, 28L, 29L, 31L)
  f <- fit_pair("GP", 2, y)
  expect_false(f$warned)
  expect_gte(f$gen$likelihood, f$leg$likelihood - 1e-6 * abs(f$leg$likelihood))
})

test_that("order 1 GP with the relu link: no stop on the plateau where lambda_t is at its floor", {
  y <- c(rep(0L, 463), rep(7L, 37))
  X <- matrix(1 + 0.25 * sin(2 * pi * (51:550) / 100), ncol = 1)
  f <- fit_pair("GP", 1, y, X, "relu")
  expect_false(f$warned)
  expect_equal(f$gen$likelihood, f$leg$likelihood, tolerance = 1e-6)
  expect_true(all(drop(X %*% f$gen$par[length(f$gen$par)]) > 0))
})

test_that("relu link with lambda_t at its floor: the certificate and the last projection", {
  n <- 80
  relu_fit <- function(type, p, y, X, ...) cocoReg(type, p, y, xreg = X, link_function = "relu", ...)
  # the coordinates of the stationary mean scale x_t' beta, not the floor 1e-10 of lambda_t: a run that ended in them was
  # certified for another likelihood, and a second fit from the estimate gained 0.016
  y <- c(1, rep(3, 6), rep(4, 3), 3, rep(4, 10), 3, rep(4, 3), 3, 2, 2, 3, 1, rep(3, 17), 2, 2, rep(2, 15), 1, 2, 1, 0,
         rep(1, 9), 2, 1, 2)
  X <- cbind(1, 3 * sin(seq_len(n) / 4))
  expect_false(cert_warned(f <- relu_fit("GP", 2, y, X)))
  g <- suppressWarnings(relu_fit("GP", 2, y, X, start = f$par))
  expect_lt(g$likelihood - f$likelihood, 1e-4)
  # an estimate next to the unit root: the projection onto the active rows cost 48 units of the log-likelihood
  y <- c(3, 0, 2, 2, rep(0, 42), 1, 1, 0, rep(1, 8), rep(2, 4), 3, 2, 3, 2, 2, 3, 2, rep(3, 6), rep(4, 6))
  f <- suppressWarnings(relu_fit("Poisson", 3, y, cbind(1, (seq_len(n) - 40) / 10)))
  expect_gt(f$likelihood, -30)
})

test_that("identity link: the estimate has lambda_t > 0 at every t and passes the optimality check", {
  n <- 100
  al <- 0.95 * c(1, 2, 1.2) / 4.2
  lb <- 1 * (1 - 0.95)
  set.seed(24)
  z <- as.numeric(arima.sim(list(ar = 0.7), n + 50))
  z <- pnorm(z / sd(z))
  X <- cbind(1, z)
  y <- suppressWarnings(cocoSim("Poisson", 2, c(al, 0.6 * lb, 0.8 * lb), n + 50, xreg = X, link_function = "identity"))
  y <- y[51:(n + 50)]
  X <- X[51:(n + 50), ]
  warned <- cert_warned(gen <- cocoReg("Poisson", 2, y, xreg = X, link_function = "identity"))
  expect_false(warned)
  expect_true(all(drop(X %*% gen$par[4:5]) > 0))
  # the dedicated fit (issue 23: a point with lambda_t <= 0 is penalised, not evaluated as a probability)
  # stays in the admissible region, has a log-likelihood below 0 and is not better than the generic fit
  leg <- suppressWarnings(cocoReg("Poisson", 2, y, xreg = X, link_function = "identity", legacy = TRUE))
  expect_true(all(drop(X %*% leg$par[4:5]) > 0))
  expect_lt(leg$likelihood, 0)
  expect_gte(gen$likelihood, leg$likelihood - 1e-6 * abs(leg$likelihood))
})

test_that("coco_ho_newton leaves a saddle along the direction of negative curvature", {
  fgh <- function(x) list(value = -x[1]^2 + x[2]^2, gradient = c(-2 * x[1], 2 * x[2]), hessian = diag(c(-2, 2)))
  f <- function(x) -x[1]^2 + x[2]^2
  A <- rbind(c(-1, 0), c(1, 0))
  b <- c(1, 1)
  r <- coco_ho_newton(fgh, f, c(0, 0.5), A, b)
  expect_equal(r$status, "ok")
  expect_equal(abs(r$par[1]), 1, tolerance = 1e-8)
  expect_equal(r$par[2], 0, tolerance = 1e-8)
})

test_that("coco_ho_face_step: Newton step if positive definite, otherwise the step of |eigenvalues|", {
  s1 <- coco_ho_face_step(diag(2) * 2, c(1, -2))
  expect_true(s1$pd)
  expect_equal(s1$v, c(-0.5, 1))
  s2 <- coco_ho_face_step(diag(c(-2, 1e17)), c(1, 1))
  expect_false(s2$pd)
  expect_equal(s2$v[1], -0.5)   # (the curvature 1e17 does not damp the other direction)
  expect_equal(abs(s2$vneg), c(1, 0))
})
