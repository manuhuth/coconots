# The likelihood (src/order12.h, src/higher_order.cpp) at the ends of its range: the largest count, means far above the
# counts, a small eta, windows whose box is far larger than what they need, covariates in rows that it does not use.

test_that("orders 3 and 4: the Hessian is that of the gradient for windows with the largest count", {
  a <- c(.1, .1, .1, .05, .05, .05, .03)
  for (big in list(c(170, 4), 170)) {
    pr <- ho_new(as.integer(c(1, 0, 2, 1, big, 1, 3, 0, 1)), 3L)
    q <- c(.3, a, .8)
    f <- function(q, grad) ho_eval(pr, q, TRUE, TRUE, NULL, "log", grad, 1L)
    H <- f(q, "hessian")$hessian
    D <- sapply(seq_along(q), function(i) {
      h <- replace(numeric(length(q)), i, 1e-5)
      (f(q + h, "adjoint")$gradient - f(q - h, "adjoint")$gradient) / 2e-5
    })
    expect_lt(max(abs(H - D)) / max(abs(D)), 1e-6)
  }
})

test_that("order 4: a Poisson window is not refused for the size of its box, which is not built", {
  pr <- ho_new(rep(20L, 6), 4L)
  X <- cbind(1, (1:6) / 6)   # (own rates at every time point: one table per window)
  q <- c(rep(.04, 15), 1, .1)
  ref <- ho_eval(pr, q, TRUE, FALSE, X, "log", "hessian", 1L)
  old <- ho_mem_limit(-2e7)   # the box has 21^5 cells of 8 bytes
  on.exit(ho_mem_limit(-old))
  expect_equal(ho_eval(ho_new(rep(20L, 6), 4L), q, TRUE, FALSE, X, "log", "hessian", 1L), ref, tolerance = 1e-13)
})

test_that("order 2: the Poisson kernel agrees with the Generalized Poisson one at eta = 0 for means far above the counts", {
  set.seed(8)
  X <- matrix(1, 3, 1)
  d <- replicate(400, {
    u <- ifelse(runif(3) < .5, 1 - 10^runif(3, -5, -.3), runif(3))
    lambda <- 10^runif(1, -1, 1)
    pr <- ho_new(as.integer(c(sample(0:10, 1), sample(c(0:10, 40:170), 1), sample(20:170, 1)))[sample(3)], 2L)
    G <- ho_eval(pr, c(u, 0, lambda), FALSE, TRUE, X, "identity", "adjoint", 1L, TRUE)$value
    if (is.finite(G)) ho_eval(pr, c(u, lambda), FALSE, FALSE, X, "identity", "adjoint", 1L, TRUE)$value - G else 0
  })
  expect_lt(max(abs(d)), 1e-9)   # (NaN and Inf fail too)
})

test_that("a small eta: the probability of a large count after zeros is that of the innovation", {
  l <- 1e-8
  eta <- .01
  for (p in 3:4) {
    v <- ho_eval(ho_new(c(rep(0L, p), 170L), p), c(l, rep(.05, 2^p - 1), eta), TRUE, TRUE, NULL, "log", "none", 1L)$value
    expect_equal(v, -(log(l) + 169 * log(l + 170 * eta) - l - 170 * eta - lgamma(171)), tolerance = 1e-12)
  }
})

test_that("covariates of the first `order` time points, which the likelihood does not use, have no influence", {
  set.seed(4)
  x <- rnorm(200)
  y <- as.integer(rpois(200, exp(1 + .5 * x)))
  for (p in 1:2) {
    f <- function(first) ho_eval(ho_new(y, p), c(rep(.05, 2^p - 1), .8, .5), TRUE, FALSE, cbind(1, replace(x, 1, first)), "log", "adjoint", 1L)
    expect_equal(f(1e12), f(0), tolerance = 1e-13)
  }
})

test_that("component rates that are 0 up to rounding are 0: an impossible window has no positive probability", {
  # rates by exact fractions: that of the set {t-1} alone is 0, and comes out of the differences of the coefficients as 2e-16
  a <- c(.3, 0, .15, .3, 0, .1, 0)
  y <- c(3L, 3L, 3L, 3L, 2L, 2L, 2L, 2L, 3L, 3L, 3L, 1L, 1L, 1L, 4L, 4L, 2L, 2L, 2L)
  for (grad in c("none", "hessian")) {
    expect_identical(ho_eval(ho_new(y, 3L), c(1, a), TRUE, FALSE, NULL, "log", grad, 1L)$value, Inf)   # (before: 65.24)
  }
})
