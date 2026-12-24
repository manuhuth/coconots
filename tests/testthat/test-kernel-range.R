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

# -log q of the window w (order length(w) - 1), th: rates by mask, by the direct sum over the counts of the components, in
# logarithms: no tables, so no limits of their range
nll_window <- function(w, th, eta) {
  lp <- function(k, th) ifelse(k == 0, 0, log(th) + (k - 1) * log(th + k * eta) - k * eta - lgamma(k + 1))
  lsum <- function(w, th) {
    d <- length(w)
    if (d == 1) return(lp(w, th))
    E <- outer(seq_along(th), 2^(seq_len(d) - 1), bitwAnd) > 0   # component (mask) x element
    several <- which(rowSums(E) > 1)
    g <- as.matrix(expand.grid(lapply(several, function(i) if (th[i] > 0) 0:min(w[E[i, ]]) else 0)))
    k <- matrix(0, nrow(g), length(th))
    k[, several] <- g
    k[, rowSums(E) == 1] <- rep(w, each = nrow(g)) - g %*% E[several, , drop = FALSE]
    k <- k[rowSums(k < 0) == 0, , drop = FALSE]
    s <- rowSums(matrix(sapply(seq_along(th), function(i) lp(k[, i], th[i])), ncol = length(th)))
    max(s) + log(sum(exp(s - max(s))))
  }
  top <- 2^(length(w) - 1)
  lag <- seq_len(top - 1)
  lsum(w[-length(w)], th[lag] + th[lag + top]) - lsum(w, th) + th[top]
}

test_that("orders 1 and 2: means far above the counts and rates close to 0 give the probability of the window", {
  far <- 1 - 1e-5   # mean 1e5 at the innovation rate 1
  cases <- list(list(w = c(100, 97), a = far, b = 0), list(w = c(100, 97, 99), a = c(0, 0, far), b = 0),
                list(w = c(9, 4), a = .6, b = -140), list(w = c(5, 4, 6), a = c(.3, .1, .25), b = -140))
  for (z in cases) for (gp in if (z$b < 0) FALSE else c(FALSE, TRUE)) {
    p <- length(z$w) - 1L
    q <- c(z$a, if (gp) .3, z$b)
    f <- function(q, grad = "none") ho_eval(ho_new(as.integer(z$w), p), q, TRUE, gp, matrix(1, p + 1, 1), "log", grad, 1L)
    r <- f(q, "hessian")
    expect_equal(r$value, nll_window(z$w, exp(z$b) * ho_rates(z$a, p, TRUE)[-1], if (gp) .3 else 0), tolerance = 1e-10)
    expect_equal(f(q)$value, r$value, tolerance = 1e-13)
    for (i in (length(z$a) + 1):length(q)) {   # derivatives in eta and in the logarithm of the innovation rate
      h <- replace(numeric(length(q)), i, 1e-4)
      expect_equal(r$gradient[i], (f(q + h)$value - f(q - h)$value) / 2e-4, tolerance = 1e-6)
      expect_equal(r$hessian[i, ], (f(q + h, "adjoint")$gradient - f(q - h, "adjoint")$gradient) / 2e-4, tolerance = 1e-6)
    }
  }
})

test_that("orders 1 and 2: what cannot be evaluated is not a likelihood above that of every parameter", {
  for (b in c(-700, -600, -300, 300, 800)) for (gp in c(FALSE, TRUE)) for (w in list(c(3L, 2L), c(10L, 0L), c(3L, 1L, 2L))) {
    p <- length(w) - 1L
    v <- ho_eval(ho_new(w, p), c(rep(.5 / (2^p - 1), 2^p - 1), if (gp) .1, b), TRUE, gp, matrix(1, p + 1, 1), "softplus", "none", 1L)$value
    expect_true(is.nan(v) || v >= 0)
  }
  # the box reaches beyond 1 - sum(alpha) = 1e-8, the bound of the estimates
  v <- sapply(c(1e-7, 1e-9), function(d) ho_eval(ho_new(c(2L, 3L, 2L), 1L), c(1, 1 - d), FALSE, FALSE, NULL, "log", "none", 1L, TRUE)$value)
  expect_identical(is.finite(v), c(TRUE, FALSE))
})

test_that("softplus is exp(x) far below 0, where 1 + exp(x) is 1", {
  pr <- ho_new(c(2L, 1L, 0L, 1L), 1L)
  f <- function(link) ho_eval(pr, c(.4, -50), TRUE, FALSE, matrix(1, 4, 1), link, "adjoint", 1L)
  expect_equal(f("softplus"), f("log"), tolerance = 1e-13)
  expect_equal(applyLinkFunctionVec(c(-50, 50), "softplus"), c(exp(-50), 50))
})

test_that("relu: a code for missing values in a covariate does not make other time points equal", {
  y <- rep(c(2L, 3L, 1L, 4L, 2L, 0L, 3L, 5L), 5)
  for (p in 1:2) {
    f <- function(code) ho_eval(ho_new(y, p), c(rep(.1, 2^p - 1), 1, .8), TRUE, FALSE, cbind(1, replace(1:40 / 40, 20, code)), "relu", "adjoint", 1L)$value
    expect_equal(f(-1e12), f(-1e3), tolerance = 1e-13)
  }
})

test_that("small component rates next to the unit root count, negative ones do not", {
  # the pattern {t-2, t} alone has the rate 5e-13, 5e-5 times the innovation rate; value by exact fractions
  v <- ho_eval(ho_new(rep(4:6, each = 3L), 2L), c(5e-8, 5e-13, 0, 1 - 1e-8 - 5e-13), TRUE, FALSE, NULL, "log", "none", 1L)$value
  expect_equal(v, 53.427462, tolerance = 1e-7)
  expect_false(is.finite(ho_eval(ho_new(c(1L, 2L, 3L, 2L), 1L), c(3, 1.2), TRUE, FALSE, NULL, "log", "none", 1L)$value))
})
