# Direct evaluation of the order-1/2 likelihood and of the law of the carried-over part R at order 2 (src/order12.h),
# and the Hessian with covariates by local tangents: compared with references that share no code with them (the plain
# sum over the components, the tables of the recursion, finite differences).

# unscaled pmf th (th + k eta)^(k-1) exp(-k eta) / k! of the components
p_ref <- function(k, th, eta) ifelse(k == 0, 1, th * (th + k * eta)^(k - 1) * exp(-k * eta) / factorial(k))

# log q(x | y0, y1) by the sum over all component values, rates by mask
logq_ref <- function(y0, y1, x, th, eta) {
  z <- expand.grid(z3 = 0:min(y0, y1), z5 = 0:min(y0, x), z6 = 0:min(y1, x), z7 = 0:min(y0, y1, x))
  n <- with(z, cbind(y0 - z3 - z5 - z7, y1 - z3 - z6 - z7, x - z5 - z6 - z7))
  z <- z[rowSums(n < 0) == 0, ]
  n <- n[rowSums(n < 0) == 0, , drop = FALSE]
  num <- sum(p_ref(n[, 1], th[1], eta) * p_ref(n[, 2], th[2], eta) * p_ref(z$z3, th[3], eta) * p_ref(n[, 3], th[4], eta) *
               p_ref(z$z5, th[5], eta) * p_ref(z$z6, th[6], eta) * p_ref(z$z7, th[7], eta))
  s <- 0:min(y0, y1)
  den <- sum(p_ref(y0 - s, th[1] + th[5], eta) * p_ref(y1 - s, th[2] + th[6], eta) * p_ref(s, th[3] + th[7], eta))
  log(num) - log(den) - th[4]
}

# law of R given (y0, y1) by the same sum, r = 0..y0 + y1
law_ref <- function(y0, y1, th, eta) {
  z <- expand.grid(z3 = 0:min(y0, y1), z5 = 0:y0, z6 = 0:y1, z7 = 0:min(y0, y1))
  z <- z[with(z, z3 + z5 + z7 <= y0 & z3 + z6 + z7 <= y1), ]
  v <- with(z, p_ref(y0 - z3 - z5 - z7, th[1], eta) * p_ref(y1 - z3 - z6 - z7, th[2], eta) * p_ref(z3, th[3], eta) *
              p_ref(z5, th[5], eta) * p_ref(z6, th[6], eta) * p_ref(z7, th[7], eta))
  g <- as.vector(tapply(v, factor(z$z5 + z$z6 + z$z7, 0:(y0 + y1)), sum, default = 0))
  g / sum(g)
}

# one-step pmf on 0..x from the tables of the recursion (order 2: the law of R from the tables, then the innovation)
pmf_tables <- function(p, th, eta, gp, h, x) {
  if (p == 1) return(coconots:::ho_density(1L, th, eta, gp, h, x))
  g <- coconots:::ho_g2(th, eta, gp, h, FALSE)
  z <- p_ref(0:x, th[5], eta) * exp(-th[5])
  vapply(0:x, function(k) { r <- 0:min(k, sum(h)); sum(g[r + 1] * z[k - r + 1]) }, 1)
}

nll_tables <- function(y, p, alpha, eta, gp, lambda) {
  unit <- pmax(coconots:::ho_rates(alpha, p, TRUE), 0)
  lambda <- rep_len(lambda, length(y) - p)
  -sum(vapply(seq_along(lambda), function(i)
    log(pmf_tables(p, lambda[i] * unit, eta, gp, y[i + seq_len(p) - 1L], y[i + p])[y[i + p] + 1]), 1))
}

fd <- function(f, q, h = 1e-5) vapply(seq_along(q), function(i) (f(replace(q, i, q[i] + h)) - f(replace(q, i, q[i] - h))) / (2 * h), f(q))

alpha12 <- list(0.4, c(0.3, 0.15, 0.08))

test_that("order 2 equals the sum over all component values", {
  y <- as.integer(c(0, 0, 1, 3, 2, 0, 4, 1, 1, 5, 2, 3, 0, 0, 2))
  X <- cbind(1, seq_along(y) / 10)
  lt <- exp(drop(X %*% c(-0.3, 0.4)))[-(1:2)]
  for (a in list(alpha12[[2]], c(0.3, 0.15, 0), c(0, 0.2, 0.1), c(0.45, 0.2, 0.1))) for (eta in c(0, 0.2)) {
    unit <- coconots:::ho_rates(a, 2, TRUE)[-1]
    ref <- function(l) -sum(vapply(seq_along(l), function(i) logq_ref(y[i], y[i + 1], y[i + 2], l[i] * unit, eta), 1))
    pr <- coconots:::ho_new(y, 2L)
    gp <- eta > 0
    expect_equal(coconots:::ho_eval(pr, c(a, if (gp) eta, -0.3, 0.4), TRUE, gp, X)$value, ref(lt), tolerance = 1e-12)
    expect_equal(coconots:::ho_eval(pr, c(1.1, a, if (gp) eta), TRUE, gp)$value, ref(rep(1.1, length(lt))), tolerance = 1e-12)
  }
})

test_that("orders 1 and 2 agree with the table recursion up to large counts and at extreme rates", {
  y <- as.integer(c(3, 40, 0, 12, 90, 78, 5, 61, 60, 2, 0, 33, 120, 45, 7))   # two lags add up to 170 at most: limit of the tables
  X <- cbind(1, cos(seq_along(y)))
  for (p in 1:2) for (gp in c(FALSE, TRUE)) for (b0 in c(-2, 2, 4)) {
    a <- alpha12[[p]]
    eta <- if (gp) 0.3 else 0
    pr <- coconots:::ho_new(y, p)
    lt <- exp(drop(X %*% c(b0, 0.2)))[-seq_len(p)]
    expect_equal(coconots:::ho_eval(pr, c(a, if (gp) eta, b0, 0.2), TRUE, gp, X)$value, nll_tables(y, p, a, eta, gp, lt), tolerance = 1e-10)
    expect_equal(coconots:::ho_eval(pr, c(exp(b0), a, if (gp) eta), TRUE, gp)$value, nll_tables(y, p, a, eta, gp, exp(b0)), tolerance = 1e-10)
  }
})

test_that("gradient and Hessian with covariates are the derivatives of the value (orders 1 to 3, all links)", {
  set.seed(21)
  y <- as.integer(rpois(40, 3) + rep(c(0, 4), 20))
  X <- cbind(1, sin(seq_along(y)), seq_along(y) / 40)
  for (p in 1:3) for (link in c("log", "identity", "relu", "softplus")) for (gp in c(FALSE, TRUE)) {
    nU <- 2^p - 1
    q <- c(rep(0.5 / nU, nU), if (gp) 0.15, if (link == "log") c(0.3, 0.1, 0.2) else c(1.5, 0.2, 0.4))
    pr <- coconots:::ho_new(y, p)
    ev <- function(q, g) coconots:::ho_eval(pr, q, TRUE, gp, X, link, g)
    r <- ev(q, "hessian")
    expect_equal(r$gradient, fd(function(q) ev(q, "none")$value, q), tolerance = 1e-6)
    expect_equal(r$hessian, fd(function(q) ev(q, "adjoint")$gradient, q), tolerance = 1e-6)
    expect_equal(r$hessian, t(r$hessian))
  }
})

test_that("derivatives at zero rates and at eta = 0 are the one-sided limits", {
  y <- as.integer(c(2, 5, 3, 1, 4, 7, 6, 2, 3, 3, 5, 2))   # y_t <= y_{t-1} + y_{t+1}: possible also with a zero rate of {t-1}
  X <- cbind(1, sin(seq_along(y)))
  zero <- list(c(0, 0.2, 0.1), c(0.3, 0, 0.1), c(0.3, 0.1, 0), c(0.45, 0.2, 0.1), c(0, 0, 0))   # alpha3 = 0, 2 alpha1 + alpha3 = 1, ...
  for (a in zero) for (eta in c(0, 0.2)) for (cov in c(FALSE, TRUE)) {
    pr <- coconots:::ho_new(y, 2L)
    g <- function(a, eta) coconots:::ho_eval(pr, if (cov) c(a, eta, 0.4, 0.2) else c(1.3, a, eta), TRUE, TRUE, if (cov) X, "log", "hessian")
    g0 <- g(a, eta)
    g1 <- g(a * (1 - 1e-8) + 1e-9, eta + 1e-9)
    expect_equal(g0$gradient, g1$gradient, tolerance = 1e-5)
    expect_equal(g0$hessian, g1$hessian, tolerance = 1e-5)
  }
})

test_that("the Poisson likelihood with covariates is that of the limit at the unit root", {
  y <- rep(c(1L, 3L), 20)   # x_t = x_(t-2): possible with sum(alpha) = 1, probability 1 if alpha_2 = 1
  X <- cbind(1, seq_along(y) / 40)
  f <- function(a) coconots:::ho_eval(coconots:::ho_new(y, 2L), c(a, 1.3, 0.4), TRUE, FALSE, X, "identity", "hessian", mean = TRUE)
  for (a in list(c(0, 1, 0), c(0, 0.6, 0.4))) {
    r <- f(a)
    near <- f(a * (1 - 1e-9))
    expect_equal(r$value, 0, tolerance = 1e-12)
    expect_equal(r$gradient, near$gradient, tolerance = 1e-7)
    expect_equal(r$hessian, near$hessian, tolerance = 1e-7)
  }
})

test_that("time points share their work only if their covariate rows are equal up to rounding", {
  set.seed(23)
  s <- 1:48
  y <- as.integer(rpois(48, 6))
  for (z in list(list(sin(2 * pi / 6 * s), 0.3), list(1e-12 * s, 1e10), list(2000 + s / 12, 0.1), list(0 * s, 1))) {
    X <- cbind(1, z[[1]])
    b <- c(1.2 - z[[2]] * mean(z[[1]]), z[[2]])
    for (p in 1:2) for (gp in c(FALSE, TRUE)) {
      v <- coconots:::ho_eval(coconots:::ho_new(y, p), c(alpha12[[p]], if (gp) 0.1, b), TRUE, gp, X)$value
      expect_equal(v, nll_tables(y, p, alpha12[[p]], if (gp) 0.1 else 0, gp, exp(drop(X %*% b))[-seq_len(p)]), tolerance = 1e-10)
    }
  }
})

test_that("a constant covariate gives the likelihood without covariates", {
  set.seed(22)
  y <- as.integer(rpois(60, 9))
  for (p in 1:2) for (gp in c(FALSE, TRUE)) {
    a <- alpha12[[p]]
    pr <- coconots:::ho_new(y, p)
    v1 <- coconots:::ho_eval(pr, c(a, if (gp) 0.1, 3), TRUE, gp, matrix(1, length(y), 1), "identity")
    v0 <- coconots:::ho_eval(pr, c(3, a, if (gp) 0.1), TRUE, gp)
    expect_equal(v1$value, v0$value, tolerance = 1e-12)
    expect_equal(v1$gradient, c(v0$gradient[-1], v0$gradient[1]), tolerance = 1e-10)
  }
})

test_that("the law of R at order 2 equals the sum over all component values, also with zero rates", {
  rates <- list(c(1.2, 0.9, 0.7, 0, 0.8, 0.6, 0.5), c(1.2, 0.9, 0, 0, 0.8, 0.6, 0), c(1.2, 0.9, 0.7, 0, 0, 0, 0),
                c(0, 0, 0, 0, 0.8, 0.6, 0.5), c(1e-6, 2, 1e-3, 0, 3, 1e-6, 0.4), c(1.2, 0, 0.7, 0, 0, 0.6, 0.5))
  for (th in rates) for (eta in c(0, 0.25, 0.8)) for (h in list(c(0L, 0L), c(0L, 5L), c(6L, 0L), c(5L, 9L), c(8L, 4L))) {
    ref <- law_ref(h[1], h[2], th, eta)
    expect_equal(coconots:::ho_g2(c(0, th), eta, eta > 0, h, TRUE), ref, tolerance = 1e-12)
    # the pmf adds the innovation; shorter and longer than the support of R
    for (x in c(0L, 3L, 20L)) {
      z <- p_ref(0:x, 1.4, eta) * exp(-1.4)
      q <- vapply(0:x, function(k) { r <- 0:min(k, sum(h)); sum(ref[r + 1] * z[k - r + 1]) }, 1)
      expect_equal(coconots:::ho_density(2L, replace(c(0, th), 5, 1.4), eta, eta > 0, h, x), q, tolerance = 1e-12)
    }
  }
})

test_that("the Hessian is finite and exact for windows with tiny probabilities", {
  set.seed(23)
  y <- as.integer(replace(rpois(60, 12), c(20, 40), 170))   # probabilities below 1e-154, whose square is 0
  X <- cbind(1, sin(seq_along(y)))
  for (p in 1:2) for (gp in c(FALSE, TRUE)) for (cov in c(FALSE, TRUE)) {
    q <- c(if (!cov) 5, alpha12[[p]], if (gp) 0.2, if (cov) c(log(5), 0.1))
    pr <- coconots:::ho_new(y, p)
    ev <- function(q, g) coconots:::ho_eval(pr, q, TRUE, gp, if (cov) X, "log", g)
    h <- ev(q, "hessian")$hessian
    expect_true(all(is.finite(h)))
    expect_equal(h, fd(function(q) ev(q, "adjoint")$gradient, q, 1e-6), tolerance = 1e-6)
  }
})

test_that("draws of several paths with covariates are the same by the law of R and by the tables (order 2)", {
  on.exit(coconots:::ho_set_direct_mode(0L))
  n <- 12L
  X <- cbind(1, sin(1:n))
  for (eta in c(0, 0.2)) for (nrep in c(3L, 200L)) {   # without and with the shared table
    set.seed(24)
    lambda <- exp(drop(X %*% c(1.5, 0.3)))
    D <- matrix(NA_integer_, nrep, n + 2L)
    D[, 1:2] <- rpois(2 * nrep, 9)
    U <- matrix(runif(n * nrep), nrep)
    I <- matrix(rpois(n * nrep, rep(lambda, each = nrep)), nrep)
    draw <- function(mode) {
      coconots:::ho_set_direct_mode(mode)
      coconots:::simHOcovmulti(2L, eta > 0, alpha12[[2]], eta, c(1.5, 0.3), n + 2L, 2L, D + 0L, X, U, I, "log")
    }
    expect_identical(draw(0L), draw(2L))
  }
})
