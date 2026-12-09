# Dedicated order-1/2 kernels (legacy = TRUE and the internal densities) where
# the normaliser underflows or the pmf tables overflow: the results agree with
# the general kernel, the likelihoods and their derivatives are finite.

cc <- asNamespace("coconots")
par_issue <- c(6.214032, 0.01720734, 0.7365303, 0.2333319, 0)  # alpha sum 0.987

test_that("dGP2 near the unit root equals the general kernel (the reported case)", {
  expect_equal(cc$Pyz(20, 16, par_issue[1], par_issue[2], par_issue[3], par_issue[4], 0), 0)
  d <- cc$dGP2(0, 20, 16, par_issue)
  expect_true(is.finite(d))
  expect_equal(d, dGP(0, past = c(16, 20), par = par_issue), tolerance = 1e-8)
  expect_equal(cc$pGP2(5, 20, 16, par_issue), pGP(5, past = c(16, 20), par = par_issue),
               tolerance = 1e-8)
})

test_that("dedicated order-2 densities equal the general kernel on a grid with large counts", {
  pars <- list(par_issue, c(3, .1, .5, .3, .2), c(1.5, .05, .6, .3, .4),
               c(0.4, .05, .6, .3, .9), c(8, .02, .5, .45, .3))
  hist <- list(c(0, 0), c(30, 28), c(100, 90), c(150, 2), c(170, 170), c(20, 16))
  for (par in pars) for (h in hist) {
    a <- cc$dGP2h_vec(60, h[1], h[2], par[1], par[2], par[3], par[4], par[5])
    b <- dGP(0:60, past = c(h[2], h[1]), par = par)
    ok <- b > 1e-250
    expect_true(all(is.finite(a)))
    expect_equal(a[ok], b[ok], tolerance = 1e-8)
  }
})

test_that("dedicated order-1 density equals the general kernel where the normaliser overflows", {
  par <- c(0.4227119, 0.5267835, 0.8363031)
  for (y in c(120, 169)) {
    a <- cc$dGP1h_vec(60, y, par[1], par[2], par[3])
    b <- dGP(0:60, past = y, par = par)
    expect_true(all(is.finite(a)))
    expect_equal(a, b, tolerance = 1e-8)
    expect_equal(cc$dGP1h(7, y, par[1], par[2], par[3]), b[8], tolerance = 1e-8)
  }
})

test_that("dR2 and dR2_vec are the conditional law of the thinning part", {
  g <- cc$dR2_vec(20, 16, par_issue[1], par_issue[2], par_issue[3], par_issue[4], 0, 1e-12)
  expect_true(all(is.finite(g)))
  expect_equal(sum(g), 1, tolerance = 1e-10)
  expect_equal(cc$dR2(10, 20, 16, par_issue[1], par_issue[2], par_issue[3], par_issue[4], 0),
               g[11], tolerance = 1e-12)
})

test_that("likelihoods near the unit root equal the sum of general log densities", {
  x <- as.integer(c(20, 16, 18, 25, 12, 22, 30, 9, 15, 21, 17, 14, 19, 23, 11, 26))
  n <- length(x)
  ref <- sum(vapply(3:n, function(t) log(dGP(x[t], past = c(x[t - 2], x[t - 1]), par = par_issue)),
                    numeric(1)))
  expect_equal(-cc$likelihoodGP2(par_issue[1], par_issue[2], par_issue[3], par_issue[4], 0, n, 1, 2, x, 1),
               ref, tolerance = 1e-8)
  xr <- matrix(1, n, 1)
  expect_equal(-cc$likelihoodGP2cov(par_issue[2], par_issue[3], par_issue[4], 0, par_issue[1],
                                    n, 1, 2, x, xr, "identity"), ref, tolerance = 1e-8)
  # order 1, normaliser overflow at counts near the limit
  p1 <- c(0.42, 0.52, 0.83)
  y <- as.integer(c(169, 100, 150, 80, 120, 60))
  m <- length(y)
  ref1 <- sum(vapply(2:m, function(t) log(dGP(y[t], past = y[t - 1], par = p1)), numeric(1)))
  expect_equal(-cc$likelihoodGP1(p1[1], p1[2], p1[3], m, 1, y), ref1, tolerance = 1e-8)
  expect_equal(-cc$likelihoodGP1cov(p1[2], p1[3], p1[1], m, 1, y, matrix(1, m, 1), "identity"),
               ref1, tolerance = 1e-8)
})

test_that("automatic differentiation through the log-scale evaluation matches finite differences", {
  x <- as.integer(c(20, 16, 18, 25, 12, 22, 30, 9, 15, 21, 17, 14, 19, 23, 11, 26))
  n <- length(x)
  f <- function(th) cc$likelihoodGP2(th[1], th[2], th[3], th[4], 0, n, 1, 2, x, 1)
  th <- par_issue[1:4]
  ad <- cc$likelihoodAD(th, 2L, FALSE, x, 1L, 2L)
  num <- vapply(1:4, function(i) {
    h <- 1e-6 * abs(th[i]); e <- numeric(4); e[i] <- h
    (f(th + e) - f(th - e)) / (2 * h)
  }, numeric(1))
  expect_true(all(is.finite(ad$gradient)))
  expect_equal(ad$gradient, num, tolerance = 1e-5)
  p1 <- c(0.42, 0.52, 0.83)
  y <- as.integer(c(169, 100, 150, 80, 120, 60))
  f1 <- function(th) cc$likelihoodGP1(th[1], th[2], th[3], length(y), 1, y)
  ad1 <- cc$likelihoodAD(p1, 1L, TRUE, y, 1L, 1L)
  num1 <- vapply(1:3, function(i) {
    h <- 1e-6 * abs(p1[i]); e <- numeric(3); e[i] <- h
    (f1(p1 + e) - f1(p1 - e)) / (2 * h)
  }, numeric(1))
  expect_equal(ad1$gradient, num1, tolerance = 1e-5)
})

test_that("the order-2 thinning draw follows the log-scale law when the normaliser underflows", {
  g <- cc$dR2_vec(20, 16, par_issue[1], par_issue[2], par_issue[3], par_issue[4], 0, 1e-12)
  cdf <- cumsum(g)
  for (u in c(0.05, 0.5, 0.95)) {
    d <- cc$simGP2(par_issue[1], par_issue[2], par_issue[3], par_issue[4], 0, 3L, 2L, 1L, 2L,
                   c(16L, 20L, 0L), c(0, 0, u), c(0L, 0L, 0L))
    expect_equal(d[3], which(cdf > u)[1] - 1L)
  }
  set.seed(3)
  paths <- cc$forecastPathsBase(2L, FALSE, par_issue[1], par_issue[2], par_issue[3], par_issue[4], 0,
                                c(16L, 20L), 1L, 4000L)
  pm <- dGP(0:170, past = c(16, 20), par = par_issue)
  mu <- sum(0:170 * pm)
  sdv <- sqrt(sum((0:170 - mu)^2 * pm))
  expect_lt(abs(mean(paths[, 1]) - mu), 4 * sdv / sqrt(4000))
})

test_that("covariate likelihoods treat a non-positive rate as an invalid point (identity link)", {
  set.seed(2)
  n <- 60
  y <- as.integer(rpois(n, 1))
  X <- cbind(1, runif(n))
  pen <- -(n - 2) * log(1e-12)
  expect_equal(cc$likelihoodGP2cov(0.1, 0.1, 0.1, 0.3, c(-1, 0.2), n, 1, 2, y, X, "identity"), pen)
  expect_equal(cc$likelihoodGP1cov(0.3, 0.3, c(-1, 0.2), n, 1, y, X, "identity"), -(n - 1) * log(1e-12))
  # regular points are untouched
  expect_true(cc$likelihoodGP2cov(0.1, 0.1, 0.1, 0.3, c(1, 0.2), n, 1, 2, y, X, "identity") < pen)
})

test_that("a legacy fit with identity link has a non-positive log-likelihood", {
  skip_on_cran()
  n <- 500
  al <- 0.95 * c(1, 2, 1.2) / 4.2
  lb <- 1 * (1 - 0.95) * (1 - 0.9)
  set.seed(2)
  z <- as.numeric(arima.sim(list(ar = 0.7), n + 50)); z <- pnorm(z / sd(z))
  X <- cbind(1, z)
  y <- suppressWarnings(cocoSim("GP", 2, c(al, 0.9, 0.6 * lb, 0.8 * lb), n + 50, xreg = X,
                                link_function = "identity"))
  y <- y[51:(n + 50)]; X <- X[51:(n + 50), ]
  fit <- suppressWarnings(cocoReg("GP", 2, y, xreg = X, link_function = "identity", legacy = TRUE, cores = 1))
  expect_lte(fit$likelihood, 0)
})
