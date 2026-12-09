# Assessment and forecasting of the order-3 and order-4 models (RCPP backend):
# the generic kernel ho_assess(), dGP()/pGP(), and the user functions.

alpha3 <- c(0.15, 0.1, 0.08, 0.04, 0.03, 0.03, 0.02)
alpha4 <- c(0.1, 0.08, 0.06, 0.05, rep(0.02, 11))

# per-observation columns of ho_assess from ho_density over 0..xmax
ho_direct <- function(x, p, lambda, alpha, eta, gp, xmax = 120) {
  n <- length(x) - p
  lambda <- rep_len(lambda, n)
  t(vapply(seq_len(n), function(i) {
    d <- ho_density(p, lambda[i] * ho_rates(alpha, p, TRUE), eta, gp, as.integer(x[i:(i + p - 1)]), xmax)
    F <- cumsum(d)
    xt <- x[i + p]
    c(d[xt + 1], sum(d^2), sum((F - (0:xmax >= xt))^2), if (xt > 0) F[xt] else 0, F[xt + 1],
      sum(0:xmax * d), sum((0:xmax - sum(0:xmax * d))^2 * d))
  }, numeric(7)))
}

test_that("the generic kernel agrees with the dedicated order-1 and order-2 code", {
  set.seed(11)
  cases <- list(list(1, "Poisson", c(1.2, 0.4)), list(1, "GP", c(1.2, 0.4, 0.15)),
                list(2, "GP", c(1.0, 0.25, 0.15, 0.1, 0.1)))
  for (cs in cases) {
    p <- cs[[1]]
    type <- cs[[2]]
    x <- cocoSim(order = p, type = type, par = cs[[3]], length = 120)
    fit <- cocoReg(type, p, x, cores = 1)
    nU <- 2^p - 1
    eta <- if (type == "GP") unname(fit$par[nU + 2]) else 0
    # order 2: alpha_1 = alpha1, alpha_2 = alpha2, alpha_12 = alpha3 (lag sets by size)
    alpha <- unname(fit$par[1 + seq_len(nU)])
    res <- ho_assess(p, type == "GP", fit$par[1], alpha, eta, as.integer(x), 50L, 1e-14, TRUE, 1L)
    s <- cocoScore(fit)
    r <- cocoResid(fit)
    expect_equal(mean(-log(res[, 1])), s$log.score, tolerance = 1e-10)
    expect_equal(mean(-2 * res[, 1] + res[, 2]), s$quad.score, tolerance = 1e-10)
    expect_equal(mean(res[, 3]), s$rps.score, tolerance = 1e-10)
    expect_equal(unname(res[, 6]), unname(r$fitted), tolerance = 1e-10)
    expect_equal(unname(res[, 7]), unname(r$cond.var), tolerance = 1e-10)
    if (p == 1 && type == "Poisson") {   # closed form alpha (1 - alpha) y + lambda
      expect_equal(unname(res[, 7]), alpha * (1 - alpha) * x[1:119] + fit$par[1], tolerance = 1e-12)
    }
    # PIT: F(x_t - 1), F(x_t)
    dens <- function(i, m) if (p == 1) dGP1h_vec(m, x[i - 1], fit$par[1], fit$par[2], eta) else
      dGP2h_vec(m, x[i - 1], x[i - 2], fit$par[1], fit$par[2], fit$par[3], fit$par[4], eta)
    F <- t(vapply((p + 1):length(x), function(i) {
      cs <- cumsum(dens(i, x[i]))
      c(if (x[i] > 0) cs[x[i]] else 0, cs[x[i] + 1])
    }, numeric(2)))
    expect_equal(unname(res[, 4:5]), unname(F), tolerance = 1e-10)
    # one-step forecast pmf
    pm <- predict(fit, epsilon = 1e-14)[[1]]$density
    pg <- ho_density(p, fit$par[1] * ho_rates(alpha, p, TRUE), eta, type == "GP",
                     as.integer(tail(x, p)), length(pm) - 1L)
    expect_equal(pg, pm, tolerance = 1e-10)
  }
})

test_that("the kernel columns at order 3 equal a direct computation from ho_density", {
  set.seed(12)
  x <- cocoSim(order = 3, type = "GP", par = c(1, alpha3, 0.1), length = 60)
  res <- ho_assess(3L, TRUE, 1, alpha3, 0.1, as.integer(x), 0L, 1e-13, TRUE, 1L)
  expect_equal(unname(res), unname(ho_direct(x, 3, 1, alpha3, 0.1, TRUE)), tolerance = 1e-9)
  lam <- exp(0.2 * sin(seq_along(x)))
  resc <- ho_assess(3L, TRUE, lam[-(1:3)], alpha3, 0.1, as.integer(x), 0L, 1e-13, TRUE, 1L)
  expect_equal(unname(resc), unname(ho_direct(x, 3, lam[-(1:3)], alpha3, 0.1, TRUE)), tolerance = 1e-9)
})

test_that("the kernel result does not depend on the number of threads", {
  set.seed(13)
  x <- as.integer(cocoSim(order = 3, type = "Poisson", par = c(1, alpha3), length = 80))
  lam <- exp(0.2 * sin(seq_along(x)))[-(1:3)]
  expect_identical(ho_assess(3L, FALSE, 1, alpha3, 0, x, 20L, 1e-10, TRUE, 1L),
                   ho_assess(3L, FALSE, 1, alpha3, 0, x, 20L, 1e-10, TRUE, 3L))
  expect_identical(ho_assess(3L, FALSE, lam, alpha3, 0, x, 20L, 1e-10, TRUE, 1L),
                   ho_assess(3L, FALSE, lam, alpha3, 0, x, 20L, 1e-10, TRUE, 3L))
  # order 4, Generalized Poisson: workspaces reused over histories in decreasing order of size
  alpha4 <- c(alpha3, .02, .02, .02, .02, .01, .01, .01, .01)
  x4 <- as.integer(cocoSim(order = 4, type = "GP", par = c(1, alpha4, 0.1), length = 80))
  expect_identical(ho_assess(4L, TRUE, 1, alpha4, 0.1, x4, 10L, 1e-10, TRUE, 1L),
                   ho_assess(4L, TRUE, 1, alpha4, 0.1, x4, 10L, 1e-10, TRUE, 4L))
})

test_that("the carried-over-part decomposition agrees with ho_density at orders 3 and 4", {
  set.seed(14)
  for (cs in list(list(3L, alpha3, FALSE, 0), list(3L, alpha3, TRUE, 0.15),
                  list(4L, alpha4, FALSE, 0), list(4L, alpha4, TRUE, 0.1))) {
    p <- cs[[1]]
    x <- as.integer(cocoSim(order = p, type = if (cs[[3]]) "GP" else "Poisson", par = c(3, cs[[2]], if (cs[[3]]) cs[[4]]),
                            length = 40))
    x[p + 7] <- x[p + 7] + 15L   # an outlier: p(x_t) needs the carried-over part far in its tail
    lam <- 3 * exp(0.2 * sin(seq_along(x)))[-seq_len(p)]
    for (l in list(3, lam)) {
      res <- ho_assess(p, cs[[3]], l, cs[[2]], cs[[4]], x, 0L, 1e-13, TRUE, 1L)
      expect_equal(unname(res), unname(ho_direct(x, p, l, cs[[2]], cs[[4]], cs[[3]], 150)), tolerance = 1e-9)
    }
  }
  # the threads share a memory budget; the result does not depend on their number
  x <- as.integer(cocoSim(order = 4, type = "GP", par = c(2, alpha4, 0.1), length = 60))
  expect_identical(ho_assess(4L, TRUE, 2, alpha4, 0.1, x, 0L, 1e-10, FALSE, 1L),
                   ho_assess(4L, TRUE, 2, alpha4, 0.1, x, 0L, 1e-10, FALSE, 4L))
})

test_that("the kernel warns once when the mass cap is reached", {
  expect_warning(ho_assess(1L, TRUE, 20, 0.5, 0.9, rep(100L, 4), 0L, 1e-10, FALSE, 1L), "less than 1 -")
})

test_that("dGP and pGP agree with the dedicated functions and ho_density", {
  par1 <- c(1.1, 0.4, 0.2)
  par2 <- c(1, 0.25, 0.15, 0.1, 0.1)
  expect_equal(dGP(0:6, 3, par1), vapply(0:6, function(k) coconots:::dGP1(k, 3, par1), 1), tolerance = 1e-12)
  expect_equal(pGP(0:6, 3, par1), vapply(0:6, function(k) coconots:::pGP1(k, 3, par1), 1), tolerance = 1e-12)
  expect_equal(dGP(0:6, c(2, 3), par2), vapply(0:6, function(k) coconots:::dGP2(k, 3, 2, par2), 1),
               tolerance = 1e-12)
  expect_equal(pGP(0:6, c(2, 3), par2), vapply(0:6, function(k) coconots:::pGP2(k, 3, 2, par2), 1),
               tolerance = 1e-12)
  par3 <- c(1, alpha3, 0.1)
  par4 <- c(0.9, alpha4, 0)
  expect_equal(dGP(0:15, c(1, 0, 2), par3),
               ho_density(3, par3[1] * ho_rates(alpha3, 3, TRUE), 0.1, TRUE, c(1L, 0L, 2L), 15L))
  expect_equal(dGP(0:15, c(1, 0, 2, 1), par4),
               ho_density(4, par4[1] * ho_rates(alpha4, 4, TRUE), 0, FALSE, c(1L, 0L, 2L, 1L), 15L))
  expect_equal(sum(dGP(0:120, c(1, 0, 2), par3)), 1, tolerance = 1e-8)
  expect_equal(pGP(c(-1, 2, 2.7), c(1, 0, 2, 1), par4)[c(1, 2)], c(0, sum(dGP(0:2, c(1, 0, 2, 1), par4))))
  expect_equal(pGP(2.7, c(1, 0, 2, 1), par4), pGP(2, c(1, 0, 2, 1), par4))
  expect_error(dGP(1, c(1, 2), par3), "par must contain 4 values.*or 5 values")
  expect_error(dGP(1, rep(1, 5), par3), "order")
  expect_error(dGP(1, c(1, -1, 2), par3), "non-negative")
  expect_error(dGP(1, c(1, 0, 2), c(-1, alpha3, 0.1)), "lambda")
  expect_error(dGP(1, c(1, 0, 2), c(1, rep(0.2, 7), 0.1)), "sum")
  expect_error(dGP(1.5, 1, par1), "integer")
})

test_that("assessment and forecasts run for order 3 without and with covariates", {
  set.seed(14)
  X <- cbind(1 + 0.25 * sin(2 * pi * (1:70) / 30))
  for (cov in c(FALSE, TRUE)) {
    gp <- cov
    x <- suppressWarnings(cocoSim(order = 3, type = if (gp) "GP" else "Poisson",
                                  par = if (cov) c(alpha3, 0.1, 0) else c(1, alpha3), length = 70,
                                  xreg = if (cov) X))
    fit <- suppressWarnings(cocoReg(if (gp) "GP" else "Poisson", 3, x, xreg = if (cov) X, cores = 1))
    s <- cocoScore(fit)
    expect_named(s, c("log.score", "quad.score", "rps.score", "bic", "aic"), ignore.order = TRUE)
    expect_true(all(is.finite(unlist(s))))
    pit <- cocoPit(fit, J = 5)
    expect_s3_class(pit, "cocoPit")
    expect_length(pit[["PIT values"]], 5)
    expect_equal(sum(pit[["PIT values"]]), 1)
    r <- cocoResid(fit)
    expect_s3_class(r, "cocoResid")
    expect_length(r$pe.resid, 67)
    expect_equal(fitted(fit), r$fitted)
    expect_equal(rstandard(fit), r$pe.resid)
    expect_equal(residuals(fit), r$residuals)
    expect_output(print(summary(fit, score = TRUE)), "Logarithmic score")
    b <- cocoBoot(fit, numb.lags = 5, rep.Bootstrap = 20)
    expect_s3_class(b, "cocoBoot")
    expect_equal(dim(b$df_plot), c(5, 4))
    f <- predict(fit, k = 3, number_simulations = 100, xcast = if (cov) X[1:3, , drop = FALSE])
    expect_s3_class(f, "cocoForecastCollection")
    expect_length(f, 3)
    expect_equal(sum(f[[1]]$density), 1, tolerance = 1e-6)
    expect_equal(sum(f[[3]]$density), 1)
    f1 <- predict(fit, xcast = if (cov) X[1, ])
    expect_length(f1, 1)
    expect_error(cocoPit(fit, julia = TRUE), "not yet available")
    expect_error(cocoBoot(fit, julia = TRUE), "not yet available")
  }
})

test_that("order 4 Poisson fit can be assessed and forecast", {
  set.seed(15)
  x <- cocoSim(order = 4, type = "Poisson", par = c(0.9, alpha4), length = 50)
  fit <- suppressWarnings(cocoReg("Poisson", 4, x, cores = 1))
  s <- cocoScore(fit, max_x = 20)
  expect_true(all(is.finite(unlist(s))))
  expect_length(cocoResid(fit)$pe.resid, 46)
  expect_equal(sum(predict(fit)[[1]]$density), 1, tolerance = 1e-6)
})

test_that("cocoSoc fits the requested orders on a common sample", {
  set.seed(16)
  x <- cocoSim(order = 3, type = "Poisson", par = c(1, alpha3), length = 70)
  soc <- suppressWarnings(cocoSoc(x, models = "Poisson", print.progress = FALSE, order = 1:3))
  expect_named(soc$fits, c("PAR1", "PAR2", "PAR3"))
  expect_equal(vapply(soc$fits, function(f) length(f$ts), 1), c(PAR1 = 68, PAR2 = 69, PAR3 = 70))
  expect_equal(nrow(soc$scores_df), 3)
  d <- suppressWarnings(cocoSoc(x, models = "Poisson", print.progress = FALSE))
  expect_named(d$fits, c("PAR1", "PAR2"))
  expect_equal(vapply(d$fits, function(f) length(f$ts), 1), c(PAR1 = 69, PAR2 = 70))
  expect_error(cocoSoc(x, order = 5, print.progress = FALSE), "subset")
})

test_that("fitted order 3 estimates are exactly admissible and usable by the assessment tools", {
  set.seed(16)
  x <- cocoSim(order = 3, type = "Poisson", par = c(1, alpha3), length = 70)
  soc <- suppressWarnings(cocoSoc(x, models = "Poisson", print.progress = FALSE, order = 1:3))
  fits <- c(list(soc$fits$PAR3), list(suppressWarnings(cocoReg("GP", 3, x, cores = 1))))
  for (fit in fits) {
    a <- unname(coef(fit)[seq_len(7) + 1])
    expect_gte(min(ho_rates(a, 3L, TRUE)), -1e-12)   # stricter than the tolerance of coco_ho_check_par()
    expect_true(all(a >= 0) && all(unname(coef(fit)) >= 0) && is.finite(fit$likelihood))
    sim <- cocoSim(order = 3, type = fit$type, par = unname(coef(fit)), length = 20)
    expect_length(sim, 20)
    expect_true(all(is.finite(unlist(cocoScore(fit, max_x = 20)))))
    expect_s3_class(cocoBoot(fit, rep.Bootstrap = 5, numb.lags = 3), "cocoBoot")
    expect_equal(sum(predict(fit)[[1]]$density), 1, tolerance = 1e-6)
  }
})

test_that("the size-biasing moments of the kernel equal the finite sum over r", {
  # reference: mean and variance of R from the pmf of R summed over 0..sum(history)
  # (ho_rmoments_ref), plus the innovation mean lambda / (1 - eta) and variance lambda / (1 - eta)^3
  ref_moments <- function(x, p, lambda, alpha, eta, gp) {
    n <- length(x) - p
    lambda <- rep_len(lambda, n)
    t(vapply(seq_len(n), function(i) {
      m <- ho_rmoments_ref(p, lambda[i] * ho_rates(alpha, p, TRUE), eta, gp, as.integer(x[i:(i + p - 1)]))
      c(m[1] + lambda[i] / (1 - eta), m[2] + lambda[i] / (1 - eta)^3)
    }, numeric(2)))
  }
  alpha2 <- c(0.25, 0.15, 0.1)
  cases <- list(list(2L, alpha2, FALSE, 0), list(2L, alpha2, TRUE, 0.15),
                list(3L, alpha3, FALSE, 0), list(3L, alpha3, TRUE, 0.15))
  set.seed(17)
  for (cs in cases) {
    p <- cs[[1]]; gp <- cs[[3]]; eta <- cs[[4]]
    x <- as.integer(cocoSim(order = p, type = if (gp) "GP" else "Poisson",
                            par = c(2, cs[[2]], if (gp) eta), length = 150))
    # constant rate: one box table for all histories
    res <- ho_assess(p, gp, 2, cs[[2]], eta, x, 0L, 1e-12, TRUE, 1L)
    expect_equal(unname(res[, 6:7]), ref_moments(x, p, 2, cs[[2]], eta, gp), tolerance = 1e-11)
    # covariates: one box table per observation
    lam <- 2 * exp(0.3 * sin(seq_len(length(x) - p)))
    resc <- ho_assess(p, gp, lam, cs[[2]], eta, x, 0L, 1e-12, TRUE, 1L)
    expect_equal(unname(resc[, 6:7]), ref_moments(x, p, lam, cs[[2]], eta, gp), tolerance = 1e-11)
  }
  # orders 1 and 2: cocoResid (same kernel; covariates and the pmf moments of dGP1/dGP2 below)
  for (type in c("Poisson", "GP")) {
    x <- cocoSim(order = 2, type = type, par = c(2, alpha2, if (type == "GP") 0.15), length = 150)
    fit <- suppressWarnings(cocoReg(type, 2, x, cores = 1))
    eta <- if (type == "GP") unname(fit$par[5]) else 0
    res <- ho_assess(2L, type == "GP", fit$par[1], unname(fit$par[2:4]), eta, as.integer(x), 0L, 1e-12, TRUE, 1L)
    r <- cocoResid(fit)
    expect_equal(unname(res[, 6]), unname(r$fitted), tolerance = 1e-8)
    expect_equal(unname(res[, 7]), unname(r$cond.var), tolerance = 1e-8)
    m <- ho_rmoments_ref(2L, fit$par[1] * ho_rates(unname(fit$par[2:4]), 2L, TRUE), eta, type == "GP",
                         as.integer(x[1:2]))
    expect_equal(unname(r$cond.var[1]), m[2] + fit$par[1] / (1 - eta)^3, tolerance = 1e-10, ignore_attr = TRUE)
  }
})

# mean and variance of the transition pmf, summed to mass 1 - 1e-12
pmf_moments <- function(dens) {
  x <- 0:(length(dens) - 1)
  m <- sum(x * dens)
  c(m, sum((x - m)^2 * dens))
}
pmf_dens <- function(order, par, y, z) {   # par with eta (0 for Poisson)
  d <- vapply(0:150, function(k) if (order == 1) coconots:::dGP1(k, y, par) else coconots:::dGP2(k, y, z, par), 1)
  stopifnot(sum(d) > 1 - 1e-12)
  d
}

test_that("cocoResid order-1 moments equal those of the transition pmf (also GP with eta > 0)", {
  for (cs in list(c(1, 0.5, 0.3), c(2, 0.3, 0.1), c(1, 0.4, 0))) {
    x <- c(3L, 30L, 0L, 7L, 1L, 12L)
    fit <- list(ts = x, par = cs, type = if (cs[3] > 0) "GP" else "Poisson", order = 1, cov = NULL,
                likelihood = 0, link_function = "log")
    if (fit$type == "Poisson") fit$par <- cs[1:2]  # Poisson fit has no eta
    class(fit) <- "coco"
    r <- cocoResid(fit)
    for (i in seq_along(x[-6])) {
      m <- pmf_moments(pmf_dens(1, cs, x[i], NULL))  # cs has eta = 0 for Poisson
      expect_equal(unname(r$fitted[i]), m[1], tolerance = 1e-8)
      expect_equal(unname(r$cond.var[i]), m[2], tolerance = 1e-8)
    }
  }
  # lambda = 1, alpha = 0.5, eta = 0.3, y = 30: 92.17 (thinning formula: 10.42)
  fit <- list(ts = c(30L, 5L), par = c(1, 0.5, 0.3), type = "GP", order = 1, cov = NULL,
              likelihood = 0, link_function = "log")
  class(fit) <- "coco"
  expect_equal(unname(cocoResid(fit)$cond.var), 92.165, tolerance = 1e-5)
  # Poisson order 1: closed form
  fitp <- list(ts = c(4L, 2L, 7L, 0L, 3L), par = c(1.3, 0.4), type = "Poisson", order = 1, cov = NULL,
               likelihood = 0, link_function = "log")
  class(fitp) <- "coco"
  r <- cocoResid(fitp)
  expect_equal(unname(r$cond.var), 0.4 * 0.6 * fitp$ts[1:4] + 1.3, tolerance = 1e-12)
  expect_equal(unname(r$fitted), 0.4 * fitp$ts[1:4] + 1.3, tolerance = 1e-12)
})

test_that("cocoResid order-2 moments equal those of the transition pmf", {
  for (gp in c(FALSE, TRUE)) {
    par <- c(1, 0.25, 0.15, 0.1, if (gp) 0.3)
    pf <- c(par, if (!gp) 0)
    x <- c(2L, 9L, 25L, 4L, 0L)
    fit <- list(ts = x, par = par, type = if (gp) "GP" else "Poisson", order = 2, cov = NULL,
                likelihood = 0, link_function = "log")
    class(fit) <- "coco"
    r <- cocoResid(fit)
    for (i in 1:3) {
      m <- pmf_moments(pmf_dens(2, pf, x[i + 1], x[i]))
      expect_equal(unname(r$fitted[i]), m[1], tolerance = 1e-8)
      expect_equal(unname(r$cond.var[i]), m[2], tolerance = 1e-8)
    }
  }
})

test_that("cocoResid with covariates equals the moments of the per-time-point pmf", {
  n <- 8
  xreg <- matrix(sin(1:n), ncol = 1)
  for (p in 1:2) for (gp in c(FALSE, TRUE)) {
    alpha <- if (p == 1) 0.5 else c(0.25, 0.15, 0.1)
    par <- c(alpha, if (gp) 0.3, 0.2)
    x <- c(3L, 12L, 0L, 5L, 20L, 2L, 1L, 6L)
    fit <- list(ts = x, par = par, type = if (gp) "GP" else "Poisson", order = p, cov = xreg,
                likelihood = 0, link_function = "log")
    class(fit) <- "coco"
    r <- cocoResid(fit)
    for (i in (p + 1):n) {
      lam <- exp(0.2 * xreg[i, 1])
      pp <- c(lam, alpha, if (gp) 0.3 else 0)
      m <- pmf_moments(pmf_dens(p, pp, x[i - 1], if (p == 2) x[i - 2]))
      expect_equal(unname(r$fitted[i - p]), m[1], tolerance = 1e-8)
      expect_equal(unname(r$cond.var[i - p]), m[2], tolerance = 1e-8)
    }
  }
})

test_that("the moments use per-history boxes when the shared box is too large", {
  chk <- function(x, p, alpha, lambda) {
    res <- ho_assess(p, FALSE, lambda, alpha, 0, x, 0L, 1e-12, TRUE, 1L)
    ref <- t(vapply(seq_len(length(x) - p), function(i) {
      m <- ho_rmoments_ref(p, lambda * ho_rates(alpha, p, TRUE), 0, FALSE, x[i:(i + p - 1)])
      c(m[1] + lambda, m[2] + lambda)
    }, numeric(2)))
    expect_equal(unname(res[, 6:7]), ref, tolerance = 1e-8)
  }
  # order 4: shared box over 2^24 cells, each history alone small (per-history boxes)
  chk(as.integer(c(170, 0, 0, 0, 170, 0, 0, 0, 1, 2)), 4L, alpha4, 5)
})

# a fit object without refitting (the assessment functions read par, ts, type, order, cov, link_function)
ho_fake_fit <- function(type, p, par, ts, cov = NULL, link = "log")
  structure(list(par = par, ts = ts, type = type, order = p, cov = cov, link_function = link,
                 likelihood = 0), class = "coco")

test_that("cocoPit stores the number of bins plus one for every order", {
  set.seed(21)
  x1 <- cocoSim(order = 1, type = "Poisson", par = c(1, 0.4), length = 80)
  x3 <- cocoSim(order = 3, type = "Poisson", par = c(1, alpha3), length = 80)
  p1 <- cocoPit(ho_fake_fit("Poisson", 1, c(1, 0.4), x1), J = 5)
  p3 <- cocoPit(ho_fake_fit("Poisson", 3, c(1, alpha3), x3), J = 5)
  expect_equal(p3$J, p1$J)
  expect_equal(p3$J, 6)
  expect_equal(summary(p3)$n_bins, summary(p1)$n_bins)
  expect_equal(summary(p3)$n_bins, 5)
  expect_output(print(p3), "Number of bins: 5")
})

test_that("cocoSoc checks the argument order", {
  x <- cocoSim(order = 1, type = "Poisson", par = c(1, 0.4), length = 30)
  for (o in list(integer(0), 1.5, 0, 5, NA, c(1, 1), c(1, NA), "1"))
    expect_error(cocoSoc(x, order = o, print.progress = FALSE), "Option 'order'")
})

test_that("at the truncation cap the scores equal the direct computation on 0..170", {
  x <- rep(100L, 4)
  expect_warning(res <- ho_assess(1L, TRUE, 20, 0.5, 0.9, x, 0L, 1e-10, FALSE, 1L), "less than 1 -")
  expect_equal(unname(res[, 1:5]), unname(ho_direct(x, 1, 20, 0.5, 0.9, TRUE, xmax = 170)[, 1:5]),
               tolerance = 1e-10)
  fit <- ho_fake_fit("GP", 3, c(1, alpha3, 0.9), rep(c(20L, 22L, 19L), 3))
  expect_warning(s <- cocoScore(fit, max_x = 10), "less than 1 -")
  d <- ho_direct(fit$ts, 3, 1, alpha3, 0.9, TRUE, xmax = 170)
  expect_equal(c(s$log.score, s$quad.score, s$rps.score),
               c(mean(-log(d[, 1])), mean(-2 * d[, 1] + d[, 2]), mean(d[, 3])), tolerance = 1e-10)
})

test_that("covariates enter the order-3 pmf, scores and forecasts at their own time points", {
  set.seed(22)
  X <- cbind(1, sin(2 * pi * (1:40) / 15))
  par <- c(alpha3, 0.1, 0.2, 0.4)
  x <- suppressWarnings(cocoSim(order = 3, type = "GP", par = par, length = 40, xreg = X))
  fit <- ho_fake_fit("GP", 3, par, x, cov = X)
  lam <- exp(drop(X %*% par[9:10]))
  dg <- function(t, k) dGP(k, x[(t - 3):(t - 1)], c(lam[t], alpha3, 0.1))
  # one-step forecast with the covariate row of time T + 1
  xc <- c(1, 0.7)
  f <- predict(fit, xcast = xc)[[1]]$density
  expect_equal(f, dGP(seq_along(f) - 1, tail(x, 3), c(exp(sum(xc * par[9:10])), alpha3, 0.1)), tolerance = 1e-10)
  # scores: observation t = 4 is the first one assessed, with the covariate row 4
  s <- cocoScore(fit)
  ld <- vapply(4:40, function(t) dg(t, x[t]), 1)
  expect_equal(s$log.score, mean(-log(ld)), tolerance = 1e-10)
  expect_equal(ho_assess(3L, TRUE, lam[-(1:3)], alpha3, 0.1, as.integer(x), 50L, 1e-10, FALSE, 1L)[1, 1],
               dg(4, x[4]), tolerance = 1e-10)
})

test_that("order-4 GP assessment with small counts, and a GP fit with eta = 0 equals the Poisson fit", {
  set.seed(23)
  x <- cocoSim(order = 4, type = "Poisson", par = c(0.9, alpha4), length = 25)
  fit <- ho_fake_fit("GP", 4, c(0.9, alpha4, 0.15), x)
  s <- cocoScore(fit, max_x = 15)
  d <- ho_direct(x, 4, 0.9, alpha4, 0.15, TRUE, xmax = 60)
  expect_equal(c(s$log.score, s$quad.score, s$rps.score),
               c(mean(-log(d[, 1])), mean(-2 * d[, 1] + d[, 2]), mean(d[, 3])), tolerance = 1e-8)
  expect_equal(sum(cocoPit(fit, J = 4)[["PIT values"]]), 1)
  fp <- ho_fake_fit("Poisson", 4, c(0.9, alpha4), x)
  fg <- ho_fake_fit("GP", 4, c(0.9, alpha4, 0), x)
  expect_equal(unlist(cocoScore(fg, max_x = 15))[1:3], unlist(cocoScore(fp, max_x = 15))[1:3],
               tolerance = 1e-10)
  expect_equal(cocoPit(fg, J = 4)[["PIT values"]], cocoPit(fp, J = 4)[["PIT values"]], tolerance = 1e-10)
})

test_that("moments of a history whose own box is too large stop with a clear error", {
  x <- as.integer(c(70, 70, 70, 70, 3))
  expect_error(ho_assess(4L, FALSE, 1, alpha4, 0, x, 0L, 1e-10, TRUE, 1L), "too large for conditional moments")
})

test_that("cocoResid rejects inadmissible order-1 and order-2 parameter vectors", {
  set.seed(5)
  x2 <- cocoSim(order = 2, type = "Poisson", par = c(1, 0.2, 0.1, 0.1), length = 60)
  fit2 <- suppressWarnings(cocoReg("Poisson", 2, x2))
  bad <- fit2; bad$par[2] <- 1.5
  expect_error(cocoResid(bad), "between or equal to zero and one")
  bad <- fit2; bad$par[3] <- -0.1
  expect_error(cocoResid(bad), "between or equal to zero and one")
  x1 <- cocoSim(order = 1, type = "Poisson", par = c(1, 0.3), length = 60)
  bad <- suppressWarnings(cocoReg("Poisson", 1, x1)); bad$par[2] <- 1.2
  expect_error(cocoResid(bad), "between or equal to zero and one")
  expect_true(all(is.finite(cocoResid(fit2)$cond.var)))
})

test_that("dGP and pGP accept coef() of a Poisson fit (eta omitted) for orders 1 to 4", {
  pars <- list(c(1.1, 0.4), c(1, 0.25, 0.15, 0.1), c(1, alpha3), c(0.9, alpha4))
  for (par in pars) {
    p <- as.integer(round(log2(length(par)))) # 2, 4, 8, 16 values -> order 1, 2, 3, 4
    past <- c(2, 0, 1, 3)[seq_len(p)]
    expect_equal(dGP(0:5, past, par), dGP(0:5, past, c(par, 0)))
    expect_equal(pGP(0:5, past, par), pGP(0:5, past, c(par, 0)))
  }
  set.seed(7)
  for (o in 1:4) {
    fit <- suppressWarnings(cocoReg("Poisson", o, cocoSim(order = o, type = "Poisson",
                                         par = c(1.5, rep(0.03, 2^o - 1)), length = 150)))
    expect_equal(sum(dGP(0:60, tail(fit$ts, o), coef(fit))), 1, tolerance = 1e-8)
  }
  expect_error(dGP(1, c(1, 2), c(1, 0.1, 0.1, 0.1, 0.1, 0.1)), "or 5 values")
})

test_that("assessment with covariates and moments is the same for any number of threads", {
  set.seed(5)
  x <- rpois(150, 3)
  xr <- matrix(rnorm(150), ncol = 1)
  for (o in 2:3) {
    f <- suppressWarnings(cocoReg("Poisson", o, x, xreg = xr, cores = 1))
    ref <- coco_ho_assess(f, moments = TRUE, cores = 1)
    for (k in c(8, 96, 256)) {
      expect_identical(coco_ho_assess(f, moments = TRUE, cores = k), ref)
    }
    expect_true(all(is.finite(cocoResid(f)$pe.resid)))
  }
})

test_that("coco_default_cores honours the CPUs allocated by the batch system", {
  old <- Sys.getenv("SLURM_CPUS_PER_TASK", unset = NA)
  on.exit({
    if (is.na(old)) Sys.unsetenv("SLURM_CPUS_PER_TASK") else Sys.setenv(SLURM_CPUS_PER_TASK = old)
  })
  Sys.setenv(SLURM_CPUS_PER_TASK = "1")
  expect_identical(coco_default_cores(), 1L)
  Sys.setenv(SLURM_CPUS_PER_TASK = "100000")
  expect_true(coco_default_cores() >= 1L)
  Sys.unsetenv("SLURM_CPUS_PER_TASK")
  expect_true(coco_default_cores() >= 1L)
})

test_that("coco_default_cores ignores OMP_NUM_THREADS and OMP_THREAD_LIMIT", {
  vars <- c("SLURM_CPUS_PER_TASK", "NSLOTS", "OMP_NUM_THREADS", "OMP_THREAD_LIMIT")
  old <- Sys.getenv(vars, unset = NA)
  old_nproc <- coco_cache$nproc
  on.exit({
    for (v in vars) if (is.na(old[[v]])) Sys.unsetenv(v) else do.call(Sys.setenv, as.list(old[v]))
    coco_cache$nproc <- old_nproc
  })
  for (v in vars) Sys.unsetenv(v)
  coco_cache$nproc <- NULL
  ref <- coco_default_cores()
  Sys.setenv(OMP_NUM_THREADS = "1", OMP_THREAD_LIMIT = "1")
  coco_cache$nproc <- NULL            # nproc is determined once per session: force a new call
  expect_identical(coco_default_cores(), ref)
  if (Sys.info()[["sysname"]] == "Linux" && nzchar(Sys.which("nproc")) && ref == 1L) {
    skip("a single CPU is available: the OMP variables cannot be distinguished")
  }
})

test_that("cocoBoot works with a single lag", {
  y <- c(6, 3, 5, 7, 4, 6, 2, 5, 8, 4)
  for (legacy in c(FALSE, TRUE)) {
    fit <- suppressWarnings(cocoReg("Poisson", 1, y, cores = 1, legacy = legacy))
    b <- cocoBoot(fit, numb.lags = 1, rep.Bootstrap = 20)
    expect_equal(dim(b$df_plot), c(1, 4))
    expect_equal(dim(b$confidence), c(1, 2))
  }
})

test_that("conditional moments stay finite when the window pmf underflows (alpha sum at 1)", {
  a <- c(0.0228758, 0.9510390, 0.0260849)
  a <- a / sum(a) * (1 - 3e-7)
  fit <- list(par = c(lambda = 0.25, alpha_1 = a[1], alpha_2 = a[2], alpha_12 = a[3], eta = 0),
              ts = c(30L, 31L, 32L, 32L, 33L, 34L, 33L), type = "GP", order = 2, cov = NULL,
              link_function = "log")
  A <- coco_ho_assess(fit, moments = TRUE, cores = 1)
  expect_true(all(is.finite(A)))
  expect_true(all(A[, 7] > 0))
  # exact finite-sum reference for the first history
  th <- 0.25 * ho_rates(a, 2L, TRUE)
  ref <- ho_rmoments_ref(2L, th, 0, TRUE, c(30L, 31L))
  expect_equal(A[1, 6], ref[1] + 0.25, tolerance = 1e-8)
  expect_equal(A[1, 7], ref[2] + 0.25, tolerance = 1e-8)
})

test_that("pmf is nonnegative when rounding makes component rates slightly negative (order 4, alpha sum near 1)", {
  par <- c(0.17391297720721358, 2.9075028297337633e-11, 7.1856243303811896e-19,
           0, 1.6658924516564557e-11, 1.5055798075156459e-10, 1.2536335933339008e-11,
           1.214829527449843e-10, 1.1437485553609095e-17, 1.5419206457539256e-11,
           1.2148295542158093e-10, 1.9782193348101044e-09, 1.8276613726259059e-09,
           1.8916623387583636e-09, 1.9332736692503807e-09, 0.99999999188955391,
           1.8567364322785794e-09)
  expect_lt(min(ho_rates(par[2:16], 4L, TRUE)), 0)   # the rounding in the rates
  d <- dGP(0:12, c(8, 8, 8, 9), par)
  expect_true(all(d >= 0))
  expect_equal(sum(d), 1, tolerance = 1e-3)
})

test_that("order-1 assessment with covariates: threads agree and match the pmf", {
  set.seed(11)
  n <- 40
  lam <- 1 + 0.5 * sin(2 * pi * (1:n) / 20)
  x <- as.integer(rpois(n, 2))
  alpha <- 0.4
  base <- ho_assess(1L, FALSE, lam[-1], alpha, 0, x, 0L, 1e-12, TRUE, 1L)
  for (cores in c(2L, 7L)) {
    expect_identical(ho_assess(1L, FALSE, lam[-1], alpha, 0, x, 0L, 1e-12, TRUE, cores), base)
  }
  rates <- ho_rates(alpha, 1L, TRUE)
  d <- ho_density(1L, lam[3] * rates, 0, FALSE, x[2], 170L)
  expect_equal(base[2, 1], d[x[3] + 1], tolerance = 1e-10)
})
