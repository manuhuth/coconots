# Generic simulator (cocoSim(legacy = FALSE), cocoBoot, k-step forecast) at orders 1 and 2

gs_par <- function(order, type, cov = FALSE) {
  a <- if (order == 1) 0.4 else c(0.3, 0.1, 0.2)
  eta <- if (type == "GP") 0.25 else NULL
  if (cov) c(a, eta, log(1.2)) else c((1 - sum(a)) * 3, a, eta)
}
gs_x <- function(n) matrix(1 + 0.2 * sin(seq_len(n) / 3), ncol = 1)

test_that("the generic kernels draw the same series as the dedicated kernels on the same random numbers", {
  set.seed(1)
  Tn <- 300
  for (gp in c(FALSE, TRUE)) {
    eta <- if (gp) 0.25 else 0
    I <- matrix(if (gp) rgenpois(Tn, 1, eta) else rpois(Tn, 1), 1)
    U <- matrix(runif(Tn), 1)
    # order 1
    d1 <- coconots:::simGP1(1, 0.4, eta, Tn, 1L, 1L, c(3L, rep(NA_integer_, Tn - 1)), U[1, ], I[1, ])
    g1 <- coconots:::simHOmulti(1L, gp, 1, 0.4, eta, Tn, 1L, matrix(c(3L, rep(NA_integer_, Tn - 1)), 1), U, I)
    expect_identical(as.integer(g1[1, ]), as.integer(d1))
    # order 2
    D2 <- c(3L, 2L, rep(NA_integer_, Tn - 2))
    d2 <- coconots:::simGP2(1, 0.3, 0.1, 0.2, eta, Tn, 2L, 1L, 2L, D2, U[1, ], I[1, ])
    g2 <- coconots:::simHOmulti(2L, gp, 1, c(0.3, 0.1, 0.2), eta, Tn, 2L, matrix(D2, 1), U, I)
    expect_identical(as.integer(g2[1, ]), as.integer(d2))
    # covariates: order 2 uses uniform t - N - 1 in both; the dedicated order-1 kernel uses
    # uniform t - 1, the generic kernel uniform t - N - 1
    X <- gs_x(Tn)
    Ic <- I[, seq_len(Tn - 2), drop = FALSE]; Uc <- U[, seq_len(Tn - 2), drop = FALSE]
    d2c <- coconots:::simGP2cov(0.3, 0.1, 0.2, eta, 0.2, Tn, 2L, 1L, 2L, D2, X[3:Tn, , drop = FALSE],
                                Uc[1, ], Ic[1, ], "log")
    g2c <- coconots:::simHOcovmulti(2L, gp, c(0.3, 0.1, 0.2), eta, 0.2, Tn, 2L, matrix(D2, 1),
                                    X[3:Tn, , drop = FALSE], Uc, Ic, "log")
    expect_identical(as.integer(g2c[1, ]), as.integer(d2c))
    D1 <- c(3L, rep(NA_integer_, Tn - 1))
    Ic <- I[, seq_len(Tn - 1), drop = FALSE]; Uc <- U[, seq_len(Tn - 1), drop = FALSE]
    d1c <- coconots:::simGP1cov(0.4, eta, 0.2, Tn, 1L, 1L, D1, X[2:Tn, , drop = FALSE],
                                c(0.5, Uc[1, ]), Ic[1, ], "log")
    g1c <- coconots:::simHOcovmulti(1L, gp, 0.4, eta, 0.2, Tn, 1L, matrix(D1, 1),
                                    X[2:Tn, , drop = FALSE], Uc, Ic, "log")
    expect_identical(as.integer(g1c[1, ]), as.integer(d1c))
  }
})

test_that("cocoSim(legacy = TRUE) is the dedicated simulator with burn-in 200", {
  for (order in 1:2) for (type in c("Poisson", "GP")) {
    par <- gs_par(order, type)
    set.seed(3)
    x <- cocoSim(type, order, par, 80, legacy = TRUE)
    set.seed(3)
    ref <- coconots:::cocoSim_base(type, order, par, 280, c(1, 2))$data[201:280]
    expect_identical(x, ref)
  }
})

test_that("cocoSim at orders 1 and 2 uses the generic simulator by default and is reproducible", {
  for (order in 1:2) for (type in c("Poisson", "GP")) for (cov in c(FALSE, TRUE)) {
    par <- gs_par(order, type, cov)
    xr <- if (cov) gs_x(60)
    init <- if (cov) rep(3, order)
    run <- function() {
      set.seed(4)
      cocoSim(type, order, par, 50, xreg = xr, init = init)
    }
    x <- run()
    expect_identical(x, run())
    expect_length(x, 50)
    set.seed(4)
    ref <- coconots:::cocoSim_ho(type, order, par, 50, xr, init, "log")
    expect_identical(x, ref)
  }
  # covariates without init: warning, as before
  expect_warning(cocoSim("Poisson", 2, gs_par(2, "Poisson", TRUE), 20, xreg = gs_x(20)), "burn-in")
})

test_that("init is used as the start (its last `order` values) by the generic simulator at orders 1 and 2", {
  par1 <- gs_par(1, "GP")
  set.seed(8); a <- cocoSim("GP", 1, par1, 30, init = c(9, 9, 3))
  set.seed(8); b <- cocoSim("GP", 1, par1, 30, init = 3)
  expect_identical(a, b)
  par2 <- gs_par(2, "Poisson")
  set.seed(8); a <- cocoSim("Poisson", 2, par2, 30, init = c(9, 4, 2))
  set.seed(8); b <- cocoSim("Poisson", 2, par2, 30, init = c(4, 2))
  expect_identical(a, b)
  # fewer than `order` values in init
  expect_error(cocoSim("Poisson", 2, par2, 30, init = 3), "at least 2")
})

test_that("the generic simulator has the distribution of the dedicated simulator at orders 1 and 2", {
  set.seed(21)
  R <- 3000; n <- 30
  for (order in 1:2) for (type in c("Poisson", "GP")) for (cov in c(FALSE, TRUE)) {
    par <- gs_par(order, type, cov)
    xr <- if (cov) gs_x(n + order)[seq_len(n + order), , drop = FALSE]
    init <- rep(3, order)
    if (cov) {
      g <- coconots:::cocoSim_ho(type, order, par, n, xr, init, "log", nrep = R)
      d <- t(vapply(seq_len(R), function(i)
        coconots:::cocoSim_cov(type, order, par, n + order, xr, c(1, 2), init, "log")$data, numeric(n)))
    } else {
      g <- coconots:::cocoSim_ho(type, order, par, n, nrep = R)
      d <- t(vapply(seq_len(R), function(i)
        coconots:::cocoSim_base(type, order, par, n + 200, c(1, 2))$data[201:(200 + n)], numeric(n)))
    }
    z <- function(u, v) (mean(u) - mean(v)) / sqrt(var(as.vector(u)) / length(u) + var(as.vector(v)) / length(v))
    info <- paste(type, order, cov)
    # per-path means are independent across paths: compare their distribution
    expect_lt(abs(z(rowMeans(g), rowMeans(d))), 4, label = paste("mean", info))
    expect_lt(abs(z(apply(g, 1, var), apply(d, 1, var))), 4, label = paste("variance", info))
    ac1 <- function(m) apply(m, 1, function(x) cor(x[-1], x[-n]))
    expect_lt(abs(z(ac1(g), ac1(d))), 4, label = paste("acf1", info))
    # last column: chi-square comparison of the two empirical distributions
    tg <- tabulate(pmin(g[, n], 12) + 1, 13); td <- tabulate(pmin(d[, n], 12) + 1, 13)
    keep <- tg + td >= 10
    chi <- sum((tg[keep] - td[keep])^2 / (tg[keep] + td[keep]))
    expect_gt(pchisq(chi, sum(keep) - 1, lower.tail = FALSE), 1e-4, label = paste("chisq", info))
  }
})

test_that("nrep gives independent paths at orders 1 and 2 and nrep = 1 the single-path stream", {
  for (order in 1:2) {
    par <- gs_par(order, "GP")
    set.seed(2); m <- coconots:::cocoSim_ho("GP", order, par, 25, nrep = 7)
    expect_equal(dim(m), c(7, 25))
    set.seed(2); m1 <- coconots:::cocoSim_ho("GP", order, par, 25, nrep = 1)
    set.seed(2); v <- coconots:::cocoSim_ho("GP", order, par, 25)
    expect_identical(as.numeric(m1), as.numeric(v))
    expect_false(any(duplicated(apply(m, 1, paste, collapse = ","))))
  }
})

test_that("the vectorised bootstrap ACF equals stats::acf", {
  set.seed(5)
  y <- matrix(rpois(7 * 60, 3), 7, 60)
  ref <- vapply(1:7, function(b) stats::acf(y[b, ], lag.max = 6, plot = FALSE)$acf[-1, 1, 1], numeric(6))
  expect_equal(coconots:::coco_acf_rows(y, 6), ref, tolerance = 1e-12)
})

test_that("cocoBoot and the k-step forecast use the generic simulator for non-legacy fits only", {
  set.seed(9)
  y <- cocoSim("GP", 2, gs_par(2, "GP"), 200)
  g <- cocoReg("GP", 2, y)
  gl <- g; gl$legacy <- TRUE
  set.seed(1); b1 <- cocoBoot(g, numb.lags = 4, rep.Bootstrap = 40)
  set.seed(1); ref <- coconots:::coco_ho_boot_acf(g, 4, 40)
  expect_equal(unname(as.matrix(b1$confidence)),
               unname(matrixStats::rowQuantiles(ref, probs = c(0.025, 0.975))), tolerance = 1e-8)
  set.seed(1); b2 <- cocoBoot(gl, numb.lags = 4, rep.Bootstrap = 40)
  expect_false(isTRUE(all.equal(b1$confidence, b2$confidence)))
  set.seed(2)
  k <- coconots:::cocoForecastKStepsRCPP(g, 3, 20)
  set.seed(2)
  paths <- coconots:::cocoSim_ho("GP", 2, g$par, 3, init = utils::tail(g$ts, 2), nrep = 20)
  ft <- as.data.frame(table(paths[, 3]) / 20)
  expect_equal(k[[3]]$frequency, ft$Freq, tolerance = 1e-12)
})
