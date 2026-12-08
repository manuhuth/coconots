a3 <- c(.3, .05, .05, .05, .02, .02, .02)
a4 <- c(a3, .02, .02, .02, .02, .01, .01, .01, .01)

test_that("cocoSim for orders 3 and 4 returns the values of the single-path implementation", {
  # first values computed with the single-path simulator before the multi-path change
  fix <- list(
    p3 = c(4, 7, 3, 4, 3, 2, 4, 4, 3, 2, 4, 4), g3 = c(5, 8, 3, 5, 3, 2, 4, 5, 3, 3, 5, 5),
    p4 = c(5, 6, 3, 5, 4, 3, 5, 6, 2, 2, 1, 4), g4 = c(7, 7, 3, 6, 4, 4, 7, 9, 3, 2, 1, 6))
  for (nm in names(fix)) {
    p <- as.integer(substr(nm, 2, 2)); gp <- substr(nm, 1, 1) == "g"
    a <- if (p == 3) a3 else a4
    set.seed(5)
    y <- cocoSim(if (gp) "GP" else "Poisson", p, c(4 * (1 - sum(a)), a, if (gp) 0.2), 300)
    expect_equal(as.numeric(y[1:12]), fix[[nm]])
  }
  set.seed(1); x <- matrix(rnorm(300), 300)
  set.seed(6)
  y <- suppressWarnings(cocoSim("GP", 3, c(a3, 0.2, 0.7), 100, xreg = x[1:100, , drop = FALSE],
                                init = c(3, 4, 2, 3, 4, 5)))
  expect_equal(as.numeric(y[1:12]), c(3, 6, 3, 4, 4, 6, 10, 10, 3, 3, 8, 6))
})

test_that("the multi-path simulators equal repeated single-path simulation on the same uniforms", {
  set.seed(3)
  n <- 5; Tn <- 40
  for (gp in c(FALSE, TRUE)) {
    eta <- if (gp) 0.2 else 0
    U <- matrix(runif(n * Tn), n, Tn)
    I <- matrix(rpois(n * Tn, 1), n, Tn)
    D <- cbind(matrix(rpois(n * 3, 3), n, 3), matrix(NA_real_, n, Tn - 3))
    multi <- simHOmulti(3, gp, 2, a3, eta, Tn, 3L, D, U, I)
    for (b in seq_len(n)) {
      one <- simHO(3L, gp, 2, a3, eta, Tn, 3L, D[b, ], U[b, ], I[b, ])
      expect_identical(multi[b, ], one)
    }
    X <- matrix(1 + 0.3 * sin(1:Tn / 5))
    Uc <- U[, 1:(Tn - 3)]; Ic <- I[, 1:(Tn - 3)]
    multi <- simHOcovmulti(3, gp, a3, eta, 0.5, Tn, 3L, D, X[4:Tn, , drop = FALSE], Uc, Ic, "log")
    for (b in seq_len(n)) {
      one <- simHOcov(3L, gp, a3, eta, 0.5, Tn, 3L, D[b, ], X[4:Tn, , drop = FALSE], Uc[b, ], Ic[b, ], "log")
      expect_identical(multi[b, ], one)
    }
  }
})

test_that("covariate multi-path simulation (per-t box plus per-history tables) equals single paths at orders 3 and 4", {
  set.seed(11)
  n <- 150; Tn <- 30
  X <- matrix(1 + 0.4 * sin(1:Tn / 3))
  for (p in 3:4) for (gp in c(FALSE, TRUE)) {
    a <- if (p == 3) a3 else a4
    eta <- if (gp) 0.2 else 0
    U <- matrix(runif(n * Tn), n, Tn); I <- matrix(rpois(n * Tn, 1), n, Tn)
    D <- cbind(matrix(rpois(n * p, 4), n, p), matrix(NA_real_, n, Tn - p))
    D[1, 1:p] <- 14L   # outliers outside the box of the quantile
    multi <- simHOcovmulti(p, gp, a, eta, 0.8, Tn, p, D, X[(p + 1):Tn, , drop = FALSE],
                           U[, 1:(Tn - p)], I[, 1:(Tn - p)], "log")
    for (b in c(1, 2, 50, n)) {
      one <- simHOcov(p, gp, a, eta, 0.8, Tn, p, D[b, ], X[(p + 1):Tn, , drop = FALSE],
                      U[b, 1:(Tn - p)], I[b, 1:(Tn - p)], "log")
      expect_identical(multi[b, ], one)
    }
  }
})

test_that("the bootstrap with covariates is reproducible", {
  x <- matrix(1 + 0.3 * sin(1:60 / 4))
  par <- c(a3, 0.2, 0.9)
  set.seed(2); ts <- suppressWarnings(cocoSim_ho("GP", 3, par, 60, x, c(3, 3, 3), "log"))
  fit <- list(par = par, ts = ts, type = "GP", order = 3, cov = x, link_function = "log")
  set.seed(4); r1 <- coconots:::coco_ho_boot_acf(fit, 5, 30)
  set.seed(4); r2 <- coconots:::coco_ho_boot_acf(fit, 5, 30)
  expect_identical(r1, r2)
  expect_equal(dim(r1), c(5L, 30L))
})

test_that("multi-path simulation is reproducible and nrep = 1 uses the single-path stream", {
  par <- c(2.5, a3, 0.2)
  set.seed(2); a <- cocoSim_ho("GP", 3, par, 50, nrep = 7)
  set.seed(2); b <- cocoSim_ho("GP", 3, par, 50, nrep = 7)
  expect_identical(a, b)
  expect_equal(dim(a), c(7L, 50L))
  set.seed(2); s <- cocoSim_ho("GP", 3, par, 50)
  set.seed(2); m <- cocoSim_ho("GP", 3, par, 50, nrep = 1)
  expect_identical(s, m[1, ])
  fit <- list(par = par, ts = a[1, ], type = "GP", order = 3, cov = NULL, link_function = "log")
  set.seed(4); r1 <- coconots:::coco_ho_boot_acf(fit, 5, 20)
  set.seed(4); r2 <- coconots:::coco_ho_boot_acf(fit, 5, 20)
  expect_identical(r1, r2)
  expect_equal(dim(r1), c(5L, 20L))
})

test_that("the first forecast step of the k-step simulation matches the analytical one-step pmf", {
  par <- c(1.5, a3, 0.2)
  set.seed(8)
  ts <- cocoSim_ho("GP", 3, par, 100)
  fit <- list(par = par, ts = ts, type = "GP", order = 3, cov = NULL, link_function = "log")
  ns <- 20000
  set.seed(9)
  f <- coconots:::cocoForecastKStepsRCPP(fit, 3, ns)
  d <- f[[1]]
  h <- utils::tail(ts, 3)
  th <- 1.5 * ho_rates(a3, 3, TRUE)
  pm <- ho_density(3L, th, 0.2, TRUE, as.integer(h), 30L)
  est <- numeric(31); est[d$value + 1] <- d$frequency
  expect_lt(max(abs(est - pm) / sqrt(pmax(pm, 1e-4) * (1 - pm) / ns + 1e-12)), 5)
})

test_that("one-path covariate simulation (closed form at order 1, kept layouts) equals the multi-path tables", {
  set.seed(11)
  n <- 400
  x <- cbind(1, sin(2 * pi * (1:n) / 30))
  for (cfg in list(list(1, FALSE, 0.5, 0), list(1, TRUE, 0.5, 0.25), list(2, TRUE, c(0.3, 0.2, 0.1), 0.2),
                   list(3, FALSE, rep(0.05, 7), 0))) {
    p <- cfg[[1]]; gp <- cfg[[2]]
    U <- matrix(stats::runif(2 * n), 2, n)
    I <- matrix(stats::rpois(2 * n, 1), 2, n)
    D <- matrix(c(2L, 1L, 3L)[seq_len(p)], 2, p, byrow = TRUE)
    D <- cbind(D, matrix(NA_integer_, 2, n - p))
    m <- simHOcovmulti(p, gp, cfg[[3]], cfg[[4]], c(0.2, 0.3), n, p, D, x, U, I, "log")
    one <- simHOcovmulti(p, gp, cfg[[3]], cfg[[4]], c(0.2, 0.3), n, p, D[1, , drop = FALSE], x,
                         U[1, , drop = FALSE], I[1, , drop = FALSE], "log")
    expect_identical(one[1, ], m[1, ])
  }
})

test_that("early-stopped one-path draws with several column blocks equal the full multi-path tables", {
  set.seed(21)
  Tn <- 300
  x <- cbind(1, sin(2 * pi * (1:Tn) / 30))
  for (cfg in list(list(2, TRUE, c(0.25, 0.15, 0.1), 0.3, Tn), list(2, FALSE, c(0.3, 0.1, 0.2), 0, Tn),
                   list(3, TRUE, rep(0.05, 7), 0.2, 60))) {
    p <- cfg[[1]]; n <- cfg[[5]]
    beta <- c(log(4), 0.3)   # counts around 10 to 20: more than one block of columns
    U <- matrix(stats::runif(2 * n), 2, n)
    I <- matrix(stats::rpois(2 * n, 6), 2, n)
    D <- cbind(matrix(rep(12L, p), 2, p, byrow = TRUE), matrix(NA_integer_, 2, n - p))
    m <- simHOcovmulti(p, cfg[[2]], cfg[[3]], cfg[[4]], beta, n, p, D, x[seq_len(n), ], U, I, "log")
    one <- simHOcovmulti(p, cfg[[2]], cfg[[3]], cfg[[4]], beta, n, p, D[1, , drop = FALSE], x[seq_len(n), ],
                         U[1, , drop = FALSE], I[1, , drop = FALSE], "log")
    expect_gt(mean(m[1, ]), 8)
    expect_identical(one[1, ], m[1, ])
  }
})

test_that("the direct evaluation of the law of R for order 2 equals the tables", {
  worst <- 0
  for (eta in c(0, 0.2, 0.6, 0.9)) for (mean in c(2, 15, 60)) {
    for (a in list(c(.3, .2, .1), c(.45, .45, .05), c(.2, .2, .59), c(0, 0, 0), c(.5, 0, 0), c(0, .5, 0), c(0, 0, .5))) {
      th <- mean * (1 - eta) * (1 - sum(a)) * ho_rates(a, 2, TRUE)
      th[5] <- 0
      th <- pmax(th, 0)
      for (h in list(c(0, 0), c(1, 0), c(0, 3), c(2, 2), round(c(mean, mean)), round(c(mean / 2, mean * 1.5)))) {
        h <- as.integer(h)
        g1 <- ho_g2(th, eta, eta > 0, h, TRUE); g0 <- ho_g2(th, eta, eta > 0, h, FALSE)
        expect_equal(sum(g1), 1, tolerance = 1e-12)
        worst <- max(worst, max(abs(cumsum(g1) - cumsum(g0))))
      }
    }
  }
  expect_lt(worst, 1e-13)
})

test_that("one-path covariate draws of order 2 are the same by the direct sums and by the tables", {
  on.exit(ho_set_direct_mode(0L))
  set.seed(8); n <- 400
  x <- matrix(1 + 0.1 * rnorm(n), ncol = 1)
  for (pr in list(list(c(.3, .2, .1), .2, 4.8), list(c(.3, .2, .1), 0, 4.8), list(c(0, 0, 0), .2, 9), list(c(.5, 0, 0), .4, 3),
                  list(c(0, 0, .5), 0, 3), list(c(.2, .2, .59), .3, .3))) {
    a <- pr[[1]]; eta <- pr[[2]]
    par <- c(a, if (eta > 0) eta, log(pr[[3]]))
    ty <- if (eta > 0) "GP" else "Poisson"
    out <- lapply(0:2, function(m) {
      ho_set_direct_mode(as.integer(m)); set.seed(9)
      suppressWarnings(cocoSim(ty, 2, par, n, xreg = x, init = c(5, 5)))
    })
    expect_identical(out[[2]], out[[3]])
    expect_identical(out[[1]], out[[3]])
  }
})
