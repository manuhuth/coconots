# Orders 3 and 4 (general window models, src/higher_order.cpp); RCPP backend only.
# Thread counts above 2 (not allowed on CRAN) are tested only when NOT_CRAN is set.

# natural parameters of the order-p model -> component rates by mask
ho_theta <- function(lambda, alpha, p) lambda * ho_rates(alpha, p, TRUE)

# brute force: joint pmf of the window by convolving the components one by one
# on the box {0..M}^(p+1); mask bit j-1 <-> element j
ho_brute_joint <- function(theta, eta, p, M, gp) {
  d <- p + 1
  dims <- rep(M + 1, d)
  P <- array(0, dims)
  P[matrix(1, 1, d)] <- 1
  coords <- as.matrix(expand.grid(rep(list(0:M), d)))
  for (m in seq_len(2^d - 1)) {
    S <- which(bitwAnd(m, bitwShiftL(1L, 0:(d - 1))) > 0)
    f <- if (theta[m + 1] == 0) c(1, rep(0, M)) else if (gp) {
      k <- 0:M
      theta[m + 1] * (theta[m + 1] + eta * k)^(k - 1) * exp(-theta[m + 1] - eta * k) /
        factorial(k)
    } else stats::dpois(0:M, theta[m + 1])
    Pn <- array(0, dims)
    for (i in seq_len(nrow(coords))) {
      x <- coords[i, ]
      kmax <- min(x[S])
      tot <- 0
      for (k in 0:kmax) {
        y <- x
        y[S] <- y[S] - k
        tot <- tot + f[k + 1] * P[matrix(y + 1, 1)]
      }
      Pn[matrix(x + 1, 1)] <- tot
    }
    P <- Pn
  }
  P
}

test_that("generic kernel at p = 1 reproduces the order-1 likelihood", {
  set.seed(1)
  par <- c(0.8, 0.4, 0.2)
  x <- cocoSim(order = 1, type = "GP", par = par, length = 150)
  pr <- ho_new(as.integer(x), 1L)
  a <- ho_eval(pr, par, TRUE, TRUE, NULL, "log", "hessian", 1L)
  b <- likelihoodGP1(par[1], par[2], par[3], length(x), 1L, as.integer(x))
  expect_equal(a$value, b, tolerance = 1e-10)
  # Poisson, covariates
  X <- cbind(1, sin(seq_along(x) / 8))
  a <- ho_eval(ho_new(as.integer(x), 1L), c(0.4, 0.1, 0.2), TRUE, FALSE, X, "log", "none", 1L)$value
  b <- likelihoodGP1cov(0.4, 0, c(0.1, 0.2), length(x), 1L, as.integer(x), X, "log")
  expect_equal(a, b, tolerance = 1e-10)
  # fit and simulation at p = 1 agree with the dedicated implementation
  y <- cocoSim_ho("GP", 1L, par, 300)
  expect_length(y, 300)
  f1 <- cocoReg_ho("GP", 1L, y)
  f0 <- cocoReg("GP", 1, y)
  expect_equal(f1$likelihood, f0$likelihood, tolerance = 1e-6)
})

test_that("generic kernel at p = 2 reproduces the order-2 likelihood", {
  set.seed(1)
  par <- c(0.8, 0.25, 0.15, 0.2, 0.2)
  x <- cocoSim(order = 2, type = "GP", par = par, length = 150)
  pr <- ho_new(as.integer(x), 2L)
  a <- ho_eval(pr, par, TRUE, TRUE, NULL, "log", "adjoint", 1L)
  b <- likelihoodGP2(par[1], par[2], par[3], par[4], par[5], length(x), 1L, 2L, as.integer(x))
  expect_equal(a$value, b, tolerance = 1e-10)
  # Poisson, covariates
  X <- cbind(1, sin(seq_along(x) / 8))
  parc <- c(0.25, 0.15, 0.2, 0.1, 0.2)
  prc <- ho_new(as.integer(x), 2L)
  a <- ho_eval(prc, parc, TRUE, FALSE, X, "log", "none", 1L)$value
  b <- likelihoodGP2cov(0.25, 0.15, 0.2, 0, c(0.1, 0.2), length(x), 1L, 2L, as.integer(x), X, "log")
  expect_equal(a, b, tolerance = 1e-10)
})

test_that("order-3 and order-4 transition densities equal brute-force enumeration", {
  for (p in 3:4) {
    nU <- 2^p - 1
    alpha <- rep(0.03, nU)
    alpha[1:p] <- c(0.15, 0.12, 0.1, 0.08)[1:p]
    for (gp in c(FALSE, TRUE)) {
      eta <- if (gp) 0.2 else 0
      theta <- ho_theta(0.7, alpha, p)
      expect_true(all(theta >= 0))
      M <- if (p == 3) 3 else 2
      P <- ho_brute_joint(theta, eta, p, M, gp)
      for (hist in list(rep(0L, p), rep(1L, p), as.integer(c(2, 0, 1, 1)[1:p]))) {
        d <- ho_density(p, theta, eta, gp, hist, M)
        full <- vapply(0:M, function(x) P[matrix(c(hist, x) + 1, 1)], 0)
        # q(x | hist) is proportional to the brute-force joint P_{p+1}(hist, x)
        expect_equal(d / d[1], full / full[1], tolerance = 1e-10)
      }
      # the conditional pmf sums to one (tail beyond the box is negligible)
      hist <- rep(1L, p)
      expect_equal(sum(ho_density(p, theta, eta, gp, hist, 60)), 1, tolerance = 1e-8)
    }
  }
})

test_that("closure evaluation equals the full lower-set evaluation (stored results)", {
  # value, gradient and Hessian computed by the version that filled the whole
  # lower set of the windows (random series, orders 2-4, Poisson/GP, with/without
  # covariates); the dependency closure must reproduce them
  ref <- readRDS(test_path("fixtures", "ho_lowerset.rds"))
  for (nm in names(ref)) {
    r <- ref[[nm]]
    p <- as.integer(strsplit(nm, " ")[[1]][1])
    gp <- strsplit(nm, " ")[[1]][2] == "TRUE"
    pr <- ho_new(as.integer(r$x), p)
    for (cores in c(1L, 2L, if (isTRUE(as.logical(Sys.getenv("NOT_CRAN")))) 3L)) {
      h <- ho_eval(pr, r$q, TRUE, gp, r$X, "log", "hessian", cores)
      expect_equal(h$value, r$h$value, tolerance = 1e-12)
      expect_equal(h$gradient, r$h$gradient, tolerance = 1e-11)
      expect_equal(h$hessian, r$h$hessian, tolerance = 1e-10)
    }
  }
})

test_that("flow parametrisation and alpha parametrisation give the same rates", {
  set.seed(2)
  for (p in 2:4) {
    z <- rnorm(2^p - 1)
    cz <- ho_rates(z, p, FALSE)
    top <- 2^p
    mu <- sum(cz[(top + 1):(2 * top)])
    alpha <- cz[coco_ho_alpha_masks(p) + 1] / mu
    expect_equal(ho_rates(alpha, p, TRUE), cz, tolerance = 1e-12)
    expect_equal(coco_ho_nat_to_z(c(1, alpha), p, FALSE, FALSE)[-1], z, tolerance = 1e-8)
    u <- plogis(z)
    expect_equal(ho_rates(u, p, FALSE, TRUE), cz, tolerance = 1e-12)
    expect_equal(coco_ho_z_to_nat(c(2, u), p, FALSE, FALSE, box = TRUE), c(2, alpha), tolerance = 1e-10)
  }
})

test_that("adjoint gradient and exact Hessian agree with finite differences for orders 3 and 4", {
  set.seed(3)
  for (p in 3:4) for (gp in c(FALSE, TRUE)) for (cov in c(FALSE, TRUE)) {
    nU <- 2^p - 1
    alpha <- rep(0.03, nU)
    alpha[1:p] <- c(0.15, 0.12, 0.1, 0.08)[1:p]
    n <- if (p == 3) 120 else 60
    type <- if (gp) "GP" else "Poisson"
    X <- NULL
    if (!cov) {
      par <- c(0.8, alpha, if (gp) 0.15)
      x <- cocoSim_ho(type, p, par, n)
    } else {
      X <- cbind(1, sin(seq_len(n) / 10))
      par <- c(alpha, if (gp) 0.15, 0, 0.2)
      x <- suppressWarnings(cocoSim_ho(type, p, par, n, xreg = X, init = rpois(p, 1)))
    }
    pr <- ho_new(as.integer(x), p)
    z <- coco_ho_nat_to_z(par, p, gp, cov)
    ev <- function(q, grad, mode) ho_eval(pr, q, mode %in% c("nat", "mean"), gp, X, "log", grad, 1L, mode == "box", mode == "mean")
    # central differences of the value and of the gradient in the logistic (z), box (u) and natural coordinates and
    # in those of the stationary mean (with covariates: log(1 - sum(alpha)) taken out of the constant)
    s <- sum(alpha)
    mu <- if (cov) replace(par, length(par) - 1, par[length(par) - 1] - log(1 - s)) else replace(par, 1, par[1] / (1 - s))
    expect_equal(ev(mu, "none", "mean")$value, ev(par, "none", "nat")$value, tolerance = 1e-12)
    for (nat in c("z", "box", "nat", "mean")) {
      q <- switch(nat, z = z, box = coco_ho_nat_to_z(par, p, gp, cov, box = TRUE), nat = par, mean = mu)
      h <- ev(q, "hessian", nat)
      expect_equal(h$value, ev(q, "adjoint", nat)$value, tolerance = 1e-12)
      expect_equal(h$gradient, ev(q, "adjoint", nat)$gradient, tolerance = 1e-12)
      step <- 1e-6
      fd <- function(f) vapply(seq_along(q), function(i) {
        up <- dn <- q
        up[i] <- q[i] + step
        dn[i] <- q[i] - step
        (f(up) - f(dn)) / (2 * step)
      }, 0)
      g_fd <- fd(function(v) ev(v, "none", nat)$value)
      expect_lt(max(abs(h$gradient - g_fd) / (abs(g_fd) + 1e-2)), 1e-4)
      H_fd <- vapply(seq_along(q), function(j) {
        up <- dn <- q
        up[j] <- q[j] + step
        dn[j] <- q[j] - step
        (ev(up, "adjoint", nat)$gradient - ev(dn, "adjoint", nat)$gradient) / (2 * step)
      }, numeric(length(q)))
      expect_equal(h$hessian, t(h$hessian), tolerance = 1e-12)
      expect_lt(max(abs(h$hessian - H_fd)) / max(abs(H_fd)), 1e-5)
    }
  }
})

test_that("results do not depend on the number of threads", {
  set.seed(4)
  x <- cocoSim(order = 3, type = "GP", par = c(0.8, 0.15, 0.12, 0.1, rep(0.03, 4), 0.15),
               length = 400)
  X <- cbind(1, cos(seq_along(x) / 9))
  for (cov in c(FALSE, TRUE)) {
    pr <- ho_new(as.integer(x), 3L)
    z <- if (cov) c(rep(-1, 7), -1.5, 0, 0.1) else c(0, rep(-1, 7), -1.5)
    for (grad in c("adjoint", "hessian")) {
      a <- ho_eval(pr, z, FALSE, TRUE, if (cov) X, "log", grad, 1L)
      for (cores in c(2L, if (isTRUE(as.logical(Sys.getenv("NOT_CRAN")))) 4L)) {
        b <- ho_eval(pr, z, FALSE, TRUE, if (cov) X, "log", grad, cores)
        expect_identical(a, b)
      }
    }
  }
})

test_that("cocoSim for orders 3 and 4 is reproducible and has the requested length", {
  par3 <- c(0.8, 0.15, 0.12, 0.1, rep(0.03, 4), 0.15)
  set.seed(5)
  a <- cocoSim(order = 3, type = "GP", par = par3, length = 80)
  set.seed(5)
  b <- cocoSim(order = 3, type = "GP", par = par3, length = 80)
  expect_identical(a, b)
  expect_length(a, 80)
  par4 <- c(0.8, 0.12, 0.1, 0.08, 0.06, rep(0.02, 11))
  expect_length(cocoSim_ho("Poisson", 4, par4, 50), 50)
  X <- cbind(1, sin(1:60 / 7))
  y <- suppressWarnings(cocoSim(order = 3, type = "Poisson", par = c(par3[2:8], 0, 0.2),
                                xreg = X, length = 60))
  expect_length(y, 60)
  expect_error(cocoSim(order = 3, type = "Poisson", par = c(0.8, rep(0.2, 7)), length = 20),
               "sum")
  expect_error(cocoSim(order = 3, type = "Poisson", par = c(0.8, 0.5, rep(0.01, 6)),
                       length = 20), "negative component rate")
  expect_error(cocoReg(type = "Poisson", order = 5, data = rpois(100, 5)), "must be 1, 2, 3 or 4")
})

test_that("order 4 works through cocoSim and cocoReg", {
  alpha4 <- c(0.1, 0.08, 0.06, 0.05, rep(0.02, 11))
  X <- cbind(1 + 0.25 * sin(2 * pi * (1:90) / 30))
  for (type in c("Poisson", "GP")) for (cov in c(FALSE, TRUE)) {
    eta <- if (type == "GP") 0.15
    par <- if (cov) c(alpha4, eta, log(1.2)) else c(0.9, alpha4, eta)
    set.seed(8)
    x <- suppressWarnings(cocoSim(order = 4, type = type, par = par, length = 90, xreg = if (cov) X))
    expect_length(x, 90)
    expect_true(all(x >= 0 & x == round(x)))
    fit <- suppressWarnings(cocoReg(type = type, order = 4, data = x, xreg = if (cov) X, cores = 1))
    expect_s3_class(fit, "coco")
    expect_equal(fit$order, 4)
    expect_length(fit$par, length(par))
    expect_true(is.finite(fit$likelihood))
    expect_true(all(c("alpha_1", "alpha_1234") %in% names(fit$par)))
    expect_equal(unname(coef(fit)), unname(fit$par))
  }
})

test_that("box-constrained fit of order 3: interior optimum, certified", {
  set.seed(3)
  par <- c(0.8, 0.15, 0.12, 0.1, 0.08, 0.07, 0.07, 0.06)
  x <- cocoSim(order = 3, type = "Poisson", par = par, length = 500)
  fit <- expect_no_warning(cocoReg(type = "Poisson", order = 3, data = x, cores = 1))
  expect_s3_class(fit, "coco")
  expect_named(fit$par, c("lambda", "alpha_1", "alpha_2", "alpha_3", "alpha_12", "alpha_13",
                          "alpha_23", "alpha_123"))
  expect_true(all(is.finite(fit$se)))
  expect_true(is.finite(fit$likelihood))
  expect_equal(unname(coef(fit)), unname(fit$par))
  expect_equal(dim(vcov(fit)), c(8, 8))
  # no active constraint: the covariance is the inverse of the full Hessian
  expect_identical(unname(fit[["inv hessian"]]), solve(unname(fit$hessian)))
  # interior optimum: the gradient vanishes (certified stationarity)
  expect_lt(max(abs(fit$gradient)), 1e-2)
})

test_that("the stationary start has the stationary marginal law", {
  set.seed(11)
  for (gp in c(FALSE, TRUE)) {
    p <- 3L
    lambda <- 2
    alpha <- c(0.15, 0.12, 0.1, 0.06, 0.05, 0.05, 0.04)
    eta <- if (gp) 0.2 else 0
    mu <- lambda / (1 - sum(alpha))
    m <- mu / (1 - eta)
    v <- mu / (1 - eta)^3
    n <- 20000
    X <- t(vapply(seq_len(n), function(i) coco_ho_stationary_start(lambda, alpha, eta, p, gp), numeric(p)))
    for (j in 1:p) {
      expect_lt(abs(mean(X[, j]) - m), 4 * sqrt(v / n))
      expect_lt(abs(var(X[, j]) / v - 1), 4 * sqrt((2 + 6 * eta / (1 - eta)) / n))
    }
    # lag-k autocorrelation of the window is the sum of the alphas containing k
    rho1 <- sum(alpha[c(1, 4, 5, 7)])
    expect_lt(abs(cor(X[, 2], X[, 3]) - rho1), 4 / sqrt(n))
  }
  # cocoSim: no burn-in (the length is the requested one) and reproducible under set.seed
  par <- c(1, 0.15, 0.12, 0.1, 0.06, 0.05, 0.05, 0.04, 0.2)
  set.seed(7); a <- cocoSim(type = "GP", order = 3, par = par, length = 60)
  set.seed(7); b <- cocoSim(type = "GP", order = 3, par = par, length = 60)
  expect_identical(a, b)
  expect_length(a, 60)
})

test_that("fit with alphas at zero ends on the bound, passes the check and beats a fit started at the truth", {
  set.seed(21)
  # only the single-lag sets are nonzero
  par <- c(1, 0.3, 0.2, 0.1, rep(0, 4))
  x <- cocoSim(order = 3, type = "Poisson", par = par, length = 600)
  w <- character()
  fit <- withCallingHandlers(cocoReg(type = "Poisson", order = 3, data = x),
                             warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("optimality check", w)))
  # several fractions are on the bound (their alphas are zero)
  expect_gte(sum(fit$par[2:8] < 1e-5), 3)
  expect_true(any(grepl("close to the boundary", w)))
  u <- local({
    r <- ho_rates(fit$par[2:8], 3L, TRUE)
    r[9:15] / (r[1:7] + r[9:15])
  })
  expect_gte(sum(pmin(u, 1 - u) < 1e-6, na.rm = TRUE), 3)
  fit0 <- suppressWarnings(cocoReg(type = "Poisson", order = 3, data = x, start = par))
  expect_gte(fit$likelihood, fit0$likelihood - 1e-6)
})

test_that("fits at a singular corner of the box coordinates are finished in the natural parameters", {
  # two smoke-run series (Poisson, order 3, T = 1000) on which L-BFGS-B, formerly the first stage, stopped near the
  # corner u_6 = 0, u_7 = 1 of the box (the face alpha_12 = 0, where alpha_123 is the
  # ratio u_6 / (1 - u_7)); the former check in the box coordinates failed on both and
  # the estimate was 0.84 and 0.57 log-likelihood units below the maximum
  ref <- readRDS(test_path("fixtures", "ho_corner.rds"))
  for (r in ref) {
    w <- character()
    fit <- withCallingHandlers(cocoReg(type = "Poisson", order = 3, data = r$x, cores = 1),
                               warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
    expect_false(any(grepl("optimality check", w)))
    expect_equal(fit$likelihood, r$loglik_new, tolerance = 1e-4 / 2700)
    expect_true(all(fit$par >= 0))
    expect_silent(cocoSim("Poisson", 3, fit$par, 50))   # every fitted vector is admissible
    # face-restricted standard errors: coefficients fixed by the face are NA, the
    # others finite and below those of the full Hessian; the covariance is PSD
    expect_true(any(grepl("restricted to the active boundary face", w)))
    pinned <- is.na(fit$se)
    expect_true(any(pinned) && !all(pinned))
    expect_true(all(fit$par[pinned] < 1e-6))
    se_full <- sqrt(diag(solve(fit$hessian)))
    expect_true(all(is.finite(fit$se[!pinned])))
    expect_true(all(fit$se[!pinned] < se_full[!pinned]))
    V <- vcov(fit)[!pinned, !pinned]
    expect_gt(min(eigen(V, symmetric = TRUE, only.values = TRUE)$values), -1e-10)
    expect_true(all(is.na(vcov(fit)[pinned, ])))
  }
})

test_that("the active-set Newton method does not cycle at a degenerate vertex", {
  # quadratic model (value, gradient, exact Hessian) of the PAR4 likelihood at the
  # L-BFGS-B point of a benchmark series (T = 1000): 12 constraints active up to the
  # box margins, of rank 10. Releasing all negative multipliers at once gave a step
  # blocked at length zero by the first released constraint, which was released again
  # (40 iterations without progress, failed optimality check, 0.03 below the maximum)
  q <- readRDS(test_path("fixtures", "ho_newton_degenerate.rds"))
  con <- coco_ho_constraints(4L, FALSE, FALSE)
  fq <- function(x) sum(q$g * (x - q$x0)) + 0.5 * sum((x - q$x0) * (q$H %*% (x - q$x0)))
  nt <- coco_ho_newton(function(x) list(value = fq(x), gradient = q$g + drop(q$H %*% (x - q$x0)),
                                        hessian = q$H), fq, q$x0, con$A, con$b)
  expect_equal(nt$status, "ok")
  expect_lt(fq(nt$par), -0.03)
  sl <- drop(con$A %*% nt$par + con$b)
  expect_gt(min(sl), -1e-12)
  # KKT, checked independently: gradient = A_act' lambda with lambda >= 0 (strictly
  # convex QP, so this is its unique minimiser)
  act <- which(sl < 1e-9)
  gr <- q$g + drop(q$H %*% (nt$par - q$x0))
  qa <- qr(t(con$A[act, , drop = FALSE]))
  lam <- qr.coef(qa, gr)
  expect_gt(min(lam, na.rm = TRUE), -1e-6)
  expect_lt(max(abs(qr.resid(qa, gr))), 1e-6)
})

test_that("counts and memory limits stop with clear errors on the main thread", {
  expect_error(ho_new(c(1L, 200L, 3L, 4L, 5L), 3L), "counts above 170")
  expect_error(ho_new(c(1L, -1L, 3L, 4L, 5L), 3L), "negative")
  # the closure of this series needs more than the cap: refused before allocating
  set.seed(1)
  pr <- ho_new(sample(0:100, 100, TRUE), 4L)
  expect_error(ho_eval(pr, c(1, rep(0.05, 15)), TRUE, FALSE), "above the cap|memory cap")
  pr <- ho_new(sample(0:170, 70, TRUE), 3L)
  expect_error(ho_eval(pr, c(1, rep(0.05, 7), 0.2), TRUE, TRUE), "above the cap|memory cap")
  # covariates, the closure of one window: refused (not allocated) when it does not fit
  pr <- ho_new(sample(0:170, 12, TRUE), 4L)
  expect_error(ho_eval(pr, c(rep(0.05, 15), 0, 0), TRUE, FALSE, cbind(1, rep(0, 12)), "log", "adjoint", 2L),
               "above the cap|memory cap")
})

test_that("order-3 orientation: alpha_j acts on x_{t-j}, and dGP equals a brute-force enumeration", {
  conv <- function(f, g) vapply(seq_along(f), function(i) sum(f[1:i] * g[i:1]), 1)
  M <- 40
  # only the single lag set j (j = 2, 3): Poisson innovation plus Binomial(x_{t-j}, alpha) thinning
  for (j in 2:3) {
    a <- numeric(7); a[j] <- 0.3
    h <- c(1, 2, 3); h[4 - j] <- 4
    expect_equal(dGP(0:M, h, c(1.2, a, 0)), conv(dpois(0:M, 1.2), dbinom(0:M, 4, 0.3)), tolerance = 1e-10)
  }
  # distinct alphas for all seven lag sets, histories that are reverses of each other
  alpha <- c(0.16, 0.1, 0.06, 0.05, 0.04, 0.03, 0.02)
  theta <- ho_theta(0.7, alpha, 3)
  expect_true(all(theta >= 0))
  P <- ho_brute_joint(theta, 0.2, 3, 3, TRUE)
  q <- list()
  for (h in list(c(2, 0, 1), c(1, 0, 2))) {
    full <- vapply(0:3, function(x) P[matrix(c(h, x) + 1, 1)], 0)
    q[[length(q) + 1]] <- dGP(0:3, h, c(0.7, alpha, 0.2))
    expect_equal(q[[length(q)]] / q[[length(q)]][1], full / full[1], tolerance = 1e-10)
  }
  expect_gt(max(abs(q[[1]] - q[[2]])), 1e-3)
})
