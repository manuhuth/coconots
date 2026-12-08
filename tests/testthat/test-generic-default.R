# The generic implementation is the default of cocoReg() for orders 1 and 2; the
# dedicated implementation is available with legacy = TRUE.

gd_models <- list(
  list(type = "Poisson", order = 1, par = c(1, 0.4)),
  list(type = "GP", order = 1, par = c(1, 0.4, 0.2)),
  list(type = "Poisson", order = 2, par = c(0.8, 0.25, 0.15, 0.2)),
  list(type = "GP", order = 2, par = c(0.8, 0.25, 0.15, 0.2, 0.2))
)
gd_xreg <- function(n) cbind(sin(2 * pi / 25 * (1:n)), cos(2 * pi / 25 * (1:n)))

gd_data <- function(m, cov, n = 300, seed = 11) {
  set.seed(seed + m$order * 10 + (m$type == "GP"))
  if (!cov) {
    return(list(data = cocoSim(order = m$order, type = m$type, par = m$par, length = n), xreg = NULL))
  }
  x <- gd_xreg(n)
  par <- c(m$par[-1], 0.3, -0.2)
  d <- suppressWarnings(cocoSim(order = m$order, type = m$type, par = par, length = n, xreg = x))
  list(data = d, xreg = x)
}

test_that("generic default agrees with legacy = TRUE (fit, assessment, forecasts), PAR1/GP1/PAR2/GP2 with and without covariates", {
  for (cov in c(FALSE, TRUE)) {
    for (m in gd_models) {
      dd <- gd_data(m, cov)
      g <- cocoReg(m$type, m$order, dd$data, xreg = dd$xreg)
      l <- cocoReg(m$type, m$order, dd$data, xreg = dd$xreg, legacy = TRUE)
      expect_false(g$legacy)
      expect_true(l$legacy)
      expect_equal(names(g$par), names(l$par))
      expect_equal(g$par, l$par, tolerance = 1e-4)
      expect_gte(g$likelihood, l$likelihood - 1e-9)
      expect_equal(g$likelihood, l$likelihood, tolerance = 1e-9)
      expect_equal(g$se, l$se, tolerance = 1e-4)
      expect_equal(unname(g[["inv hessian"]]), unname(l[["inv hessian"]]), tolerance = 1e-3)

      # same fitted object, density-based quantities of the generic and the dedicated code
      gl <- g
      gl$legacy <- TRUE
      s_g <- cocoScore(g)
      s_l <- cocoScore(gl)
      expect_equal(unlist(s_g), unlist(s_l), tolerance = 1e-10)
      p_g <- cocoPit(g, J = 8)
      p_l <- cocoPit(gl, J = 8)
      expect_equal(p_g[["PIT values"]], p_l[["PIT values"]], tolerance = 1e-10)
      expect_equal(p_g$p_value, p_l$p_value, tolerance = 1e-8)
      xc <- if (cov) matrix(c(0.1, 0.9), nrow = 1) else NULL
      f_g <- predict(g, k = 1, xcast = xc)[[1]]
      f_l <- predict(gl, k = 1, xcast = xc)[[1]]
      n <- min(length(f_g$density), length(f_l$density))
      expect_equal(f_g$density[1:n], f_l$density[1:n], tolerance = 1e-10)
      expect_equal(f_g$mode, f_l$mode)
      # bootstrap and k-step forecast: the generic simulator for the default fit, the dedicated
      # simulators for the legacy fit (different draws for the same seed); each is reproducible
      boot_ci <- function(fit, seed) {
        set.seed(seed)
        cocoBoot(fit, numb.lags = 4, rep.Bootstrap = 30)$confidence
      }
      expect_identical(boot_ci(g, 5), boot_ci(g, 5))
      expect_identical(boot_ci(gl, 5), boot_ci(gl, 5))
      expect_false(identical(boot_ci(g, 5), boot_ci(gl, 5)))
      xk <- if (cov) gd_xreg(5)[1:3, ] else NULL
      kstep <- function(fit, seed) {
        set.seed(seed)
        predict(fit, k = 3, number_simulations = 50, xcast = xk)
      }
      k_g <- kstep(g, 6)
      k_l <- kstep(gl, 6)
      expect_identical(kstep(g, 6)[[2]]$density, k_g[[2]]$density)
      expect_identical(kstep(gl, 6)[[2]]$density, k_l[[2]]$density)
      expect_equal(sum(k_g[[2]]$density), 1, tolerance = 1e-10)
      expect_equal(k_g[[1]]$density[1:n], k_l[[1]]$density[1:n], tolerance = 1e-10)
      # the fit with covariates is also a valid input to cocoResid
      expect_true(all(is.finite(residuals(g))))
    }
  }
})

test_that("a fit on the boundary has NA standard errors and a warning and can be simulated from", {
  set.seed(2)
  d <- rpois(300, 2)
  expect_warning(g <- cocoReg("GP", 1, d), "boundary")
  expect_equal(unname(g$par["alpha"]), 0)
  expect_true(is.na(g$se[["alpha"]]))
  expect_false(anyNA(g$se[c("lambda", "eta")]))
  # the dedicated simulators and the checks of cocoSim accept the estimate
  expect_no_error(cocoSim("GP", 1, g$par, 30))
  expect_no_error(b <- cocoBoot(g, numb.lags = 3, rep.Bootstrap = 20))
  expect_false(anyNA(b$confidence))
  expect_no_error(p <- predict(g, k = 2, number_simulations = 30))
  expect_no_error(cocoScore(g))
  # order 2: some alpha at the boundary
  w <- testthat::capture_warnings(g2 <- cocoReg("Poisson", 2, d))
  expect_true(any(grepl("boundary", w)))
  expect_true(any(is.na(g2$se)))
  expect_no_error(cocoBoot(g2, numb.lags = 3, rep.Bootstrap = 20))
  expect_no_error(predict(g2, k = 2, number_simulations = 30))
})

test_that("a generic fit with alpha exactly 1 can be assessed, and J is bins + 1 on every path", {
  set.seed(3)
  d <- cumsum(c(0, rpois(150, 0.05)))
  g <- suppressWarnings(cocoReg("GP", 1, d))
  g$par[["alpha"]] <- 1
  expect_true(all(is.finite(unlist(cocoScore(g)[1:3]))))
  expect_no_error(pit <- cocoPit(g))
  expect_true(is.finite(pit$p_value))
  expect_true(all(is.finite(residuals(g))))
  x1 <- cocoSim(order = 1, type = "Poisson", par = c(2, 0.3), length = 200)
  x3 <- cocoSim(order = 3, type = "Poisson", par = c(1.7, 0.2, 0.1, 0.1, 0.05, 0.05, 0.02, 0.05), length = 200)
  J <- c(cocoPit(cocoReg("Poisson", 1, x1))$J, cocoPit(cocoReg("Poisson", 1, x1, legacy = TRUE))$J,
         cocoPit(suppressWarnings(cocoReg("Poisson", 3, x3)))$J)
  expect_equal(J, rep(11, 3))
})

test_that("printed fits show the link function only with covariates, on both paths", {
  set.seed(4)
  x <- cocoSim(order = 1, type = "Poisson", par = c(2, 0.3), length = 100)
  for (l in c(FALSE, TRUE)) expect_false(any(grepl("Link Function", capture.output(print(cocoReg("Poisson", 1, x, legacy = l))))))
})

test_that("a fit without the legacy field is treated as a legacy fit at orders 1 and 2", {
  m <- gd_models[[4]]
  dd <- gd_data(m, FALSE)
  g <- cocoReg(m$type, m$order, dd$data)
  old <- g
  old$legacy <- NULL
  gl <- g
  gl$legacy <- TRUE
  expect_identical(cocoScore(old), cocoScore(gl))
  expect_identical(cocoPit(old, J = 5)[["PIT values"]], cocoPit(gl, J = 5)[["PIT values"]])
  expect_identical(predict(old)[[1]]$density, predict(gl)[[1]]$density)
  expect_true(coconots:::coco_use_generic(g))
  expect_false(coconots:::coco_use_generic(old))
  # orders 3 and 4 always use the generic code
  expect_true(coconots:::coco_use_generic(list(order = 3, legacy = NULL)))
})

test_that("legacy = TRUE is an error at orders 3 and 4", {
  set.seed(3)
  d <- rpois(120, 2)
  expect_error(cocoReg("Poisson", 3, d, legacy = TRUE), "legacy")
  expect_error(cocoReg("GP", 4, d, legacy = TRUE), "legacy")
})

test_that("cocoSoc(legacy = TRUE) reproduces the table of the dedicated implementation", {
  fx <- readRDS(test_path("fixtures", "soc_legacy.rds"))   # computed with the version before the change
  soc <- suppressWarnings(cocoSoc(fx$data, print.progress = FALSE, legacy = TRUE))
  # expect_equal uses a relative tolerance (mean relative difference). The Nelder-Mead path depends on the
  # compiler and floating-point flags: differences of about 8e-6 in parameters, 1.6e-7 in a score and
  # 2.8e-9 (6.5e-12 relative) in the likelihood. Tolerances: parameters and scores 1e-4, likelihoods 1e-8.
  expect_equal(soc$scores_df, fx$scores_df, tolerance = 1e-4)
  for (nm in names(fx$par)) {
    expect_equal(soc$fits[[nm]]$par, fx$par[[nm]], tolerance = 1e-4)
    expect_equal(soc$fits[[nm]]$likelihood, fx$likelihood[[nm]], tolerance = 1e-8)
    expect_true(soc$fits[[nm]]$legacy)
  }
  soc_g <- suppressWarnings(cocoSoc(fx$data, print.progress = FALSE))
  expect_equal(soc_g$scores_df[, -1], fx$scores_df[, -1], tolerance = 1e-5)
  expect_false(soc_g$fits[[1]]$legacy)
})

test_that("a user-supplied start is used by the generic fit (layout of coef)", {
  m <- gd_models[[4]]
  dd <- gd_data(m, FALSE)
  g0 <- cocoReg(m$type, m$order, dd$data)
  g1 <- cocoReg(m$type, m$order, dd$data, start = m$par)
  expect_equal(g1$par, g0$par, tolerance = 1e-5)
  expect_error(cocoReg(m$type, m$order, dd$data, start = m$par[-1]), "Number of initial starting values")
  dc <- gd_data(m, TRUE)
  gc <- cocoReg(m$type, m$order, dc$data, xreg = dc$xreg, start = c(0.25, 0.15, 0.2, 0.2, 0.3, -0.2))
  expect_equal(gc$par, cocoReg(m$type, m$order, dc$data, xreg = dc$xreg)$par, tolerance = 1e-5)
})

test_that("the generic order-2 parameters are the dedicated alpha1, alpha2, alpha3 on the same admissible region", {
  # lag sets {1}, {2}, {1,2} = alpha1, alpha2, alpha3: same likelihood at the same vector
  set.seed(1)
  par <- c(0.8, 0.25, 0.15, 0.2, 0.2)
  x <- cocoSim(order = 2, type = "GP", par = par, length = 150)
  pr <- coconots:::ho_new(as.integer(x), 2L)
  a <- coconots:::ho_eval(pr, par, TRUE, TRUE, NULL, "log", "none", 1L)$value
  b <- coconots:::likelihoodGP2(par[1], par[2], par[3], par[4], par[5], length(x), 1L, 2L, as.integer(x))
  expect_equal(a, b, tolerance = 1e-10)
  # admissible region: sum(alpha) <= 1, 2 alpha1 + alpha3 <= 1, alpha >= 0, lambda >= 0, 0 <= eta <= 1
  con <- coconots:::coco_ho_constraints(2, TRUE, FALSE)
  set.seed(9)
  for (i in 1:2000) {
    q <- c(runif(1, -0.1, 1), runif(3, -0.2, 1.2), runif(1, -0.1, 1.1))
    inside_generic <- all(drop(con$A %*% q + con$b) >= 0)
    inside_dedicated <- q[1] >= 0 && all(q[2:4] >= 0) && sum(q[2:4]) <= 1 &&
      2 * q[2] + q[4] <= 1 && q[5] >= 0 && q[5] <= 1
    expect_identical(inside_generic, inside_dedicated)
  }
})
