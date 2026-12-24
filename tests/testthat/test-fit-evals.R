# Evaluations of the generic fit (cocoReg_ho.R): no evaluation is repeated at a point already evaluated with at
# least the same derivatives, the Newton method returns the derivatives of the point it ends at, and a point that
# starts on the active face needs no second Hessian.

test_that("the generic fit never repeats an evaluation at a point already evaluated with the same derivatives", {
  set.seed(21)
  y <- cocoSim("GP", 2, c(1.5, 0.3, 0.2, 0.1, 0.15), 120)
  calls <- list()
  orig <- coconots:::ho_eval
  testthat::local_mocked_bindings(
    ho_eval = function(prob, q, nat, gp, xreg = NULL, link_function = "log", grad = "adjoint", cores = 1,
                       box = FALSE, mean = FALSE) {
      calls[[length(calls) + 1L]] <<- list(key = paste(nat, box, mean, paste(format(q, digits = 17), collapse = ",")),
                                           lev = match(grad, c("none", "adjoint", "hessian")))
      orig(prob, q, nat, gp, xreg, link_function, grad, cores, box, mean)
    },
    .package = "coconots")
  repeated <- function() {
    best <- list()
    n <- 0L
    for (cl in calls) {
      if (!is.null(best[[cl$key]]) && best[[cl$key]] >= cl$lev) n <- n + 1L
      best[[cl$key]] <- max(best[[cl$key]], cl$lev)
    }
    n
  }
  suppressWarnings(f <- cocoReg("GP", 2, y, cores = 1))
  expect_equal(repeated(), 0L)
  expect_lte(sum(vapply(calls, function(cl) cl$lev == 3L, NA)), 3L)   # Hessians
  expect_lte(length(calls), 400L)
  expect_true(is.finite(f$likelihood))
  # orders 3 and 4: Newton steps from both starts, every one with the Hessian
  calls <- list()
  suppressWarnings(f <- cocoReg("GP", 3, y, cores = 1))
  expect_equal(repeated(), 0L)
  expect_lte(length(calls), 80L)
  expect_identical(f$status, "ok")
})

test_that("the Newton method returns the derivatives of the point it ends at, and with project0 starts on the active face", {
  # minimise (x1 + 1)^2 + (x2 - 2)^2 subject to x1 >= 0: the minimum is at (0, 2) with x1 active
  nfg <- 0L
  fgh <- function(x) {
    nfg <<- nfg + 1L
    list(value = (x[1] + 1)^2 + (x[2] - 2)^2, gradient = c(2 * (x[1] + 1), 2 * (x[2] - 2)), hessian = diag(2, 2))
  }
  f <- function(x) fgh(x)$value
  A <- rbind(c(1, 0))
  b <- 0
  x0 <- c(1e-9, 1.5)
  r0 <- coconots:::coco_ho_newton(fgh, f, x0, A, b)
  expect_equal(r0$status, "ok")
  expect_identical(r0$derivs$value, f(r0$par))
  nfg <- 0L
  r1 <- coconots:::coco_ho_newton(fgh, f, x0, A, b, project0 = TRUE)
  expect_equal(r1$status, "ok")
  expect_equal(r1$par[1], 0, tolerance = 1e-15)
  expect_equal(r1$par[2], 2, tolerance = 1e-10)
  expect_lte(nfg, 5L)
  expect_identical(r1$derivs$gradient, fgh(r1$par)$gradient)
  # no certificate (iteration limit): the derivatives are those of the last exact evaluation if it is at the point returned
  r2 <- coconots:::coco_ho_newton(fgh, f, c(5, -3), A, b, maxit = 1L)
  expect_true(is.null(r2$derivs) || identical(r2$derivs$value, f(r2$par)))
})

test_that("no Hessian is evaluated twice at a point, also for a nearly deterministic series", {
  set.seed(5)
  y <- as.integer(round(seq(0, 25, length.out = 60) + rpois(60, 1)))
  at <- character()
  orig <- coconots:::ho_eval
  testthat::local_mocked_bindings(
    ho_eval = function(prob, q, nat, gp, xreg = NULL, link_function = "log", grad = "adjoint", cores = 1,
                       box = FALSE, mean = FALSE) {
      if (grad == "hessian") at <<- c(at, paste(nat, box, mean, paste(format(q, digits = 17), collapse = ",")))
      orig(prob, q, nat, gp, xreg, link_function, grad, cores, box, mean)
    },
    .package = "coconots")
  f <- suppressWarnings(cocoReg("Poisson", 2, y, cores = 1))
  expect_equal(dim(f$hessian), rep(length(f$par), 2))
  expect_false(anyDuplicated(at) > 0)
  expect_lte(length(at), 20L)   # (two finished runs)
})

test_that("a fit whose tables are above the memory limit (8 GB or 40 percent of the RAM) stops before the first derivatives", {
  skip_on_cran()
  y <- as.integer(70 + (1:100 %% 20))   # order 4, counts around 80: the tables need about 10 GB
  adj <- 0L
  orig <- coconots:::ho_eval
  testthat::local_mocked_bindings(
    ho_eval = function(prob, q, nat, gp, xreg = NULL, link_function = "log", grad = "adjoint", cores = 1,
                       box = FALSE, mean = FALSE) {
      if (grad %in% c("adjoint", "hessian")) adj <<- adj + 1L
      orig(prob, q, nat, gp, xreg, link_function, grad, cores, box, mean)
    },
    .package = "coconots")
  expect_error(cocoReg("GP", 4, y, cores = 1), "above the cap")
  expect_equal(adj, 0L)
})

test_that("orders 3 and 4: a constant among the combinations of the covariates gives the fit of a constant column", {
  set.seed(4)
  n <- 150
  d <- rep(0:1, length.out = n)
  y <- cocoSim("Poisson", 3, c(0.2, 0.15, 0.1, 0.05, 0.05, 0, 0, 0.3, 0.4), n, xreg = cbind(1, d))
  f1 <- suppressWarnings(cocoReg("Poisson", 3, y, xreg = cbind(1, d), cores = 1))
  f2 <- suppressWarnings(cocoReg("Poisson", 3, y, xreg = cbind(1 - d, d), cores = 1))
  expect_identical(c(f1$status, f2$status), c("ok", "ok"))
  expect_equal(f1$likelihood, f2$likelihood, tolerance = 1e-10)
  expect_equal(unname(f1$par[1:7]), unname(f2$par[1:7]), tolerance = 1e-5)
  expect_equal(unname(f1$par[8] + c(0, f1$par[9])), unname(f2$par[8:9]), tolerance = 1e-5)
  expect_equal(unname(f1$se[1:8]), unname(f2$se[1:8]), tolerance = 1e-4)
})
