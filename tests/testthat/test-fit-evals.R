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
      if (grad != "hessian_check") {
        calls[[length(calls) + 1L]] <<- list(key = paste(nat, box, mean, paste(format(q, digits = 17), collapse = ",")),
                                             lev = match(grad, c("none", "adjoint", "hessian")))
      }
      orig(prob, q, nat, gp, xreg, link_function, grad, cores, box, mean)
    },
    .package = "coconots")
  suppressWarnings(f <- cocoReg("GP", 2, y, cores = 1))
  best <- list()
  repeated <- 0L
  for (cl in calls) {
    if (!is.null(best[[cl$key]]) && best[[cl$key]] >= cl$lev) repeated <- repeated + 1L
    best[[cl$key]] <- max(best[[cl$key]], cl$lev)
  }
  expect_equal(repeated, 0L)
  expect_lte(sum(vapply(calls, function(cl) cl$lev == 3L, NA)), 3L)   # Hessians
  expect_lte(length(calls), 400L)
  expect_true(is.finite(f$likelihood))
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

test_that("the estimate of a fit whose certificate fails has the Hessian of the point returned (one Hessian less)", {
  set.seed(5)
  y <- as.integer(round(seq(0, 25, length.out = 60) + rpois(60, 1)))
  calls <- 0L
  orig <- coconots:::ho_eval
  testthat::local_mocked_bindings(
    ho_eval = function(prob, q, nat, gp, xreg = NULL, link_function = "log", grad = "adjoint", cores = 1,
                       box = FALSE, mean = FALSE) {
      if (grad == "hessian") calls <<- calls + 1L
      orig(prob, q, nat, gp, xreg, link_function, grad, cores, box, mean)
    },
    .package = "coconots")
  f <- suppressWarnings(cocoReg("Poisson", 2, y, cores = 1))
  expect_equal(dim(f$hessian), rep(length(f$par), 2))
  expect_lte(calls, 4L)
})

test_that("a fit whose Hessian tables are above the memory cap stops before the L-BFGS-B stage", {
  skip_on_cran()
  y <- as.integer(90 + (1:100 %% 40))   # order 3, counts around 100: the gradient fits under the cap, the Hessian does not
  adj <- 0L
  orig <- coconots:::ho_eval
  testthat::local_mocked_bindings(
    ho_eval = function(prob, q, nat, gp, xreg = NULL, link_function = "log", grad = "adjoint", cores = 1,
                       box = FALSE, mean = FALSE) {
      if (grad %in% c("adjoint", "hessian")) adj <<- adj + 1L
      orig(prob, q, nat, gp, xreg, link_function, grad, cores, box, mean)
    },
    .package = "coconots")
  expect_error(cocoReg("GP", 3, y, cores = 1), "above the cap")
  expect_equal(adj, 0L)
})
