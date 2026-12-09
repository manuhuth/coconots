# Interactions of the near-unit-root fit (#22), the unit-root warning and fail-fast checks, the clamping of
# component rates in the consumers, and the legacy kernels (#23): each piece keeps its documented behaviour.

y_ur <- c(14L, 10L, 13L, 6L, 15L, 5L, 13L, 6L, 15L, 11L, 12L, 10L, 11L, 9L, 11L, 13L, 13L, 11L, 13L, 12L, 12L,
          15L, 14L, 10L, 16L, 12L, 17L, 14L, 12L, 12L, 14L, 15L, 12L, 18L, 14L, 17L, 16L, 14L, 14L, 17L, 13L, 16L,
          12L, 17L, 16L, 17L, 12L, 17L, 12L, 19L, 16L, 16L, 19L, 14L, 14L, 13L, 14L, 9L, 11L, 8L, 10L, 10L, 10L,
          10L, 11L, 8L, 13L, 10L, 11L, 11L, 12L, 13L, 16L, 15L, 16L, 19L, 17L, 14L, 16L, 14L, 16L, 17L, 11L, 14L,
          13L, 15L, 14L, 19L, 19L, 26L, 19L, 22L, 18L, 23L, 17L, 19L, 15L, 20L, 15L, 18L)

test_that("a fit certified at the unit root is admissible, warns, and fails fast in the simulating tools", {
  w <- character()
  f <- withCallingHandlers(cocoReg("Poisson", 2, y_ur), warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
  })
  slack <- 1 - sum(f$par[2:4])
  expect_lte(slack, 1e-7)
  expect_true(any(grepl("sum to one", w)))
  expect_false(any(grepl("optimality check", w)))
  expect_equal(f$likelihood, -220.19273, tolerance = 1e-6)
  ok <- coco_ho_check_par(f$par[2:4], 0, FALSE, 2L, f$par[1])   # coef() passes the admissibility check
  expect_true(is.list(ok))
  expect_error(cocoSim("Poisson", 2, coef(f), 50), "unit root|sum to one")
  expect_error(cocoBoot(f, rep.Bootstrap = 10, numb.lags = 3), "sum to one")
  expect_error(predict(f, k = 2, number_simulations = 20), "sum to one")
  p1 <- predict(f, k = 1)           # the analytical one-step forecast does not simulate
  expect_length(p1, 1)
})

test_that("the unit-root warning fires only within the tolerance 1e-7", {
  set.seed(7)
  y <- cocoSim("Poisson", 1, c(2, 0.4), 300)
  w <- character()
  f <- withCallingHandlers(cocoReg("Poisson", 1, y), warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
  })
  expect_gt(1 - sum(f$par[2]), 1e-7)
  expect_false(any(grepl("sum to one", w)))
  expect_silent(cocoBoot(f, rep.Bootstrap = 20, numb.lags = 3))
})

test_that("fit path is unclamped, consumers clamp (order 4, alpha sum near 1)", {
  par <- c(0.17391297720721358, 2.9075028297337633e-11, 7.1856243303811896e-19,
           0, 1.6658924516564557e-11, 1.5055798075156459e-10, 1.2536335933339008e-11,
           1.214829527449843e-10, 1.1437485553609095e-17, 1.5419206457539256e-11,
           1.2148295542158093e-10, 1.9782193348101044e-09, 1.8276613726259059e-09,
           1.8916623387583636e-09, 1.9332736692503807e-09, 0.99999999188955391,
           1.8567364322785794e-09)
  a <- par[2:16]
  expect_lt(min(ho_rates(a, 4L, TRUE)), 0)          # ho_rates is the fit-path mapping: not clamped
  expect_true(all(dGP(0:12, c(8, 8, 8, 9), par) >= 0))   # density: clamped
})

test_that("natural and mean coordinates evaluate the same unclamped likelihood at the unit-root fit", {
  f <- suppressWarnings(cocoReg("Poisson", 2, y_ur))
  a <- f$par[2:4]
  prob <- ho_new(y_ur, 2L)
  e1 <- ho_eval(prob, unname(f$par), TRUE, FALSE, NULL, "log", "adjoint", 1L)
  e2 <- ho_eval(prob, unname(c(f$par[1] / (1 - sum(a)), a)), TRUE, FALSE, NULL, "log", "adjoint", 1L, FALSE, TRUE)
  expect_true(is.finite(e1$value) && is.finite(e2$value))
  expect_equal(e2$value, e1$value, tolerance = 1e-6)
  expect_true(all(is.finite(e2$gradient)))
})

test_that("legacy (#23) and generic fits agree where lambda_t > 0 under the identity link", {
  set.seed(3)
  X <- cbind(1, runif(120))
  y <- suppressWarnings(cocoSim("Poisson", 1, c(0.4, 2, 1), 120, xreg = X, link_function = "identity",
                                init = c(3L)))
  g <- suppressWarnings(cocoReg("Poisson", 1, y, xreg = X, link_function = "identity"))
  l <- suppressWarnings(cocoReg("Poisson", 1, y, xreg = X, link_function = "identity", legacy = TRUE))
  expect_true(all(drop(X %*% l$par[2:3]) > 0))
  expect_equal(g$likelihood, l$likelihood, tolerance = 1e-5)
  expect_equal(unname(g$par), unname(l$par), tolerance = 1e-3)
})
