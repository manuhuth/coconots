# Active-set Newton method (generic fit, order 4) at a vertex with many active rows next to the unit root:
# a row released by the multiplier of the quadratic model (polluted by the curvature of the move onto the
# face, 1e13 in the stationary-mean coordinates) was blocked again at length zero, and the iteration cycled
# until its limit without a certificate. The series are simulated order-4 near-unit-root cases.

y_pois <- c(4, 4, 3, 3, 2, 4, 3, 3, 4, 7, 1, 2, 5, 6, 2, 4, 6, 6, 3, 7, 9, 7, 5, 7, 8, 6, 5, 6, 8, 8, 5, 10, 9, 6, 7, 6, 9, 6, 5, 3, 8, 0, 6, 5, 7, 4, 9, 5, 5, 4, 9, 8, 3, 8, 5, 5, 4, 6, 5, 5, 5, 4, 6, 6, 5, 3, 5, 4, 4, 3, 3, 4, 3, 2, 5, 4, 4, 3, 8, 6, 8, 6, 9, 8, 4, 11, 11, 6, 7, 15, 3, 6, 10, 9, 8, 7, 8, 8, 9, 5)
y_gp <- c(3, 3, 3, 4, 3, 4, 2, 3, 2, 5, 2, 5, 4, 2, 1, 5, 3, 2, 3, 5, 6, 3, 6, 5, 6, 5, 5, 2, 6, 7, 6, 5, 7, 7, 6, 9, 6, 5, 9, 4, 4, 7, 5, 5, 3, 5, 4, 3, 3, 5, 6, 2, 7, 3, 7, 6, 8, 5, 2, 6, 9, 7, 5, 6, 13, 6, 5, 8, 6, 7, 2, 8, 5, 3, 4, 7, 2, 2, 7, 4, 4, 4, 8, 6, 5, 3, 5, 3, 5, 4, 2, 7, 5, 5, 7, 7, 5, 8, 2, 5)

fit_warnings <- function(type, y) {
  w <- character()
  f <- withCallingHandlers(cocoReg(type, 4, y, cores = 1), warning = function(c) {
    w <<- c(w, conditionMessage(c))
    invokeRestart("muffleWarning")
  })
  list(fit = f, cert_failed = any(grepl("optimality check", w)))
}

test_that("order 4 near the unit root: the Newton method certifies the fit instead of cycling at a degenerate vertex", {
  r <- fit_warnings("Poisson", y_pois)
  expect_false(r$cert_failed)
  expect_gte(r$fit$likelihood, -191.0485 * (1 + 1e-6))   # (before: iteration limit, -191.926)
  r <- fit_warnings("GP", y_gp)
  expect_false(r$cert_failed)
  expect_gte(r$fit$likelihood, -189.3060 * (1 + 1e-6))   # (before: iteration limit, -190.285)
})
