# Regression tests for defects found by a robustness study of the generic kernel

test_that("dGP/pGP at tiny rates and large pasts match the dedicated order-1/2 densities", {
  for (y in c(100, 170)) for (lam in c(0.025, 1e-8)) {
    g <- dGP(0:4, y, c(lam, 0.05))
    d <- coconots:::dGP1h_vec(4, y, lam, 0.05, 0)
    expect_true(all(is.finite(g)))
    expect_equal(g, d, tolerance = 1e-8)
  }
  g <- dGP(0:3, c(120, 100), c(0.5, 0.1, 0.1, 0.1))
  expect_equal(g, coconots:::dGP2h_vec(3, 100, 120, 0.5, 0.1, 0.1, 0.1, 0), tolerance = 1e-8)
  g <- dGP(0:3, c(170, 170), c(1, 0.1, 0.1, 0.1, 0.2))
  expect_equal(g, coconots:::dGP2h_vec(3, 170, 170, 1, 0.1, 0.1, 0.1, 0.2), tolerance = 1e-8)
  # beyond the dedicated code: finite, nonnegative, cdf consistent
  g <- dGP(0:3, c(170, 170), c(1, 0.1, 0.1, 0.1))
  expect_true(all(is.finite(g) & g >= 0))
  expect_equal(pGP(3, c(170, 170), c(1, 0.1, 0.1, 0.1)), sum(g), tolerance = 1e-8)
  g <- dGP(0:3, c(60, 60, 60, 60), c(0.01, rep(0.01, 15)))
  expect_true(all(is.finite(g) & g >= 0 & g <= 1))
})
