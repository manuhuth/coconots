# Early, clear errors: constant series, unit root and counts beyond the cap in simulations.

test_that("cocoReg rejects a constant series (all-zero included) at entry on every path", {
  xr <- cbind(1, sin(1:40))
  for (x in list(rep(0L, 40), rep(1L, 40), rep(3, 40))) {
    for (p in 1:4) for (ty in c("Poisson", "GP")) {
      expect_error(cocoReg(ty, p, x), "constant.*not identified")
      expect_error(cocoReg(ty, p, x, xreg = xr), "constant.*not identified")
      if (p <= 2) expect_error(cocoReg(ty, p, x, legacy = TRUE), "constant.*not identified")
    }
  }
  expect_error(cocoReg("GP", 1, rep(0, 40), julia = TRUE), "constant.*not identified")
  # a series with two different values is still accepted
  expect_s3_class(suppressWarnings(cocoReg("Poisson", 1, c(rep(1, 39), 2))), "coco")
})
