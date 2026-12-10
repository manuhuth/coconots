# Generalized Poisson order 2 with one covariate and the log link: the likelihood has a second local
# maximum (coefficient of the lag set {1, 2} positive, eta positive) next to the boundary maximum with that
# coefficient and eta at 0 where the default start ends. The fit takes one more run from a start with 0.3 on
# the lag set {1, 2} when the fitted coefficient is 0, and reaches the likelihood of the dedicated fit.

x_t <- matrix(1 + 0.25 * sin(2 * pi * (1:100) / 100), ncol = 1)
y1 <- c(15, 16, 12, 21, 16, 16, 15, 16, 17, 18, 14, 16, 12, 10, 12, 12, 10, 13, 13, 12, 13, 19, 13, 11, 10, 11, 10, 16, 9, 14, 8, 12, 12, 11, 16, 11, 14, 11, 16, 11, 13, 9, 12, 11, 17, 14, 13, 14, 11, 14, 9, 16, 11, 9, 13, 16, 20, 12, 21, 13, 25, 17, 24, 27, 26, 26, 22, 16, 20, 17, 16, 22, 15, 17, 25, 18, 30, 18, 25, 18, 28, 16, 19, 21, 25, 19, 17, 24, 23, 30, 21, 19, 18, 18, 15, 20, 21, 20, 11, 11)
y2 <- c(13, 21, 16, 14, 22, 26, 21, 20, 17, 22, 16, 32, 15, 14, 11, 8, 17, 12, 15, 13, 18, 14, 15, 14, 10, 19, 11, 16, 19, 23, 18, 16, 10, 15, 12, 23, 11, 21, 15, 20, 15, 15, 14, 15, 13, 10, 17, 16, 18, 17, 18, 15, 18, 10, 10, 7, 5, 8, 10, 17, 16, 22, 23, 18, 21, 13, 19, 18, 14, 23, 17, 17, 20, 18, 19, 15, 16, 13, 15, 15, 16, 16, 17, 28, 20, 22, 31, 19, 22, 27, 24, 18, 19, 18, 15, 20, 13, 14, 20, 22)

test_that("GP order 2 with a covariate: the fit reaches the likelihood of the dedicated fit at a second maximum", {
  for (y in list(y1, y2)) {
    gen <- suppressWarnings(cocoReg("GP", 2, y, xreg = x_t, link_function = "log"))
    leg <- suppressWarnings(cocoReg("GP", 2, y, xreg = x_t, link_function = "log", legacy = TRUE))
    expect_gte(gen$likelihood, leg$likelihood - 1e-6 * abs(leg$likelihood))   # (before: 0.28 and 1.67 below)
  }
})

test_that("coco_ho_start(top = TRUE) puts 0.3 on the largest lag set and eta 0.2", {
  st <- coco_ho_start(y1, 2, TRUE, NULL, "log", -10, top = TRUE)
  expect_equal(st[2:5], c(0.01, 0.01, 0.3, 0.2))
  st <- coco_ho_start(y1, 4, FALSE, NULL, "log", -10, top = TRUE)
  expect_equal(st[2:16][15], 0.3)
  expect_true(all(st[2:15] == 0.01))
})

test_that("Poisson order 2 takes the extra run from the top start too (alpha3 fitted at 0)", {
  y <- rep(c(2, 3, 2, 3, 3), 30)
  fit <- suppressWarnings(cocoReg("Poisson", 2, y))
  expect_gt(fit$likelihood, -100)
})
