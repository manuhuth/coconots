# Complete fits (cocoReg_ho.R) of series that hardly vary, are short or follow a pattern. Component rates are 0 there, window
# and lag probabilities can be 0 together, and the likelihood has several local maxima: a fit must end at an admissible
# estimate with the likelihood of its parameters, and at the best of the maxima that its runs find.

fit_v <- function(type, order, y, X = NULL, link = "log") {
  f <- suppressWarnings(cocoReg(type, order, y, xreg = X, link_function = link, cores = 1))
  v <- -ho_eval(ho_new(as.integer(y), as.integer(order)), f$par, TRUE, type == "GP", X, link, "none", 1L)$value
  expect_equal(f$likelihood, v, tolerance = 1e-9)
  expect_lte(v, 1e-8)
  f
}

test_that("orders 3 and 4: fits with component rates of 0 end at the maximum (values of version 2.0.6)", {
  s <- function(n) sin(2 * pi * seq_len(n) / 12)
  y1 <- c(0,1,0,2,3,4,3,2,3,4,6,4,3,4,5,2,1,3,4,3,3,5,4,4,2,3,5,4,2,3,3,3,2,2,2,4,5,5,6,5,4,2,1,1,2,2,3,4,5,5)
  expect_gte(fit_v("Poisson", 3, y1)$likelihood, -68.6303)
  expect_gte(fit_v("Poisson", 3, c(1,2,0,0,0,1,2,1,0,0,0,1,1,2), cbind(1, s(14)))$likelihood, -8.9891)
  expect_gte(fit_v("Poisson", 3, c(0,1,0,0,0,1,1,rep(0, 13)), cbind(rep(1, 20)), "identity")$likelihood, -3.8333)
  expect_gte(fit_v("GP", 3, c(3,7,3,2,2,1,3,4,1,2,3,4,5,3))$likelihood, -17.1151)
  expect_gte(fit_v("Poisson", 3, c(rep(1, 4), rep(5, 16)))$likelihood, -12.9658)
  y2 <- c(1,3,1,5,5,5,5,5,5,5,5,5,5,5,6,4,4,4,4,4,4,2,2,2,1,1,1,2,2,2,3,3,3,3,3,3,2,2,2,2,2,2,2,2,2,3,3,3,3,3,3,4,4,4,4,4,4,4,4,4,
          4,4,4,3,3,2,2,2,2,2,2,2,2,2,2,2,2,2,3,4)
  expect_gte(fit_v("GP", 3, y2, cbind(1, (1:80 - 40) / 10))$likelihood, -52.6783)
})

test_that("orders 1 and 2: a series that a constant covariate explains has no likelihood above 0", {
  f <- fit_v("Poisson", 2, c(rep(4, 23), rep(3, 57)), cbind(rep(1, 80)))
  expect_gte(f$likelihood, -5.15)
  expect_lte(abs(fit_v("Poisson", 2, rep(c(2, 4), 20), cbind(rep(1, 40)))$likelihood), 1e-4)
})

test_that("orders 3 and 4: every start finds the best maximum of some series", {
  # start next to the unit root: a seasonal pattern (the other starts end at -82.8 and -93.0)
  expect_gte(fit_v("Poisson", 3, rep(1:4, 15))$likelihood, -56.6037)
  # start from the centre (the default start and the one next to the unit root end at -27.02)
  y <- c(1, 4, 4, 3, 3, 3, 3, rep(1, 24), rep(0, 34), rep(2, 13), 1, 1)
  expect_gte(fit_v("Poisson", 3, y)$likelihood, -24.0780)
})

test_that("order 2: the run from the persistent start is finished although its first stage ends above the first fit", {
  y <- c(4,4,4,4,3,4,3,4,4,3,5,5,3,5,4,4,5,4,4,4,5,5,4,4,5,4,5,6,4,7,4,6,4,5,5,5,6,7,6,5,5,5,7,6,10,6,7,7,5,8)
  expect_gte(fit_v("Poisson", 2, y)$likelihood, -70.8389)   # (first run: -71.2335)
})

test_that("large counts at order 3 and 4: estimates on their bounds are admissible", {
  # one coefficient ends at 0 (in the Newton method at about -1e-41)
  y <- c(15,16,19,26,16,19,15,19,24,15,18,26,26,21,22,23,25,22,22,17,25,25,16,14,23,28,24,25,23,26,16,15,11,17,21,15,22,20,18,21)
  f <- fit_v("Poisson", 3, y)
  expect_identical(f$status, "ok")
  expect_gte(f$likelihood, -104.7180)
  expect_true(all(f$par >= 0))
  skip_on_cran()
  # the innovation rate ends at its lower bound
  f <- fit_v("Poisson", 4, rep(c(10, 8), each = 40))
  expect_gte(f$likelihood, -9.8380)
  expect_gt(f$par[["lambda"]], 0)
})

test_that("a run that ends without an admissible estimate is dropped, with an error only if none is left", {
  # lambda_t = log(1 + exp(x_t' beta)) underflows to 0 at the first time points, which the likelihood does not use
  y <- c(2, 3, 3, 0, 0, 3, 0, 3, 3)
  X <- cbind(1, sin(2 * pi * (1:9) / 12))
  f <- tryCatch(fit_v("Poisson", 3, y, X, "softplus"), error = function(e) conditionMessage(e))
  if (is.character(f)) expect_match(f, "No run of the fit ended") else expect_gte(f$likelihood, -1)
})
