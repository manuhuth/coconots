# Threads of the covariate likelihood depend on the size of the problem, results never on the number of threads
test_that("covariate fits are identical for any number of threads", {
  set.seed(3)
  for (o in 1:2) {
    n <- 150
    x <- matrix(1 + 0.5 * sin(seq_len(n) / 10), ncol = 1)
    na <- 2^o - 1
    y <- suppressWarnings(cocoSim("GP", o, c(rep(0.3 / na, na), 0.1, log(2)), n, xreg = x))
    f1 <- suppressWarnings(cocoReg("GP", o, y, xreg = x, cores = 1))
    f4 <- suppressWarnings(cocoReg("GP", o, y, xreg = x, cores = 4))
    expect_identical(f1$par, f4$par)
    expect_identical(f1$likelihood, f4$likelihood)
    expect_identical(f1$se, f4$se)
  }
})

test_that("ho_acf_rows equals the R computation (constant rows give NaN as before)", {
  ref <- function(y, nlags) {
    T <- ncol(y)
    yc <- y - rowMeans(y)
    den <- rowSums(yc^2)
    sapply(seq_len(nlags), function(k) rowSums(yc[, seq_len(T - k), drop = FALSE] * yc[, (k + 1L):T, drop = FALSE]) / den)
  }
  set.seed(4)
  y <- matrix(rpois(60 * 80, 4), 60)
  y[3, ] <- 2L
  expect_identical(t(coconots:::ho_acf_rows(y, 12)), unname(ref(y, 12)))
  expect_error(coconots:::ho_acf_rows(y, 80))
})
