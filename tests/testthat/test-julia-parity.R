# Parity of the Julia backend (Coconots.jl, generic implementation) with the RCPP backend for orders 1 to 4,
# Poisson and Generalized Poisson, with and without covariates: fit, scores, PIT, residuals and one-step
# forecast to numerical precision; bootstrap and k-step forecast (simulation based) in shape and rough
# distribution. At most 2 Julia threads (helper-julia.R).

parity_case <- function(type, order, cov) {
  gp <- type == "GP"
  nU <- 2^order - 1
  alpha <- rep(c(0.12, 0.06, 0.04, 0.02)[order], nU)
  n <- 120
  xreg <- if (cov) cbind(1, sin(2 * pi * (1:n) / 12)) else NULL
  par <- c(if (!cov) 0.9, alpha, if (gp) 0.15, if (cov) c(0.3, 0.3))
  set.seed(1000 * order + 10 * gp + cov)
  data <- cocoSim(type, order, par, n, xreg = xreg, init = if (cov) rep(1, order))
  list(type = type, order = order, data = data, xreg = xreg)
}

collect_warnings <- function(expr) {
  w <- character(0)
  val <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, conditionMessage(c))
    invokeRestart("muffleWarning")
  })
  list(value = val, warnings = sort(unique(w)))
}

test_that("Julia and RCPP fits, assessment and forecasts agree for orders 1 to 4", {
  skip_on_cran()
  skip_if_no_julia()
  for (order in 1:4) for (type in c("Poisson", "GP")) for (cov in c(FALSE, TRUE)) {
    label <- sprintf("%s order %d covariates %s", type, order, cov)
    cs <- parity_case(type, order, cov)
    args <- list(type = cs$type, order = cs$order, data = cs$data, xreg = cs$xreg)
    rc <- collect_warnings(do.call(cocoReg, c(args, list(julia_installed = TRUE))))
    jl <- collect_warnings(do.call(cocoReg, c(args, list(julia = TRUE))))
    fr <- rc$value
    fj <- jl$value

    # fit: coefficients (tolerance max(1e-5, 4e-3 se)), log-likelihood, status, NA pattern, warnings
    expect_identical(names(fj$par), names(fr$par), info = label)
    tol <- pmax(1e-5, 4e-3 * ifelse(is.na(fr$se), 0, fr$se))
    expect_true(all(abs(fj$par - fr$par) <= tol), info = label)
    expect_lt(abs(fj$likelihood - fr$likelihood), 1e-6 * max(1, abs(fr$likelihood)), label = label)
    expect_identical(fj$status, fr$status, info = label)
    expect_identical(is.na(fj$se), is.na(fr$se), info = label)
    expect_identical(fj$legacy, FALSE)
    expect_identical(jl$warnings, rc$warnings, info = label)

    # assessment of the same fit by both backends (1e-10)
    sr <- cocoScore(fr)
    sj <- cocoScore(fr, julia = TRUE)
    expect_equal(unlist(sj[c("log.score", "quad.score", "rps.score")]),
                 unlist(sr[c("log.score", "quad.score", "rps.score")]), tolerance = 1e-10, info = label)
    pr <- cocoPit(fr)
    pj <- cocoPit(fr, julia = TRUE)
    expect_equal(pj[["PIT values"]], pr[["PIT values"]], tolerance = 1e-10, info = label)
    expect_identical(pj$J, pr$J)
    expect_equal(pj$p_value, pr$p_value, tolerance = 1e-8, info = label)
    rr <- cocoResid(fr)
    rj <- cocoResid(fr, julia = TRUE)
    expect_equal(rj$fitted, rr$fitted, tolerance = 1e-10, info = label)
    expect_equal(rj$cond.var, rr$cond.var, tolerance = 1e-10, info = label)
    xcast <- if (cov) matrix(c(1, 0.5, 1, -0.5, 1, 0), 3, 2, byrow = TRUE) else NULL
    or <- predict(fr, k = 1, xcast = xcast[1, , drop = FALSE], max = 15)[[1]]
    oj <- predict(fr, k = 1, xcast = xcast[1, , drop = FALSE], max = 15, julia = TRUE)[[1]]
    expect_equal(oj$density, or$density, tolerance = 1e-10, info = label)

    # bootstrap and k-step forecast: shapes and rough distribution
    br <- cocoBoot(fr, numb.lags = 3, rep.Bootstrap = 300)
    bj <- cocoBoot(fr, numb.lags = 3, rep.Bootstrap = 300, julia = TRUE)
    expect_identical(dim(bj$confidence), dim(br$confidence))
    expect_true(all(bj$confidence$X2.5. < bj$confidence$X97.5., na.rm = TRUE))
    expect_lt(max(abs(unlist(bj$confidence) - unlist(br$confidence)), na.rm = TRUE), 0.2, label = label)
    kr <- predict(fr, k = 3, number_simulations = 500, xcast = xcast)
    kj <- predict(fr, k = 3, number_simulations = 500, xcast = xcast, julia = TRUE)
    expect_length(kj, 3)
    for (i in 1:3) {
      expect_equal(sum(kj[[i]]$density), 1, tolerance = 1e-6)
      expect_lt(abs(kj[[i]]$mean - kr[[i]]$mean), 0.5, label = label)
    }
    o1 <- predict(fr, k = 1, xcast = xcast[1, , drop = FALSE])[[1]]   # step 1 is exact, not simulated
    expect_equal(kj[[1]]$density, o1$density, tolerance = 1e-6, info = label)
  }
})

test_that("Julia fits pass legacy through and set the layout of the R package", {
  skip_on_cran()
  skip_if_no_julia()
  set.seed(7)
  data <- cocoSim("GP", 2, c(1, 0.2, 0.1, 0.2, 0.2), 150)
  fj <- cocoReg("GP", 2, data, julia = TRUE, legacy = TRUE)
  fr <- cocoReg("GP", 2, data, legacy = TRUE)
  expect_true(fj$legacy)
  expect_identical(names(fj$par), names(fr$par))
  expect_lt(abs(fj$likelihood - fr$likelihood), 1e-3)
  expect_error(cocoReg("GP", 3, data, julia = TRUE, legacy = TRUE), "orders 1 and 2")
  sj <- cocoSim("Poisson", 3, c(1, rep(0.05, 7)), 40, julia = TRUE, julia_seed = 1)
  expect_length(sj, 40)
})

test_that("the default Julia thread count is the default number of cores", {
  old <- Sys.getenv("JULIA_NUM_THREADS", unset = NA)
  on.exit(if (is.na(old)) Sys.unsetenv("JULIA_NUM_THREADS") else Sys.setenv(JULIA_NUM_THREADS = old))
  Sys.unsetenv("JULIA_NUM_THREADS")
  coconots:::set_julia_threads()
  expect_identical(Sys.getenv("JULIA_NUM_THREADS"), as.character(coconots:::coco_default_cores()))
  Sys.setenv(JULIA_NUM_THREADS = "2")
  coconots:::set_julia_threads()
  expect_identical(Sys.getenv("JULIA_NUM_THREADS"), "2")
})
