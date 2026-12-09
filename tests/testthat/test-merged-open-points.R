# Interactions of the branches: threaded table fill with the resampling functions, extra starts of the fit, cost message.

test_that("coco_default_cores is at most 2 under _R_CHECK_LIMIT_CORES_", {
  old <- Sys.getenv("_R_CHECK_LIMIT_CORES_", NA)
  Sys.setenv(`_R_CHECK_LIMIT_CORES_` = "TRUE")
  on.exit(if (is.na(old)) Sys.unsetenv("_R_CHECK_LIMIT_CORES_") else Sys.setenv(`_R_CHECK_LIMIT_CORES_` = old))
  expect_lte(coconots:::coco_default_cores(), 2L)
})

test_that("cocoSim, cocoBoot and predict(k > 1) give the same draws for 1 and 4 threads", {
  skip_on_cran()
  set.seed(11)
  y <- cocoSim(order = 3, type = "GP", par = c(1.5, rep(0.08, 7), 0.1), length = 120)
  fit <- suppressWarnings(cocoReg(type = "GP", order = 3, data = y))
  run <- function(cores) {
    testthat::local_mocked_bindings(coco_default_cores = function() cores, .package = "coconots")
    set.seed(5)
    s <- cocoSim(order = 3, type = "GP", par = coef(fit), length = 60)
    set.seed(6)
    b <- cocoBoot(fit, rep.Bootstrap = 20, numb.lags = 5)
    set.seed(7)
    pr <- predict(fit, k = 3, number_simulations = 100)
    b <- unclass(b); b$duration <- NULL
    list(s, b, pr[[3]])
  }
  r1 <- run(1L)
  r4 <- run(4L)
  expect_equal(r1[[1]], r4[[1]])
  expect_equal(r1[[2]], r4[[2]])
  expect_equal(r1[[3]], r4[[3]])
})

test_that("a regular fit is silent, prints the cost message at most once and makes at most five starts", {
  skip_on_cran()
  set.seed(3)
  y <- cocoSim(order = 2, type = "GP", par = c(1.5, 0.3, 0.2, 0.0, 0.1), length = 150)
  orig <- coconots:::coco_ho_start
  starts <- 0L
  notes <- 0L
  testthat::local_mocked_bindings(
    coco_ho_start = function(...) { starts <<- starts + 1L; orig(...) },
    coco_ho_cost_note = function(...) { notes <<- notes + 1L; invisible(0) },
    .package = "coconots")
  expect_no_message(suppressWarnings(cocoReg(type = "GP", order = 2, data = y)))
  expect_equal(notes, 1L)
  expect_lte(starts, 5L)
})
