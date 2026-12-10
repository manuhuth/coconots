# print, summary and plot methods of all result classes

local_objects <- function() {
  set.seed(4711)
  x <- cocoSim(order = 1, type = "Poisson", par = c(1.2, 0.4), length = 120)
  fit <- cocoReg("Poisson", 1, x, cores = 1)
  list(
    coco = fit,
    cocoBoot = cocoBoot(fit, rep.Bootstrap = 50, numb.lags = 5),
    cocoPit = cocoPit(fit, J = 5),
    cocoResid = cocoResid(fit),
    cocoScore = cocoScore(fit),
    cocoSoc = suppressWarnings(cocoSoc(x, models = "Poisson", print.progress = FALSE, order = 1:2, cores = 1)),
    cocoForecast = predict(fit, k = 1)[[1]],
    cocoForecastCollection = predict(fit, k = 3, number_simulations = 100),
    x = x
  )
}

objs <- local_objects()
classes <- setdiff(names(objs), "x")

test_that("print gives plain text, returns its argument invisibly and opens no graphics device", {
  for (cl in classes) {
    obj <- objs[[cl]]
    before <- grDevices::dev.list()
    v <- NULL
    out <- capture.output(v <- withVisible(print(obj)))
    expect_true(length(out) >= 2, info = cl)
    expect_false(v$visible, info = cl)
    expect_identical(v$value, obj, info = cl)
    expect_identical(grDevices::dev.list(), before, info = cl)
    expect_false(any(grepl("\033", out, fixed = TRUE)), info = cl)  # no colour codes in captured output
  }
})

test_that("summary returns summary.<class> whose print differs from print", {
  for (cl in classes) {
    s <- summary(objs[[cl]])
    expect_s3_class(s, paste0("summary.", cl))
    out_s <- capture.output(v <- withVisible(print(s)))
    expect_false(v$visible, info = cl)
    expect_false(identical(out_s, capture.output(print(objs[[cl]]))), info = cl)
  }
})

test_that("autoplot returns a ggplot and plot draws it", {
  for (cl in setdiff(classes, "cocoForecastCollection")) {
    p <- autoplot(objs[[cl]])
    expect_s3_class(p, "ggplot")
  }
  p <- autoplot(objs$cocoForecastCollection)
  expect_s3_class(p, "ggplot")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  for (cl in classes) {
    v <- NULL
    expect_no_error(v <- withVisible(plot(objs[[cl]])))
    expect_false(v$visible, info = cl)
  }
})

test_that("plot.coco draws all panels in one figure without waiting for input", {
  p <- autoplot(objs$coco, which = "all")
  expect_s3_class(p, "patchwork")
  expect_s3_class(autoplot(objs$coco, which = "residuals"), "ggplot")
  expect_s3_class(autoplot(objs$coco, which = "acf"), "ggplot")
  expect_error(autoplot(objs$coco, which = "x"), "Invalid 'which'")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_warning(plot(objs$coco))
  expect_warning(plot(objs$coco, interactive = TRUE), "deprecated")
})

test_that("cocoScore keeps its elements and adds the scores of the observations", {
  s <- objs$cocoScore
  expect_s3_class(s, "cocoScore")
  expect_true(all(c("log.score", "quad.score", "rps.score", "aic", "bic") %in% names(s)))
  o <- s$obs.scores
  expect_equal(nrow(o), length(objs$x) - 1)
  expect_equal(mean(o$log), s$log.score)
  expect_equal(mean(o$quad), s$quad.score)
  expect_equal(mean(o$rps), s$rps.score)
  expect_equal(objs$cocoSoc$scores_list$PAR1$log.score, objs$cocoSoc$scores_df[1, "Logarithmic Score"])
  ss <- summary(s)
  expect_equal(dim(ss$table), c(3, 7))
})

test_that("the summary of a fit holds the coefficient table and the scores on request", {
  s <- summary(objs$coco)
  expect_equal(rownames(s$coefficients), c("lambda", "alpha"))
  expect_equal(unname(s$coefficients[, "Estimate"]), unname(objs$coco$par))
  expect_output(print(s), "Std. Error")
  expect_output(print(summary(objs$coco, score = TRUE)), "Logarithmic score")
})

test_that("cocoSoc plot compares the criteria across the orders", {
  p <- autoplot(objs$cocoSoc)
  expect_equal(nlevels(p$data$Criterion), 5)
  expect_output(print(summary(objs$cocoSoc)), "lowest value")
})
