# Evaluation of the likelihood, gradient and Hessian of orders 3/4 (src/higher_order.cpp): children of the
# backward pass in blocks, Hessian columns in blocks of tangents, message for expensive fits.

fd_grad <- function(pr, q, gp, X = NULL, link = "log", h = 1e-6) {
  vapply(seq_along(q), function(i) {
    e <- replace(q * 0, i, h)
    (ho_eval(pr, q + e, TRUE, gp, X, link, "adjoint")$gradient -
       ho_eval(pr, q - e, TRUE, gp, X, link, "adjoint")$gradient)[seq_along(q)] / (2 * h)
  }, numeric(length(q)))
}

test_that("the Hessian by blocks of tangents is the Jacobian of the gradient (n >= 5), also with covariates", {
  set.seed(11)
  for (p in 2:3) {
    y <- as.integer(rpois(60, 4) + rep(c(0, 3), 30))
    nU <- 2^p - 1
    q <- c(1.2, rep(0.5 / nU, nU), 0.15)
    pr <- ho_new(y, p)
    H <- ho_eval(pr, q, TRUE, TRUE, grad = "hessian", cores = 1)$hessian
    expect_equal(H, t(H))
    expect_equal(H, fd_grad(pr, q, TRUE), tolerance = 1e-5)
    X <- cbind(sin(seq_along(y) / 5))
    qc <- c(rep(0.5 / nU, nU), 0.15, 0.4)
    Hc <- ho_eval(pr, qc, TRUE, TRUE, X, "softplus", "hessian", cores = 1)$hessian
    expect_equal(Hc, fd_grad(pr, qc, TRUE, X, "softplus"), tolerance = 1e-5)
  }
})

test_that("Hessian and gradient do not depend on the number of threads", {
  set.seed(12)
  y <- as.integer(rpois(80, 5))
  pr <- ho_new(y, 3L)
  q <- c(1.5, rep(0.07, 7), 0.1)
  a <- ho_eval(pr, q, TRUE, TRUE, grad = "hessian", cores = 1)
  b <- ho_eval(pr, q, TRUE, TRUE, grad = "hessian", cores = 2)
  expect_identical(a, b)
})

test_that("the gradient of an order-4 model with a rate pattern that has many children matches differences", {
  set.seed(13)
  y <- as.integer(rpois(40, 3))
  pr <- ho_new(y, 4L)
  q <- c(1, rep(0.04, 15))
  g <- ho_eval(pr, q, TRUE, FALSE)$gradient
  f <- function(i, h) ho_eval(pr, replace(q, i, q[i] + h), TRUE, FALSE, grad = "none")$value
  for (i in c(1, 2, 9, 16)) expect_equal(g[i], (f(i, 1e-6) - f(i, -1e-6)) / 2e-6, tolerance = 1e-5)
})

test_that("the cost note appears only for expensive fits", {
  expect_silent(coconots:::coco_ho_cost_note(1, 3))
  expect_message(coconots:::coco_ho_cost_note(10, 4), "order-4")
  expect_equal(suppressMessages(coconots:::coco_ho_cost_note(12, 3)), 12 * 20 / 60)
  expect_equal(suppressMessages(coconots:::coco_ho_cost_note(0.2, 2)), 0.2 * 3 * 300 / 60)
  expect_no_message(suppressWarnings(cocoReg("Poisson", 3, as.integer(rpois(40, 2)), cores = 1L)))
})
