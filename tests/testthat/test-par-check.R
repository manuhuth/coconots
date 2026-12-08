# One admissible parameter set (coco_ho_check_par) for the fit and all generic consumers:
# simulation, bootstrap, forecasts, scores, PIT, residuals, dGP/pGP.

pc_alpha <- function(p) {      # single-lag coefficients only: many alphas at the boundary 0
  a <- rep(0, 2^p - 1)
  a[seq_len(p)] <- c(0.25, 0.15, 0.1, 0.05)[seq_len(p)]
  a
}
pc_n <- 50
pc_x <- function(n) cbind(1, sin(2 * pi / 20 * seq_len(n)))

pc_fit <- function(order, type, cov) {
  set.seed(100 + order * 10 + (type == "GP") * 5 + cov)
  gp <- type == "GP"
  a <- pc_alpha(order)
  if (!cov) {
    y <- cocoSim(type, order, c(1, a, if (gp) 0.1), pc_n)
    return(suppressWarnings(cocoReg(type, order, y, cores = 1)))
  }
  x <- pc_x(pc_n)
  y <- suppressWarnings(cocoSim(type, order, c(a, if (gp) 0.1, 0.2, 0.3), pc_n, xreg = x))
  suppressWarnings(cocoReg(type, order, y, xreg = x, cores = 1))
}

pc_consumers <- function(fit) {
  cov <- !is.null(fit$cov)
  p <- fit$order
  xc1 <- if (cov) matrix(c(1, 0.2), nrow = 1)
  xc2 <- if (cov) matrix(c(1, 0.2, 1, 0.4), nrow = 2, byrow = TRUE)
  list(
    sim = function() suppressWarnings(cocoSim(fit$type, p, coef(fit), 20, xreg = if (cov) pc_x(20),
                                              init = if (cov) fit$ts[seq_len(p)])),
    boot = function() cocoBoot(fit, numb.lags = 2, rep.Bootstrap = 3),
    pred1 = function() predict(fit, k = 1, xcast = xc1),
    predk = function() predict(fit, k = 2, number_simulations = 20, xcast = xc2),
    score = function() cocoScore(fit),
    pit = function() cocoPit(fit, J = 4),
    resid = function() cocoResid(fit),
    dGP = function() if (!cov) {
      dGP(0:3, fit$ts[seq_len(p)], coef(fit)); pGP(3, fit$ts[seq_len(p)], coef(fit))
    }
  )
}

pc_msg <- function(f) tryCatch({ suppressWarnings(f()); "ok" }, error = function(e) conditionMessage(e))

pc_fits <- list()
for (p in 1:4) for (type in c("Poisson", "GP")) for (cov in c(FALSE, TRUE)) {
  pc_fits[[sprintf("%s%d%s", type, p, if (cov) "cov" else "")]] <- local({
    if (p >= 3 && type == "GP" && cov) NULL else pc_fit(p, type, cov)
  })
}

test_that("every fitted parameter vector, boundary fits included, passes all consumers", {
  nb <- 0
  for (nm in names(pc_fits)) {
    fit <- pc_fits[[nm]]
    if (is.null(fit)) next
    cov <- !is.null(fit$cov)
    pa <- unname(coef(fit)[(if (cov) 0 else 1) + seq_len(2^fit$order - 1)])
    eta <- if (fit$type == "GP") coef(fit)[["eta"]] else 0
    if (any(pa < 1e-12) || eta < 1e-12) nb <- nb + 1
    expect_no_error(coconots:::coco_ho_check_par(pa, eta, fit$type == "GP", fit$order))
    for (cn in names(pc_consumers(fit))) {
      expect_identical(pc_msg(pc_consumers(fit)[[cn]]), "ok", info = paste(nm, cn))
    }
  }
  expect_gte(nb, 8)   # boundary fits: alpha or eta at zero, at every order
})

test_that("rates at -1e-16 from rounding and the boundary of the region are admissible", {
  # order 2: 2 alpha1 + alpha3 = 1 gives a rate of order -1e-16
  a <- c(0.3, 0.2, 0.4)
  expect_lt(min(coconots:::ho_rates(a, 2L, TRUE)), 1e-12)
  expect_no_error(coconots:::coco_ho_check_par(a, 0, FALSE, 2L, 1))
  expect_no_error(coconots:::coco_ho_check_par(c(0.4, 0.2, 0.2), 1, TRUE, 2L, 1))
  expect_length(cocoSim("Poisson", 2, c(1, a), 20), 20)
  expect_equal(sum(dGP(0:60, c(2, 1), c(1, a))), 1, tolerance = 1e-8)
  # alpha sum = 1 and eta = 1 belong to the closed set of the regression: assessment and
  # density use the limit from the inside, the simulation has no stationary law there
  expect_no_error(dGP(0:3, 2, c(1, 1, 0.2)))
  expect_equal(dGP(0:3, 2, c(1, 1 - 1e-13, 0)), dGP(0:3, 2, c(1, 1, 0)), tolerance = 1e-8)
  expect_error(cocoSim("Poisson", 1, c(1, 1), 20), "counts above 170")
})

test_that("inadmissible vectors are rejected by all consumers with the same message", {
  bad_pars <- list(
    "alpha above one" = function(p, gp) { a <- pc_alpha(p); a[1] <- 1.5; c(1, a, if (gp) 0.1) },
    "alpha negative" = function(p, gp) { a <- pc_alpha(p); a[1] <- -0.1; c(1, a, if (gp) 0.1) },
    "eta above one" = function(p, gp) c(1, pc_alpha(p), 1.5),
    "sum above one" = function(p, gp) c(1, rep(1.2 / (2^p - 1), 2^p - 1), if (gp) 0.1),
    "negative rate" = function(p, gp) {
      a <- rep(0.01, 2^p - 1); a[1] <- 0.5 + 0.2 * (p == 2); if (p == 2) a <- c(0.45, 0, 0.2)
      c(1, a, if (gp) 0.1)
    },
    "lambda zero" = function(p, gp) c(0, pc_alpha(p), if (gp) 0.1),
    "lambda negative" = function(p, gp) c(-1, pc_alpha(p), if (gp) 0.1)
  )
  expected <- c("alpha above one" = "between or equal to zero and one",
                "alpha negative" = "between or equal to zero and one",
                "eta above one" = "between or equal to zero and one",
                "sum above one" = "sum\\(alpha\\) <= 1",
                "negative rate" = "negative component rate",
                "lambda zero" = "lambda must be finite and positive",
                "lambda negative" = "lambda must be finite and positive")
  for (p in 1:4) for (type in c("GP")) {
    fit <- pc_fits[[sprintf("GP%d", p)]]
    for (nm in names(bad_pars)) {
      par <- bad_pars[[nm]](p, TRUE)
      if (p == 1 && nm %in% c("negative rate", "sum above one")) next
      bad <- fit
      bad$par[] <- par
      msgs <- vapply(pc_consumers(bad), function(f) pc_msg(f), character(1))
      msgs[["sim"]] <- pc_msg(function() cocoSim("GP", p, par, 20))
      expect_identical(length(unique(msgs)), 1L, info = paste(p, nm, paste(unique(msgs), collapse = " | ")))
      expect_match(msgs[[1]], expected[[nm]], info = paste(p, nm))
    }
  }
  # Poisson fits: eta is not part of the vector, the other checks are the same
  fit <- pc_fits[["Poisson2"]]
  bad <- fit; bad$par[2] <- 1.5
  expect_error(cocoSim("Poisson", 2, bad$par, 20), "between or equal to zero and one")
  expect_error(cocoScore(bad), "between or equal to zero and one")
  # with covariates
  fit <- pc_fits[["GP2cov"]]
  bad <- fit; bad$par[2] <- 1.5
  m <- vapply(pc_consumers(bad)[setdiff(names(pc_consumers(bad)), "dGP")], pc_msg, character(1))
  expect_identical(length(unique(m)), 1L, info = paste(m, collapse = " | "))
  expect_match(m[[1]], "between or equal to zero and one")
})
