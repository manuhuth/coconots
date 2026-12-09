# Assessment of the fits of the generic implementation (RCPP backend; every fit with legacy = FALSE,
# orders 1 to 4): one C++ pass (ho_assess) over the one-step predictive pmfs of a fitted model.

#' Columns of `ho_assess()` for the observations t = order + 1, ..., T of a fit:
#' p(x_t), sum_x p(x)^2, ranked probability score, F(x_t - 1), F(x_t),
#' conditional mean, conditional variance (NA unless `moments`; exact, not
#' truncated). `lower` is the smallest upper limit of the summation range,
#' `tol` the mass left out at most (see ho_assess).
#' @noRd
coco_ho_assess <- function(coco, lower = 0L, tol = 1e-10, moments = FALSE,
                           cores = coco_default_cores()) {
  p <- coco$order
  gp <- identical(coco$type, "GP")
  nU <- 2^p - 1
  par <- unname(coco$par)
  cov <- !is.null(coco$cov)
  alpha <- par[(if (cov) 0L else 1L) + seq_len(nU)]
  eta <- if (gp) par[(if (cov) 0L else 1L) + nU + 1L] else 0
  if (cov) {
    beta <- par[-seq_len(nU + gp)]
    lambda <- applyLinkFunctionVec(as.matrix(coco$cov) %*% beta, coco$link_function)
    lambda <- lambda[-seq_len(p)]
  } else {
    lambda <- par[1]
  }
  ok <- coco_ho_check_par(alpha, eta, gp, p, lambda)
  alpha <- ok$alpha
  eta <- ok$eta
  res <- ho_assess(p, gp, as.numeric(lambda), alpha, eta, as.integer(coco$ts),
                   as.integer(lower), tol, moments, as.integer(cores))
  coco_check_finite_pmf(res[, if (moments) 1:7 else 1:5], "predictive pmf")
  res
}

#' Sample ACFs (lags 1..nlags) of `nB` parametric bootstrap series of the fit,
#' as a nlags x nB matrix. Without covariates each series starts from the exact
#' stationary start (no burn-in); with covariates from the first `order`
#' observations, with the covariate rows of the remaining time points.
#' @noRd
coco_ho_boot_acf <- function(coco, nlags, nB) {
  p <- coco$order
  T <- length(coco$ts)
  cov <- !is.null(coco$cov)
  head <- coco$ts[seq_len(p)]
  xreg <- if (cov) as.matrix(coco$cov)[(p + 1):T, , drop = FALSE]
  y <- if (cov) {
    cbind(matrix(head, nB, p, byrow = TRUE),
          cocoSim_ho(coco$type, p, coco$par, T - p, xreg, head, coco$link_function, nrep = nB))
  } else {
    cocoSim_ho(coco$type, p, coco$par, T, nrep = nB)
  }
  coco_acf_rows(y, nlags)
}

#' Sample ACF (lags 1..nlags, as stats::acf) of every row of `y`, as a nlags x nrow(y)
#' matrix; rows are processed in blocks to bound the memory of the centred copy.
#' @noRd
coco_acf_rows <- function(y, nlags) {
  nB <- nrow(y)
  T <- ncol(y)
  out <- matrix(NA_real_, nlags, nB)
  step <- max(1L, as.integer(floor(5e6 / T)))
  for (from in seq(1L, nB, by = step)) {
    idx <- from:min(nB, from + step - 1L)
    yc <- y[idx, , drop = FALSE] - rowMeans(y[idx, , drop = FALSE])
    den <- rowSums(yc^2)
    for (k in seq_len(nlags)) {
      out[k, idx] <- rowSums(yc[, seq_len(T - k), drop = FALSE] * yc[, (k + 1L):T, drop = FALSE]) / den
    }
  }
  out
}
