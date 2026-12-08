# Simulation of the general order-3 and order-4 models (src/higher_order.cpp; internally
# also at orders 1 and 2):
# inverse transform of the carried-over part R given the last `order` values,
# plus a (Generalized) Poisson innovation; same conventions (init, random
# number order) as cocoSim_base / cocoSim_cov. Without covariates and init the
# first `order` values are an exact draw from the stationary window law and
# there is no burn-in; with covariates the behaviour is that of cocoSim_cov.

#' First `p` values from the stationary law of the order-p window model:
#' X_j = sum of the independent components W_T ~ GP(m_T, eta), T a nonempty
#' subset of the lags 1..p containing j, m_T = theta_T + theta_{T + {p+1}}
#' (the rates of the margin of the first p window elements). X_j has the
#' marginal GP(mu, eta), mu = lambda / (1 - sum(alpha)).
#' @noRd
coco_ho_stationary_start <- function(lambda, alpha, eta, p, gp) {
  top <- 2^p
  theta <- lambda * ho_rates(alpha, p, TRUE)          # by mask, index mask + 1
  tt <- seq_len(top - 1L)
  m <- theta[tt + 1L] + theta[tt + top + 1L]
  W <- numeric(length(m))                              # W_T = 0 for m_T = 0 (no draw)
  pos <- m > 0
  W[pos] <- if (gp) rgenpois(n = sum(pos), m[pos], eta) else stats::rpois(n = sum(pos), m[pos])
  vapply(seq_len(p), function(j) sum(W[bitwAnd(tt, bitwShiftL(1L, j - 1L)) > 0]), numeric(1))
}
#' Error unless alpha (lag-set coefficients) and eta are admissible for the order-p
#' model: in [0, 1), sum(alpha) < 1, nonnegative component rates (up to 1e-7, the
#' tolerance of the fit; as in the C++ simulator).
#' @noRd
coco_ho_check_par <- function(alpha, eta, gp, p) {
  if (any(alpha < 0) || any(alpha >= 1)) stop("The alpha parameters must be within the unit interval")
  if (gp && (eta < 0 || eta >= 1)) stop("eta must be within the unit interval")
  if (sum(alpha) >= 1) stop("The condition sum(alpha) < 1 is not satisfied")
  if (any(ho_rates(alpha, p, TRUE)[-1] < -1e-7)) {
    stop(sprintf(paste("The alpha parameters imply a negative component rate for order %d",
                       "(they are outside the admissible region)"), p))
  }
  invisible(NULL)
}

#' @importFrom stats rpois runif
cocoSim_ho <- function(type, order, par, length, xreg = NULL, init = NULL,
                       link_function = "log") {
  p <- as.integer(order)
  if (!(identical(type, "Poisson") || identical(type, "GP"))) {
    stop("Option 'type' must be either Poisson or GP")
  }
  if (!is.numeric(length) || base::length(length) != 1 || is.na(length) ||
      length != round(length) || length < 1) {
    stop("The value of 'length' must be a positive integer value")
  }
  if (!is.null(init) && base::length(init) < p) {
    stop(sprintf("Option 'init' must contain at least %d values (the order of the model)", p))
  }
  gp <- identical(type, "GP")
  nU <- 2^p - 1
  cov <- !is.null(xreg)
  if (!is.numeric(par)) stop("Option 'par' must be a numeric vector")
  k <- if (cov) ncol(xreg) else 0L
  n_expected <- (if (cov) 0L else 1L) + nU + gp + k
  if (length(par) != n_expected) {
    stop(sprintf("Number of parameters must equal %d for the %s %d model%s", n_expected, type, p,
                 if (cov) sprintf(" with %d covariates", k) else ""))
  }
  o <- if (cov) 0L else 1L
  alpha <- par[o + seq_len(nU)]
  eta <- if (gp) par[o + nU + 1L] else 0
  coco_ho_check_par(alpha, eta, gp, p)

  # simulated positions: the p start values (or the last p values of init), then the rest
  size <- max(length + (if (is.null(init)) 0L else p), p)
  start <- if (!is.null(init)) init[(base::length(init) - p + 1):base::length(init)]

  if (!cov) {
    lambda <- par[1]
    if (lambda <= 0) stop("lambda must be a positive reel number")
    data <- if (is.null(start)) coco_ho_stationary_start(lambda, alpha, eta, p, gp) else start
    data <- c(data, rep(NaN, size - p))
    innovations <- if (gp) rgenpois(n = size, lambda, eta) else stats::rpois(n = size, lambda)
    uniform <- stats::runif(n = size, 0, 1)
    data <- simHO(p, gp, lambda, alpha, eta, size, p, data, uniform, innovations)
    if (!is.null(init)) data <- data[(p + 1):base::length(data)]
    return(data[seq_len(length)])
  }

  xreg <- as.matrix(xreg)
  beta <- par[-seq_len(nU + gp)]
  lambdas <- simCovLambdas(xreg, beta, link_function, size, init, p)
  data <- start
  if (is.null(data)) {
    lam0 <- applyLinkFunctionVec(xreg[seq_len(p), , drop = FALSE] %*% beta, link_function)
    data <- if (gp) rgenpois(n = p, lam0, eta) else stats::rpois(n = p, lam0)
  }
  data <- c(data, rep(NaN, size - p))
  innovations <- if (gp) rgenpois(n = base::length(lambdas), lambdas, eta) else
    stats::rpois(n = base::length(lambdas), lambdas)
  uniform <- stats::runif(n = size, 0, 1)
  rows <- simCovRows(size, p, init, xreg)
  data <- simHOcov(p, gp, alpha, eta, beta, size, p, data, xreg[rows, , drop = FALSE],
                   uniform, innovations[rows], link_function)
  if (is.null(init)) {
    warning("No burn-in period is specified using the init argument. Hence, the resulting simulated time series might not be stationary. You can add a custom burn-in period by passing it to the init argument. This could be, for example, done by simulating a burn-in period with appropriate covariates using cocoSim and passing the resulting time series to the init argument of a new cocoSim run.")
    return(data[seq_len(length)])
  }
  data[(p + 1):base::length(data)]
}
