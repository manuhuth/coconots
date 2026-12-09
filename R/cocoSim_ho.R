# Simulation of the general order-1 to order-4 models (src/higher_order.cpp); the default
# simulator of cocoSim() (legacy = TRUE uses cocoSim_base / cocoSim_cov at orders 1 and 2):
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
coco_ho_stationary_start <- function(lambda, alpha, eta, p, gp, n = 1L) {
  top <- 2^p
  theta <- pmax(lambda * ho_rates(alpha, p, TRUE), 0)          # by mask, index mask + 1
  tt <- seq_len(top - 1L)
  m <- theta[tt + 1L] + theta[tt + top + 1L]
  W <- matrix(0, n, length(m))                         # W_T = 0 for m_T = 0 (no draw)
  pos <- m > 0
  mm <- rep(m[pos], each = n)
  W[, pos] <- if (gp) rgenpois(n = length(mm), mm, eta) else stats::rpois(n = length(mm), mm)
  # n x p matrix, one stationary start per row
  matrix(vapply(seq_len(p), function(j) rowSums(W[, bitwAnd(tt, bitwShiftL(1L, j - 1L)) > 0, drop = FALSE]),
                numeric(n)), n, p)
}
#' Stop before simulating if the model implies counts that cannot stay below the count limit
#' COCO_MAX_COUNT (170). An upper bound m_t of the mean count is run forward over the simulated
#' steps: m_t = sum(alpha) * max(m_(t-1), ..., m_(t-p)) + lambda_t / (1 - eta), started at the
#' means `start` of the p start values (the means of the init values, or lambda_t / (1 - eta) of
#' the first p time points; the stationary mean without covariates). The bound is exact for the
#' stationary mean lambda / ((1 - sum(alpha)) (1 - eta)) and grows without limit when
#' sum(alpha) = 1 (unit root). The simulation, `cocoBoot` and the k-step `predict` stop with an error if
#' the bound is not finite or exceeds the limit at some step: without it a path whose counts grow like a
#' random walk builds ever larger recursion tables for hours before the count limit is reached.
#' The unit root is rejected whatever the horizon: 1 - sum(alpha) <= COCO_UNIT_ROOT_TOL (1e-7, the slack with which the generic fit
#' treats the constraint as active), where the stationary mean is not finite for practical purposes and the counts grow like a random walk.
#' `lambdas`: innovation rates of the simulated steps (one value and `constant = TRUE` without covariates).
#' @noRd
coco_check_sim_mean <- function(p, alpha, eta, lambdas, start, constant = FALSE) {
  s <- sum(alpha)
  inn <- lambdas / (1 - eta)
  fail <- function(msg, ...) {
    stop(paste0(sprintf("coconots: counts above %d are not supported (factorial overflow in the C++ backend); ",
                        COCO_MAX_COUNT), sprintf(msg, ...),
                sprintf(" The mean count would exceed the largest supported count %d (a simulation, bootstrap or k-step",
                        COCO_MAX_COUNT),
                " forecast cannot stay below it). Causes are an innovation rate that is too large for the count limit or",
                " autoregressive coefficients that sum to one (unit root); check the fitted parameters."), call. = FALSE)
  }
  if (1 - s <= COCO_UNIT_ROOT_TOL) {
    fail("The autoregressive coefficients sum to one (1 - sum(alpha) = %s <= %s), so the stationary mean is not finite.",
         format(1 - s, digits = 3), format(COCO_UNIT_ROOT_TOL))
  }
  if (constant) {   # constant rate: the bound is monotone in t and tends to the stationary mean
    mu <- inn / (1 - s)
    if (!is.finite(mu) || mu > COCO_MAX_COUNT || max(start) > COCO_MAX_COUNT) {
      fail("The stationary mean lambda / ((1 - sum(alpha)) (1 - eta)) = %s (sum(alpha) = %s, eta = %s).",
           format(mu, digits = 4), format(s, digits = 12), format(eta, digits = 4))
    }
    return(invisible(NULL))
  }
  m <- as.numeric(start)
  for (t in seq_along(inn)) {
    new <- s * max(m) + inn[t]
    if (!is.finite(new) || new > COCO_MAX_COUNT) {
      fail("At step %d the mean count is bounded by %s (innovation mean lambda_t / (1 - eta) = %s, sum(alpha) = %s).",
           t, format(new, digits = 4), format(inn[t], digits = 4), format(s, digits = 12))
    }
    m <- c(m[-1L], new)
  }
  invisible(NULL)
}

#' @importFrom stats rpois runif
cocoSim_ho <- function(type, order, par, length, xreg = NULL, init = NULL,
                       link_function = "log", nrep = NULL) {
  # nrep = NULL: one path (vector). nrep = n: n independent paths from one C++ call
  # (shared tables), an n x length matrix; the random numbers are drawn for all paths
  # at once (for nrep = 1 the stream is that of the single-path call).
  n <- if (is.null(nrep)) 1L else as.integer(nrep)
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
  if (!cov) {
    ok <- coco_ho_check_par(alpha, eta, gp, p, par[1])
    alpha <- ok$alpha
    eta <- ok$eta
  }

  # simulated positions: the p start values (or the last p values of init), then the rest
  size <- max(length + (if (is.null(init)) 0L else p), p)
  start <- if (!is.null(init)) init[(base::length(init) - p + 1):base::length(init)]

  # a rare history of large counts needs the table of its whole window (a few GB at order 4) for one draw:
  # allow it up to 8 GB or 40 percent of the physical memory (the evaluation limit of 2 GB applies otherwise)
  old_limit <- ho_mem_limit(8e9)
  on.exit(ho_mem_limit(old_limit), add = TRUE)

  if (!cov) {
    lambda <- par[1]
    # fail at once if the stationary mean alone needs more than the memory limit: the table of a history of
    # that size is about 2.2 (mean + 1)^(order + 1) bytes (measured at order 4); the simulation would build
    # larger and larger tables for minutes before it stops
    mu <- lambda / ((1 - sum(alpha)) * (1 - eta))
    need <- 2.2 * (mu + 1)^(p + 1)
    if (is.finite(need) && need > 8e9 && p >= 4) {
      stop(sprintf(paste("coconots: the order-%d recursion needs about %.1f GB for one evaluation at the stationary",
                         "mean %.1f, above the cap (the counts are too large for this order)"), p, need / 1e9, mu), call. = FALSE)
    }
    coco_check_sim_mean(p, alpha, eta, lambda, if (is.null(start)) 0 else start, constant = TRUE)
    data <- if (is.null(start)) coco_ho_stationary_start(lambda, alpha, eta, p, gp, n) else
      matrix(start, n, p, byrow = TRUE)
    coco_check_count_limit(data, "simulated")   # stationary mean lambda / (1 - sum(alpha)) too large
    data <- cbind(data, matrix(NA_real_, n, size - p))
    innovations <- if (gp) rgenpois(n = n * size, lambda, eta) else stats::rpois(n = n * size, lambda)
    uniform <- matrix(stats::runif(n = n * size, 0, 1), n, size)
    data <- simHOmulti(p, gp, lambda, alpha, eta, size, p, data, uniform,
                       matrix(innovations, n, size), coco_default_cores())
    coco_ho_sim_notice()
    if (!is.null(init)) data <- data[, (p + 1):base::ncol(data), drop = FALSE]
    data <- data[, seq_len(length), drop = FALSE]
    return(if (is.null(nrep)) data[1, ] else data)
  }

  xreg <- as.matrix(xreg)
  beta <- par[-seq_len(nU + gp)]
  lambdas <- simCovLambdas(xreg, beta, link_function, size, init, p, check = FALSE)
  ok <- coco_ho_check_par(alpha, eta, gp, p, lambdas)
  alpha <- ok$alpha
  eta <- ok$eta
  rows <- simCovRows(size, p, init, xreg)
  lam1 <- if (is.null(start)) applyLinkFunctionVec(xreg[seq_len(p), , drop = FALSE] %*% beta, link_function)
  coco_check_sim_mean(p, alpha, eta, lambdas[rows][seq_len(size - p)],
                      if (is.null(start)) lam1 / (1 - eta) else start)
  data <- if (is.null(start)) {
    lam0 <- rep(lam1, each = n)
    matrix(if (gp) rgenpois(n = n * p, lam0, eta) else stats::rpois(n = n * p, lam0), n, p)
  } else matrix(start, n, p, byrow = TRUE)
  data <- cbind(data, matrix(NA_real_, n, size - p))
  nl <- base::length(lambdas)
  lam_rep <- rep(lambdas, each = n)
  innovations <- matrix(if (gp) rgenpois(n = n * nl, lam_rep, eta) else
    stats::rpois(n = n * nl, lam_rep), n, nl)
  uniform <- matrix(stats::runif(n = n * size, 0, 1), n, size)
  data <- simHOcovmulti(p, gp, alpha, eta, beta, size, p, data, xreg[rows, , drop = FALSE],
                        uniform, innovations[, rows, drop = FALSE], link_function, coco_default_cores())
  coco_ho_sim_notice()
  if (is.null(init)) {
    warning("No burn-in period is specified using the init argument. Hence, the resulting simulated time series might not be stationary. You can add a custom burn-in period by passing it to the init argument. This could be, for example, done by simulating a burn-in period with appropriate covariates using cocoSim and passing the resulting time series to the init argument of a new cocoSim run.")
    data <- data[, seq_len(length), drop = FALSE]
  } else {
    data <- data[, (p + 1):base::ncol(data), drop = FALSE]
  }
  if (is.null(nrep)) data[1, ] else data
}
