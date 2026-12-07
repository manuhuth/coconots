# Fit of the general order-3 and order-4 models (see src/higher_order.cpp; internally
# also usable at orders 1 and 2, for comparison with the dedicated implementations).
#
# The likelihood is maximised over the box coordinates: the fractions u_T in
# [1e-8, 1 - 1e-8] of the pattern rates that enter the next observation (one per
# nonempty lag pattern T), lambda >= 1e-8, eta in [1e-8, 1 - 1e-8]; the
# regression coefficients beta are free. Box-constrained L-BFGS-B uses the exact
# gradient of the C++ recursion (adjoint); the fit is certified by the bound-aware
# check of coco_fit_lbfgsb_checked() (exact forward-over-adjoint Hessian,
# ho_eval(..., grad = "hessian")). Standard errors come from the exact Hessian in
# the natural parameters.

# L-BFGS-B memory (optim's default is 5): the likelihood is flat towards the
# boundary of the admissible set (coefficients near zero); a longer memory needs
# fewer evaluations at the same optimum.
coco_ho_lmm <- 20L

#' Names of the lag-set coefficients of the order-p model (by size, then
#' lexicographic): alpha_1, alpha_2, ..., alpha_12, ...
#' @noRd
coco_ho_alpha_names <- function(p) {
  vapply(ho_lagsets(p), function(m) {
    paste0("alpha_", paste(which(bitwAnd(m, bitwShiftL(1L, 0:(p - 1L))) > 0), collapse = ""))
  }, character(1))
}

#' Mask (of the window set {p+1} and p+1-l, l in the lag set) of each alpha
#' @noRd
coco_ho_alpha_masks <- function(p) {
  vapply(ho_lagsets(p), function(m) {
    lags <- which(bitwAnd(m, bitwShiftL(1L, 0:(p - 1L))) > 0)
    as.integer(2^p + sum(2^(p - lags)))
  }, integer(1))
}

#' Parameter names of coco$par for the order-3/4 models
#' @noRd
coco_ho_par_names <- function(p, gp, k = 0L) {
  c(if (k == 0L) "lambda", coco_ho_alpha_names(p), if (gp) "eta",
    if (k > 0L) paste0("beta", seq_len(k)))
}

#' Natural parameters (layout of coco$par) to unconstrained coordinates z
#' (logit of the fractions, log lambda, logit eta) or, with box = TRUE, to the
#' box coordinates (fractions u, lambda, eta; start values kept 1e-6 inside).
#' @noRd
coco_ho_nat_to_z <- function(nat, p, gp, cov, box = FALSE) {
  nU <- 2^p - 1
  top <- 2^p
  o <- if (cov) 0L else 1L
  alpha <- nat[o + seq_len(nU)]
  if (any(alpha < 0) || sum(alpha) >= 1) {
    stop("The alpha parameters of 'start' must be nonnegative with sum below one")
  }
  rates <- ho_rates(alpha, p, TRUE)
  if (any(rates[-1] < 0)) {
    stop("The alpha parameters of 'start' imply a negative component rate (outside the admissible region)")
  }
  tt <- seq_len(top - 1L)
  u <- rates[tt + top + 1L] / (rates[tt + 1L] + rates[tt + top + 1L])
  u[!is.finite(u)] <- 0.5   # both rates of the pair are zero
  u <- pmin(pmax(u, 1e-6), 1 - 1e-6)
  z <- if (box) c(if (!cov) nat[1], u) else c(if (!cov) log(nat[1]), stats::qlogis(u))
  o <- o + nU
  if (gp) {
    e <- min(max(nat[o + 1L], 1e-6), 1 - 1e-6)
    z <- c(z, if (box) e else stats::qlogis(e))
    o <- o + 1L
  }
  c(z, nat[-seq_len(o)])
}

#' Unconstrained (or box) coordinates to natural parameters
#' @noRd
coco_ho_z_to_nat <- function(z, p, gp, cov, box = FALSE) {
  nU <- 2^p - 1
  top <- 2^p
  o <- if (cov) 0L else 1L
  rates <- ho_rates(z[o + seq_len(nU)], p, FALSE, box)
  mu <- sum(rates[(top + 1L):(2L * top)])
  alpha <- rates[coco_ho_alpha_masks(p) + 1L] / mu
  o <- o + nU
  nat <- c(if (!cov) (if (box) z[1] else exp(z[1])), alpha)
  if (gp) {
    nat <- c(nat, if (box) z[o + 1L] else stats::plogis(z[o + 1L]))
    o <- o + 1L
  }
  c(nat, z[-seq_len(o)])
}

#' Moment-based starting values (natural parameters): eta and the marginal
#' mean from the sample mean and variance, the coefficients of the single-lag
#' sets from the sample autocorrelations at lags 1..p, 0.01 on all other sets
#' (rescaled and halved until the derived rates are positive), and for
#' covariates the GLM-based beta of cocoReg_cov (rescaled to the innovation
#' rate).
#' @noRd
coco_ho_start <- function(y, p, gp, X, link_function, b.beta) {
  ybar <- mean(y)
  v <- stats::var(y)
  eta <- 0
  if (gp) {
    eta <- 1 - sqrt(ybar / v)
    eta <- if (is.finite(eta)) min(max(eta, 0.01), 0.9) else 0.01
  }
  rho <- stats::acf(y, lag.max = p, plot = FALSE)$acf[2:(p + 1L)]
  rho[!is.finite(rho)] <- 0
  ls <- ho_lagsets(p)
  alpha <- rep(0.01, length(ls))
  single <- which(ls %in% bitwShiftL(1L, 0:(p - 1L)))
  alpha[single] <- pmin(pmax(rho[match(ls[single], bitwShiftL(1L, 0:(p - 1L)))], 0.02), 0.8)
  if (sum(alpha) > 0.9) alpha <- alpha * 0.9 / sum(alpha)
  for (i in seq_len(40)) {
    if (all(ho_rates(alpha, p, TRUE)[-1] > 1e-8)) break
    alpha <- alpha * 0.5
  }
  if (is.null(X)) {
    return(c(max(ybar * (1 - eta) * (1 - sum(alpha)), 1e-3), alpha, if (gp) eta))
  }
  fallback <- if (link_function == "log") {
    stats::glm.fit(X, y, family = stats::poisson())$coefficients
  } else {
    b <- stats::lm.fit(X, y)$coefficients
    b[b <= 0] <- 1e-5
    b
  }
  beta <- covariateStartingValues(y, X, link_function, (1 - sum(alpha)) * (1 - eta),
                                  fallback, b.beta)
  c(alpha, if (gp) eta, as.numeric(beta))
}

cocoReg_ho <- function(type, order, data, xreg = NULL, start = NULL, b.beta = -10,
                       link_function = "log", cores = 1) {
  start_time <- Sys.time()
  if (is.data.frame(data)) data <- as.matrix(data)
  if (is.data.frame(xreg)) xreg <- as.matrix(xreg)
  y <- as.numeric(data)
  if (anyNA(y) || any(y < 0) || any(y != round(y))) {
    stop("For orders 3 and 4 the data must be nonnegative integer counts without missing values")
  }
  p <- as.integer(order)
  gp <- identical(type, "GP")
  cov <- !is.null(xreg)
  nU <- 2^p - 1
  X <- NULL
  if (cov) {
    X <- data.matrix(xreg)
    if (nrow(X) != length(y)) stop("xreg must have one row per observation")
    if (!(link_function %in% c("log", "identity", "relu", "softplus"))) {
      stop("Choose either identity, log, relu, or softplus as link function.")
    }
  }
  k <- if (cov) ncol(X) else 0L
  n_par <- (if (cov) 0L else 1L) + nU + gp + k

  prob <- ho_new(as.integer(y), p)
  # box coordinates: lambda (no covariates), the fractions u_T, eta (GP), beta
  eval_b <- function(q, grad) {
    ho_eval(prob, q, FALSE, gp, X, link_function, grad, cores, TRUE)
  }
  eval_nat <- function(par, grad) {
    ho_eval(prob, par, TRUE, gp, X, link_function, grad, cores)
  }

  if (is.null(start)) {
    nat0 <- coco_ho_start(y, p, gp, X, link_function, b.beta)
  } else {
    if (length(start) != n_par) {
      stop(sprintf("Number of initial starting values must equal %d for the %s %d model%s",
                   n_par, type, p, if (cov) sprintf(" with %d covariates", k) else ""))
    }
    nat0 <- as.numeric(start)
  }
  q0 <- coco_ho_nat_to_z(nat0, p, gp, cov, box = TRUE)
  if (!is.finite(eval_b(q0, "none")$value)) {
    stop("The likelihood is not finite at the starting values")
  }

  f <- function(q) eval_b(q, "none")$value
  fg <- function(q) eval_b(q, "adjoint")
  gr <- function(q) fg(q)$gradient
  fgh <- function(q) eval_b(q, "hessian")
  # simple bounds q >= lo0 (rows e_i, ci = lo0) and q <= up0 (rows -e_i); the
  # helpers move them inward by margin = 1e-8
  lo0 <- c(if (!cov) 0, rep(0, nU), if (gp) 0, rep(-Inf, k))
  up0 <- c(if (!cov) Inf, rep(1, nU), if (gp) 1, rep(Inf, k))
  margin <- 1e-8
  lo <- lo0 + margin
  up <- up0 - margin
  # L-BFGS-B and the bound-aware optimality check of coco_fit_lbfgsb_checked()
  # (KKT conditions on active bounds, positive definite reduced Hessian, Newton
  # decrement) for the coordinates `free`, the others kept at q[-free]; no
  # fallback (derivs is NULL if the check failed)
  fit_box <- function(q, free) {
    emb <- function(v) { x <- q; x[free] <- v; x }
    ui <- matrix(0, 0, length(free))
    ci <- numeric(0)
    for (i in seq_along(free)) {
      e <- numeric(length(free))
      e[i] <- 1
      if (is.finite(lo0[free[i]])) { ui <- rbind(ui, e); ci <- c(ci, lo0[free[i]]) }
      if (is.finite(up0[free[i]])) { ui <- rbind(ui, -e); ci <- c(ci, -up0[free[i]]) }
    }
    r <- coco_fit_lbfgsb_checked(
      q[free], function(v) f(emb(v)), function(v) gr(emb(v))[free],
      function(v) {
        h <- fgh(emb(v))
        list(value = h$value, gradient = h$gradient[free], hessian = h$hessian[free, free, drop = FALSE])
      }, ui, ci, fallback = function() NULL,
      fg = function(v) { h <- fg(emb(v)); list(value = h$value, gradient = h$gradient[free]) },
      lmm = coco_ho_lmm)
    if (!is.null(r$fit)) r$fit$par <- emb(as.numeric(unlist(r$fit$par, use.names = FALSE)))
    r
  }
  opt <- fit_box(q0, seq_len(n_par))
  if (is.null(opt$fit)) stop("The optimisation failed to evaluate the likelihood")
  q <- opt$fit$par
  certified <- !is.null(opt$derivs)
  # Bound polish: coordinates within 1e-6 of a bound whose gradient points out
  # of the box are put on the bound and the free coordinates are re-optimised
  # (L-BFGS-B can stop just short of a bound); kept if not worse and the KKT
  # signs of the fixed coordinates still hold.
  g <- gr(q)
  act <- ((q - lo <= 1e-6) & (g > 0)) | ((up - q <= 1e-6) & (g < 0))
  if (any(act) && any(q[act] != ifelse(g[act] > 0, lo[act], up[act]))) {
    q2 <- q
    q2[act] <- ifelse(g[act] > 0, lo[act], up[act])
    ok2 <- TRUE
    if (!all(act)) {
      opt2 <- fit_box(q2, which(!act))
      ok2 <- !is.null(opt2$fit) && !is.null(opt2$derivs)
      if (!is.null(opt2$fit)) q2 <- opt2$fit$par
    }
    g2 <- gr(q2)
    kkt <- all(g2[act & (q2 - lo <= 1e-6)] >= 0) && all(g2[act & (up - q2 <= 1e-6)] <= 0)
    f2 <- f(q2)
    if (kkt && is.finite(f2) && f2 <= f(q) + 1e-8) {
      q <- q2
      certified <- ok2
    }
  }
  if (!certified) {
    warning(paste("The optimality check (KKT conditions on active bounds, positive definite",
                  "reduced Hessian and Newton decrement) failed; the estimate may not be a",
                  "local maximum of the likelihood."))
  }
  pars <- coco_ho_z_to_nat(q, p, gp, cov, box = TRUE)
  names(pars) <- coco_ho_par_names(p, gp, k)

  fit_nat <- eval_nat(pars, "hessian")
  hes <- fit_nat$hessian
  inv_hes <- tryCatch(solve(hes), error = function(e) matrix(NA_real_, n_par, n_par))
  se <- suppressWarnings(sqrt(diag(inv_hes)))
  if (any(!is.finite(se))) {
    warning("The Hessian at the estimate is not invertible; standard errors are not available.")
  }
  # as for orders 1 and 2: standard errors of the full natural-parameter Hessian,
  # with a warning for coefficients at the boundary of their range
  for (nm in names(pars)[seq_len(nU + gp) + (if (cov) 0L else 1L)]) {
    if (pars[[nm]] < 1e-5 || pars[[nm]] > 1 - 1e-5) {
      warning(sprintf("The estimate of %s is close to the boundary. Standard errors might not be valid.", nm))
    }
  }
  dimnames(hes) <- dimnames(inv_hes) <- list(names(pars), names(pars))
  names(se) <- names(pars)
  gra <- fit_nat$gradient
  names(gra) <- names(pars)

  list("par" = pars, "gradient" = gra, "hessian" = hes, "inv hessian" = inv_hes,
       "se" = se, "ts" = data, "type" = type, "order" = order, cov = xreg,
       "seasonality" = c(1, 2), "likelihood" = -fit_nat$value,
       "duration" = Sys.time() - start_time, julia_reg = NULL,
       "link_function" = link_function)
}
