# Fit of the general order-1 to order-4 models (see src/higher_order.cpp). This is the
# default of cocoReg(); the dedicated order-1/2 code is used with legacy = TRUE.
# At orders 1 and 2 the natural parameters have the layout of the dedicated code (lag
# sets {1}, {2}, {1,2} = alpha1, alpha2, alpha3), and the admissible region of
# coco_ho_constraints() equals the one of the dedicated constrOptim:
# sum(alpha) <= 1, 2 alpha1 + alpha3 <= 1, alpha >= 0, lambda >= 0, 0 <= eta <= 1.
#
# Orders 1 and 2: the likelihood is maximised over the box coordinates: the fractions
# u_T in [1e-8, 1 - 1e-8] of the pattern rates that enter the next observation (one per
# nonempty lag pattern T), lambda >= 1e-8, eta in [1e-8, 1 - 1e-8]; the
# regression coefficients beta are free. Box-constrained L-BFGS-B uses the exact
# gradient. Orders 3 and 4, where the Hessian costs little more than the value: Newton's
# method from the start values with the constraints of the natural parameters
# (coco_ho_sqp()); a run that ends without a certificate is repeated with L-BFGS-B on the
# box coordinates. The fit is finished and certified by an active-set Newton method in the
# natural parameters (coco_ho_newton(); ho_eval(..., grad = "hessian")). Standard errors
# come from the exact Hessian in the natural parameters.
#
# Next to the unit root (sum(alpha) = 1) the natural parameters are singular: lambda
# and 1 - sum(alpha) tend to 0 together and the Hessian has a curvature of order 1e17
# in that direction. After a failed certificate (or when the first stage ends at
# 1 - sum(alpha) < 1e-4) the Newton method therefore runs in the coordinates xi with
# the stationary mean mu = lambda / (1 - sum(alpha)) in place of lambda (identity and
# relu link: beta / (1 - sum(alpha)) in place of beta; log link at orders 3 and 4 with a
# constant x_t' v = 1 among the combinations of the covariates: beta - log(1 - sum(alpha)) v),
# in which the likelihood is smooth
# up to the unit root (ho_eval(..., mean = TRUE)); the constraint rows are the same,
# with 1 - sum(alpha) >= 1e-8 and mu >= 1e-8 (natural parameters: lambda >= 1e-8), and standard errors are mapped back by the
# delta method. With the identity and relu link the rows x_t' beta >= 1e-9 are constraints.
#
# Further runs from other starts (the centre of the box, shrunk alphas after a failed certificate, a persistent start with
# sum(alpha) close to 1, and at order 2 a start with mass on the lag set {1, 2}; see the end of the fit) are made by
# run_start(), which calls fit_from(); the best end point is kept (pick()).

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

#' Parameter names of the fits of order 1 and 2 (established layout: alpha, or
#' alpha1, alpha2, alpha3 = the lag sets {1}, {2}, {1,2} of the generic model)
#' @noRd
coco_ho_par_names_12 <- function(p, gp, k = 0L) {
  c(if (k == 0L) "lambda", if (p == 1L) "alpha" else paste0("alpha", 1:3), if (gp) "eta",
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
  alpha <- coco_ho_check_par(alpha, 0, FALSE, p)$alpha   # the admissible set of the regression
  rates <- ho_rates(alpha, p, TRUE)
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
#' rate). `top`: 0.3 on the largest lag set, eta 0.2. `centre`: all fractions u_T = 1/2.
#' @noRd
coco_ho_start <- function(y, p, gp, X, link_function, b.beta, shrink = 1, persistent = FALSE, top = FALSE, centre = FALSE) {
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
  if (top) {   # 0.3 on the largest lag set, 0.01 elsewhere, eta 0.2 (halved on the largest set until the derived rates are positive)
    alpha <- replace(rep(0.01, length(ls)), which.max(ls), 0.3)
    if (gp) eta <- 0.2
    for (i in seq_len(40)) {
      if (all(ho_rates(alpha, p, TRUE)[-1] > 1e-8)) break
      alpha[which.max(ls)] <- alpha[which.max(ls)] / 2
    }
  } else if (persistent) {   # the mass on the single-lag sets, sum(alpha) = 0.98 (reduced until the derived rates are positive)
    alpha <- replace(rep(0.001, length(ls)), single, 1)
    alpha <- alpha / sum(alpha)
    tot <- 0.98
    for (i in seq_len(60)) {
      if (all(ho_rates(alpha * tot, p, TRUE)[-1] * (1 - tot) > 1e-8)) break
      tot <- tot * 0.9
    }
    alpha <- alpha * tot
  } else if (centre) {
    alpha <- coco_ho_z_to_nat(rep(0.5, length(ls)), p, FALSE, TRUE, box = TRUE)
  } else {
    if (sum(alpha) > 0.9) alpha <- alpha * 0.9 / sum(alpha)
    alpha <- alpha * shrink
    for (i in seq_len(40)) {
      if (all(ho_rates(alpha, p, TRUE)[-1] > 1e-8)) break
      alpha <- alpha * 0.5
    }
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

#' Admissible set in the natural parameters (layout of coco$par) as linear
#' constraints A %*% par + b >= 0: the unit rates times 1 - sum(alpha) (affine
#' in alpha; the rate of the innovation gives 1 - sum(alpha) >= 0), lambda >= 0
#' (no covariates), 0 <= eta <= 1 (GP). Duplicate rows are dropped.
#' @noRd
coco_ho_constraints <- function(p, gp, cov, k = 0L) {
  nU <- 2^p - 1
  n_par <- (if (cov) 0L else 1L) + nU + gp + k
  o <- if (cov) 0L else 1L
  ar <- function(alpha) (ho_rates(alpha, p, TRUE) * (1 - sum(alpha)))[-1]
  a0 <- ar(rep(0, nU))
  B <- vapply(seq_len(nU), function(i) 2 * (ar(replace(rep(0, nU), i, 0.5)) - a0), a0)
  A <- matrix(0, length(a0), n_par)
  A[, o + seq_len(nU)] <- B
  b <- a0
  e <- function(j, s = 1) replace(numeric(n_par), j, s)
  if (!cov) { A <- rbind(A, e(1)); b <- c(b, 0) }
  if (gp) { A <- rbind(A, e(o + nU + 1), e(o + nU + 1, -1)); b <- c(b, 0, 1) }
  keep <- rowSums(A != 0) > 0 & !duplicated(round(cbind(A, b), 12))
  list(A = A[keep, , drop = FALSE], b = b[keep])
}

#' Step on a face: v minimising g'v + v'Mv / 2 for a symmetric reduced Hessian M
#' and gradient g. M positive definite (Cholesky succeeds): the Newton step, `pd`.
#' Otherwise (indefinite, or singular to rounding: the unit root has curvature of order
#' 1e17 in the direction of the innovation rate against sum(alpha) next to
#' directions of order 1): the step of the Hessian with the eigenvalues replaced by
#' their absolute values, at least `delta` (saddle-free Newton: the damping acts per
#' eigendirection instead of one shift of the order of the largest curvature), and the
#' eigenvector of the most negative eigenvalue (`vneg`, NULL if none is below
#' -`delta`). NULL if M is not finite.
#' @noRd
coco_ho_face_step <- function(Mz, gz, delta = 1e-6) {
  if (!all(is.finite(Mz)) || !all(is.finite(gz))) return(NULL)
  R <- tryCatch(chol(Mz), error = function(e) NULL)
  if (!is.null(R)) {
    return(list(v = -backsolve(R, forwardsolve(t(R), gz)), pd = TRUE, vneg = NULL))
  }
  e <- eigen((Mz + t(Mz)) / 2, symmetric = TRUE)
  a <- crossprod(e$vectors, gz)
  v <- -drop(e$vectors %*% (a / pmax(abs(e$values), delta)))
  m <- length(e$values)
  list(v = v, pd = FALSE, vneg = if (e$values[m] < -delta) e$vectors[, m] else NULL)
}

#' Active-set Newton method in the natural parameters for the constraints
#' A %*% x + b >= 0 (coco_ho_constraints), with the exact Hessian `fgh(x)`
#' (list of value, gradient, hessian of the negative log-likelihood) and the
#' value `f(x)`. With `project0` the start is first moved onto the face of the constraints with slack at most `tol_act`. Constraints with slack at most `tol_act` at the start are
#' active (afterwards a constraint becomes active only by blocking a step); the step
#' is the Newton step on the face they span (null space Z of the active rows,
#' plus the least-norm move onto the face); an active constraint whose
#' Lagrange multiplier is below -`tol_lam` is released, one per step (a
#' further one only while the step on the face is negligible: releasing several
#' at once can give a step that leaves the polytope through an earlier released
#' constraint, which then blocks it at length zero and is released again, a
#' cycle at degenerate vertices); steps are cut at the first inactive
#' constraint they reach (which becomes active) and halved until `f`
#' decreases. Certified ("ok") when the reduced Hessian Z'HZ is
#' positive definite, the multipliers are nonnegative and the Newton decrement
#' on the face is at most `tol_dec`. Returns list(par, derivs (fgh at par, NULL if the last
#' exact evaluation is at another point), status ("ok", "not_pd", "no_decrease", "maxit", "singular", "diverged"), active (row indices)).
#'
#' Terminal states without a certificate: `singular`, the first-order conditions hold (decrement and multipliers) and
#' the reduced Hessian has no eigenvalue below -1e-6 but is not positive definite (a flat direction: parameters not
#' identified, e.g. series with too little variation); `diverged`, the largest component of the gradient exceeds
#' 1e6 times its value (at least 1) at the start of the run, which the iterates of a certified fit never come near
#' (at most about 5 in the tests): the iterates run along a ray to the boundary at infinity (for a nearly
#' deterministic series the likelihood has no interior maximum) and further iterations only double the gradient;
#' `maxit`, 40 iterations (15 in the natural parameters if the xi coordinates are available) without any of these.
#'
#' The multiplier of a row at the point of the quadratic model includes the term H s of the move s onto the
#' face, which is of order 1e13 next to the unit root in the natural parameters and in xi; after a step of
#' length zero a row is therefore released only if its multiplier at x (from the gradient alone) is negative
#' too, and with an indefinite reduced Hessian the multipliers are those at x. If the step with the
#' released row freed does not leave that row (the damped step is not a minimiser), the projected gradient
#' is used, which leaves it. A row violated by rounding blocks at length zero.
#'
#' After a step cut by a constraint (usually tiny: rates left just above zero
#' by the box margins), H is kept and the gradient is linearised, g + t H s,
#' while the total move since the last exact Hessian is at most `tol_move`
#' (max norm); an exact Hessian is computed after any other step, when the
#' line search fails with a kept H, and always before the certification.
#'
#' Why natural parameters: at a face where a natural coefficient is zero, the
#' box coordinates (fractions u_T) can be singular (e.g. alpha_12 = 0 at
#' order 3 is the corner u_6 = 0, u_7 = 1, and alpha_123 is the ratio
#' u_6 / (1 - u_7)), so that a check in the box coordinates sees curvature of
#' order 1e12 and fails at valid maxima, or misses directions along the
#' corner. In the natural parameters the admissible set is a polytope and the
#' likelihood is smooth up to its faces.
#' @noRd
coco_ho_newton <- function(fgh, f, x, A, b, tol_act = 1e-7, tol_lam = 1e-6,
                           tol_dec = 1e-6, tol_move = 1e-2, maxit = 40L, project0 = FALSE) {
  slack <- function(x) drop(A %*% x + b)
  n <- length(x)
  W <- which(slack(x) <= tol_act)
  if (project0 && length(W)) {
    # start on the face of the active rows (the move that the first step makes in any case, and that the
    # estimate gets in the end): the derivatives of the point where the method ends are then those of the
    # estimate, and no further Hessian is needed for it
    AW <- A[W, , drop = FALSE]
    qa <- qr(t(AW))
    Q1 <- qr.Q(qa)[, seq_len(qa$rank), drop = FALSE]
    x1 <- x + drop(Q1 %*% qr.solve(AW %*% Q1, -slack(x)[W]))
    if (all(is.finite(x1)) && all(slack(x1) >= -1e-12) && is.finite(f(x1))) x <- x1
  }
  status <- "maxit"
  d <- NULL   # derivatives of the last exact evaluation, at the point xd
  xd <- NULL
  fresh <- TRUE   # g, H exact at x
  stalled <- FALSE   # the last step had length zero
  g_ref <- NULL
  for (it in seq_len(maxit)) {
    if (fresh) {
      d <- fgh(x)
      xd <- x
      fx <- d$value
      g <- as.numeric(d$gradient)
      H <- as.matrix(d$hessian)
      moved <- 0
      if (is.null(g_ref)) g_ref <- max(1, max(abs(g)))
      if (!is.finite(fx) || any(!is.finite(g)) || any(!is.finite(H))) {
        status <- "no_decrease"
        break
      }
      if (max(abs(g)) > 1e6 * g_ref) {   # see `diverged` in the documentation
        status <- "diverged"
        break
      }
    }
    released <- FALSE
    jrel <- NA
    repeat {
      s <- numeric(n)
      Z <- diag(n)
      lam <- numeric(0)
      if (length(W)) {
        AW <- A[W, , drop = FALSE]
        qa <- qr(t(AW))
        Q <- qr.Q(qa, complete = TRUE)
        Z <- Q[, -seq_len(qa$rank), drop = FALSE]
        Q1 <- Q[, seq_len(qa$rank), drop = FALSE]
        s <- drop(Q1 %*% qr.solve(AW %*% Q1, -slack(x)[W]))   # least-norm move onto the face
      }
      gz <- drop(crossprod(Z, g + H %*% s))
      v <- numeric(0)
      R <- matrix(0, 0, 0)
      damped <- FALSE
      vneg <- NULL
      if (ncol(Z)) {
        Mz <- crossprod(Z, H %*% Z)
        fs <- coco_ho_face_step(Mz, gz)
        if (is.null(fs)) {
          R <- NULL
          break
        }
        v <- fs$v
        damped <- !fs$pd
        vneg <- fs$vneg
        s <- s + drop(Z %*% v)
        if (damped && released && sum(A[jrel, ] * s) < -1e-12) {
          # the damped step does not leave the row just released (its curvature is not reliable): projected gradient
          v <- -drop(crossprod(Z, g))
          s <- drop(Z %*% v)
        }
      }
      if (length(W)) {
        lam <- qr.coef(qa, if (damped) g else g + drop(H %*% s))
        lam[is.na(lam)] <- 0
        lam_x <- if (damped) lam else qr.coef(qa, g)   # multipliers of the gradient at x
        lam_x[is.na(lam_x)] <- 0
        small <- -0.5 * sum(gz * v) <= tol_dec
        # one release per step, unless the step on the face is negligible; after a step of length zero, while
        # the step on the face is not negligible, only a row whose multiplier at x is negative too (the
        # multiplier at the point of the quadratic model is polluted by the curvature of the move onto the
        # face, up to 1e13 near the unit root, and a row released by it is blocked again at length zero: a
        # cycle)
        rel <- which(lam < -tol_lam & (small | lam_x < 0 | !stalled))
        if (length(rel) && (!released || small)) {
          i <- rel[which.min(lam[rel])]
          jrel <- W[i]
          W <- W[-i]
          released <- TRUE
          next
        }
      }
      break
    }
    escape <- FALSE
    if (is.null(R) || -0.5 * sum(gz * v) <= tol_dec) {
      if (!fresh) {
        fresh <- TRUE
        next
      }
      if (is.null(R)) {
        status <- "not_pd"
        break
      }
      if (!damped) {
        return(list(par = x, derivs = d, status = "ok", active = W))
      }
      # stationary (to the tolerance) on a face with an indefinite or singular reduced
      # Hessian: leave along the direction of most negative curvature, downhill
      if (is.null(vneg)) {   # stationary, no direction of negative curvature: the Hessian is singular on the face
        status <- "singular"
        break
      }
      s <- drop(Z %*% vneg)
      if (sum(g * s) > 0) s <- -s
      escape <- TRUE
    }
    # cut the step at the first inactive constraint it reaches
    sl <- pmax(slack(x), 0)   # (a row violated by rounding blocks at length 0, never at a negative length)
    As <- drop(A %*% s)
    tmax <- 1
    blk <- NA
    for (j in setdiff(which(As < -1e-12), W)) {
      if (-sl[j] / As[j] < tmax) {
        tmax <- -sl[j] / As[j]
        blk <- j
      }
    }
    t <- tmax
    ok <- FALSE
    for (k in 1:(if (escape) 45 else 30)) {
      fn <- f(x + t * s)
      # a step that only reaches a blocking constraint may leave f unchanged
      if (is.finite(fn) && (fn < fx || (t == tmax && tmax < 1 && fn <= fx + 1e-12 * abs(fx)))) {
        ok <- TRUE
        break
      }
      t <- t / 2
    }
    if (!ok) {
      if (!fresh) {
        fresh <- TRUE
        next
      }
      status <- if (escape) "not_pd" else "no_decrease"
      break
    }
    x <- x + t * s
    stalled <- t <= 0
    blocked <- !is.na(blk) && t == tmax
    if (blocked) W <- c(W, blk)
    moved <- moved + max(abs(t * s))
    fresh <- !blocked || moved > tol_move
    if (!fresh) {
      g <- g + t * drop(H %*% s)
      fx <- fn
    }
  }
  # (the derivatives are returned also without a certificate if they are those of the point returned)
  list(par = x, derivs = if (!is.null(d) && identical(xd, x) && is.finite(d$value) && all(is.finite(d$hessian))) d,
       status = status, active = W)
}

# Result of ho_eval() at which a fit can go on: all finite and not below 0 by more than rounding (a probability above 1)
coco_ho_usable <- function(d) !is.null(d) && all(is.finite(unlist(d))) && d$value > -1e-8

#' Newton's method for the constraints A %*% x + b >= 0 with all of them in the quadratic model: every step goes to (or
#' towards) the minimum of the model over the polytope, found by coco_ho_newton() on the model, so that the active set
#' can change by many rows per evaluation of `fgh` (value, gradient, Hessian). An indefinite Hessian is replaced by
#' the one with the absolute eigenvalues; steps are halved until the value decreases. Ends when the predicted decrease
#' is at most `tol` (with that last step taken) or after `maxit` iterations; returns the point reached.
#' @noRd
coco_ho_sqp <- function(fgh, x, A, b, tol = 1e-8, maxit = 60L) {
  d <- fgh(x)
  if (!coco_ho_usable(d)) return(x)
  for (it in seq_len(maxit)) {
    g <- as.numeric(d$gradient)
    H <- as.matrix(d$hessian)
    pd <- !is.null(tryCatch(chol(H), error = function(e) NULL))
    if (!pd) {
      e <- eigen(H, symmetric = TRUE)
      H <- e$vectors %*% (pmax(abs(e$values), 1e-8 * max(abs(e$values))) * t(e$vectors))
    }
    model <- function(z) {
      h <- drop(H %*% (z - x))
      list(value = sum((g + h / 2) * (z - x)), gradient = g + h, hessian = H)
    }
    s <- coco_ho_newton(model, function(z) model(z)$value, x, A, b, tol_dec = tol / 100, maxit = 200L)$par - x
    dec <- -sum(g * s)
    if (!(dec > tol)) return(if (pd) x + s else x)
    t <- 1
    repeat {
      dn <- tryCatch(fgh(x + t * s), error = function(e) NULL)
      if (coco_ho_usable(dn) && dn$value < d$value - 1e-4 * t * dec) break
      t <- t / 2
      if (t < 1e-10) return(x)
    }
    x <- x + t * s
    d <- dn
  }
  x
}

#' Covariance of the estimate for the Hessian `H` (natural parameters) restricted
#' to the face of the active constraint rows `AW` (A %*% par + b = 0): Z (Z'HZ)^-1 Z'
#' with Z an orthonormal basis of the null space of AW; without active rows,
#' solve(H). Parameters fixed by the face (zero row of Z) are `pinned`; their rows
#' and columns are NA.
#' @noRd
coco_ho_face_vcov <- function(H, AW) {
  n <- ncol(H)
  na <- matrix(NA_real_, n, n)
  if (!nrow(AW)) {
    return(list(vcov = tryCatch(solve(H), error = function(e) na), pinned = rep(FALSE, n)))
  }
  qa <- qr(t(AW))
  Z <- qr.Q(qa, complete = TRUE)[, -seq_len(qa$rank), drop = FALSE]
  pinned <- rowSums(Z^2) < 1e-12
  V <- if (ncol(Z)) tryCatch(Z %*% solve(crossprod(Z, H %*% Z), t(Z)), error = function(e) na) else na
  V <- (V + t(V)) / 2
  V[pinned, ] <- NA
  V[, pinned] <- NA
  list(vcov = V, pinned = pinned)
}

cocoReg_ho <- function(type, order, data, xreg = NULL, start = NULL, b.beta = -10,
                       link_function = "log", cores = 1) {
  start_time <- Sys.time()
  if (is.data.frame(data)) data <- as.matrix(data)
  if (is.data.frame(xreg)) xreg <- as.matrix(xreg)
  y <- as.numeric(data)
  if (anyNA(y) || any(y < 0) || any(y != round(y))) {
    stop("The data must be nonnegative integer counts without missing values")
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

  # The tables of one evaluation (the same for value, gradient and Hessian) are allowed up to 8 GB or 40 percent of
  # the physical memory, as in the simulators (the default limit is 2 GB); above it the fit stops with the memory
  # error at the first evaluation.
  old_limit <- ho_mem_limit(8e9)
  on.exit(ho_mem_limit(old_limit), add = TRUE)
  prob <- ho_new(as.integer(y), p)
  # The last evaluations are kept by coordinates and point (memo): a request at a point already evaluated with at
  # least the derivatives asked for is answered from it (the same ho_eval result), e.g. the value at the start
  # (asked three times) or at the point where the Newton method ended.
  memo <- list()
  ho_memo <- function(q, nat, grad, box = FALSE, mean = FALSE) {
    kind <- paste(nat, box, mean)
    lev <- match(grad, c("none", "adjoint", "hessian"))
    q <- as.numeric(q)
    for (m in memo[[kind]]) {
      if (m$lev >= lev && identical(m$q, q)) return(m$r[c("value", "gradient", "hessian")[seq_len(lev)]])
    }
    r <- ho_eval(prob, q, nat, gp, X, link_function, grad, cores, box, mean)
    memo[[kind]] <<- c(list(list(q = q, lev = lev, r = r)), utils::head(memo[[kind]], 3L))
    r
  }
  # box coordinates: lambda (no covariates), the fractions u_T, eta (GP), beta
  eval_b <- function(q, grad) ho_memo(q, FALSE, grad, TRUE)
  eval_nat <- function(par, grad) ho_memo(par, TRUE, grad)
  # coordinates xi of the unit root: the stationary mean mu = lambda / (1 - sum(alpha)) in place of lambda
  # (no covariates), beta / (1 - sum(alpha)) in place of beta (identity and relu link, which are positively
  # homogeneous, relu only above its floor: see run()), beta - log(1 - sum(alpha)) one with X one = 1 (orders 3 and 4: log link, a constant among the
  # combinations of the covariates); the likelihood is smooth in xi up to sum(alpha) = 1 where the natural
  # parameters are singular
  one <- NULL
  if (cov && p > 2L && link_function == "log") {
    one <- qr.coef(qr(X), rep(1, nrow(X)))
    one[is.na(one)] <- 0
    if (max(abs(X %*% one - 1)) > 1e-10) one <- NULL
  }
  use_xi <- !cov || link_function %in% c("identity", "relu") || !is.null(one)
  ia <- (if (cov) 0L else 1L) + seq_len(nU)
  ib <- if (cov) length(ia) + gp + seq_len(k) else 1L
  eval_xi <- function(xi, grad) ho_memo(xi, TRUE, grad, FALSE, TRUE)
  nat_to_xi <- function(nat) {
    d <- 1 - sum(nat[ia])
    if (!(d > 0)) return(NULL)
    nat[ib] <- if (is.null(one)) nat[ib] / d else nat[ib] - log(d) * one
    if (!cov && !(nat[1] < 1e6 * max(1, mean(y)))) return(NULL)
    nat
  }
  xi_to_nat <- function(xi, back = 1e-8) {   # margin: 1 - sum(alpha) at least `back`, as in the box coordinates
    s <- sum(xi[ia])
    if (s > 1 - back) {
      xi[ia] <- xi[ia] * ((1 - back) / s)
      s <- sum(xi[ia])
    }
    xi[ib] <- if (is.null(one)) xi[ib] * (1 - s) else xi[ib] + log(1 - s) * one
    xi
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
  lambda_ok <- function(par) {   # lambda_t = link(x_t' beta) finite and positive at every t
    !cov || {
      lt <- applyLinkFunctionVec(drop(X %*% par[length(par) - k + seq_len(k)]), link_function)
      all(is.finite(lt) & lt > 0)
    }
  }
  if (!lambda_ok(nat0)) {
    stop(paste0("The innovation rate lambda_t = link(x_t' beta) is not positive at the starting values",
                if (link_function == "identity") " (with the identity link every row of xreg needs x_t' beta > 0; supply start values or rescale xreg)" else ""))
  }
  t_eval <- proc.time()[["elapsed"]]
  v0 <- eval_b(q0, "none")$value
  t_eval <- proc.time()[["elapsed"]] - t_eval
  if (!is.finite(v0)) {
    stop("The likelihood is not finite at the starting values")
  }

  coco_ho_cost_note(t_eval, p)
  f <- function(q) eval_b(q, "none")$value
  # simple bounds q >= lo0 (rows e_i, ci = lo0) and q <= up0 (rows -e_i);
  # coco_polish_fit() moves them inward by margin = 1e-8
  lo0 <- c(if (!cov) 0, rep(0, nU), if (gp) 0, rep(-Inf, k))
  up0 <- c(if (!cov) Inf, rep(1, nU), if (gp) 1, rep(Inf, k))
  ui <- rbind(diag(n_par), -diag(n_par))
  ci <- c(lo0, -up0)
  ui <- ui[is.finite(ci), , drop = FALSE]
  ci <- ci[is.finite(ci)]
  con <- coco_ho_constraints(p, gp, cov, k)
  sumrow <- which(con$b == 1 & rowSums(con$A[, ia, drop = FALSE] == -1) == length(ia) & rowSums(con$A != 0) == length(ia))
  murow <- if (cov) integer(0) else which(con$A[, 1] == 1 & rowSums(con$A != 0) == 1)
  # 1 - sum(alpha) >= 1e-8 and lambda >= 1e-8, as in the box coordinates (the likelihood is singular or not defined at 0)
  con$b[sumrow] <- 1 - 1e-8
  con$b[murow] <- -1e-8
  # Values for the line searches: Inf where the likelihood is not defined, not finite or not possible (below 0 by more than
  # rounding). Orders 3 and 4: the derivatives cost little more than the value, are asked for next at most points and
  # have to be finite too.
  val <- function(ev) function(x) {
    r <- tryCatch(ev(x, if (p > 2L) "hessian" else "none"), error = function(e) NULL)
    if (coco_ho_usable(r)) r$value else Inf
  }
  f_nat <- val(eval_nat)
  f_xi <- val(eval_xi)
  # Identity and relu link: lambda_t = x_t' beta is a linear function of beta and the model needs it positive
  # (identity: it is not defined otherwise; relu: below zero the likelihood is flat in beta where lambda_t is at
  # its floor, a plateau on which the optimiser stops). The rows x_t' beta >= 1e-9 (reduced to the distinct
  # directions, the tightest of each) are constraints of the optimisation, those the start values satisfy.
  kink_all <- NULL
  if (cov && link_function %in% c("identity", "relu")) {
    # identity: every t, as lambda_ok() at the end; relu: those of the likelihood
    Ak <- if (link_function == "identity") X else X[(p + 1L):nrow(X), , drop = FALSE]
    nr <- sqrt(rowSums(Ak^2))
    keep <- nr > 0
    Ak <- Ak[keep, , drop = FALSE] / nr[keep]
    bk <- rep(-1e-9, nrow(Ak)) / nr[keep]
    key <- apply(round(Ak, 9), 1, paste, collapse = ",")
    ord <- order(key, bk)
    ord <- ord[!duplicated(key[ord])]
    kink_all <- list(A = cbind(matrix(0, length(ord), n_par - k), Ak[ord, , drop = FALSE]), b = bk[ord])
  }
  con_with <- function(nat) {   # constraint rows of a run started at `nat`
    if (is.null(kink_all)) return(c(con, list(kink = FALSE)))
    kp <- drop(kink_all$A %*% nat + kink_all$b) >= 0
    list(A = rbind(con$A, kink_all$A[kp, , drop = FALSE]), b = c(con$b, kink_all$b[kp]),
         kink = any(kp), nbase = length(con$b))
  }
  # table cost of the series: the mean over t of prod(window + 1). Above 5000 (an evaluation takes tenths of seconds
  # to seconds) the Newton method starts on the face of the active rows, which saves the evaluation that the estimate
  # would need after its projection; the extra starts below are limited to the same cost.
  cost <- mean(Reduce(`*`, lapply(seq_len(p) - 1L, function(j) y[seq_len(length(y) - p) + j] + 1)))
  # The better of two runs (NULL: failed): the one with the lower value, a certified one if the values agree to the
  # accuracy of the certificate (Newton decrement 1e-6)
  pick <- function(nt, nt1) {
    if (is.null(nt) || is.null(nt1)) return(if (is.null(nt)) nt1 else nt)
    tol <- max(1e-6, 1e-8 * abs(nt1$value))
    if (isTRUE(nt1$value < nt$value - tol || (nt1$status == "ok" && nt$status != "ok" && nt1$value <= nt$value + tol))) nt1 else nt
  }
  # a step towards the coefficients at the centre of the box, an interior point: it raises every rate that is 0 or negative
  centre <- coco_ho_z_to_nat(rep(0.5, n_par), p, gp, cov, box = TRUE)[ia]
  inwards <- function(x, e) replace(x, ia, x[ia] + e * (centre - x[ia]))
  # The end of a run as an estimate, an exactly admissible point in the natural parameters `pars` with its derivatives
  # `fit` (value: that of this point); NULL if the likelihood cannot be evaluated there. First choice: the end point
  # projected onto the face of the active rows and of the rows violated there (the active-set steps leave slacks of order
  # 1e-9), with the coefficients at an active single-coordinate bound exactly on it.
  finish <- function(nt) {
    con <- nt$con
    pars <- nt$par
    act <- nt$active
    for (it in 1:5) {
      act <- union(act, which(drop(con$A %*% pars + con$b) < -1e-12))   # (check_par accepts -1e-12: projecting rows with rounding-level slack moves the point by O(1) in the likelihood near the unit root)
      AW <- con$A[act, , drop = FALSE]
      if (!nrow(AW)) break
      qa <- qr(t(AW))
      Q1 <- qr.Q(qa)[, seq_len(qa$rank), drop = FALSE]
      pars <- pars + drop(Q1 %*% qr.solve(AW %*% Q1, -drop(AW %*% pars + con$b[act])))
    }
    bounds <- function(x, act) {   # simple bounds exactly (also those violated by rounding only)
      for (j in intersect(union(act, which(drop(con$A %*% x + con$b) < 0)), which(rowSums(con$A != 0) == 1))) {
        i <- which(con$A[j, ] != 0)
        x[i] <- -con$b[j] / con$A[j, i]
      }
      x
    }
    ra <- setdiff(which(rowSums(con$A[, ia, drop = FALSE] != 0) > 0), sumrow)
    inside <- function(x) {   # rates that are still negative: a step of that order towards an interior point
      low <- function(x) min(drop(con$A[ra, , drop = FALSE] %*% x + con$b[ra]))
      if (low(x) >= -1e-12) x else inwards(x, low(x) / (low(x) - low(inwards(x, 1))))
    }
    # Next to the unit root, and where active rows contradict each other (a vertex with 1 - sum(alpha) = 1e-8), the
    # projection can cost likelihood: then the end point itself, if it is better.
    tol <- 1e-6 * max(1, abs(nt$value))
    best <- list(value = Inf)
    for (x in list(inside(bounds(pars, act)), inside(bounds(nt$par, integer(0))))) {
      if (nt$xi) x <- xi_to_nat(x)
      # (cost > 5000: after the projection at the start of the method the one here changes the point by rounding only, and
      # the derivatives of the end point are those of the estimate)
      same <- cost > 5000 && !nt$xi && all(abs(x - nt$par) <= 1e-14 * pmax(1, abs(nt$par)))
      d <- tryCatch(eval_nat(if (same) nt$par else x, "hessian"), error = function(e) NULL)
      if (lambda_ok(x) && isTRUE(d$value > -1e-8 && d$value < best$value)) best <- list(pars = x, fit = d, value = d$value)
      if (best$value <= nt$value + tol) break
    }
    if (is.infinite(best$value)) return(NULL)
    if (nt$status == "ok" && best$value > nt$value + tol) nt$status <- "no_decrease"   # (the certificate is that of another point)
    c(best, list(status = nt$status, act = act, con = con, xi = nt$xi))
  }
  # One run from the box coordinates q0: a first stage, then the active-set Newton method (coco_ho_newton) in the natural
  # parameters, and, if that gives no certificate, in the coordinates xi. First stage: Newton's method from the start
  # (coco_ho_sqp), in xi if available, or L-BFGS-B on the box coordinates. NULL if no point can be evaluated.
  run_from <- function(q0, newton, maxit, xi_first) {
    nat_s <- coco_ho_z_to_nat(q0, p, gp, cov, box = TRUE)
    cn <- con_with(nat_s)
    if (newton) {
      xi_s <- if (use_xi) nat_to_xi(nat_s)
      nat1 <- if (is.null(xi_s)) coco_ho_sqp(function(x) eval_nat(x, "hessian"), nat_s, cn$A, cn$b)
              else xi_to_nat(coco_ho_sqp(function(x) eval_xi(x, "hessian"), xi_s, cn$A, cn$b))
    } else {
      pol <- function(ui1, ci1) {
        coco_polish_fit(list(par = q0, value = f(q0)), f, ui1, ci1,
                        gr = function(q) eval_b(q, "adjoint")$gradient,
                        fg = function(q) eval_b(q, "adjoint"), lmm = coco_ho_lmm, maxit = maxit)
      }
      opt <- pol(ui, ci)
      if (cn$kink) {
        # the L-BFGS-B point must satisfy the rows x_t' beta >= 0 (a relu fit can end on the plateau where lambda_t
        # is at its floor for all t); if not, the stage is repeated with the rows as (penalised) constraints
        kr <- cn$nbase + seq_len(length(cn$b) - cn$nbase)
        nat1 <- coco_ho_z_to_nat(as.numeric(opt$par), p, gp, cov, box = TRUE)
        if (any(drop(cn$A[kr, , drop = FALSE] %*% nat1 + cn$b[kr]) < 0)) {
          opt <- pol(rbind(ui, cn$A[kr, , drop = FALSE]), c(ci, -cn$b[kr]))
        }
      }
      nat1 <- coco_ho_z_to_nat(as.numeric(opt$par), p, gp, cov, box = TRUE)
    }
    # the Newton method from x0; `value` is that of the natural parameters also for a run in xi (NULL: not finite)
    run <- function(cn, x0, xi, maxit = if (!xi && use_xi) 15L else 40L) {
      eh <- if (xi) function(par) eval_xi(par, "hessian") else function(par) eval_nat(par, "hessian")
      r <- tryCatch(coco_ho_newton(eh, if (xi) f_xi else f_nat, x0, cn$A, cn$b, maxit = maxit, project0 = cost > 5000), error = function(e) NULL)
      if (is.null(r)) return(NULL)
      # relu: xi scale x_t' beta, not the floor 1e-10 of lambda_t: with a lambda_t at it the likelihood is another one,
      # and the run is finished in the natural parameters
      if (xi && link_function == "relu" && any(drop(X[(p + 1L):nrow(X), , drop = FALSE] %*% r$par[ib]) <= 0)) {
        return(run(cn, xi_to_nat(r$par), FALSE, 40L))
      }
      r$value <- f_nat(if (xi) xi_to_nat(r$par) else r$par)
      r$xi <- xi
      r$con <- cn
      if (is.finite(r$value)) r
    }
    # where the likelihood is 0 in the natural parameters (rates that the differences of the coefficients do not resolve next to
    # the unit root): steps towards the centre until it is not
    for (e in 10^(-11:-6)) if (is.infinite(f_nat(nat1))) nat1 <- inwards(nat1, e)
    # The natural parameters are singular at the unit root: start in xi when the first stage ends next to it. A run that
    # ends above its start is not taken.
    nt1 <- list(par = nat1, status = "no_decrease", active = integer(0), value = f_nat(nat1), xi = FALSE, con = cn)
    xi1 <- if (use_xi) nat_to_xi(nat1)
    near <- !is.null(xi1) && (xi_first || 1 - sum(nat1[ia]) < 1e-4)
    nt <- pick(if (near) run(cn, xi1, TRUE), nt1)
    if (identical(nt, nt1)) nt <- pick(run(cn, nat1, FALSE), nt1)
    if (nt$status != "ok" && !near && !is.null(xi1)) nt <- pick(nt, run(cn, xi1, TRUE))
    # relu: the rows x_t' beta >= 0 restrict the fit to the region where the link is the identity; if some
    # of them are active, continue without them (the likelihood is continuous at the kink)
    if (cn$kink && link_function == "relu" && any(nt$active > cn$nbase)) {
      n2 <- run(list(A = con$A, b = con$b, kink = FALSE), nt$par, nt$xi, 40L)
      if (!is.null(n2) && n2$value < nt$value - 1e-8 * abs(nt$value)) nt <- n2
    }
    finish(nt)
  }
  # Orders 3 and 4: the Newton stage takes far fewer steps than L-BFGS-B, but works on the coefficients, which are
  # singular where several component rates are 0 (series that hardly vary). Without a certificate the run is repeated with
  # L-BFGS-B on the box coordinates, which are regular there (an extra run only if it ends below `gate`, the value so far).
  fit_from <- function(q0, maxit = 1000L, gate = NULL, xi_first = FALSE) {
    try_run <- function(newton) tryCatch(run_from(q0, newton, maxit, xi_first), error = function(e) NULL)
    nt <- if (p > 2L) try_run(TRUE)
    if (p > 2L && (identical(nt$status, "ok") || (!is.null(gate) && !isTRUE(nt$value < gate)))) return(nt)
    pick(nt, try_run(FALSE))
  }
  nt <- fit_from(q0)
  # Further runs from other starting values (only when the tables are small: mean over t of prod(window + 1)
  # at most 5000; a fit with large counts at order 3 or 4 costs minutes per run). The best result is kept (pick()).
  # (1) The likelihood can have several local maxima, often at orders 3 and 4 (one run finds the best of all runs in about 8
  # of 10 series that vary little or are short) and in series that grow or fall steadily. A run from the centre of the box:
  # always at orders 3 and 4, else unless the first run is certified, with all coefficients positive and sum(alpha) < 0.75.
  # (2) No certificate: near the unit root (sum of the alphas close to 1, innovation rate close to 0) the
  # likelihood has plateaus where the first run can stop. Restart from starting values with the alphas
  # shrunk (at most two runs).
  # (3) Persistent fit (sum(alpha) at least 0.75), and always at orders 3 and 4: the likelihood can have a second
  # local maximum next to the unit root; one more run from a start with the mass on the single-lag sets and
  # sum(alpha) = 0.98.
  run_start <- function(nat1, maxit = 1000L, gate = NULL) {   # (restarts continue in xi at once: they follow a failed or doubtful first run)
    if (is.null(nat1) || !lambda_ok(nat1)) return(NULL)
    q1 <- coco_ho_nat_to_z(nat1, p, gp, cov, box = TRUE)
    if (is.finite(f(q1))) tryCatch(fit_from(q1, maxit, gate, xi_first = TRUE), error = function(e) NULL)
  }
  start_at <- function(...) tryCatch(coco_ho_start(y, p, gp, X, link_function, b.beta, ...), error = function(e) NULL)
  if (is.null(start) && cost <= 5000) {
    persistent <- function() p > 2L || sum(nt$pars[ia]) >= 0.75
    if (persistent() || !identical(nt$status, "ok") || any(nt$pars[ia] <= 1e-8)) {
      nt <- pick(nt, run_start(start_at(centre = TRUE), gate = nt$value))
    }
    for (shrink in c(0.5, 0.1)) if (!identical(nt$status, "ok")) nt <- pick(nt, run_start(start_at(shrink)))
    if (persistent()) nt <- pick(nt, run_start(start_at(persistent = TRUE), maxit = 200L, gate = nt$value))
    # (4) Order 2 (Generalized Poisson and Poisson) with the coefficient of the lag set {1, 2} at 0: for the Generalized
    # Poisson model a second local maximum with that coefficient and eta positive occurred in 2 of 102 such fits of a
    # simulation experiment (and none in the other 456 fits); the run is made for the Poisson model too. One more run
    # from a start with 0.3 on that set, kept if it ends below the value of the fit
    if (p == 2L && isTRUE(nt$pars[ia[nU]] <= 1e-8)) nt <- pick(nt, run_start(start_at(top = TRUE)))
  }
  if (is.null(nt)) {
    stop("No run of the fit ended at a finite likelihood", if (cov) " and innovation rates lambda_t = link(x_t' beta) that are positive at every t; the model may not be estimable with these covariates and link function")
  }
  pars <- nt$pars
  fit_nat <- nt$fit
  act <- nt$act
  con <- nt$con
  if (nt$status != "ok") {
    warning(paste("The optimality check (KKT conditions on the active constraints, positive definite",
                  "reduced Hessian and Newton decrement, in the natural parameters) failed",
                  sprintf("(%s); the estimate may not be a local maximum of the likelihood.",
                          switch(nt$status, maxit = "iteration limit of the Newton method reached",
                                 not_pd = "reduced Hessian not positive definite",
                                 singular = paste("stationary point with a singular reduced Hessian: the likelihood is flat in",
                                                  "some direction, the parameters are not identified by the series"),
                                 diverged = paste("the gradient grows without bound along the iterates: the likelihood has no",
                                                  "maximum in the interior of the parameter set for this series"),
                                 no_decrease = "no decrease of the likelihood along the step", nt$status))))
  }
  fit_xi <- NULL
  if (nt$xi) {
    xi <- nat_to_xi(pars)
    fit_xi <- if (!is.null(xi)) tryCatch(eval_xi(xi, "hessian"), error = function(e) NULL)
    if (!coco_ho_usable(fit_xi)) fit_xi <- NULL
  }
  names(pars) <- if (p <= 2L) coco_ho_par_names_12(p, gp, k) else coco_ho_par_names(p, gp, k)
  # the estimate lies in the admissible set that every consumer checks
  oo <- if (cov) 0L else 1L
  coco_ho_check_par(pars[oo + seq_len(nU)], if (gp) pars[oo + nU + 1L] else 0, gp, p,
                    if (!cov) pars[1])

  hes <- fit_nat$hessian
  if (is.null(fit_xi)) {
    vc <- coco_ho_face_vcov(hes, con$A[act, , drop = FALSE])
  } else {
    # covariance in the coordinates xi (regular at the unit root), mapped to the natural parameters by the delta method
    vc <- coco_ho_face_vcov(fit_xi$hessian, con$A[act, , drop = FALSE])
    Jn <- diag(length(pars))
    d1 <- 1 - sum(xi[ia])
    if (!any(sumrow %in% act)) {   # (else the sum of the coefficients is fixed)
      Jn[ib, ia] <- -matrix(if (is.null(one)) xi[ib] else one / d1, length(ib), length(ia))
    }
    Jn[cbind(ib, ib)] <- if (is.null(one)) d1 else 1
    V0 <- vc$vcov
    if (!anyNA(V0[!vc$pinned, !vc$pinned])) {
      V0[is.na(V0)] <- 0
      V0 <- Jn %*% V0 %*% t(Jn)
      V0[vc$pinned, ] <- NA
      V0[, vc$pinned] <- NA
      vc$vcov <- (V0 + t(V0)) / 2
    } else {
      vc$vcov[] <- NA_real_
    }
  }
  inv_hes <- vc$vcov
  se <- suppressWarnings(sqrt(diag(inv_hes)))
  if (any(!is.finite(se) & !vc$pinned)) {
    warning("The Hessian at the estimate is not invertible; standard errors are not available.")
  }
  # with active constraints: standard errors of the model restricted to the active
  # face (the boundary coefficients fixed), with a warning for coefficients at the
  # boundary of their range
  warned <- FALSE
  for (nm in names(pars)[seq_len(nU + gp) + (if (cov) 0L else 1L)]) {
    if (pars[[nm]] < 1e-5 || pars[[nm]] > 1 - 1e-5) {
      warned <- TRUE
      warning(sprintf("The estimate of %s is close to the boundary. %s", nm, if (length(act)) {
        paste("Standard errors are those of the model restricted to the active boundary face",
              "(boundary coefficients fixed) and are conditional on it.")
      } else "Standard errors might not be valid."))
    }
  }
  if (length(act) && !warned) {
    warning(paste("Constraints on the component rates are active at the estimate. Standard errors are",
                  "those of the model restricted to the active boundary face and are conditional on it."))
  }
  dimnames(hes) <- dimnames(inv_hes) <- list(names(pars), names(pars))
  names(se) <- names(pars)
  gra <- fit_nat$gradient
  names(gra) <- names(pars)

  list("par" = pars, "gradient" = gra, "hessian" = hes, "inv hessian" = inv_hes,
       "se" = se, "ts" = data, "type" = type, "order" = order, cov = xreg,
       "seasonality" = c(1, 2), "likelihood" = -fit_nat$value,
       "duration" = Sys.time() - start_time, julia_reg = NULL,
       "link_function" = link_function, "legacy" = FALSE, "status" = nt$status)
}
