# Fit of the general order-1 to order-4 models (see src/higher_order.cpp). This is the
# default of cocoReg(); the dedicated order-1/2 code is used with legacy = TRUE.
# At orders 1 and 2 the natural parameters have the layout of the dedicated code (lag
# sets {1}, {2}, {1,2} = alpha1, alpha2, alpha3), and the admissible region of
# coco_ho_constraints() equals the one of the dedicated constrOptim:
# sum(alpha) <= 1, 2 alpha1 + alpha3 <= 1, alpha >= 0, lambda >= 0, 0 <= eta <= 1.
#
# The likelihood is maximised over the box coordinates: the fractions u_T in
# [1e-8, 1 - 1e-8] of the pattern rates that enter the next observation (one per
# nonempty lag pattern T), lambda >= 1e-8, eta in [1e-8, 1 - 1e-8]; the
# regression coefficients beta are free. Box-constrained L-BFGS-B uses the exact
# gradient of the C++ recursion (adjoint); the fit is finished and certified by an
# active-set Newton method in the natural parameters (coco_ho_newton(); exact
# forward-over-adjoint Hessian, ho_eval(..., grad = "hessian")). Standard errors
# come from the exact Hessian in the natural parameters.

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
#' rate).
#' @noRd
coco_ho_start <- function(y, p, gp, X, link_function, b.beta, shrink = 1) {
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
  alpha <- alpha * shrink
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

#' Active-set Newton method in the natural parameters for the constraints
#' A %*% x + b >= 0 (coco_ho_constraints), with the exact Hessian `fgh(x)`
#' (list of value, gradient, hessian of the negative log-likelihood) and the
#' value `f(x)`. Constraints with slack at most `tol_act` at the start are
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
#' on the face is at most `tol_dec`. Returns list(par, derivs (fgh at par),
#' status ("ok", "not_pd", "no_decrease", "maxit"), active (row indices)).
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
                           tol_dec = 1e-6, tol_move = 1e-2, maxit = 40L) {
  slack <- function(x) drop(A %*% x + b)
  n <- length(x)
  W <- which(slack(x) <= tol_act)
  status <- "maxit"
  fresh <- TRUE   # g, H exact at x
  for (it in seq_len(maxit)) {
    if (fresh) {
      d <- fgh(x)
      fx <- d$value
      g <- as.numeric(d$gradient)
      H <- as.matrix(d$hessian)
      moved <- 0
      if (!is.finite(fx) || any(!is.finite(g)) || any(!is.finite(H))) {
        status <- "no_decrease"
        break
      }
    }
    released <- FALSE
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
      if (ncol(Z)) {
        Mz <- crossprod(Z, H %*% Z)
        R <- tryCatch(chol(Mz), error = function(e) NULL)
        if (is.null(R) && all(is.finite(Mz))) {   # not positive definite: damped Newton step (not a certificate)
          sc <- max(1, abs(diag(Mz)))
          for (tau in sc * 10^(-8:4)) {
            R <- tryCatch(chol(Mz + tau * diag(nrow(Mz))), error = function(e) NULL)
            if (!is.null(R)) break
          }
          damped <- !is.null(R)
        }
        if (is.null(R)) break
        v <- -backsolve(R, forwardsolve(t(R), gz))
        s <- s + drop(Z %*% v)
      }
      if (length(W)) {
        lam <- qr.coef(qa, g + drop(H %*% s))
        lam[is.na(lam)] <- 0
        # one release per step, unless the step on the face is negligible
        if (min(lam) < -tol_lam && (!released || -0.5 * sum(gz * v) <= tol_dec)) {
          W <- W[-which.min(lam)]
          released <- TRUE
          next
        }
      }
      break
    }
    if (is.null(R) || -0.5 * sum(gz * v) <= tol_dec) {
      if (!fresh) {
        fresh <- TRUE
        next
      }
      if (is.null(R) || damped) {
        status <- "not_pd"
        break
      }
      return(list(par = x, derivs = d, status = "ok", active = W))
    }
    # cut the step at the first inactive constraint it reaches
    sl <- slack(x)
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
    for (k in 1:30) {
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
      status <- "no_decrease"
      break
    }
    x <- x + t * s
    blocked <- !is.na(blk) && t == tmax
    if (blocked) W <- c(W, blk)
    moved <- moved + max(abs(t * s))
    fresh <- !blocked || moved > tol_move
    if (!fresh) {
      g <- g + t * drop(H %*% s)
      fx <- fn
    }
  }
  list(par = x, derivs = NULL, status = status, active = W)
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
  if (!is.finite(eval_b(q0, "none")$value)) {
    stop("The likelihood is not finite at the starting values")
  }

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
  f_nat <- function(par) {
    v <- tryCatch(eval_nat(par, "none")$value, error = function(e) NA_real_)
    if (is.finite(v)) v else Inf
  }
  # L-BFGS-B on the box coordinates, finished and certified in the natural parameters (coco_ho_newton())
  fit_from <- function(q0) {
    opt <- coco_polish_fit(list(par = q0, value = f(q0)), f, ui, ci,
                           gr = function(q) eval_b(q, "adjoint")$gradient,
                           fg = function(q) eval_b(q, "adjoint"), lmm = coco_ho_lmm)
    nt <- coco_ho_newton(function(par) eval_nat(par, "hessian"), f_nat,
                         coco_ho_z_to_nat(as.numeric(opt$par), p, gp, cov, box = TRUE), con$A, con$b)
    nt$value <- f_nat(nt$par)
    nt
  }
  nt <- fit_from(q0)
  # No certificate: near the unit root (sum of the alphas close to 1, innovation rate close to 0) the
  # likelihood has plateaus where the first run can stop. Restart from starting values with the alphas
  # shrunk (at most two runs, only after a failed certificate); keep a certified result, else the lowest value.
  # (only when the tables are small: mean over t of prod(window + 1) at most 5000; a fit with large counts
  # at order 3 or 4 costs minutes per run)
  cost <- mean(Reduce(`*`, lapply(seq_len(p) - 1L, function(j) y[seq_len(length(y) - p) + j] + 1)))
  if (nt$status != "ok" && is.null(start) && cost <= 5000) {
    for (shrink in c(0.5, 0.1)) {
      nat1 <- tryCatch(coco_ho_start(y, p, gp, X, link_function, b.beta, shrink), error = function(e) NULL)
      if (is.null(nat1) || !lambda_ok(nat1)) next
      q1 <- coco_ho_nat_to_z(nat1, p, gp, cov, box = TRUE)
      if (!is.finite(f(q1))) next
      nt1 <- tryCatch(fit_from(q1), error = function(e) NULL)
      if (is.null(nt1) || !is.finite(nt1$value)) next
      ok1 <- nt1$status == "ok"; ok0 <- nt$status == "ok"
      if ((ok1 && !ok0) || (ok1 == ok0 && nt1$value < nt$value)) nt <- nt1
      if (nt$status == "ok") break
    }
  }
  if (nt$status != "ok") {
    warning(paste("The optimality check (KKT conditions on the active constraints, positive definite",
                  "reduced Hessian and Newton decrement, in the natural parameters) failed",
                  sprintf("(%s); the estimate may not be a local maximum of the likelihood.",
                          switch(nt$status, maxit = "iteration limit of the Newton method reached",
                                 not_pd = "reduced Hessian not positive definite",
                                 no_decrease = "no decrease of the likelihood along the step", nt$status))))
  }
  # exactly admissible estimate: project onto the face of the active rows and of the rows
  # violated at the Newton point (the active-set steps leave slacks of order 1e-9), then put
  # coefficients with an active single-coordinate bound exactly on it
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
  for (j in intersect(union(act, which(drop(con$A %*% pars + con$b) < 0)), which(rowSums(con$A != 0) == 1))) {   # simple bounds exactly (also those violated by rounding only)
    i <- which(con$A[j, ] != 0)
    pars[i] <- -con$b[j] / con$A[j, i]
  }
  ia <- (if (cov) 0L else 1L) + seq_len(nU)
  if (sum(pars[ia]) > 1) pars[ia] <- pars[ia] / sum(pars[ia])   # rounding only (slack above -1e-12)
  fit_nat <- nt$derivs
  if (is.null(fit_nat) || any(pars != nt$par)) {
    fit_nat <- tryCatch(eval_nat(pars, "hessian"), error = function(e) NULL)
    if (is.null(fit_nat) || !is.finite(fit_nat$value)) {   # keep the Newton point
      pars <- nt$par
      fit_nat <- if (is.null(nt$derivs)) eval_nat(pars, "hessian") else nt$derivs
    }
  }
  names(pars) <- if (p <= 2L) coco_ho_par_names_12(p, gp, k) else coco_ho_par_names(p, gp, k)
  # the estimate lies in the admissible set that every consumer checks
  oo <- if (cov) 0L else 1L
  coco_ho_check_par(pars[oo + seq_len(nU)], if (gp) pars[oo + nU + 1L] else 0, gp, p,
                    if (!cov) pars[1])
  if (!lambda_ok(pars)) {
    stop("The estimate has an innovation rate lambda_t = link(x_t' beta) that is not positive at some t; the model is not estimable with these covariates and link function.")
  }

  hes <- fit_nat$hessian
  vc <- coco_ho_face_vcov(hes, con$A[act, , drop = FALSE])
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
       "link_function" = link_function, "legacy" = FALSE)
}
