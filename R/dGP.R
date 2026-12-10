#' @title Transition Probabilities and Distribution Function of the (Generalized) Poisson Models
#' @description Probability mass function `dGP()` and distribution function `pGP()` of
#' the one-step transition distribution of the (Generalized) Poisson integer-autoregressive
#' models of order 1 to 4, given the last `order` observations.
#' @param x,q Vectors of non-negative integer counts (at most 170).
#' @param past The last `order` observations, oldest first. The order of the model is
#' `length(past)` (1 to 4). Covariates are not supported.
#' @param par Parameters in the layout of `coef()` of a fit without covariates (models with covariates are not supported):
#' `lambda`, the `alpha` coefficients, `eta`. For order 1 these are `lambda, alpha, eta`;
#' for order 2 `lambda, alpha1, alpha2, alpha3, eta`; for orders 3 and 4 the coefficients
#' of the lag sets by size, then lexicographically, as in `cocoReg()`. `eta = 0` is the
#' Poisson model. `eta` may be omitted (then `eta = 0`), so that `coef()` of a Poisson fit
#' can be passed directly.
#' @return `dGP()` returns the probabilities `P(X_t = x | past)`, `pGP()` the probabilities
#' `P(X_t <= q | past)`. `x` must be integer; non-integer `q` is rounded down. Negative `x` and `q` give probability 0.
#' @examples
#' par <- c(1, 0.2, 0.1, 0.1, 0.05, 0.05, 0.05, 0.05, 0)
#' dGP(0:3, past = c(2, 0, 1), par = par)
#' pGP(3, past = c(2, 0, 1), par = par)
#' dGP(0:3, past = c(2, 0, 1), par = par[-9]) # Poisson, eta omitted
#' @export
dGP <- function(x, past, par) {
  x <- coco_dp_check_x(x, "x")
  if (any(x != round(x))) stop("x must be an integer")
  keep <- x >= 0
  out <- numeric(length(x))
  if (any(keep)) out[keep] <- coco_ho_pmf(past, par, max(x[keep]))[x[keep] + 1]
  out
}

#' @rdname dGP
#' @export
pGP <- function(q, past, par) {
  q <- floor(coco_dp_check_x(q, "q"))
  keep <- q >= 0
  out <- numeric(length(q))
  if (any(keep)) out[keep] <- cumsum(coco_ho_pmf(past, par, max(q[keep])))[q[keep] + 1]
  out
}

coco_dp_check_x <- function(x, arg) {
  if (!is.numeric(x) || anyNA(x)) stop(sprintf("%s must be a numeric vector without missing values", arg))
  coco_check_support_limit(max(x, 0), arg)
  x
}

#' Predictive pmf on 0..xmax for the order `length(past)` model with parameters
#' `par` = (lambda, alpha, eta) (no-covariate layout), orders 1 to 4.
#' @noRd
coco_ho_pmf <- function(past, par, xmax) {
  p <- length(past)
  if (!(p %in% 1:4)) stop("past must contain the last 'order' observations, with order 1, 2, 3 or 4")
  if (any(!is.finite(past)) || any(past < 0) || any(past != round(past))) {
    stop("past must contain non-negative integers")
  }
  coco_check_count_limit(past)
  nU <- 2^p - 1
  if (!is.numeric(par) || !(length(par) %in% c(nU + 1, nU + 2))) {
    stop(sprintf(paste0("par must contain %d values (lambda, %d alpha coefficients; Poisson, eta = 0) ",
                        "or %d values (lambda, %d alpha coefficients, eta) for order %d"),
                 nU + 1, nU, nU + 2, nU, p))
  }
  par <- unname(par)
  if (length(par) == nU + 1) par <- c(par, 0)
  ok <- coco_ho_check_par(par[1 + seq_len(nU)], par[nU + 2], TRUE, p, par[1])
  alpha <- ok$alpha
  eta <- ok$eta
  ho_density(p, pmax(par[1] * ho_rates(alpha, p, TRUE), 0), eta, par[nU + 2] != 0, as.integer(past), as.integer(xmax))
}
