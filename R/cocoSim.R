#' @title Simulation of Count Time Series
#' @description The function generates a time series of low counts from the (G)PAR model class for a specified
#'  innovation distribution, sample size, lag order,
#' and parameter values. 
#' @param type character, either "Poisson" or "GP" indicating the type of the innovation distribution
#' @param order integer, 1, 2, 3 or 4 indicating the order of the model. Orders 3 and 4 are the general
#'  model with one coefficient per nonempty lag set (see \code{\link{cocoReg}}). Without covariates and without \code{init} the first \code{order} values are drawn from the exact stationary law of the window, so no burn-in is used. With \code{init}, which must contain at least \code{order} values, the last \code{order} values of \code{init} start the series. With covariates and without \code{init}, no burn-in is used and a warning is issued, as for orders 1 and 2. With the generic simulator (all orders, \code{legacy = FALSE}) the parameters must lie in the admissible set of \code{\link{cocoReg}}, which is the one checked by every generic function (simulation, \code{cocoBoot}, \code{predict}, \code{cocoScore}, \code{cocoPit}, \code{cocoResid}, \code{dGP}, \code{pGP}) with the same messages: \code{lambda} (or \code{lambda_t}) positive, 0 <= alpha <= 1, sum(alpha) <= 1, nonnegative component rates (up to rounding, 1e-12) and 0 <= eta <= 1. On the boundary sum(alpha) = 1 or eta = 1 the limit from the inside is used; the stationary mean is not finite and the simulation stops with an error (see Details).
#' @param par numeric vector, the parameters of the model, the number of elements
#'  in the vector depends on the type and order specified. Without covariates the layout is \code{lambda, alpha[, eta]} (order 1) and \code{lambda, alpha1, alpha2, alpha3[, eta]} (order 2), with \code{eta} for type "GP" only. With covariates there is no \code{lambda}: the layout is \code{alpha[, eta], beta_1, ..., beta_k} (order 1) and \code{alpha1, alpha2, alpha3[, eta], beta_1, ..., beta_k} (order 2), with one coefficient per column of \code{xreg}. For orders 3 and 4: \code{lambda}, the coefficients
#'  \code{alpha_1, alpha_2, alpha_3, alpha_12, alpha_13, alpha_23, alpha_123, ...} (7 for order 3, 15 for order 4; ordered by the size of
#'  the lag set, then lexicographically), and \code{eta} for type "GP"
#'  (with covariates: the coefficients, \code{eta}, and the regression coefficients, without \code{lambda}). 
#' @param length integer, the number of observations in the generated time series
#' @param xreg matrix or data frame of control variables, or a numeric vector for one covariate (default: NULL). No constant term is added; a column of ones must be included for an intercept.
#' @param init numeric vector, initial data to use (default: NULL). See details
#' for more information on the usage.
#' @param julia If TRUE, the \proglang{julia} implementation is used. All orders are available (Coconots.jl, same parameter layout and model as the RCPP backend). The generic Julia simulator takes \code{init} like the RCPP one; with \code{legacy = TRUE} (orders 1 and 2) the old Julia simulator is used, which ignores \code{init} (default: FALSE).
#' @param link_function Specifies the link function for the conditional mean of the innovation (\eqn{\lambda}). The default is `log`, but other available options include `identity`, `relu`, and `softplus`. This parameter is applicable only when covariates are used. Note that using the `identity` link function may result in \eqn{\lambda} becoming negative. To prevent this, ensure all covariates are positive and restrict the parameter \eqn{\beta} to positive values.
#' @param julia_seed Seed for the \proglang{julia} implementation. Only used if \proglang{julia} equals TRUE.
#' @param legacy logical, only for orders 1 and 2 on the RCPP backend (with \code{julia = TRUE} it selects the old Julia simulator; orders 3 and 4 always use a generic simulator). If FALSE (default), the series is simulated by the generic simulator that is used for all orders: the carried-over part of the past is drawn by inverse transform with one uniform per observation, the innovation is added; without covariates and without \code{init} the first \code{order} values are an exact draw from the stationary law and no burn-in is used. If TRUE, the dedicated simulator of versions up to 2.0.5 is used, which draws the start values from the innovation distribution and, without covariates and without \code{init}, discards a burn-in of 200 observations. The two give series with the same distribution but different draws for the same seed.
#' @return a vector of the simulated time series 
#' @section Memory (orders 3 and 4):
#' The simulator keeps its tables, the per-history cache and the box of precomputed tables within 2 GB together and hands freed memory back after large evaluations. A rare history of large counts needs one window table whose size grows roughly with the fifth power of the counts (four counts of 60 need about 2 GB, of 70 about 5 GB). Such a table is allowed up to 8 GB; the simulation then releases the cache and the box, warns with the size and the history, and frees the table after the draw. A larger table stops with an error naming the history, the path and the time; a table whose size a lower bound already exceeds is refused at once ("needs at least"), before it is built (Poisson and Generalized Poisson), and otherwise while it is built. If the next table of a step, larger than the one before, would exceed the limit, the largest extent that fits is tried first, so that an error occurs only if the draw lies beyond that table too. The fill of a large window table is shared by the threads that \code{cores} of the fit functions would use (all but one of the physical cores by default). The draws do not depend on these limits or on the number of threads.
#' @details The function checks for valid input of the type, order, parameters, and initial data
#' before generating the time series. Criterion for the generic simulator: an upper bound of the mean count, m_t = sum(alpha) * max(m_(t-1), ..., m_(t-p)) + lambda_t / (1 - eta), is run forward over the simulated steps from the mean of the start values (the values of \code{init}, or lambda_t / (1 - eta) of the first \code{order} time points; without covariates it is the stationary mean lambda / ((1 - sum(alpha)) (1 - eta))). The function stops with an error before any random number is drawn if (i) 1 - sum(alpha) <= 1e-7 (the autoregressive coefficients sum to one: the stationary mean is not finite and the counts grow like a random walk, which makes the recursions very slow long before the count limit is reached), or (ii) the bound is not finite or exceeds the largest supported count 170 at some simulated step (innovation rate too large for the count limit, or a stationary mean above 170). Models whose bound stays below 170 are simulated as before. The same check applies to \code{\link{cocoBoot}} and to \code{predict} with \code{k > 1} of a fit (which simulate from the fitted model).
#'
#'The init parameter allows users to set a custom burn-in period
#'for the simulation. By default, when simulating with covariates, no burn-in
#'period is specified since there is no clear choice on the covariates.
#'However, the init argument gives users the flexibility to select an
#'appropriate burn-in period for the covariate case. One way to do this is to
#'simulate a time series using \code{\link{cocoSim}} with appropriate covariates and pass the
#'resulting time series to the
#'init argument of a new \code{\link{cocoSim}} run so that the first time series is used as
#'the burn-in period. 
#'If init is not specified for the covariate case, a warning will be returned
#'to prompt the user to specify a custom burn-in period. This helps ensure that
#'the simulation accurately captures the dynamics of the system being modeled.
#' @author Manuel Huth
#' @examples
#' #First Order Model
#' lambda <- 1
#' alpha <- 0.4
#' set.seed(12345)
#' 
#' # Simulate using the RCPP implementation
#' data_rcpp <- cocoSim(order = 1, type = "Poisson", par = c(lambda, alpha), length = 100)
#' 
#' @examples
#' # Second Order Model
#' lambda <- 1
#' alpha_1 <- 0.3
#' alpha_2 <- 0.1
#' alpha_3 <- 0.2
#' eta <- 0.2
#' data_gp2 <- cocoSim(order = 2, type = "GP",
#'                     par = c(lambda, alpha_1, alpha_2,alpha_3,eta),
#'                     length = 100)
#' @export

cocoSim <- function(type, order, par, length, xreg = NULL, init = NULL, 
                    julia=FALSE, julia_seed = NULL, link_function="log",
                    legacy = FALSE) {
  seasonality <- c(1, 2) #will be used as argument in future versions
  
  xreg <- coco_as_xreg(xreg)
  if (!is.null(init)) {
    coco_check_count_limit(init, "initial")
  }
  
  if (julia && (!isTRUE(legacy) || order > 2)) {   # generic Julia simulator (legacy at orders 3 and 4: an error of Coconots.jl)
    coco_check_order(order)
    setJuliaSeed(julia_seed)
    return(coco_check_simulated(cocoSimJulia(type, order, par, length, xreg, link_function, init, legacy = isTRUE(legacy))))
  }

  if (order %in% c(3, 4)) {
    coco_check_order(order)
    return(coco_check_simulated(cocoSim_ho(type, order, par, length, xreg, init, link_function)))
  }

  if (!legacy && !julia) {   # generic kernels: parameter checks of coco_ho_check_par()
    return(coco_check_simulated(cocoSim_ho(type, order, par, length, xreg, init, link_function)))
  }

  if (is.null(init)) {
    length_burn_in <- 200
    init_add <- 0
  } else {
    length_burn_in <- 0
    init_add <- order
  }
  
  if (is.null(xreg)) {
    if (order == 2){
      
      if (par[2] + par[4] > 1) {
        stop("The condition alpha_1 + alpha_3 < 1 ist not satisfied")
      }
      
      if ((par[2] < 0) | (par[3] < 0) | (par[4] < 0) | (par[2] >= 1) | (par[3] >= 1) | (par[4] >= 1)) {
        stop("The alpha parameters must be within the unit interval")
      }
      

      if ((type == "GP") & ((par[5] < 0) | (par[5] >= 1))) {
          stop("eta must be within the unit interval")
      }


    } else {
      if ((par[2] < 0) | (par[2] >= 1))  {
        stop("alpha must be within the unit interval")
      }
      if ((type == "GP") & ((par[3] < 0) | (par[3] >= 1))){
        stop("eta must be within the unit interval")
      }
    }
    
    if (julia){
      if (!is.null(julia_seed)){
        setJuliaSeed(julia_seed)
      }
      return(coco_check_simulated(cocoSimJulia(type, order, par, length, xreg, link_function, legacy = TRUE)))
    }
    size <- length + length_burn_in + init_add
    output <- cocoSim_base(type = type, order = order, par = par, size = size,
                           seasonality = seasonality, init = init)
    output$data <- output$data[(length_burn_in+1):(length+length_burn_in)]
  } else {
    if (order == 2){
      
      if (par[1] + par[3] > 1) {
        stop("The condition alpha_1 + alpha_3 < 1 ist not satisfied")
      }
      
      if ((par[1] < 0) | (par[2] < 0) | (par[3] < 0) | (par[1] >= 1) | (par[2] >= 1) | (par[3] >= 1)) {
        stop("The alpha parameters must be within the unit interval")
      }

      if ((type == "GP") & ((par[4] < 0) | (par[4] >= 1))){
        stop("eta must be within the unit interval")
      }
      
    } else {
      if ((par[1] < 0) | (par[1] >= 1))  {
        stop("alpha must be within the unit interval")
      }
      if ((type == "GP") & ((par[2] < 0) | (par[2] >= 1))){
        stop("eta must be within the unit interval")
      }
    }
    
    if (julia){
      setJuliaSeed(julia_seed)
      return(coco_check_simulated(cocoSimJulia(type, order, par, length, xreg, link_function, legacy = TRUE)))
    }
    size <- length + init_add
    output <- cocoSim_cov(
      type = type, order = order, par = par, size = size, xreg = xreg,
      seasonality = seasonality, init = init, link_function=link_function
    )
    
  }

  return(coco_check_simulated(output$data))
}

#' Simulated counts above COCO_MAX_COUNT are outside the supported range
#' (the C++ simulation already stops when such a count enters the thinning
#' step; this also covers the last value and the Julia backend).
#' @noRd
coco_check_simulated <- function(x) {
  coco_check_count_limit(x, "simulated")
  x
}
