#' @title Fitting (G)PAR Models of Order 1 to 4
#' @description The function fits (Generalized) Poisson
#' integer autoregressive \code{(G)PAR} time series models of order 1 to 4 for count data as discussed in Jung and Tremayne (2011). Autoregressive dependence on past counts is modeled using a special random operator that preserves integer values and, through closure under convolution, ensures that the marginal distribution remains within the same family as the innovations.
#'
#' These models can be viewed as stationary finite-order Markov chains, where the innovation distribution can be either Poisson or Generalized Poisson, the latter accounting for overdispersion. Estimation is performed via maximum likelihood on the admissible parameter set. The choice between constrained and unconstrained optimization (\code{constrained.optim}) exists only with \code{legacy = TRUE} (orders 1 and 2); without constraints the parameters may then fall outside the theoretically feasible space, but optimization may be faster.
#'
#' Starting values for the numerical optimization are computed from the data (method of moments, for covariates a Poisson regression), and custom starting values can be provided. If \proglang{julia} is installed, users can opt to run the optimization in \proglang{julia} for potentially faster computation and improved numerical stability via automatic differentiation. See below for details on the \proglang{julia} implementation.
#' @param type character, either "Poisson" or "GP" indicating the type of the innovation distribution
#' @param order integer, 1, 2, 3 or 4 indicating the order of the model. Orders 3 and 4 are the general
#' window model: independent (Generalized) Poisson components for every nonempty subset of the window
#' of \code{order + 1} consecutive observations, with one coefficient \code{alpha_L} per nonempty lag set
#' (7 coefficients for order 3 and 15 for order 4, named by their lags, e.g. \code{alpha_13}). The likelihood is first maximised by box-constrained L-BFGS-B over the fractions of the
#' component rates, lambda, and eta, with the exact gradient of the recursion. An active-set Newton method in the
#' natural parameters (the coefficients, lambda, eta and beta), with the exact Hessian, then finishes the fit and
#' checks optimality (multipliers of the active constraints, positive definite reduced Hessian, Newton decrement);
#' if this check fails, a warning is issued. The Newton method ends without a certificate, with the reason in the
#' warning, if it reaches a stationary point whose reduced Hessian is singular (the likelihood is flat in some
#' direction, e.g. for a series with too little variation; the standard errors are \code{NA}), if the gradient grows to
#' more than 1e6 times its value at the start of the run (the likelihood has no maximum in the interior of the parameter
#' set, as for a nearly deterministic series), or after 40 iterations (15 in the natural parameters if the
#' coordinates with the stationary mean are available); a fit never takes more than five runs of the optimiser, and
#' a run takes at most 1000 L-BFGS-B iterations, each costing at least one gradient evaluation (a message announces fits expected to
#' take minutes). The Newton method continues next to the unit root
#' (\code{sum(alpha)} close to 1), where the natural parameters are singular, in the coordinates with the stationary
#' mean \code{lambda / (1 - sum(alpha))} in place of \code{lambda}; with the identity and relu link the rows
#' \code{X \%*\% beta >= 1e-9} (all rows of the covariate matrix) are constraints, and the fit is repeated from a start with \code{sum(alpha)} close to 1 if
#' the fit has \code{sum(alpha) >= 0.75} (the likelihood can have a second local maximum there), keeping the better
#' result. If constraints of the admissible set are active at the estimate, the
#' standard errors are those of the model restricted to the active face; coefficients fixed by the face get
#' \code{NA} standard errors, and a warning is issued. With covariates, \code{b.beta} is used only for the starting
#' values of the covariate coefficients; the coefficients are not bounded. The arguments
#' \code{constrained.optim}, \code{method_optim}, \code{start.val.adjust}, \code{replace.start.val},
#' \code{iteration.start.val} and \code{method.hessian} are ignored for orders 3 and 4, and
#' \code{julia = TRUE} uses the same algorithm in Coconots.jl (version 0.3 or higher, all orders). The assessment functions (\code{predict}, \code{cocoPit},
#' \code{cocoScore}, \code{cocoResid}, \code{cocoBoot}, \code{cocoSoc}) work for orders 3 and 4 on both backends.
#' @param data time series data to be used in the analysis: a numeric vector (or one-column matrix or data frame) of finite, non-negative integer counts, with at least \code{order + 2} observations. Counts above 170 are not supported. A constant series (in particular an all-zero one) is rejected with an error: the likelihood of such data is largest at an innovation rate of zero with the autoregressive coefficients summing to one, so the model is not identified.
#' @param xreg optional matrix (or data frame, or numeric vector for one covariate) of finite explanatory variables for use in a regression model, with one row per observation. No constant term is added: the model has one coefficient per column of \code{xreg}, and a column of ones must be included for an intercept
#' @param constrained.optim logical indicating whether optimization should be constrained, used only with \code{legacy = TRUE} (orders 1 and 2)
#' @param b.beta numeric value indicating the lower bound for the parameters of the explanatory variables for the optimization, used as a bound only with \code{legacy = TRUE} (orders 1 and 2) and in the \proglang{julia} implementation. With the generic implementation (the default, and orders 3 and 4) the covariate coefficients are not bounded and \code{b.beta} only enters the starting values
#' @param start optional numeric vector of starting values for the optimization, in the order of the fitted parameters: \code{lambda, alpha[, eta]} (order 1), \code{lambda, alpha1, alpha2, alpha3[, eta]} (order 2), \code{lambda, alpha_1, alpha_2, alpha_3, alpha_12, ...[, eta]} (orders 3 and 4, natural parameters), or \code{alpha[s][, eta], beta1, ..., betak} with covariates
#' @param start.val.adjust logical indicating whether starting values should be adjusted, used only with \code{legacy = TRUE}
#' @param method_optim character string indicating the optimization method to be used, used only with \code{legacy = TRUE} (the generic implementation always uses L-BFGS-B followed by an active-set Newton method). In the \proglang{julia} implementation this is by default the LBFGS algorithm
#' @param replace.start.val numeric value indicating the value to replace any invalid starting values, used only with \code{legacy = TRUE}
#' @param iteration.start.val numeric value indicating the proportion of the interval to use as the new starting value, used only with \code{legacy = TRUE}
#' @param method.hessian deprecated and ignored. On both backends the gradient and the Hessian of the log-likelihood are computed by forward-mode automatic differentiation (dual numbers in the \proglang{R}/C++ version, ForwardDiff in the \proglang{julia} version).
#' @param cores numeric indicating the number of threads used to evaluate the likelihood of order-2, order-3 and order-4 models on the RCPP backend. Defaults to the number of physical cores minus one, at most the CPUs allocated to the process (\code{SLURM_CPUS_PER_TASK}, \code{NSLOTS}, affinity mask on Linux) (capped at 2 while \code{_R_CHECK_LIMIT_CORES_} is set, e.g. during CRAN checks). On the generic implementation (default) the value is passed to the likelihood evaluations of all orders, but threads are used only for tables of sufficient size, which in practice occur at orders 2 to 4. With \code{legacy = TRUE} only the order-2 kernels use it, and it has no effect on order-1 models. It has no effect on the Julia backend. Results are identical for any number of threads.
#' @param julia if TRUE, the model is estimated with \proglang{julia}. This can improve computational speed significantly since \proglang{julia} makes use of derivatives using autodiff. All orders are available (Coconots.jl 0.3 or higher, the same model, parameter layout, algorithm and results as the RCPP backend up to numerical precision, standard errors and warnings as there; the status of the optimality check is stored in \code{$status}). Only \code{type}, \code{order}, \code{data}, \code{xreg}, \code{start}, \code{link_function}, \code{b.beta} and \code{legacy} are used as other inputs (default: FALSE). The Julia session uses \code{JULIA_NUM_THREADS} threads; if the variable is not set when the session starts it is set to the default of \code{cores}.
#' @param julia_installed if TRUE, the model \proglang{R} output will contain a \proglang{julia} compatible output element.
#' @param legacy logical. If FALSE (default), models of all orders are fitted by the generic implementation: box-constrained L-BFGS-B with the exact gradient, followed by an active-set Newton method with the exact Hessian. If TRUE, models of order 1 and 2 are fitted by the dedicated implementation of earlier versions (Nelder-Mead or BFGS via \code{constrOptim}/\code{optim}, controlled by \code{method_optim}, \code{constrained.optim}, \code{start.val.adjust}, \code{replace.start.val} and \code{iteration.start.val}). \code{legacy = TRUE} is an error for orders 3 and 4. With \code{julia = TRUE} it selects the frozen order 1 and 2 code of Coconots.jl. The fitted object stores the value in \code{$legacy}; \code{cocoScore}, \code{cocoPit} and \code{predict} use the dedicated density code for a legacy fit and the generic code otherwise (a fit without this field is treated as a legacy fit at orders 1 and 2). The simulations of \code{cocoBoot} and of the k-step forecasts use the generic simulator for a non-legacy fit and the dedicated simulators (orders 1 and 2) for a legacy fit; \code{cocoSim} has its own argument \code{legacy}.
#' @param link_function Specifies the link function for the conditional mean of the innovation (\eqn{\lambda}). The default is `log`, but other available options include `identity`, `relu`, and `softplus`. This parameter is applicable only when covariates are used. Note that using the `identity` link function may result in \eqn{\lambda} becoming negative. With the default implementation (\code{legacy = FALSE}) the rows \eqn{x_t'\beta \ge 10^{-9}} are constraints of the fit for the identity and the relu link, and \code{b.beta} only enters the starting values. With \code{legacy = TRUE} or \code{julia = TRUE}, the positivity of \eqn{\lambda} can be supported by ensuring that all covariates are positive and by setting \code{b.beta} to a small positive value, which restricts \eqn{\beta} to positive values.
#' @importFrom JuliaConnectoR juliaGet juliaLet
#' @importFrom stats nobs rstandard vcov coef residuals fitted extractAIC logLik
#' @importFrom ggplot2 autoplot
#' @author Manuel Huth
#' @return an object of class coco. It contains the parameter estimates, standard errors, the log-likelihood, 
#' and information on the model specifications. If \proglang{julia} is used for parameter estimation or the \proglang{julia} installation
#' parameter is set to TRUE, the results contain an additional Julia element that is called from the model \proglang{julia}
#' assessment tools if they are run with the \proglang{julia} implementation.
#' @details 
#' Memory at orders 3 and 4: the likelihood evaluations of the fit are limited to 8 GB or 40 percent of the physical memory, whichever is smaller (the Hessian pass has dual numbers and needs twice the table size of the gradient), for all tables together, and use fewer threads when the tables of several threads would exceed it; a window that needs more stops with an error giving the size, checked for the Hessian pass before the optimisation starts. The assessment functions keep the limit of 2 GB; simulation (also in \code{\link{cocoBoot}}) may exceed it for one table, see \code{\link{cocoSim}}.
#'
#' A warning is issued if the fitted autoregressive coefficients sum to one (1 - sum(alpha) <= 1e-7, the slack with which the generic fit treats a constraint as active): the implied stationary mean is then not finite and \code{\link{cocoSim}}, \code{\link{cocoBoot}} and \code{predict} with \code{k > 1} stop with an error for the fit.
#' Let a time series of counts be \eqn{\{X_t\}} and be \eqn{R(\cdot)} a random operator that differs between model specifications.
#' For more details on the random operator, see Jung and Tremayne (2011) and Joe (1996).
#' The general first-order model is of the form
#' \deqn{X_t = R(X_{t-1}) + W_t,}
#' and the general second-order model of the form
#' \deqn{X_t = R(X_{t-1}, X_{t-2}) + W_t,}
#' where \eqn{W_t} are i.i.d Poisson (\eqn{W_t \sim Po(\lambda_t)}) or Generalized
#' Poisson (\eqn{W_t \sim GP(\lambda_t, \eta)}) innovations. Through closure under convolution
#' the marginal distributions of \eqn{\{X_t\}} are therefore Poisson or Generalized Poisson distributions, respectively.
#' 
#' If no covariates are used \eqn{\lambda_t = \lambda} and if covariates are used
#' \deqn{g(\lambda_t) = \sum_{j = 1}^k \beta_j \cdot z_{t,j},}
#' whereby \eqn{z_{t,j}} is the \eqn{j}-th covariate at time \eqn{t} and \eqn{g} is a link function. No intercept is added; a constant term requires a column of ones in \code{xreg}. 
#' Currently supported link functions are: the identity \eqn{g(x) = x}, the logarithmic link
#' \eqn{g(x) = \ln x}, relu \eqn{g(x) = \max(x, \epsilon)} for small \eqn{\epsilon > 0}, and softplus
#' \eqn{g(x) = \log(\exp(x) - 1)}. To ensure positivity of \eqn{\lambda} if the identity function is used, the default implementation constrains \eqn{\sum_j \beta_j z_{t,j} \ge 10^{-9}} for all \eqn{t}; with \code{legacy = TRUE} or \code{julia = TRUE}, \eqn{\beta_j, z_{t,j} > 0} can be enforced via \code{b.beta}.
#' Alternatively, computational values of \eqn{\lambda \leq 0} can be set to a small positive value.
#' This option is named 'relu', due to its similarity to a ReLU function commonly used in machine learning.
#' The softplus link uses a numerically stable implementation of its inverse \eqn{\log(1 + \exp(x))}, ensuring \eqn{\lambda > 0} and smooth gradients everywhere.
#' 
#' 
#' Standard errors are computed by the square root of the diagonal elements of the inverse Hessian.
#' With the default generic implementation, the parameters of the order-2 model are the coefficients of the lag sets \eqn{\{1\}}, \eqn{\{2\}} and \eqn{\{1,2\}}, in the same order and with the same names (\code{alpha1}, \code{alpha2}, \code{alpha3}) as before, and the admissible region is the same (\eqn{\alpha_i \ge 0}, \eqn{\alpha_1 + \alpha_2 + \alpha_3 \le 1}, \eqn{2\alpha_1 + \alpha_3 \le 1}). Estimates for orders 1 and 2 can differ from those of earlier versions (or of \code{legacy = TRUE}) by about 1e-7, and by more where the Nelder-Mead fit had not converged. If the estimate lies on the boundary of the admissible region, the standard errors are those of the model restricted to the active face, \code{NA} for the coefficients fixed by the face, and a warning is issued.
#' 
#' This function is implemented in two versions. The default runs on RCPP. 
#' An alternative version uses a \proglang{julia} implementation which can be chosen by 
#' setting the argument \proglang{julia} to TRUE. In order to
#' use this feature, a running \proglang{julia} installation is required on the system.
#' The RCPP implementation uses by default box-constrained L-BFGS-B followed by an active-set Newton method (exact derivatives); with \code{legacy = TRUE} (orders 1 and 2) it uses the derivative-free Nelder-Mead optimizer
#' to obtain parameter estimates. The \proglang{julia} implementation (default, \code{legacy = FALSE}) runs the same algorithm as the generic RCPP implementation; with \code{legacy = TRUE} it uses \proglang{julia}'s
#' automatic differentiation in order to obtain gradients such that it can use the LBFGS algorithm for
#' optimization. This enhances the numeric stability of the optimization and yields 
#' an internal validation if both methods yield qualitatively same parameter estimates.
#' Furthermore, the \proglang{julia} implementation can increase the computational speed
#' significantly, especially for large models. 
#' 
#' The model assessment tools \code{\link{cocoBoot}}, \code{\link{cocoPit}}, and \code{\link{cocoScore}}
#' will use a \proglang{julia} implementation as well if they are called with \code{julia = TRUE} and the fit contains the \proglang{julia} handle, i.e. if \code{\link{cocoReg}} was run with \proglang{julia} or with \code{julia_installed = TRUE}. Otherwise the \proglang{R}/C++ code is used.
#' Additionally, one can make the RCPP output of \code{\link{cocoReg}} compatible with the \proglang{julia}
#' model assessments by setting \code{julia_installed} to true. In this case, the user can choose
#' between the \pkg{RCPP} and the \proglang{julia} implementation for model assessment.
#' 
#' @references 
#' Jung, R. C. and Tremayne, A. R. (2011) Convolution-closed models for count time series with applications. \emph{Journal of Time Series Analysis}, \bold{32}, 268--280.
#' 
#' Joe, H. (1996) Time series models with univariate margins in the convolution-closed infinitely divisible class. \emph{Journal of Applied Probability}, \bold{33}, 664--677.
#' @examples
#' ## GP2 model without covariates
#' length <- 1000
#' par <- c(0.5,0.2,0.05,0.3,0.3)
#' data <- cocoSim(order = 2, type = "GP", par = par, length = length)
#' fit <- cocoReg(order = 2, type = "GP", data = data)
#' 
#' ##Poisson1 model with covariates
#' length <- 1000
#' period <- 12
#' sin <- sin(2*pi/period*(1:length))
#' cos <- cos(2*pi/period*(1:length))
#' cov <- cbind(sin, cos)
#' par <- c(0.2, 0.2, -0.2)
#' data <- cocoSim(order = 1, type = "Poisson", par = par, xreg = cov, length = length,
#'                 init = 1)
#' fit <- cocoReg(order = 1, type = "Poisson", data = data, xreg = cov)
#' @export
cocoReg <- function(type, order, data, xreg = NULL, 
                    constrained.optim = TRUE, b.beta = -10,
                    start = NULL, start.val.adjust = TRUE, method_optim = "Nelder-Mead",
                    replace.start.val = 1e-5, iteration.start.val = 0.6,
                    method.hessian = NULL, cores=NULL, julia=FALSE,
                    julia_installed=FALSE, link_function="log", legacy = FALSE) {
  seasonality <- c(1, 2) #will be used as argument in future versions

  if (!is.null(method.hessian)) {
    warning("'method.hessian' is deprecated and ignored: derivatives are computed by automatic differentiation.")
  }

  if (is.null(cores)) {
    cores <- coco_default_cores()
  }

  if ((type != "GP") & (type != "Poisson")) {
    stop("Option 'type' must be either Poisson or GP")
  }

  coco_check_order(order)

  # Input checks shared by both backends: the starting values need the sample
  # variance and the autocorrelation at lag `order`, and the likelihood at
  # least two transitions; counts above COCO_MAX_COUNT overflow the
  # factorials; a rank-deficient xreg leaves the model unidentified.
  coco_check_data(data)
  xreg <- coco_as_xreg(xreg, length(coco_count_values(data)))
  coco_check_length(length(coco_count_values(data)), order + 2, "cocoReg",
                    sprintf("order-%d model: starting values from the lag-%d autocorrelation, at least two transitions in the likelihood",
                            order, order))
  coco_check_count_limit(data)
  if (!is.null(xreg)) {
    coco_check_xreg_rank(xreg)
  }

  if (order > 2) {
    if (isTRUE(legacy)) stop("legacy = TRUE is available only for orders 1 and 2; orders 3 and 4 are fitted by the generic implementation.")
  }

  # Default: the generic implementation for all orders (cocoReg_ho). The dedicated
  # order-1/2 implementation (legacy = TRUE) and the julia backend are used otherwise.
  if (!julia && !isTRUE(legacy)) {
    output <- cocoReg_ho(type = type, order = order, data = data, xreg = xreg, start = start,
                         b.beta = b.beta, link_function = link_function, cores = cores)
    if (julia_installed) {
      output$julia_reg <- coco_make_julia_reg(output)
    }
    class(output) <- "coco"
    coco_warn_unit_root(output)
    return(output)
  }

  if (julia){
    start_time <- Sys.time()
    # the parameter layout is the one of the R package on both backends (lambda first)
    fit_julia <- cocoRegJulia(type, order, data, xreg, start, link_function, b.beta, isTRUE(legacy))
    end_time <- Sys.time()

    # fit_julia: proxy of the result dict without its "optimization" entry
    fit_vals <- juliaRegSummary(fit_julia)
    nms <- if (order <= 2L) coco_ho_par_names_12(order, type == "GP", if (is.null(xreg)) 0L else ncol(xreg)) else
      coco_ho_par_names(order, type == "GP", if (is.null(xreg)) 0L else ncol(xreg))
    pars <- stats::setNames(fit_vals$parameter, nms)
    se <- stats::setNames(fit_vals$se, nms)
    hes <- fit_vals$hessian
    if (length(hes)) dimnames(hes) <- list(nms, nms)
    inv_hes <- fit_vals$covariance_matrix
    dimnames(inv_hes) <- list(nms, nms)
    gra <- fit_vals$gradient
    if (length(gra)) names(gra) <- nms

    julia_out <- list(
      "par" = pars, "gradient" = if (length(gra)) gra else NULL, "hessian" = if (length(hes)) hes else NULL,
      "inv hessian" = inv_hes, "se" = se, "ts" = data, "type" = type, "order" = order, cov = xreg,
      "seasonality" = seasonality, "likelihood" = fit_vals$log_likelihood,
      "duration" = end_time - start_time, julia_reg = fit_julia,
      "link_function" = link_function, "legacy" = isTRUE(legacy), "status" = fit_vals$status)
    class(julia_out) <- "coco"

    # the warnings of the Julia fit (the same texts as on the RCPP path)
    for (w in fit_vals$warnings) warning(w, call. = FALSE)
    if (!any(grepl("sum to one", fit_vals$warnings, fixed = TRUE))) coco_warn_unit_root(julia_out)
    return(julia_out)
  }
  
  if (is.null(xreg)) {
    
    output <- cocoReg_base(
      type = type, order = order, data = data, seasonality = seasonality, 
      constrained.optim = constrained.optim, start = start,
      start.val.adjust = start.val.adjust, replace.start.val = replace.start.val, method_optim=method_optim,
      iteration.start.val = iteration.start.val, method.hessian = method.hessian, julia_installed=julia_installed, link_function=link_function,
      cores = cores
    )
  } else {
    output <- cocoReg_cov(
      type = type, order = order, data = data, xreg = xreg, seasonality = seasonality,
      constrained.optim = constrained.optim, b.beta = b.beta, start = start, method_optim=method_optim,
      start.val.adjust = start.val.adjust, replace.start.val = replace.start.val,
      iteration.start.val = iteration.start.val, method.hessian = method.hessian, julia_installed=julia_installed, link_function=link_function,
      cores = cores
    )
  }
  
  output$legacy <- TRUE
  class(output) <- "coco"

  coco_warn_unit_root(output)
  return(output)
}

#' Warning if the fitted autoregressive coefficients sum to one (1 - sum(alpha) at most 1e-7, the
#' slack with which the active-set method of the generic fit treats a constraint as active): the
#' stationary mean lambda / ((1 - sum(alpha)) (1 - eta)) is then not finite or huge and
#' simulation-based tools (cocoSim, cocoBoot, predict with k > 1) stop with an error.
#' @noRd
coco_warn_unit_root <- function(fit) {
  nU <- 2^fit$order - 1L
  alpha <- unname(fit$par[(if (is.null(fit$cov)) 1L else 0L) + seq_len(nU)])
  if (anyNA(alpha) || !all(is.finite(alpha))) return(invisible(NULL))
  slack <- 1 - sum(alpha)
  if (slack <= COCO_UNIT_ROOT_TOL) {
    warning(sprintf(paste("The autoregressive coefficients of the fit sum to one (1 - sum(alpha) = %.2g): the",
                          "estimate is at the unit root and the implied stationary mean is not finite. The",
                          "likelihood-based tools remain available, but cocoSim(), cocoBoot() and predict() with",
                          "k > 1 (which simulate from the fit) stop with an error."), max(slack, 0)), call. = FALSE)
  }
  invisible(NULL)
}

#' Julia-compatible result dict of an R fit (generic fits of any order; same parameter layout on both
#' sides, the "legacy" flag of the fit selects the Julia code path)
#' @noRd
coco_make_julia_reg <- function(fit) {
  pars <- unname(fit$par)
  addJuliaFunctions()
  JuliaConnectoR::juliaCall("Coconots.create_julia_dict",
                            list("parameter", "covariance_matrix", "log_likelihood",
                                 "type", "order", "data", "covariates",
                                 "link", "starting_values", "optimizer",
                                 "lower_bounds", "upper_bounds", "optimization",
                                 "max_loop", "legacy"),
                            list(pars, unname(fit[["inv hessian"]]), fit$likelihood,
                                 fit$type, as.integer(fit$order), as.numeric(fit$ts), fit$cov,
                                 fit$link_function, NULL, NULL, NULL, NULL,
                                 NULL, NULL, isTRUE(fit$legacy)))
}

#' Does the density-based assessment of a fit use the generic implementation?
#' Orders 3 and 4 always; orders 1 and 2 unless the fit is a legacy fit (a fit
#' without the `legacy` field, e.g. from an older version or from julia, counts as legacy).
#' @noRd
coco_use_generic <- function(coco) {
  coco$order > 2 || identical(coco$legacy, FALSE)
}

#' @exportS3Method
summary.coco <- function(object, ..., score = FALSE) {
  # Attach score flag to the object and set the class to "summary.coco"
  object$score <- score
  class(object) <- "summary.coco"
  return(object)
}

#' @exportS3Method
print.summary.coco <- function(x, ...) {
  coco <- x
  
  # Create data vectors with rounded values
  estimates <- round(coco$par, 4)
  se_values <- round(coco$se, 4)
  t_values <- round(coco$par / coco$se, 4)
  
  # Combine into a data frame for display
  df <- data.frame("Estimate" = estimates,
                   "Std. Error" = se_values,
                   "t" = t_values)
  
  # Parameter names (model order and type; covariate names instead of lambda)
  rownames(df) <- get_coco_param_names(coco)
  
  cat("Coefficients:\n")
  print(df, print.gap = 3, quote = FALSE, na.print = "")
  
  # Check if Julia regression flag is set
  julia <- !is.null(coco$julia_reg)
  
  # Build the output string with basic model statistics
  output_lines <- paste0(
    "\nType: ", coco$type,
    "\nOrder: ", coco$order,
    "\n\nLog-likelihood: ", round(coco$likelihood, 4)
  )
  
  if (isTRUE(coco$score)) {
    # When score flag is true, compute the additional scores
    score_vals <- cocoScore(coco, julia = julia)
    output_lines <- paste0(
      output_lines,
      "\nLogarithmic score: ", round(score_vals$log.score, 4),
      "\nQuadratic score: ", round(score_vals$quad.score, 4),
      "\nRanked probability score: ", round(score_vals$rps.score, 4),
      "\nAIC: ", round(score_vals$aic, 4),
      "\nBIC: ", round(score_vals$bic, 4)
    )
  } else {
    # Calculate AIC and BIC using the default formulas
    aic_value <- round(2 * length(coco$par) - 2 * coco$likelihood, 4)
    bic_value <- round(length(coco$par) * log(length(coco$ts)) - 2 * coco$likelihood, 4)
    output_lines <- paste0(
      output_lines,
      "\nAIC: ", aic_value,
      "\nBIC: ", bic_value
    )
  }
  
  cat(output_lines, "\n")
}

#' @exportS3Method
print.coco <- function(x, ...) {
  # Title and basic model information
  cat("Fitted coco Model\n")
  cat("====================================\n")
  cat("Type: ", x$type, "\n", sep = "")
  cat("Order: ", x$order, "\n", sep = "")
  # the link function exists only with covariates (legacy fits store NULL without them)
  if (!is.null(x$cov) && !is.null(x$link_function)) cat("Link Function: ", x$link_function, "\n", sep = "")
  
  # Coefficient information (with names assigned via coef.coco)
  cat("\nCoefficients:\n")
  print(coef(x))
  
  # Log-likelihood
  cat("\nLog-likelihood: ", round(x$likelihood, 4), "\n", sep = "")
  
  # Duration of model estimation (if available)
  if(!is.null(x$duration)) {
    cat("Duration (seconds): ", as.numeric(x$duration), "\n", sep = "")
  }
  
  # Covariate information (if available)
  if(!is.null(x$cov)) {
    cov_names <- colnames(x$cov)
    if(is.null(cov_names)) {
      cov_names <- paste0("X", seq_len(ncol(x$cov)))
    }
    cat("Covariates: ", paste(cov_names, collapse = ", "), "\n")
  }
  
  invisible(x)
}

#' @exportS3Method
fitted.coco <- function(object, ...) {
  # Compute the residuals (fitted values, residuals, and other diagnostics)
  res <- cocoResid(object, ...)
  # Return only the fitted values
  res$fitted
}

#' @exportS3Method
residuals.coco <- function(object, ...) {
  res <- cocoResid(object, ...)
  res$residuals
}

#' @exportS3Method
coef.coco <- function(object, ...) {
  params <- object$par
  names(params) <- get_coco_param_names(object)
  params
}


#' @exportS3Method
vcov.coco <- function(object, ...) {
  if (!is.null(object[["inv hessian"]])) {
    V <- object[["inv hessian"]]
  } else {
    stop("Covariance matrix not available for this object")
  }
  
  param_names <- get_coco_param_names(object)
  rownames(V) <- param_names
  colnames(V) <- param_names
  V
}

#' @exportS3Method
rstandard.coco <- function(model, ...) {
  res <- cocoResid(model, ...)
  res$pe.resid
}

#' @exportS3Method
nobs.coco <- function(object, ...) {
  length(object$ts)
}

#' @exportS3Method
extractAIC.coco <- function(fit, scale = 0, k = 2, ...) {
  df <- length(fit$par)
  aic_value <- -2 * fit$likelihood + k * df
  c(df, aic_value)
}

#' @exportS3Method
logLik.coco <- function(object, ...) {
  val <- object$likelihood
  npar <- length(object$par)
  
  attr(val, "nobs") <- length(object$ts)
  attr(val, "df") <- npar
  class(val) <- "logLik"
  val
}

get_coco_param_names <- function(object) {
  # Define parameter names based on the model order and type.
  if (object$order == 1) {
    if (object$type == "Poisson") {
      param_names <- c("lambda", "alpha")
    } else if (object$type == "GP") {
      param_names <- c("lambda", "alpha", "eta")
    } else {
      param_names <- character(0)
    }
  } else if (object$order > 2) {
    param_names <- coco_ho_par_names(object$order, object$type == "GP")
  } else if (object$order == 2) {
    if (object$type == "Poisson") {
      param_names <- c("lambda", "alpha1", "alpha2", "alpha3")
    } else if (object$type == "GP") {
      param_names <- c("lambda", "alpha1", "alpha2", "alpha3", "eta")
    } else {
      param_names <- character(0)
    }
  } else {
    param_names <- character(0)
  }
  
  # If covariates are included, remove "lambda" and append the covariate names.
  if (!is.null(object$cov)) {
    if (is.null(colnames(object$cov))) {
      colnames(object$cov) <- paste0("X", seq_len(ncol(object$cov)))
    }
    param_names <- c(param_names[param_names != "lambda"], colnames(object$cov))
  }
  
  param_names
}

#' @exportS3Method
autoplot.coco <- function(object, which = "fitted", ...) {
  # Ensure ggplot2 namespace is loaded
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for this function to work")
  }
  
  # Calculate fitted values and residuals using your internal function.
  resid_out <- cocoResid(object, ...)
  ts_obs <- object$ts
  # Generate a time index; note that fitted values and residuals are computed for observations
  # starting at index (order + 1)
  time_index <- seq_along(ts_obs)
  valid_index <- time_index[(object$order + 1):length(ts_obs)]
  
  if (which == "fitted") {
    # Create a data frame for plotting the observed and fitted values.
    df <- data.frame(Time = valid_index,
                     Observed = ts_obs[(object$order + 1):length(ts_obs)],
                     Fitted = resid_out$fitted)
    
    p <- ggplot2::ggplot(df, ggplot2::aes(x = Time)) +
      ggplot2::geom_line(ggplot2::aes(y = Observed), color = "black") +
      ggplot2::geom_line(ggplot2::aes(y = Fitted), color = "steelblue", linetype = "dashed") +
      ggplot2::labs(title = "Observed vs. Fitted Values",
                    y = "Count") +
      ggplot2::theme_bw()
    
    return(p)
    
  } else if (which == "residuals") {
    # Plot the standardized (Pearson) residuals over time.
    df <- data.frame(Time = valid_index,
                     Residuals = resid_out$pe.resid)
    
    p <- ggplot2::ggplot(df, ggplot2::aes(x = Time, y = Residuals)) +
      ggplot2::geom_line(color = "black") +
      ggplot2::labs(title = "Pearson Residuals",
                    y = "Pearson Residual") +
      ggplot2::theme_bw()
    
    return(p)
    
  } else if (which == "acf") {
    # Create an ACF plot of the standardized residuals.
    acf_obj <- stats::acf(resid_out$pe.resid, plot = FALSE)
    df <- data.frame(Lag = as.numeric(acf_obj$lag),
                     ACF = acf_obj$acf)
    
    p <- ggplot2::ggplot(df, ggplot2::aes(x = Lag, y = ACF)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
      ggplot2::geom_bar(stat = "identity", fill = "steelblue") +
      ggplot2::labs(title = "ACF of Pearson Residuals") +
      ggplot2::theme_bw()
    
    return(p)
    
  } else {
    stop("Invalid 'which' argument. Choose from 'fitted', 'residuals', or 'acf'.")
  }
}

#' @exportS3Method
plot.coco <- function(x, interactive = TRUE, ...) {
  
  if (interactive) {
    # Display the standardized residuals plot first.
    p_resid <- autoplot.coco(x, which = "residuals", ...)
    print(p_resid)
    
    # Wait for user input before continuing.
    readline(prompt = "Press Enter to view the ACF plot...")
    
    # Now display the ACF plot of the standardized residuals.
    p_acf <- autoplot.coco(x, which = "acf", ...)
    print(p_acf)
    
  } else {
    # For non-interactive usage, default to a single plot.
    # For example, the observed vs. fitted plot.
    p <- autoplot.coco(x, which = "acf", ...)
    print(p)
  }
}
