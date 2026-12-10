#' @title K-Step Ahead Forecast Distributions
#' @description Computes the k-step ahead forecast (distributions) using the models in the coconots package. 
#' 
#' @param object An object that has been fitted previously, of class coco.
#' @param k The number of steps ahead for which the forecast should be computed (Default: 1).
#' @param number_simulations The number of simulation runs to compute (Default: 1000).
#' @param alpha Significance level used to construct the prediction intervals (Default: 0.05).
#' @param simulate_one_step_ahead If FALSE, the one-step ahead prediction is obtained using the analytical predictive distribution. If TRUE, bootstrapping is used.
#' @param max The maximum number of the forecast support for the plot. If NULL all values for which the cumulative distribution function is below 1- epsilon are used for the plot.
#' @param epsilon If max is NULL, epsilon determines the range of the support that is used by subsequent automatic plotting using R's plot() function.
#' @param xcast An optional matrix of covariate values for the forecasting, with one column per column of the \code{xreg} of the fit (no constant term is added; one row per step; a vector is read as one covariate over the steps, or as the covariates of one step if the model has several). If `NULL`, the function assumes no covariates.
#' @param decimals Number of decimal places for the forecast probabilities
#' @param julia  if TRUE, the estimate is predicted with \proglang{julia} (Default: FALSE). All orders are available. For \code{k = 1} with \code{simulate_one_step_ahead = FALSE}, \proglang{julia} is used only if the fit contains the \proglang{julia} handle (fitted with \code{julia = TRUE} or \code{julia_installed = TRUE}), otherwise the \proglang{R}/C++ code is used. Whenever the k-step bootstrap is run (\code{k > 1} or \code{simulate_one_step_ahead = TRUE}), \code{julia = TRUE} calls \proglang{julia} on the handle of the fit without a check; for a fit without the handle this results in an error from \proglang{julia}.
#' @param ... Not used.
#'
#' @return A \code{cocoForecastCollection} object (list of \code{cocoForecast} objects, one per step ahead). Use \code{summary()} to obtain a data frame of point forecasts (mean, median, mode) and prediction intervals. Individual steps are accessible via \code{forecast[[i]]}.
#' 
#' @importFrom ggplot2 autoplot
#' @importFrom stats predict
#' @details For \code{k > 1} the function simulates from the fitted model and stops with an error, before simulating, if the autoregressive coefficients sum to one or the model implies a mean count above the largest supported count 170 (see \code{\link{cocoSim}}). The one-step forecast stops with an error if less than half of the predictive probability lies on the supported counts 0, ..., 170 (an innovation rate far above the count limit); with an explicit \code{max} no such check is made.
#' Returns forecasts for each mass point of the k-step ahead
#' distribution for the fitted model. The exact predictive distributions for
#' one-step ahead predictions for
#' the models included here are provided in Jung and Tremayne (2011), maximum
#' likelihood estimates replace the true model parameters. 
#' For k>1 forecast distributions are estimated using a parametric bootstrap. See Jung and Tremayne (2006).
#' Out-of-sample values
#' for covariates can be provided, if necessary. The paths of the bootstrap are simulated by the generic simulator for a fit with \code{legacy = FALSE} and by the dedicated simulators for a fit with \code{legacy = TRUE} (orders 1 and 2). With \code{julia = TRUE} the k-step paths are simulated by Coconots.jl, which also returns the exact one-step distribution as step 1 of a generic fit (unless \code{simulate_one_step_ahead = TRUE}).
#' 
#' @examples
#' length <- 500
#' pars <- c(1, 0.4)
#' set.seed(12345)
#' data <- cocoSim(order = 1, type = "Poisson", par = pars, length = length)
#' fit <- cocoReg(order = 1, type = "Poisson", data = data)
#' forecast <- predict(fit, k=1, simulate_one_step_ahead = FALSE)
#' plot(forecast[[1]]) #plot one-step ahead forecast distribution
#' 
#' @references 
#' Jung, R.C. and Tremayne, A. R. (2011) Convolution-closed models for count time series with applications. \emph{Journal of Time Series Analysis}, \bold{32}, 3, 268--280.
#' 
#' Jung, R.C. and Tremayne, A.R. (2006) Coherent forecasting in integer time series models. 
#'  \emph{International Journal of Forecasting} \bold{22}, 223--238
#' @rdname predict.coco
#' @exportS3Method
predict.coco <- function(object, k=1, number_simulations=1000,
                         alpha=0.05,
                         simulate_one_step_ahead = FALSE,
                         max=NULL, epsilon=1e-8, xcast=NULL,
                         decimals = 4,
                         julia=FALSE,...) {
  if (!is.null(xcast)) {
    if (is.data.frame(xcast)) xcast <- as.matrix(xcast)
    if (is.null(dim(xcast))) {   # a vector: one covariate over k steps, or the covariates of one step
      xcast <- if (!is.null(object$cov) && ncol(as.matrix(object$cov)) == 1) matrix(xcast, ncol = 1) else matrix(xcast, nrow = 1)
    }
    if (!is.numeric(xcast) || anyNA(xcast)) stop("'xcast' must be numeric without missing values", call. = FALSE)
  }
  
  if ((k==1) & (!simulate_one_step_ahead)){
    return(cocoForecastOneStep(object, max=max, epsilon=epsilon, xcast=xcast,
                               alpha=alpha,
                    decimals=decimals, julia=julia))
  } else if ((k > 1) & (!simulate_one_step_ahead))  {
    
    k_steps <- cocoForecastKSteps(object, k=k, number_simulations=number_simulations,
                       covariates=xcast, alpha=alpha,
                       decimals=decimals, 
                       julia=julia, simulate_one_step_ahead=FALSE, max=max, epsilon=epsilon)
    # Coconots.jl returns the exact step 1 itself for generic fits; the legacy Julia code and the
    # RCPP backend simulate it, so it is replaced here
    if (!(julia && !isTRUE(object$legacy))) {
      k_steps[[1]] <- cocoForecastOneStep(object, max=max, epsilon=epsilon, xcast=xcast,
                                          alpha=alpha,
                                          decimals=decimals, julia=julia)[[1]]
    }
    return(k_steps)
  } else {
    return(cocoForecastKSteps(object, k=k, number_simulations=number_simulations,
                              covariates=xcast, alpha=alpha,
                              decimals=decimals, 
                              julia=julia, simulate_one_step_ahead=TRUE, max=max, epsilon=epsilon))
  }
}


#' @importFrom ggplot2 autoplot
#' @export
ggplot2::autoplot


#' @exportS3Method
autoplot.cocoForecast <- function(object, width = 0.9, ...) {
  df <- data.frame(x = factor(object$x, levels = sort(unique(object$x))),
                   p = as.numeric(object$densities_plot))
  
  ggplot2::ggplot(df, ggplot2::aes(x = x, y = p)) +
    ggplot2::geom_col(width = width) +
    ggplot2::labs(title = "Probability Forecast", x = "Support", y = "Probability") +
    ggplot2::theme_bw() +
    ggplot2::theme(text = ggplot2::element_text(size = 20))
}


#' @exportS3Method
plot.cocoForecast <- function(x, ...) {
  p <- autoplot(
    x,
    ...
  )
  suppressWarnings({print(p)})
}

#' @importFrom ggplot2 autoplot
#' @export
ggplot2::autoplot
#' @exportS3Method
autoplot.cocoForecastCollection <- function(object, forecast_type="mode",
                                            n_lags_plot=30, ...){
  return_forecast <- function(i){
    L <- object[[i]]
    c(df_data[nrow(df_data), "t"]+i, NA, L[[forecast_type]], L[["lower"]], L[["upper"]])
  }
  
  relevant_data <- object[[1]]$data[max(1,(length(object[[1]]$data)-n_lags_plot+1)):length(object[[1]]$data)]
  df_data <- cbind(max(1,(length(object[[1]]$data)-n_lags_plot+1)):length(object[[1]]$data), relevant_data, NA, NA, NA)
  colnames(df_data) <- c("t", "x", "forecast", "lower", "upper")
  
  df <- as.data.frame(t(sapply(1:length(object), return_forecast)))
  colnames(df) <- c("t", "x", "forecast", "lower", "upper")
  
  df_plot <- rbind(df_data, df)
  
  df_transition <- df_plot[(nrow(df_plot)-length(object)):nrow(df_plot) ,]
  df_transition[1, "forecast"] <- df_transition[1, "x"] 
  
  pl <- ggplot2::ggplot(mapping = ggplot2::aes(x = df_plot[, "t"], y = df_plot[, "x"])) +
    ggplot2::geom_point(ggplot2::aes(color="Data")) + ggplot2::geom_line() + 
    ggplot2::geom_point(mapping = ggplot2::aes(x = df[, "t"], y = df[, "forecast"],
                                               color = "Prediction")) +
    ggplot2::geom_line(mapping = ggplot2::aes(x = df_transition[, "t"],
                                              y = df_transition[, "forecast"]),
                       color = "steelblue", linetype = "dotted") +
    ggplot2::geom_errorbar(mapping = ggplot2::aes(
      ymin = df_plot[, "lower"],
      ymax = df_plot[, "upper"]), color = "steelblue") +
    ggplot2::labs(title = paste0(forecast_type, " forecast"), x = "Time", y = "Count (x)") +
    ggplot2::theme_bw() + ggplot2::theme(text = ggplot2::element_text(size = 20)) +
    ggplot2::scale_color_manual(name='',
                                breaks=c('Data', 'Prediction'),
                                values=c('Data'='black', 'Prediction'='steelblue'))
  
  pl
}

#' @exportS3Method
plot.cocoForecastCollection <- function(x, ...) {
  p <- autoplot(
    x,
    ...
  )
  suppressWarnings({print(p)})
}

#'@exportS3Method
print.cocoForecastCollection <- function(x, ...) {
  suppressWarnings({print(autoplot(x, ...,))})
  invisible(x)
}

#' @exportS3Method
summary.cocoForecast <- function(object, ...) {
  out <- data.frame(
    step   = if (!is.null(object$k)) object$k else 1L,
    mean   = object$mean,
    median = object$median,
    mode   = object$mode,
    lower  = object$lower,
    upper  = object$upper
  )
  class(out) <- c("summary.cocoForecast", "data.frame")
  out
}

#' @exportS3Method
print.summary.cocoForecast <- function(x, ...) {
  cat("---- Forecast Summary ----\n")
  print.data.frame(x, row.names = FALSE, ...)
  invisible(x)
}

#' @exportS3Method
summary.cocoForecastCollection <- function(object, ...) {
  rows <- lapply(seq_along(object), function(i) {
    fc <- object[[i]]
    data.frame(
      step   = if (!is.null(fc$k)) fc$k else i,
      mean   = fc$mean,
      median = fc$median,
      mode   = fc$mode,
      lower  = fc$lower,
      upper  = fc$upper
    )
  })
  out <- do.call(rbind, rows)
  class(out) <- c("summary.cocoForecastCollection", "data.frame")
  out
}

#' @exportS3Method
print.summary.cocoForecastCollection <- function(x, ...) {
  cat("---- Forecast Summary ----\n")
  print.data.frame(x, row.names = FALSE, ...)
  invisible(x)
}