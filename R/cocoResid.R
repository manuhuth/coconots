#' @title Residual Based Model Assessment Procedure
#' @description Calculates the (Pearson) residuals of a fitted model for model evaluation purposes.
#' @param coco An object of class "coco".
#' @param val.num Not used any more and kept for compatibility. The conditional moments are exact (summed over the whole finite support of the part shared with the past).
#' @param julia if TRUE and the fit contains the \proglang{julia} handle, the conditional moments are computed in \proglang{julia} (default: FALSE).
#' @author Manuel Huth
#' @importFrom stats var fitted residuals
#' @importFrom ggplot2 autoplot
#' @return an object of class \code{cocoResid}, a list with the elements \code{fitted} (conditional expectations), \code{residuals}, \code{pe.resid} (Pearson residuals), \code{cond.var} (conditional variances), \code{type}, \code{order}, \code{ts}, \code{par}, \code{duration} and \code{xreg} (the covariates of the fit).
#'@details The Pearson residuals are computed as the scaled
#'deviation of the observed count from its conditional expectation given the relevant 
#'past history, including covariates, if applicable. If a fitted model is correctly specified,
#'the Pearson residuals should exhibit mean zero, variance one, and no significant serial correlation.
#'The conditional mean and variance are those of the one-step predictive distribution (all orders, one code path). In versions up to and including 2.0.5 the order-1 conditional variance of Generalized-Poisson models was \eqn{\alpha(1-\alpha)y+\lambda/(1-\eta)^3}, which is too small for \eqn{\eta>0}.
#' With \code{julia = TRUE} and a fit that contains the \proglang{julia} handle (see \code{\link{cocoReg}}) the conditional moments are computed by Coconots.jl; otherwise by the \proglang{R}/C++ code.
#' @examples
#' set.seed(12345)
#' data <- cocoSim(order = 1, type = "Poisson", par = c(1, 0.4), length = 100)
#' fit <- cocoReg(order = 1, type = "Poisson", data = data)
#' resid <- cocoResid(fit)
#'@export
cocoResid <- function(coco, val.num = 1e-10, julia = FALSE) {
  start.time <- Sys.time()

  coco_check_count_limit(coco$ts)
  coco_check_length(length(coco$ts), coco$order + 1, "cocoResid",
                    sprintf("an order-%d model has residuals for the observations after the first %d",
                            coco$order, coco$order))

  # conditional mean and variance of the one-step predictive pmf (exact,
  # all orders): one C++ pass of the generic kernel
  if (julia && !is.null(coco$julia_reg)) {
    addJuliaFunctions()
    d <- JuliaConnectoR::juliaGet(JuliaConnectoR::juliaLet("cocoResid(fit)", fit = coco$julia_reg))
    fitted <- as.numeric(getJuliaValue(d, "fitted"))
    varX <- as.numeric(getJuliaValue(d, "cond_var"))
  } else {
    res <- coco_ho_assess(coco, moments = TRUE)
    fitted <- res[, 6]
    varX <- res[, 7]
  }
  data <- coco$ts
  par <- coco$par

  # Residuals
  residuals <- data[(coco$order+1):length(data)] - fitted

  # Pearson Residuals
  peResid <- residuals / varX^0.5

  end.time <- Sys.time()

  time <- end.time - start.time

  list_out <- list(
    "fitted" = fitted, "residuals" = residuals, "pe.resid" = peResid,
    "cond.var" = varX, "type" = coco$type, "order" = coco$order, "ts" = coco$ts,
    "par" = par,"duration" = time, xreg = coco$cov
  )

  class(list_out) <- "cocoResid"

  return(list_out)
} # end function


#------------------S3 methods--------------------------------------------------
#' @importFrom ggplot2 autoplot theme_bw ggtitle
#' @export
ggplot2::autoplot
#' @exportS3Method
autoplot.cocoResid <- function(object, ...){
  forecast::ggAcf(object$pe.resid) + theme_bw() + ggtitle("Pearson Residuals") + ggplot2::theme(text = ggplot2::element_text(size = 20)) 
}

#' @exportS3Method
plot.cocoResid <- function(x, ...) {
  p <- autoplot(
    x,
    ...
  )
  print(p)
}

#'@exportS3Method
print.cocoResid <- function(x, ...) {
  print(autoplot(x, ...,))
  invisible(x)
}

#' @exportS3Method
print.cocoResid <- function(x, ...) {
  cat("cocoResid Object\n")
  cat("Model Type: ", x$type, "\n")
  cat("Model Order: ", x$order, "\n")
  cat("Number of Fitted Values: ", length(x$fitted), "\n")
  
  # Display covariate information
  if (is.null(x$xreg)) {
    cat("Covariates: None\n")
  } else {
    n_cov <- if (is.data.frame(x$xreg) || is.matrix(x$xreg)) ncol(as.matrix(x$xreg)) else 1
    cat("Covariates: Present (", n_cov, " variable(s))\n", sep = "")
  }
  
  cat("Calculation Duration: ", as.numeric(x$duration, units = "secs"), " seconds\n", sep = "")
  cat("\n")
  
  invisible(x)
}

#' @exportS3Method
summary.cocoResid <- function(object, ...) {
  # Build a summary list extracting key information from the cocoResid object
  res <- list(
    model_type = object$type,
    model_order = object$order,
    ts_length = length(object$ts),
    n_fitted = length(object$fitted),
    covariates = if (is.null(object$xreg)) {
      "None"
    } else if (is.data.frame(object$xreg) || is.matrix(object$xreg)) {
      paste("Present (", ncol(as.matrix(object$xreg)), " variable(s))", sep = "")
    } else {
      "Present (1 variable)"
    },
    residuals_summary = summary(object$residuals),
    pearson_residuals_summary = summary(object$pe.resid),
    cond_var_summary = summary(object$cond.var),
    duration = as.numeric(object$duration, units = "secs")
  )
  
  # Assign a class to the summary object so that print.summary.cocoResid is dispatched.
  class(res) <- "summary.cocoResid"
  return(res)
}

#' @exportS3Method
print.summary.cocoResid <- function(x, ...) {
  cat("---- Residual Analysis Summary ----\n")
  cat("Model Type: ", x$model_type, "\n")
  cat("Model Order: ", x$model_order, "\n")
  cat("Time Series Length: ", x$ts_length, "\n")
  cat("Number of Fitted Values: ", x$n_fitted, "\n")
  cat("Covariates: ", x$covariates, "\n\n")
  
  cat("--- Residuals ---\n")
  print(x$residuals_summary)
  
  cat("\n--- Pearson Residuals ---\n")
  print(x$pearson_residuals_summary)
  
  cat("\n--- Conditional Variance ---\n")
  print(x$cond_var_summary)
  
  cat("\nCalculation Duration: ", x$duration, " seconds\n", sep = "")
  cat("\n")
  invisible(x)
}


#' @exportS3Method
fitted.cocoResid <- function(object, ...) {
  object$fitted
}

#' @exportS3Method
residuals.cocoResid <- function(object, ...) {
  object$residuals
}

