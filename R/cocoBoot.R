#' @title Bootstrap Based Model Assessment Procedure
#' @description Model checking procedure emphasising reproducibility in fitted models, as proposed by Tsay (1992).
#' @param coco An object of class coco
#' @param numb.lags Number of lags for which to compute sample autocorrelations (default: 21).
#' @param rep.Bootstrap Number of bootstrap replicates to use (default: 1000)
#' @param conf.alpha \eqn{100(1-\code{conf.alpha})\%} probability interval for the acceptance envelopes (default: 0.05)
#' @param julia  if TRUE, the bootstrap is run with \proglang{julia} (default: FALSE). All orders are available; the replicates are simulated by Coconots.jl (generic fits: stationary start, for covariates the first \code{order} observations as start values). It takes effect only if the fit contains the \proglang{julia} handle (fitted with \code{julia = TRUE} or \code{julia_installed = TRUE}); otherwise the \proglang{R}/C++ code is used.
#' @param julia_seed Seed for the \proglang{julia} implementation. Only used if \proglang{julia} equals TRUE
#' @return an object of class cocoBoot. It contains the bootstrapped confidence intervals
#' of the autocorrelations and information on the model specifications.
#' @details If the fitted \code{alpha} sum to one or the fitted model implies a mean count above the largest supported count 170, the function stops with an error before simulating, see \code{\link{cocoSim}}.
#' @details For orders 3 and 4 the replicates are simulated with the multi-path simulator of \code{\link{cocoSim}}, whose memory behaviour applies: tables and caches stay within 2 GB, and one window table of a rare history of large counts may need more (up to 8 GB, with a warning that names its size and history). Beyond that the call stops with an error naming the history.
#' Bootstrap-generated acceptance envelopes for the autocorrelation function provides an overall evaluation by comparing it with the sample autocorrelation function in a joint plot. 
#' On the RCPP backend, the replicates of a fit with \code{legacy = FALSE} (the default of \code{\link{cocoReg}}; all orders) are simulated by the generic simulator in one multi-path call: without covariates each replicate starts from the exact stationary law of the window and no burn-in is used, with covariates each replicate starts from the first \code{order} observations. A fit with \code{legacy = TRUE} (orders 1 and 2) uses the dedicated simulators of earlier versions (burn-in of 200 observations without covariates).
#' @importFrom forecast Acf
#' @importFrom matrixStats rowQuantiles
#' @importFrom ggplot2 autoplot
#' @references 
#' Tsay, R. S. (1992) Model checking via parametric bootstraps in time series analysis. \emph{Applied Statistics} \bold{41}, 1--15.
#' @examples
#' lambda <- 1
#' alpha <- 0.4
#' set.seed(12345)
#' data <- cocoSim(order = 1, type = "Poisson", par = c(lambda, alpha), length = 100)
#' fit <- cocoReg(order = 1, type = "Poisson", data = data)
#'
#' # bootstrap model assessment - R implementation
#' boot_r <- cocoBoot(fit, rep.Bootstrap=400)
#' plot(boot_r)
#' @export

cocoBoot <- function(coco, numb.lags = 21, rep.Bootstrap = 1000,
                 conf.alpha = 0.05, julia = FALSE, julia_seed = NULL
                 ) {
  start.time <- Sys.time()
  confidence <- 1 - conf.alpha
  if ((confidence <= 0) | (confidence >= 1)) {
    stop("Option confidence must be a real number between 0 and 1")
  }

  if ((numb.lags != round(numb.lags)) | (numb.lags < 1)) {
    stop("The value of numb.lags must be a positive integer")
  }

  if ((rep.Bootstrap != round(rep.Bootstrap)) | (rep.Bootstrap < 1)) {
    stop("The value of rep.Bootstrap must be a positive integer")
  }
  
  data <- coco$ts

  # the sample ACF of a series of length T is defined up to lag T - 1
  coco_check_count_limit(data)
  coco_check_length(length(data), coco$order + 2, "cocoBoot",
                    sprintf("a fitted order-%d model has at least %d observations", coco$order, coco$order + 2))
  if (numb.lags > length(data) - 1) {
    stop(sprintf(paste0("cocoBoot: numb.lags = %d must be smaller than the length of the ",
                        "time series (%d); the sample autocorrelation is defined up to lag %d"),
                 as.integer(numb.lags), length(data), length(data) - 1L), call. = FALSE)
  }
  
  if (!is.null(coco$julia_reg) & julia){
    if (!is.null(julia_seed)){
      setJuliaSeed(julia_seed)
    }
    addJuliaFunctions()
    # Generic fits: the simulation policy (stationary start, covariate rows) is that of Coconots.jl.
    # Legacy fits: burn-in as on the legacy RCPP path (without covariates 200, with covariates none).
    n_burn_in <- if (!isTRUE(coco$legacy)) NULL else if (is.null(coco$cov)) 200L else 0L
    coco_boot <- JuliaConnectoR::juliaGet(JuliaConnectoR::juliaLet(
      'cocoBoot(fit; lags = 1:nl, n_bootstrap = nb, alpha = a, n_burn_in = nbi)',
      fit = coco$julia_reg, nl = as.integer(numb.lags), nb = as.integer(rep.Bootstrap),
      a = 1 - confidence, nbi = n_burn_in))
    # "acfs" is n_bootstrap x lags; rowQuantiles below needs lags x replicates. The envelope is
    # recomputed here (identical on both backends)
    ac <- t(getJuliaValue(coco_boot, "acfs"))
    #confidence_bands <- data.frame(cbind(coco_boot$values[[3]], coco_boot$values[[4]]))
    #colnames(confidence_bands) <- c("upper", "lower")
  } else {
    
    seasonality <- c(1,2) #will be used as argument in future versions

    par <- coco$par

    # Parametric Bootstrap
    T <- length(data)
    nlags <- numb.lags
    nB <- rep.Bootstrap

    # All replicates are simulated and their sample ACFs computed in one C++
    # call (bootAcfBase / bootAcfCov). Each replicate is the series the former
    # per-replicate cocoSim() call returned (same model, burn-in, covariate
    # alignment and draw order of the random numbers) and its ACF is the
    # stats::acf estimate forecast::Acf returned, so the procedure is
    # unchanged; the thinning distributions are memoized across replicates.
    use_generic <- coco_use_generic(coco)
    if (use_generic) {
      ac <- coco_ho_boot_acf(coco, nlags, nB)
    } else if ((is.null(coco$cov)) ) {
      # cocoSim(length = T + 10) with its burn-in of 200, first 10 values dropped
      bootCheckParBase(coco$type, coco$order, par)
      gp <- coco$type == "GP"
      if (coco$order == 1) {
        ac <- bootAcfBase(1L, gp, par[1], par[2], 0, 0, if (gp) par[3] else 0,
                          as.integer(T + 10 + 200), as.integer(T),
                          as.integer(nlags), as.integer(nB))
      } else {
        ac <- bootAcfBase(2L, gp, par[1], par[2], par[3], par[4], if (gp) par[5] else 0,
                          as.integer(T + 10 + 200), as.integer(T),
                          as.integer(nlags), as.integer(nB))
      }
    }


    if (!use_generic && !is.null(coco$cov)) {
      # cocoSim(length = T, xreg = xreg) without burn-in
      xreg <- as.matrix(coco$cov)
      link_function <- coco$link_function
      type <- coco$type
      order <- coco$order
      bootCheckParCov(type, order, par, xreg)
      gp <- type == "GP"
      n_ar <- if (order == 1) 1 else 3
      alpha <- par[1:n_ar]
      eta <- if (gp) par[n_ar + 1] else 0
      vec_lambda <- par[-(1:(n_ar + gp))]
      init_lambdas <- numeric(order)
      for (t in 1:order) {
        if (order == 2 && nrow(xreg) <= 1) {
          lambda_start1 <- c(0, 0)
        } else {
          lambda_start1 <- as.numeric(as.vector(xreg[t, ])) %*% vec_lambda
        }
        init_lambdas[t] <- applyLinkFunction(lambda_start1, link_function)
      }
      lambdas <- applyLinkFunctionVec(xreg %*% vec_lambda, link_function)
      n_unif <- T
      if (order == 2 && nrow(xreg) < (if (gp) 3 else 2)) n_unif <- T + 2
      if (order == 1) alpha <- c(alpha, 0, 0)
      ac <- bootAcfCov(as.integer(order), gp, alpha[1], alpha[2], alpha[3], eta,
                       vec_lambda, xreg, lambdas, init_lambdas, as.integer(T),
                       as.integer(n_unif), as.integer(nlags), as.integer(nB),
                       link_function)
    }


  } #end julia
  acfdata <- forecast::Acf(data, plot = FALSE, lag.max = numb.lags)$acf[2:(numb.lags + 1)]
  confidence_bands <- data.frame(matrixStats::rowQuantiles(ac, probs = c((1-confidence)/2, 1-(1-confidence)/2), drop = FALSE))
  df_plot <- cbind(acfdata, 1:numb.lags, confidence_bands)
  colnames(df_plot) <- c("y", "x", "lower", "upper")
  

  end.time <- Sys.time()
  time <- end.time - start.time
  list_out <- list(
    "type" = coco$type, "order" = coco$order, "ts" = coco$ts, "cov" = coco$cov, means = acfdata,
    "confidence" = confidence_bands, "duration" = time, "df_plot" = df_plot, "rep.Bootstrap" = rep.Bootstrap
  )
  class(list_out) <- "cocoBoot"
  return(list_out)
} # end function

#' @exportS3Method
print.cocoBoot <- function(x, ...) {
  cat("cocoBoot Object")
  cat("\nModel Type: ", x$type, sep = "")
  cat("\nModel Order: ", x$order, sep = "")
  cat("\nBootstrap Draws: ", as.numeric(x$rep.Bootstrap), sep = "")
  cat("\nBootstrapping Duration: ", as.numeric(x$duration, units = "secs"), " seconds\n", sep = "")
  cat("\n")
  
  invisible(x)
}

#' @importFrom ggplot2 autoplot
#' @export
ggplot2::autoplot
#' @exportS3Method
autoplot.cocoBoot <- function(object, ...){
  
  pl <- ggplot2::ggplot(object$df_plot, ggplot2::aes_string("x", "y")) +
    ggplot2::geom_point()+
    ggplot2::geom_line()+
    ggplot2::geom_ribbon(data=object$df_plot,ggplot2::aes_string(ymin="lower",ymax="upper"),
                         fill="steelblue", alpha=0.3) +
    ggplot2::theme_bw() + ggplot2::xlab("Lags") + ggplot2::ylab("Autocorrelation") +
    ggplot2::ggtitle("Parametric Bootstrap") +
    ggplot2::theme(text = ggplot2::element_text(size = 20))
  pl
  
}

#' @exportS3Method
plot.cocoBoot <- function(x, ...) {
  p <- autoplot(
    x,
    ...
  )
  print(p)
}

#' @exportS3Method
summary.cocoBoot <- function(object, ...) {
  sum_obj <- list(
    model_type    = object$type,
    model_order   = object$order,
    ts_length     = length(object$ts),
    covariates    = if (is.null(object$cov)) {
      "None"
    } else {
      if (is.data.frame(object$cov) || is.matrix(object$cov)) {
        paste("Present (", ncol(as.matrix(object$cov)), " variable(s))", sep = "")
      } else {
        "Present (1 variable)"
      }
    },
    out_of_region = sum(object$df_plot$y < object$df_plot$lower | object$df_plot$y > object$df_plot$upper),
    total_rows    = nrow(object$df_plot),
    bootstrap_draws = as.numeric(object$rep.Bootstrap),
    boot_duration = as.numeric(object$duration, units = "secs")
  )
  
  class(sum_obj) <- "summary.cocoBoot"
  return(sum_obj)
}

#' @exportS3Method
print.summary.cocoBoot <- function(x, ...) {
  cat("---- Bootstrap Assessment Summary ----\n")
  cat("Model Type:         ", x$model_type, "\n")
  cat("Model Order:        ", x$model_order, "\n")
  cat("Time Series Length: ", x$ts_length, "\n")
  cat("Covariates:         ", x$covariates, "\n")
  cat("Bootstrap Draws:    ", x$bootstrap_draws, "\n")
  cat("Bootstrapping Duration: ", x$boot_duration, " seconds\n", sep = "")
  cat("ACF values outside bootstrapped confidence region: ", 
      x$out_of_region, " out of ", x$total_rows, "\n")
  cat("\n")
  invisible(x)
}


# Parameter checks of cocoSim / cocoSim_base (no covariates), with the same
# messages, run once for all bootstrap replicates.
bootCheckParBase <- function(type, order, par) {
  if (order == 2) {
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
    if ((par[2] < 0) | (par[2] >= 1)) {
      stop("alpha must be within the unit interval")
    }
    if ((type == "GP") & ((par[3] < 0) | (par[3] >= 1))) {
      stop("eta must be within the unit interval")
    }
  }
  if ((type != "GP") & (type != "Poisson")) {
    stop("Option 'type' must be either Poisson or GP")
  }
  if ((order != 1) & order != (2)) {
    stop("Option 'order' must be 1 or 2")
  }
  if (!is.numeric(par)) {
    stop("Option 'par' must be a numeric vector")
  }
  if (par[1] <= 0) {
    stop("lambda must be a positive reel number")
  }
  if (!((all(par[-1] >= 0)) & all(par[-1] < 1))) {
    stop(" The autoregressive parameters and eta must be between zero and one")
  }
  n_par <- (if (type == "GP") 3 else 2) + 2 * (order - 1)
  if (length(par) != n_par) {
    stop(paste("Number of parameteres must equal", n_par, "for the", type, order, "model"))
  }
  invisible(TRUE)
}

# Parameter checks of cocoSim / cocoSim_cov (covariates), with the same
# messages, run once for all bootstrap replicates.
bootCheckParCov <- function(type, order, par, xreg) {
  if (order == 2) {
    if (par[1] + par[3] > 1) {
      stop("The condition alpha_1 + alpha_3 < 1 ist not satisfied")
    }
    if ((par[1] < 0) | (par[2] < 0) | (par[3] < 0) | (par[1] >= 1) | (par[2] >= 1) | (par[3] >= 1)) {
      stop("The alpha parameters must be within the unit interval")
    }
    if ((type == "GP") & ((par[4] < 0) | (par[4] >= 1))) {
      stop("eta must be within the unit interval")
    }
  } else {
    if ((par[1] < 0) | (par[1] >= 1)) {
      stop("alpha must be within the unit interval")
    }
    if ((type == "GP") & ((par[2] < 0) | (par[2] >= 1))) {
      stop("eta must be within the unit interval")
    }
  }
  if ((type != "GP") & (type != "Poisson")) {
    stop("Option 'type' must be either Poisson or GP")
  }
  if ((order != 1) & order != (2)) {
    stop("Option 'order' must be 1 or 2")
  }
  if (!is.numeric(par)) {
    stop("Option 'par' must be a numeric vector")
  }
  if (any(par[-c((length(par) - ncol(xreg)):length(par))] < 0) |
    any(par[-c((length(par) - ncol(xreg)):length(par))] > 1)) {
    stop("The autoregressive parameters and eta must be between zero and one")
  }
  n_par <- (if (order == 1) 1 else 3) + (type == "GP") + ncol(xreg)
  if (length(par) != n_par) {
    stop(paste("Number of parameters must equal", n_par, "for the", type, order,
               "model with", ncol(xreg), "covariates"))
  }
  invisible(TRUE)
}
