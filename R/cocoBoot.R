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
    # stats::acf estimate, so the procedure is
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
  acfdata <- as.numeric(coco_acf(data, lag.max = numb.lags)$acf)[2:(numb.lags + 1)]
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
  d <- x$df_plot
  out <- sum(d$y < d$lower | d$y > d$upper)
  coco_head(paste("cocoBoot:", coco_model_name(x)))
  coco_kv("Model" = coco_model_long(x),
          "Bootstrap draws" = as.character(as.numeric(x$rep.Bootstrap)),
          "Lags" = as.character(nrow(d)),
          "Outside envelope" = sprintf("%d of %d autocorrelations", out, nrow(d)),
          "Duration" = coco_fmt_secs(x$duration))
  coco_hint("Use summary() for the table and plot() for the envelope plot.")
  invisible(x)
}

#' @importFrom ggplot2 autoplot
#' @export
ggplot2::autoplot
#' @exportS3Method
autoplot.cocoBoot <- function(object, ...){
  df <- object$df_plot
  df$outside <- factor(df$y < df$lower | df$y > df$upper, levels = c(FALSE, TRUE),
                       labels = c("Inside envelope", "Outside envelope"))
  ggplot2::ggplot(df, ggplot2::aes(x = .data$x)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                         fill = coco_cols[["blue"]], alpha = 0.2) +
    ggplot2::geom_hline(yintercept = 0, colour = coco_cols[["grey"]]) +
    ggplot2::geom_line(ggplot2::aes(y = .data$y), colour = coco_cols[["dark"]]) +
    ggplot2::geom_point(ggplot2::aes(y = .data$y, colour = .data$outside), size = 2) +
    coco_scale_lag() +
    ggplot2::scale_y_continuous(limits = coco_sym_limits(df$y, df$lower, df$upper)) +
    ggplot2::scale_colour_manual(NULL, values = c("Inside envelope" = coco_cols[["dark"]],
                                                  "Outside envelope" = coco_cols[["vermillion"]])) +
    ggplot2::labs(title = "Sample autocorrelation and bootstrap envelope", x = "Lag",
                  y = "Autocorrelation", caption = sprintf("%s, %s bootstrap draws", coco_caption(object),
                                                           as.numeric(object$rep.Bootstrap))) +
    coco_theme()
}

#' @exportS3Method
plot.cocoBoot <- function(x, ...) {
  print(autoplot(x, ...))
  invisible(x)
}

#' @exportS3Method
summary.cocoBoot <- function(object, ...) {
  d <- object$df_plot
  tab <- data.frame(Lag = d$x, Autocorrelation = d$y, Lower = d$lower, Upper = d$upper,
                    Outside = d$y < d$lower | d$y > d$upper)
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
    out_of_region = sum(tab$Outside),
    total_rows    = nrow(d),
    bootstrap_draws = as.numeric(object$rep.Bootstrap),
    boot_duration = as.numeric(object$duration, units = "secs"),
    table         = tab
  )

  class(sum_obj) <- "summary.cocoBoot"
  return(sum_obj)
}

#' @exportS3Method
print.summary.cocoBoot <- function(x, ...) {
  coco_head(paste("Summary of the cocoBoot assessment:", coco_model_name(list(type = x$model_type, order = x$model_order))))
  coco_kv("Observations" = as.character(x$ts_length),
          "Covariates" = tolower(x$covariates),
          "Bootstrap draws" = as.character(x$bootstrap_draws),
          "Duration" = coco_fmt_secs(x$boot_duration),
          "Outside envelope" = sprintf("%d of %d autocorrelations", x$out_of_region, x$total_rows))
  cat("\nSample autocorrelations and envelope\n")
  m <- cbind(coco_fmt_mat(as.matrix(x$table[, c("Autocorrelation", "Lower", "Upper")])),
             Outside = ifelse(x$table$Outside, "yes", "no"))
  rownames(m) <- paste("lag", x$table$Lag)
  coco_print_table(m)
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
