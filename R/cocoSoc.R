#' @title Computes Scores for Various Models Maintaining a Common Sample 
#'
#' @description This function computes log, quadratic and ranked probability scores for Poisson and Generalized Poisson models.
#'
#' @param data A numeric vector containing the data to be used for modeling, with at least `max(order) + 2` observations.
#' @param models A character string specifying which innovation distributions to use: `"all"` (default; Poisson and GP models), `"Poisson"` or `"GP"`.
#' @param print.progress A logical value indicating whether to print progress messages (Default: `TRUE`).
#' @param max_x_score An integer which is used as the maximum count for the computation
#'  of the score (default: `50`)
#' @param order The model orders to fit, a subset of 1 to 4 (default: `1:2`). Orders 3 and 4 are
#' available on the RCPP backend only.
#' @param julia if TRUE, \code{cocoSoc} is run with \proglang{julia} (default: FALSE); not available for orders 3 and 4.
#' @param legacy logical, passed to `cocoReg`: if TRUE, the orders 1 and 2 are fitted by the dedicated implementation (default: FALSE; not available for orders 3 and 4).
#' @param ... Additional arguments to be passed to the `cocoReg` function (for example `xreg`, `link_function`, `cores`).
#' 
#' @author Manuel Huth
#' 
#' @details Supports model selection by computing score over a range of models while maintaining a common sample and 
#' a common specification. The Poisson model of order `o` is named `PAR<o>` and the Generalized Poisson model `GP<o>` (for example `PAR1`, `GP2`). The model of order `o` is fitted to `data[(max(order) + 1 - o):n]`, so that all models are scored on the same observations, namely those after the first `max(order)`.
#' @return A list of class `"cocoSoc"` containing:
#' \describe{
#'   \item{fits}{A list of fitted model objects.}
#'   \item{scores_list}{A list of score objects for each model.}
#'   \item{scores_df}{A data frame containing the logarithmic, quadratic, and ranked probability scores for each model.}
#' }
#'
#'
#' @export
cocoSoc <- function(data, models = "all", print.progress=TRUE,
                       max_x_score=50, julia = FALSE, order = 1:2, legacy = FALSE, ...
          ) {
  if (!is.numeric(order) || length(order) < 1 || anyNA(order) || !all(order %in% 1:4) || anyDuplicated(order))
    stop("Option 'order' must be a non-empty subset of 1, 2, 3, 4 without repeated values")
  order <- sort(unique(order))
  # the models of order o are fitted to data[-(1:(max(order) - o))], so that all
  # use the observations after the first max(order); the largest order is fitted
  # to all of data and needs cocoReg's minimum of order + 2 observations
  coco_check_length(length(coco_count_values(data)), max(order) + 2, "cocoSoc",
                    sprintf("the order-%d models are fitted to data and need order + 2 observations", max(order)))
  coco_check_count_limit(data)
  coco_check_support_limit(max_x_score, "max_x_score")

  fits <- list()
  scores <- list()
  
  n_models <- ifelse(models == "all", 2, 4)
  
  if (models == "all"){
    models_use <- c("Poisson", "GP")
  } else {
    models_use <- c(models)
  } 
  
  #exclude first observation for order 1 models
  index <- 1
  for (type in models_use){
    for (o in order){
      data_use <- data[(max(order) + 1 - o):length(data)]
      if (type == "Poisson"){name <- "PAR"} else {name <- "GP"}
      
      if (print.progress){
        print(paste0("Computing ", name, o, " model."))
      }
      
      name_mod <- paste0(name, o)
      
      fits[[name_mod]] <- cocoReg(type, o, data_use, julia = julia, legacy = legacy, ...)

      scores[[name_mod]] <- cocoScore(fits[[name_mod]], max_x = max_x_score, julia = julia)
      index <- index + 1
    }
  }
  
  log_score <- c()
  quad_score <- c()
  rps_score <- c()
  for (model in names(scores)){
    log_score <- c(log_score, scores[[model]]$log.score)
    quad_score <- c(quad_score, scores[[model]]$quad.score)
    rps_score <- c(rps_score, scores[[model]]$rps.score)
  }
  
  df <- data.frame(names(scores))
  colnames(df) <- c(" ")
  df[c("Logarithmic Score", "Quadratic Score", "Ranked Probability Score")] <- cbind(log_score, quad_score, rps_score)

  list_out <- list("fits" = fits, "scores_list" = scores, "scores_df" = df)
  class(list_out) <- "cocoSoc"
  
  return(list_out)

  } # end function

#' @exportS3Method
summary.cocoSoc <- function(object, ...) {
  class(object) <- "summary.cocoSoc"
  return(object)
}

#' @exportS3Method
print.summary.cocoSoc <- function(x, ...) {
  
  print(x$scores_df, print.gap=3, quote=FALSE, na.print="")
  
}