#' @title Computes Scores for Various Models Maintaining a Common Sample 
#'
#' @description This function computes log, quadratic and ranked probability scores for Poisson and Generalized Poisson models.
#'
#' @param data A numeric vector containing the data to be used for modeling, with at least `max(order) + 2` observations.
#' @param models A character string specifying which innovation distributions to use: `"all"` (default; Poisson and GP models), `"Poisson"` or `"GP"`.
#' @param print.progress A logical value indicating whether to print progress messages (Default: `TRUE`).
#' @param max_x_score An integer which is used as the maximum count for the computation
#'  of the score (default: `50`)
#' @param order The model orders to fit, a subset of 1 to 4 (default: `1:2`).
#' @param julia if TRUE, \code{cocoSoc} is run with \proglang{julia} (default: FALSE).
#' @param legacy logical, passed to `cocoReg`: if TRUE, the orders 1 and 2 are fitted by the dedicated implementation (default: FALSE; an error for orders 3 and 4).
#' @param ... Additional arguments to be passed to the `cocoReg` function (for example `xreg`, `link_function`, `cores`).
#' 
#' @author Manuel Huth
#' 
#' @details Supports model selection by computing score over a range of models while maintaining a common sample and 
#' a common specification. The Poisson model of order `o` is named `PAR<o>` and the Generalized Poisson model `GP<o>` (for example `PAR1`, `GP2`). The model of order `o` is fitted to `data[(max(order) + 1 - o):n]`, so that all models are scored on the same observations, namely those after the first `max(order)`.
#' @return A list of class `"cocoSoc"` (with `print`, `summary` and `plot` methods: lowest criteria, table of all criteria, criteria across the orders) containing:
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

# table of the criteria of all fitted models
coco_soc_table <- function(x) {
  nm <- names(x$fits)
  data.frame(Model = nm,
             Type = vapply(x$fits, function(f) f$type, ""),
             Order = vapply(x$fits, function(f) as.integer(f$order), 1L),
             "Logarithmic score" = x$scores_df[["Logarithmic Score"]],
             "Quadratic score" = x$scores_df[["Quadratic Score"]],
             "Ranked probability score" = x$scores_df[["Ranked Probability Score"]],
             AIC = vapply(x$scores_list, function(s) s$aic, 1),
             BIC = vapply(x$scores_list, function(s) s$bic, 1),
             check.names = FALSE, row.names = NULL)
}

coco_soc_criteria <- c("Logarithmic score", "Quadratic score", "Ranked probability score", "AIC", "BIC")

#' @exportS3Method
print.cocoSoc <- function(x, ...) {
  tab <- coco_soc_table(x)
  n <- x$scores_list[[1]]$obs.scores
  coco_head("cocoSoc: model comparison")
  coco_kv("Models" = paste(tab$Model, collapse = ", "),
          "Scored observations" = if (is.null(n)) "NA" else as.character(nrow(n)))
  best <- vapply(coco_soc_criteria, function(k) tab$Model[which.min(tab[[k]])], "")
  cat("\nBest model (lowest value)\n")
  do.call(coco_kv, as.list(best))
  coco_hint("Use summary() for the table of all criteria and plot() to compare them.")
  invisible(x)
}

#' @exportS3Method
summary.cocoSoc <- function(object, ...) {
  object$table <- coco_soc_table(object)
  class(object) <- "summary.cocoSoc"
  return(object)
}

#' @exportS3Method
print.summary.cocoSoc <- function(x, ...) {
  tab <- x$table
  coco_head("Summary of the cocoSoc model comparison")
  m <- as.matrix(tab[, coco_soc_criteria])
  f <- coco_fmt_mat(m, c(4, 4, 4, 2, 2))
  best <- apply(m, 2, which.min)
  for (j in seq_along(best)) f[best[j], j] <- paste0(f[best[j], j], "*")
  rownames(f) <- tab$Model
  colnames(f) <- c("Log score", "Quad score", "RPS", "AIC", "BIC")
  coco_print_table(f)
  coco_hint("RPS: ranked probability score; * lowest value of the criterion")
  invisible(x)
}

#' @exportS3Method
autoplot.cocoSoc <- function(object, ...) {
  tab <- coco_soc_table(object)
  long <- data.frame(Order = rep(tab$Order, length(coco_soc_criteria)),
                     Value = unlist(lapply(coco_soc_criteria, function(k) tab[[k]])),
                     Criterion = factor(rep(coco_soc_criteria, each = nrow(tab)), levels = coco_soc_criteria),
                     Distribution = rep(ifelse(tab$Type == "GP", "Generalized Poisson", "Poisson"), length(coco_soc_criteria)))
  ggplot2::ggplot(long, ggplot2::aes(x = .data$Order, y = .data$Value, colour = .data$Distribution,
                                     shape = .data$Distribution, group = .data$Distribution)) +
    ggplot2::geom_line() +
    ggplot2::geom_point(size = 2.5) +
    ggplot2::facet_wrap(ggplot2::vars(.data$Criterion), scales = "free_y", ncol = 3) +
    ggplot2::scale_x_continuous(breaks = sort(unique(tab$Order)), expand = ggplot2::expansion(add = 0.3)) +
    ggplot2::scale_colour_manual(NULL, values = c(Poisson = coco_cols[["blue"]], "Generalized Poisson" = coco_cols[["vermillion"]])) +
    ggplot2::scale_shape_manual(NULL, values = c(Poisson = 16, "Generalized Poisson" = 17)) +
    ggplot2::labs(title = "Model comparison by order", x = "Model order", y = "Value (lower is better)") +
    coco_theme()
}

#' @exportS3Method
plot.cocoSoc <- function(x, ...) {
  print(autoplot(x, ...))
  invisible(x)
}
