# Internal helpers of the print, summary and plot methods of all result classes:
# text output through cli (plain text where colour is not supported), number
# formatting, one ggplot2 theme and palette.

#' Print, summary and plot methods of the result classes
#'
#' The result classes \code{coco}, \code{cocoBoot}, \code{cocoPit}, \code{cocoResid},
#' \code{cocoScore}, \code{cocoSoc}, \code{cocoForecast} and \code{cocoForecastCollection}
#' follow one convention.
#' \itemize{
#'   \item \code{print} writes a few lines of text (the kind of object, the model and the key
#'   numbers) and returns its argument invisibly. It never draws.
#'   \item \code{summary} returns an object of class \code{summary.<class>} with the full tables
#'   (coefficients, bin and lag tables, distributions of the scores, criteria of all models, forecasts
#'   of all steps); its \code{print} method formats them.
#'   \item \code{plot} draws a plot and returns its argument invisibly. \code{autoplot} returns the
#'   \code{ggplot} object (for \code{plot.coco(x)} and \code{autoplot(x, which = "all")} a
#'   \code{patchwork} object with the panels fitted values, Pearson residuals and their autocorrelation).
#' }
#' The text output uses the \pkg{cli} package and is plain text where colour is not supported.
#' All plots share one theme and a colour-blind-safe palette. \code{cocoSim}, \code{dGP} and
#' \code{pGP} return plain vectors.
#'
#' @name coconots-methods
#' @aliases coconots-methods
#' @param x,object an object of one of the classes above.
#' @param ... further arguments passed on, for example \code{which} (\code{"fitted"},
#'   \code{"residuals"}, \code{"acf"} or \code{"all"}) in \code{autoplot.coco}, or \code{score = TRUE}
#'   in \code{summary.coco} to add the scoring rules.
#' @return \code{print} and \code{plot}: the object, invisibly. \code{summary}: an object of class
#'   \code{summary.<class>}. \code{autoplot}: a \code{ggplot} object.
#' @examples
#' set.seed(12345)
#' data <- cocoSim(order = 1, type = "Poisson", par = c(1, 0.4), length = 100)
#' fit <- cocoReg(order = 1, type = "Poisson", data = data)
#' fit
#' summary(fit)
#' plot(fit)
#' @importFrom ggplot2 .data
NULL

# Okabe-Ito colours (colour-blind safe)
coco_cols <- c(blue = "#0072B2", orange = "#E69F00", vermillion = "#D55E00",
               green = "#009E73", grey = "#7F7F7F", dark = "#303030")

coco_theme <- function(base_size = 12) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 1),
      plot.caption = ggplot2::element_text(colour = "grey40", hjust = 0, size = base_size - 3),
      axis.title = ggplot2::element_text(colour = "grey25"),
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold"),
      legend.position = "bottom"
    )
}

# short name of the model of a fit or a result object: PAR<order> or GP<order>
coco_model_name <- function(x) paste0(if (identical(x$type, "GP")) "GP" else "PAR", x$order)

coco_model_long <- function(x) {
  sprintf("%s (%s, order %d)", coco_model_name(x),
          if (identical(x$type, "GP")) "Generalized Poisson" else "Poisson", x$order)
}

coco_caption <- function(x, n = length(x$ts)) sprintf("%s, n = %d", coco_model_name(x), n)

# numbers with a fixed count of decimals, never in scientific notation; NA is shown as "NA"
coco_fmt <- function(x, d = 4) {
  x <- as.numeric(x)
  out <- formatC(x, format = "f", digits = d)
  out <- sub("^-(0\\.?0*)$", "\\1", out)  # no negative zero
  out[is.na(x)] <- "NA"
  unname(out)
}

# columnwise with d decimals (one value or one per column)
coco_fmt_mat <- function(m, d = 4) {
  d <- rep_len(d, ncol(m))
  out <- m
  out[] <- NA_character_
  for (j in seq_len(ncol(m))) out[, j] <- coco_fmt(m[, j], d[j])
  out
}

# counts (quantiles of a count distribution): no decimals unless some value is not an integer
coco_fmt_count <- function(x) coco_fmt(x, if (all(is.na(x) | x == round(x))) 0 else 4)

# p-value with 3 decimals, "< 0.001" below
coco_fmt_p <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "< 0.001", formatC(p, format = "f", digits = 3)))

# integer breaks for axes that show counts
coco_int_breaks <- function(l) {
  b <- pretty(l)
  unique(b[b == round(b)])
}

coco_fmt_secs <- function(d) sprintf("%.2f seconds", as.numeric(d, units = "secs"))

coco_ic <- function(fit) {
  k <- length(fit$par)
  list(aic = 2 * k - 2 * fit$likelihood,
       bic = k * log(length(fit$ts)) - 2 * fit$likelihood)
}

coco_covariates <- function(cov) {
  if (is.null(cov)) return("none")
  m <- as.matrix(cov)
  nm <- colnames(m)
  if (is.null(nm)) nm <- paste0("X", seq_len(ncol(m)))
  paste(nm, collapse = ", ")
}

# header rule
coco_head <- function(title) cli::cat_rule(left = cli::style_bold(title), width = 60)

# aligned key-value lines; the arguments are named character values
coco_kv <- function(...) {
  kv <- list(...)
  keys <- paste0(names(kv), ":")
  keys <- format(keys, width = max(nchar(keys)))
  for (i in seq_along(kv)) cat(cli::col_grey(keys[i]), " ", kv[[i]], "\n", sep = "")
  invisible(NULL)
}

coco_hint <- function(text) cli::cat_line(cli::col_grey(text))

# character matrix printed right-aligned without quotes
coco_print_table <- function(m) {
  print(m, quote = FALSE, right = TRUE)
  invisible(m)
}

# Min, quartiles, mean, max and standard deviation of each element of a named list of vectors
coco_dist_table <- function(lst) {
  t(vapply(lst, function(v) {
    v <- v[is.finite(v)]
    q <- stats::quantile(v, c(0, 0.25, 0.5, 0.75, 1), names = FALSE)
    c(Min = q[1], Q1 = q[2], Median = q[3], Mean = mean(v), Q3 = q[4], Max = q[5],
      SD = if (length(v) > 1) stats::sd(v) else NA_real_)
  }, numeric(7)))
}

# autocorrelation values (lags 0 to lag.max) of a series; lag.max = NULL: the default of stats::acf
coco_acf <- function(x, lag.max = NULL) stats::acf(x, plot = FALSE, lag.max = lag.max)

# bar plot of the autocorrelations at lags 1, 2, ... with approximate 95 percent limits
coco_acf_plot <- function(x, title = "Autocorrelation", lag.max = NULL) {
  a <- coco_acf(x, lag.max)
  df <- data.frame(Lag = as.numeric(a$lag)[-1], ACF = as.numeric(a$acf)[-1])
  b <- stats::qnorm(0.975) / sqrt(length(x))
  ggplot2::ggplot(df, ggplot2::aes(x = .data$Lag, y = .data$ACF)) +
    ggplot2::geom_hline(yintercept = 0, colour = coco_cols[["grey"]]) +
    ggplot2::geom_hline(yintercept = c(-b, b), linetype = "dashed", colour = coco_cols[["orange"]]) +
    ggplot2::geom_col(width = 0.25, fill = coco_cols[["blue"]]) +
    ggplot2::labs(title = title, x = "Lag", y = "Autocorrelation") +
    coco_theme()
}
