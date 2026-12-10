#' @importFrom JuliaConnectoR juliaCall
cocoRegJulia <- function(type, order, data, xreg, start, link_function, b.beta, legacy = FALSE){
  addJuliaFunctions()
  # fit and drop the "optimization" entry (the solver object, not used in R) in one
  # round trip; returns a proxy of the result dict. b.beta: start of the covariate coefficients
  # (generic fit) or their lower bound (legacy fit)
  return(JuliaConnectoR::juliaLet(
    'fit = cocoReg(type, order, data; covariates = xreg, link = link, starting_values = start, legacy = legacy,
                   b_beta = lb, lower_bound_covariates = lb); delete!(fit, "optimization"); fit',
    type = type, order = as.integer(order), data = as.numeric(data), xreg = xreg,
    start = if (is.null(start)) NULL else as.numeric(start),
    link = link_function, lb = as.numeric(b.beta), legacy = legacy))
}

#' Result entries of a Julia fit read by key
#'
#' One round trip: the entries used by the R object (not the data, covariates and
#' optimizer object) are copied into a Dict and read by key with getJuliaValue().
#' Values are unchanged (the parameter layout is lambda first on both sides); `NaN`
#' standard errors (no standard error, e.g. a coefficient on an active boundary) become `NA`.
#' @noRd
juliaRegSummary <- function(fit_julia) {
  d <- JuliaConnectoR::juliaGet(JuliaConnectoR::juliaLet(
    'Dict{String, Any}(k => fit[k] for k in ("parameter", "covariance_matrix", "se", "log_likelihood",
                                            "status", "warnings", "gradient", "hessian"))',
    fit = fit_julia))
  num <- function(key) as.numeric(unlist(getJuliaValue(d, key)))
  se <- num("se")
  se[is.nan(se)] <- NA_real_
  n_par <- length(num("parameter"))
  cov_matrix <- matrix(num("covariance_matrix"), n_par, n_par)
  cov_matrix[is.nan(cov_matrix)] <- NA_real_
  hes <- num("hessian")
  list(parameter = num("parameter"),
       covariance_matrix = cov_matrix,
       se = se,
       log_likelihood = num("log_likelihood"),
       status = as.character(getJuliaValue(d, "status")),
       warnings = as.character(unlist(getJuliaValue(d, "warnings"))),
       gradient = num("gradient"),
       hessian = if (length(hes) == n_par^2) matrix(hes, n_par, n_par) else matrix(numeric(0), 0, 0))
}
