#' @importFrom JuliaConnectoR juliaLet
cocoSimJulia <- function(type, order, par, length, xreg, link_function, init = NULL, legacy = FALSE){
  addJuliaFunctions()

  # The parameter layout is that of the R package (lambda first). The generic simulator starts from
  # the stationary law and takes `init`; the legacy simulator uses a burn-in (200 without covariates,
  # none with, as on the RCPP backend) and ignores `init`.
  n_burn_in <- if (!legacy) NULL else if (is.null(xreg)) 200L else 0L
  as.numeric(JuliaConnectoR::juliaLet(
    'cocoSim(type, order, par, n; covariates = xreg, link = link, init = init, legacy = legacy, n_burn_in = nb)',
    type = type, order = as.integer(order), par = as.numeric(par), n = as.integer(length), xreg = xreg,
    link = link_function, init = if (legacy || is.null(init)) NULL else as.integer(init),
    legacy = legacy, nb = n_burn_in))
}
