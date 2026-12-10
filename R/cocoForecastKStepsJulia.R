#' @importFrom JuliaConnectoR juliaLet
cocoForecastKStepsJulia <- function(fit, k=3, number_simulations=1000, covariates=NULL,
                                    simulate_one_step_ahead=TRUE, max=NULL, epsilon=1e-8){
  # Generic fits: step 1 is the exact one-step pmf unless simulate_one_step_ahead (as in Coconots.jl);
  # legacy fits simulate all steps.
  dict_out <- JuliaConnectoR::juliaLet(
    'cocoPredictKsteps(fit, k; number_simulations = ns, covariates = xcast,
                       simulate_one_step_ahead = sim1, epsilon = eps, max = mx)',
    fit = fit$julia_reg, k = as.integer(k), ns = as.integer(number_simulations),
    xcast = if (is.null(covariates)) NULL else as.matrix(covariates),
    sim1 = isTRUE(simulate_one_step_ahead), eps = epsilon,
    mx = if (is.null(max)) NULL else as.integer(max))
  return_frequencies <- function(i){as.data.frame(dict_out[[paste0("prediction_", i)]])}
  return(lapply(1:dict_out[["length"]], return_frequencies))
}
