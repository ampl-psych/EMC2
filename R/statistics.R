#' Posterior intervals
#' @inheritParams draws
#' @param probs Quantiles to report.
#' @return A posterior summary table with one row per parameter.
#' @export
credint <- function(x, selection = "mean", scale = "natural", formula = NULL,
                    probs = c(.025, .5, .975)) {
  posterior::summarise_draws(parameters(x, selection, scale, formula),
    quantiles = function(z) stats::quantile(z, probs = probs))
}
