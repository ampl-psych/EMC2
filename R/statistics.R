#' Posterior intervals
#' @inheritParams parameters
#' @param selection,scale,formula See [BYOM::draws()].
#' @param probs Quantiles to report.
#' @return A posterior summary table with one row per parameter.
#' @export
credint <- function(x, selection = "mean", scale = "natural", formula = NULL,
                    probs = c(.025, .5, .975), component = NULL) {
  posterior::summarise_draws(parameters(x, selection, scale, formula, component = component),
    quantiles = function(z) stats::quantile(z, probs = probs))
}

#' @export
assess.emc <- function(x, ...) {
  x <- .restore_emc(x)
  NextMethod()
}

#' @export
bridge_sampling.emc <- function(x, ...) {
  x <- .restore_emc(x)
  NextMethod()
}
