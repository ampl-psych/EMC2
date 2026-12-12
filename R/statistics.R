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

#' Assess predictive performance of a cognitive model
#' @param x A fitted EMC2 model.
#' @param holdout Prediction units, or "all" for evidence. NULL selects the default.
#' @param method Assessment criterion, including "evidence".
#' @param ... Arguments to BYOM::assess().
#' @export
assess.emc <- function(x, holdout = NULL, method = "loo", ...) {
  fitted <- .emc_fit(x)
  fitted$likelihoods <- list(.emc_likelihood(x, assessment = !identical(method, "evidence")))
  result <- BYOM::assess(fitted, holdout = holdout, method = method, ...)
  result$object <- x
  result
}

#' @importFrom BYOM assess compare model_average
#' @export
BYOM::assess
#' @export
BYOM::compare
#' @export
BYOM::model_average

#' @rdname assess.emc
#' @export
bridge_sampling.emc <- function(x, ...) {
  fitted <- .emc_fit(x)
  fitted$likelihoods <- list(.emc_likelihood(x))
  BYOM::bridge_sampling(fitted, ...)
}

#' @importFrom BYOM bridge_sampling
#' @export
BYOM::bridge_sampling
