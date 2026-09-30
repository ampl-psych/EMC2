#' Gaussian population means and Huang--Wand population covariance prior
#'
#' `mean` and `covariance` describe the Gaussian prior on population regression
#' coefficients. `df` and `scale` specify the Huang--Wand prior on participant
#' covariance. Named vectors may update a subset; unnamed vectors must be scalar
#' or complete. Default mean covariance is identity, df is 2 and scale is 0.3.
#' @export
prior <- function(design, mean = 0, covariance = 1, df = 2, scale = .3,
                  group_design = NULL) {
  coefficients <- names(sampled_pars(design))
  means <- add_group_par_names(coefficients, group_design)
  expand <- function(value, names, default) {
    out <- stats::setNames(rep(default, length(names)), names)
    if (!is.null(names(value))) {
      if (any(!names(value) %in% names)) stop("Unknown prior coefficient: ", paste(setdiff(names(value), names), collapse = ", "))
      out[names(value)] <- value
    } else {
      if (!length(value) %in% c(1L, length(names))) stop("Prior length must be one or the number of coefficients.")
      out[] <- value
    }
    out
  }
  mean <- expand(mean, means, 0)
  if (!is.matrix(covariance)) {
    covariance <- diag(expand(covariance, means, 1), nrow = length(means))
    dimnames(covariance) <- list(means, means)
  } else if (!is.null(rownames(covariance))) {
    covariance <- covariance[means, means, drop = FALSE]
  }
  list(mean = mean, covariance = covariance, df = df,
       scale = expand(scale, coefficients, .3))
}
