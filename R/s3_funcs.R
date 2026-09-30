#' @export
print.emc <- function(x, ...) {
  cat("EMC2:", length(x$design), "data set(s),", length(x$prepared), "participants\n")
  if (is.null(x$fit)) cat("Model compiled; no posterior draws\n") else print(x$fit)
  invisible(x)
}

#' Summarize posterior parameters
#' @inheritParams draws
#' @param object An EMC2 model with a posterior fit.
#' @param probs Quantiles to report.
#' @param ... Further arguments to posterior::summarise_draws.
#' @export
summary.emc <- function(object, selection = "mean", scale = "natural", formula = NULL,
                        probs = c(.025, .5, .975), ...) {
  posterior::summarise_draws(parameters(object, selection, scale, formula),
    "mean", "sd", quantiles = function(z) stats::quantile(z, probs = probs),
    "rhat", "ess_bulk", "ess_tail", ...)
}

#' @export
plot.emc <- function(x, ...) plot_pars(x, ...)

# Select entire joint draws before mapping or generating new individuals.
.joint_draws <- function(fit, n) {
  shape <- dim(fit$draws$fixed)
  indices <- sample.int(shape[1L] * shape[2L], n, replace = TRUE)
  fit$draws <- lapply(fit$draws, function(a) {
    if (is.null(a)) return(NULL)
    dimensions <- dim(a)
    labels <- dimnames(a)
    dim(a) <- c(prod(dimensions[1:2]), prod(dimensions[-(1:2)]))
    a <- a[indices, , drop = FALSE]
    dim(a) <- c(1L, n, dimensions[-(1:2)])
    if (!is.null(labels)) dimnames(a) <- c(list(NULL, NULL), labels[-(1:2)])
    a
  })
  list(fit = fit, indices = data.frame(
    .chain = (indices - 1L) %% shape[1L] + 1L,
    .iteration = (indices - 1L) %/% shape[1L] + 1L))
}

.sampling_median <- function(x, dataset = 1L) {
  a <- BYOM::coefficient_draws(.emc_fit(x))
  values <- apply(a, c(3L, 4L), stats::median)
  values <- matrix(values, nrow = dim(a)[3L], ncol = dim(a)[4L],
                   dimnames = dimnames(a)[3:4])
  values <- values[, x$parameter_columns[[dataset]], drop = FALSE]
  colnames(values) <- names(sampled_pars(x$design[[dataset]]))
  values
}

#' Simulate joint posterior or prior predictive data
#'
#' Each replicated data set uses one joint draw for every participant and model.
#' New individuals regenerate Gaussian effects conditional on that population
#' draw at the model's existing grouping identities and covariates.
#' @param object An EMC2 model, fitted unless prior is TRUE.
#' @param n_post Number of replicated data sets.
#' @param n_cores Number of simulation processes.
#' @param prior Generate draws from the declared prior instead of the posterior.
#' @param new_individuals Generate new random effects conditional on each draw.
#' @param seed Optional random seed.
#' @param data Optional simulation data, with the model's participant identities.
#' @param ... Arguments passed to make_data.
#' @return Simulated data with postn and attributes pars and draw_indices;
#' one data frame per model for joint models.
#' @export
predict.emc <- function(object, n_post = 50L, n_cores = 1L, prior = FALSE,
                        new_individuals = FALSE, seed = NULL, data = NULL, ...) {
  if (length(n_post) != 1L || !is.finite(n_post) || n_post < 1 || n_post != floor(n_post))
    stop("n_post must be a positive integer")
  if (!is.null(seed)) set.seed(seed)
  if (prior) {
    selected <- list(fit = BYOM::sample_prior(object$model, n_post, seed = sample.int(.Machine$integer.max, 1L)),
                     indices = data.frame(.chain = 1L, .iteration = seq_len(n_post)))
  } else selected <- .joint_draws(.emc_fit(object), n_post)
  if (new_individuals && !prior)
    selected$fit <- BYOM::new_individuals(selected$fit, seed = sample.int(.Machine$integer.max, 1L))
  alpha <- BYOM::coefficient_draws(selected$fit)
  if (is.null(data)) data <- object$data
  if (is.data.frame(data)) data <- list(data)
  if (length(data) != length(object$design)) stop("Supply one simulation data frame per model")
  subjects <- dimnames(alpha)[[3L]]
  dots <- list(...)
  results <- lapply(seq_along(object$design), function(dataset) {
    design <- object$design[[dataset]]
    current <- data[[dataset]]
    if (!is.data.frame(current) || !"subjects" %in% names(current))
      stop("Simulation data must contain a subjects column")
    if (any(!as.character(current$subjects) %in% subjects))
      stop("Simulation data contain participant identities absent from the compiled model")
    columns <- object$parameter_columns[[dataset]]
    pars <- lapply(seq_len(n_post), function(i) {
      out <- matrix(alpha[1L, i, , columns, drop = FALSE], length(subjects), length(columns),
                    dimnames = list(subjects, names(sampled_pars(design))))
      out[unique(as.character(current$subjects)), , drop = FALSE]
    })
    simulate <- function(i) {
      value <- do.call(make_data, c(list(parameters = pars[[i]], design = design, data = current), dots))
      if (!is.data.frame(value))
        stop("Predictive draw ", i, " was rejected by the model's simulation bounds")
      value
    }
    simulated <- if (n_cores == 1L) lapply(seq_len(n_post), simulate) else
      parallel::mclapply(seq_len(n_post), simulate, mc.cores = n_cores)
    failed <- vapply(simulated, inherits, logical(1L), "try-error")
    if (any(failed)) stop("Predictive simulation failed: ", simulated[[which(failed)[1L]]])
    result <- do.call(rbind, lapply(seq_along(simulated), function(i)
      cbind(postn = i, simulated[[i]])))
    rownames(result) <- NULL
    attr(result, "pars") <- pars
    attr(result, "draw_indices") <- selected$indices
    if (isTRUE(dots$return_trialwise_parameters))
      attr(result, "trialwise_parameters") <- lapply(simulated, attr, "trialwise_parameters")
    result
  })
  names(results) <- names(object$design)
  if (length(results) == 1L) results[[1L]] else results
}

#' Original data associated with a compiled EMC2 model
#' @param x An EMC2 model.
#' @return The original data frame, or a named list for a joint model.
#' @export
get_data <- function(x) {
  if (length(x$data) == 1L) x$data[[1L]] else x$data
}

#' Designs associated with a compiled EMC2 model
#' @param x An EMC2 model.
#' @return A list of EMC2 designs.
#' @export
get_design <- function(x) x$design

#' Prior specification associated with a compiled EMC2 model
#' @param x An EMC2 model.
#' @return The generic BYOM prior specification.
#' @export
get_prior <- function(x) x$prior

#' @export
sampled_pars.emc <- function(x, ...) sampled_pars(x$design, ...)
