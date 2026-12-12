#' @export
print.emc <- function(x, ...) {
  cat("EMC2:", length(x$prepared), "participants\n")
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
  fit$draws <- lapply(fit$draws[c("fixed", "effects", "covariance")], function(a) {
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

.sampling_median <- function(x) {
  a <- BYOM::coefficient_draws(.emc_fit(x))
  values <- apply(a, c(3L, 4L), stats::median)
  values <- matrix(values, nrow = dim(a)[3L], ncol = dim(a)[4L],
                   dimnames = dimnames(a)[3:4])
  values <- values[, x$parameter_columns, drop = FALSE]
  colnames(values) <- names(sampled_pars(x$design))
  values
}

#' Simulate joint posterior or prior predictive data
#'
#' Each replicated data set uses one joint draw for every participant.
#' New individuals regenerate Gaussian effects conditional on that population
#' draw at the model's existing grouping identities and covariates.
#' @param object An EMC2 model, fitted unless prior is TRUE.
#' @param n_post Number of replicated data sets.
#' @param n_cores Number of simulation processes.
#' @param prior Generate draws from the declared prior instead of the posterior.
#' @param regenerate NULL retains fitted effects. Grouping names regenerate
#'   only those groups, for example "subjects".
#'   Unselected effects stay aligned with the same posterior draw. With
#'   prior = TRUE, all effects are generated from the prior.
#' @param seed Optional random seed.
#' @param data Optional simulation data, with the model's participant identities.
#' @inheritParams make_data
#' @return Simulated data with postn and attributes pars and draw_indices.
#' @export
predict.emc <- function(object, n_post = 50L, n_cores = 1L, prior = FALSE,
                        regenerate = NULL, seed = NULL, data = NULL,
                        expand = 1L, functions = NULL, return_trialwise_parameters = FALSE, feedback = NULL) {
  if (length(n_post) != 1L || !is.finite(n_post) || n_post < 1 || n_post != floor(n_post))
    stop("n_post must be a positive integer")
  if (!is.null(seed)) set.seed(seed)
  if (prior) {
    selected <- list(fit = BYOM::sample_prior(object$model, n_post, seed = sample.int(.Machine$integer.max, 1L)),
                     indices = data.frame(.chain = 1L, .iteration = seq_len(n_post)))
  } else selected <- .joint_draws(.emc_fit(object), n_post)
  if (prior) regenerate <- NULL
  alpha <- BYOM::coefficient_draws(selected$fit, regenerate = regenerate,
    seed = if (is.null(regenerate)) 0 else sample.int(.Machine$integer.max, 1L))
  if (is.null(data)) data <- object$data
  subjects <- dimnames(alpha)[[3L]]
  model <- object$design$model()
  if (.feedback_mode(model, feedback)) {
    .check_feedback(object$design, feedback)
    model$trend <- .prepare_trend(model$trend)
    if (!is.null(feedback)) .native_pointer(feedback$source, "feedback_pointer")
  }
  prepared <- .prepare_simulation(object$design, model, data, subjects,
                                   expand = expand, functions = functions)
  columns <- object$parameter_columns
  coefficient_names <- names(sampled_pars(object$design))
  simulated_subjects <- unique(as.character(data$subjects))
  pars <- lapply(seq_len(n_post), function(i) {
    out <- matrix(alpha[1L, i, , columns, drop = FALSE], length(subjects), length(columns),
                  dimnames = list(subjects, coefficient_names))
    out[simulated_subjects, , drop = FALSE]
  })
  simulate <- function(subject) {
    candidates <- matrix(alpha[1L, , subject, columns, drop = FALSE], n_post, length(columns),
                          dimnames = list(NULL, coefficient_names))
    rows <- prepared[[subject]]
    .simulate_candidates(candidates, rows, model, return_trialwise_parameters, feedback)
  }
  simulated <- auto_mclapply(names(prepared), simulate, mc.cores = n_cores)
  failed <- vapply(simulated, inherits, logical(1L), "try-error")
  if (any(failed)) stop("Predictive simulation failed: ", simulated[[which(failed)[1L]]])
  result <- do.call(rbind, lapply(seq_len(n_post), function(i)
    cbind(postn = i, do.call(rbind, lapply(simulated, `[[`, i)))))
  rownames(result) <- NULL
  attr(result, "pars") <- pars
  attr(result, "draw_indices") <- selected$indices
  if (return_trialwise_parameters)
    attr(result, "trialwise_parameters") <- lapply(seq_len(n_post), function(i)
      do.call(rbind, lapply(simulated, function(s) attr(s[[i]], "trialwise_parameters"))))
  if (return_trialwise_parameters && .feedback_mode(model, feedback))
    attr(result, "trialwise_feedback") <- lapply(seq_len(n_post), function(i)
      do.call(rbind, lapply(simulated, function(s) attr(s[[i]], "trialwise_feedback"))))
  result
}

#' Original data associated with a compiled EMC2 model
#' @param x An EMC2 model.
#' @return The original data frame.
#' @export
get_data <- function(x) x$data

#' Designs associated with a compiled EMC2 model
#' @param x An EMC2 model.
#' @return The EMC2 design.
#' @export
get_design <- function(x) x$design

#' Prior specification associated with a compiled EMC2 model
#' @param x An EMC2 model.
#' @return The generic BYOM prior specification.
#' @export
get_prior <- function(x) x$prior

#' @export
sampled_pars.emc <- function(x, ...) sampled_pars(x$design, ...)
