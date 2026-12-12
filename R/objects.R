#' Extract joint BYOM draws
#'
#' @param x An EMC2 model with a posterior fit, or BYOM prior/posterior draws.
#' @param selection One of individual, mean, variance, covariance or correlation.
#' @param scale One of coefficient, linear or natural.
#' @param formula Optional formula retaining conditions to summarize.
#' @param regenerate Grouping names to regenerate, for example "subjects".
#'   NULL retains fitted effects. Applies only to selection = "individual".
#' @param seed Random seed for effect regeneration.
#' @return Structured arrays with joint chain and iteration dimensions.
#' @export
draws <- function(x, selection = "individual", scale = "natural", formula = NULL,
                  regenerate = NULL, seed = 20260812) {
  if (inherits(x, "byom_average")) {
    if (!missing(selection) || !missing(scale) || !missing(formula) ||
        !missing(regenerate) || !missing(seed))
      stop("Define draw options inside the model average's quantity functions")
    return(BYOM::draws(x))
  }
  if (inherits(x, "emc")) x <- .emc_fit(x)
  BYOM::draws(x, selection = selection, scale = scale, formula = formula,
              regenerate = regenerate, seed = seed)
}

.emc_fit <- function(x) {
  if (is.null(x$fit)) stop("Run fit() before requesting posterior draws")
  x$fit
}

.draw_groups <- function(x) {
  if (is.array(x)) list(all = x) else x
}

.feature_names <- function(x) {
  sizes <- dim(x)[-(1:2)]
  labels <- dimnames(x)[-(1:2)]
  if (is.null(labels)) labels <- vector("list", length(sizes))
  for (i in seq_along(sizes))
    if (is.null(labels[[i]])) labels[[i]] <- as.character(seq_len(sizes[i]))
  grid <- do.call(expand.grid, c(labels, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE))
  if (ncol(grid) == 1L) grid[[1L]] else apply(grid, 1L, paste, collapse = ":")
}

.as_draws_array <- function(x) {
  groups <- .draw_groups(x)
  if (!length(groups)) stop("This selection has no parameters")
  values <- lapply(seq_along(groups), function(i) {
    a <- groups[[i]]
    shape <- dim(a)
    labels <- .feature_names(a)
    if (!is.array(x)) labels <- paste(names(groups)[i], labels, sep = ":")
    dim(a) <- c(shape[1:2], prod(shape[-(1:2)]))
    a <- aperm(a, c(2L, 1L, 3L))
    dimnames(a) <- list(iteration = as.character(seq_len(shape[2L])),
                       chain = as.character(seq_len(shape[1L])), variable = labels)
    posterior::as_draws_array(a)
  })
  do.call(posterior::bind_draws, c(values, along = "variable"))
}

#' Convert parameters to a posterior draws array
#'
#' Joint iteration and chain identities are preserved. Use posterior package
#' functions to subset, summarize or resample complete draws.
#' @inheritParams draws
#' @return A posterior::draws_array, ordered iteration, chain, variable.
#' @export
parameters <- function(x, selection = "individual", scale = "natural", formula = NULL,
                       regenerate = NULL, seed = 20260812) {
  .as_draws_array(draws(x, selection, scale, formula, regenerate, seed))
}

#' Rank diagnostics for selected parameters
#' @inheritParams draws
#' @return A named list of tables containing rank Rhat and bulk ESS.
#' @export
diagnostics <- function(x, selection = "mean", scale = "natural", formula = NULL) {
  lapply(.draw_groups(draws(x, selection, scale, formula)), function(a) {
    result <- BYOM::diagnostics(a)
    data.frame(parameter = .feature_names(a), rhat = result$rhat,
               ess_bulk = result$bulk_ess, row.names = NULL)
  })
}

# Helpers shared by data simulation and domain plots.
add_defaults <- function(dots, ...) {
  defaults <- list(...)
  for (name in names(defaults))
    if (is.null(dots[[name]])) dots[[name]] <- defaults[[name]]
  dots
}

fix_dots_plot <- function(dots, exclude = "") {
  dots <- dots[!(names(dots) %in% exclude)]
  dots[names(dots) %in% c(names(par()), names(formals(arrows)), names(formals(plot.default)))]
}

fix_dots <- function(dots, fun, exclude = "", consider_dots = TRUE) {
  dots <- dots[!(names(dots) %in% exclude)]
  arguments <- names(formals(fun))
  if (consider_dots && "..." %in% arguments) dots else dots[names(dots) %in% arguments]
}
