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
  groups <- if (is.array(x)) list(all = x) else x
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
#' @param x Posterior or prior draws.
#' @param component Name supplied to [joint_model()]. Omit for all components.
#' @param ... Selection, scale, formula and regeneration options for [BYOM::draws()].
#' @return A posterior::draws_array, ordered iteration, chain, variable.
#' @export
parameters <- function(x, ..., component = NULL) {
  a <- if (is.null(component)) draws(x, ...) else draws(x, ..., component = component)
  .as_draws_array(a)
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
