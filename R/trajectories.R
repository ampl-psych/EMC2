#' Inspect learning on each recorded trial
#'
#' Replay the observed history separately for each participant and draw.
#' A state is the prediction before feedback. A prediction error uses the
#' feedback on that trial. The values are kernel outputs before trend weights,
#' coding or links. Missing feedback leaves the corresponding error missing.
#'
#' @param x An EMC2 fit, or a model from [make_emc()] with `parameters`.
#' @param subjects Participant labels to include, by default all.
#' @param kernel Kernel names from `make_trend()`, e.g. `"k1"`. By default
#'   include every kernel, recording a shared kernel once.
#' @param output Stream names or numbers, by default all streams. Delta learning
#'   has `"state"` and `"prediction_error"`. For custom kernels use the stream
#'   number from [make_base()].
#' @param level Probability covered by the central posterior interval. Use
#'   `NULL` to retain the values by chain and iteration.
#' @param parameters A named vector of coefficients or matrix with participant
#'   row names for evaluating a prepared model at known values.
#' @param component Name of the component to replay in a [joint_model()].
#'   Participants are matched by label and reported in that component's order.
#' @return A data frame with posterior means and pointwise credible intervals
#'   or individual values. The default update unit gives one row per trial
#'   per output and input. Rowwise kernels can have several rows per trial.
#' @examples
#' trials <- data.frame(subjects = factor(1), R = factor(c("L", "R", "L")),
#'                      rt = .6, reward = c(1, 0, 1))
#' learner <- make_kernel("reward", "delta")
#' trend <- make_trend(make_base("v", "lin", learner, phase = "pretransform"))
#' des <- design(v ~ 1, data = trials, model = DDM, trend = trend)
#' model <- make_emc(trials, des)
#' p <- sampled_pars(des)
#' p["v.q0"] <- .5
#' trajectories(model, parameters = p)
#' \dontrun{
#' fit1 <- fit(model)
#' plot(trajectories(fit1, level = .9))
#' }
#' @export
trajectories <- function(x, subjects = NULL, kernel = NULL, output = NULL, level = .95,
                         parameters = NULL, component = NULL) {
  spec <- .component(x, component)$emc
  if (length(spec$components))
    stop("Choose a component from ", paste(names(spec$components), collapse = ", "))
  design <- spec$design
  model <- design$model()
  kernels <- model$trend$kernels
  if (!length(kernels)) stop("This model has no trend kernels.")
  ids <- levels(spec$data$subjects)
  subjects <- as.character(subjects %||% ids)
  kernel <- kernel %||% names(kernels)
  if (!length(subjects) || any(!subjects %in% ids)) stop("Choose subjects by their labels.")
  if (!length(kernel) || any(!kernel %in% names(kernels)))
    stop("Choose a kernel from ", paste(names(kernels), collapse = ", "))
  if (!is.null(level) && (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1))
    stop("Use a level between zero and one or NULL for draws.")
  if (is.null(parameters)) {
    if (is.null(x$draws)) stop("Supply a fit or set parameters to known coefficients.")
    alpha <- coefficient_draws(x)
    participant <- setNames(spec$index %||% seq_len(nlevels(spec$units)), levels(spec$units))
    columns <- if (is.null(component)) spec$coefficients else paste(component, spec$coefficients, sep = ".")
    shape <- dim(alpha)
    candidates <- function(id) {
      matrix(alpha[, , participant[[id]], columns], prod(shape[1:2]),
             dimnames = list(NULL, spec$coefficients))
    }
  } else {
    shared <- is.null(dim(parameters))
    p <- if (shared) rbind(parameters) else as.matrix(parameters)
    if (!all(spec$coefficients %in% colnames(p)) || (!shared && !all(subjects %in% rownames(p))))
      stop("Supply named coefficients for each selected participant.")
    candidates <- function(id) p[if (shared) 1L else id, spec$coefficients, drop = FALSE]
  }
  reporting <- .reporting_rows(spec$data, design, model)
  block <- .rows_per_trial(reporting)
  if (nlevels(spec$units) > length(ids) && .trend_ordered(model$trend)) {
    if (!all(vapply(kernels[kernel], function(k) k$sequential, TRUE)))
      stop("Select sequential kernels when replaying crossed learning.")
    # All inputs to these kernels are shared across the participant's units.
    if (is.null(parameters))
      participant <- setNames(as.integer(spec$units[match(ids, spec$data$subjects)]), ids)
  } else attr(reporting, "units") <- rep(spec$units, each = block)
  data <- dm_list(reporting)
  trend <- .prepare_trend(model$trend, block)
  for (key in kernel) {
    labels <- .stream_labels(kernels[[key]])
    streams <- if (is.null(output)) seq_along(labels) else if (is.character(output))
      match(output, labels) else output
    if (!length(streams) || any(!streams %in% seq_along(labels)))
      stop("Choose outputs for ", key, " from ", paste(labels, collapse = ", "))
    trend$kernels[[key]]$record <- unique(as.integer(streams))
  }
  pieces <- list()
  for (unit in names(data)) {
    rows <- data[[unit]]
    id <- as.character(rows$subjects[1L])
    if (!id %in% subjects) next
    p <- candidates(if (is.null(parameters)) unit else id)
    plan <- list(designs = get_designs_expanded(rows), p_types = names(model$p_types),
      constants = design$constants, transform = model$transform,
      pre_transform = model$pre_transform, trend = trend, block = block,
      measurement = model$measurement, multipliers = attr(rows, "multipliers"))
    replay <- kernel_trajectories(p, rows, plan, level %||% 0)
    for (key in kernel) {
      k <- trend$kernels[[key]]
      labels <- .stream_labels(k)
      streams <- k$record
      values <- replay[[key]]
      stride <- attr(values, "stride")
      index <- seq.int(1L, nrow(rows), by = stride)
      n <- length(index)
      width <- attr(values, "width")
      inputs <- c(k$cov_names, k$par_input)
      if (length(inputs) != width) inputs <- if (width == 1L) "joint" else as.character(seq_len(width))
      frame <- data.frame(subjects = id, trials = rows$trials[index], kernel = key,
        output = rep(labels[streams], each = n * width), input = rep(inputs, each = n))
      if (block > 1L && stride == 1L) frame$row <- seq_len(block)
      if (!is.null(k$reset)) frame$reset <- as.logical(rows[[k$reset]][index])
      if (is.null(level)) {
        frame <- frame[rep(seq_len(nrow(frame)), each = nrow(p)), , drop = FALSE]
        if (is.null(parameters)) {
          frame$.chain <- seq_len(shape[1L])
          frame$.iteration <- rep(seq_len(shape[2L]), each = shape[1L])
        }
        frame$value <- as.vector(values$draws)
      } else frame <- cbind(frame, as.data.frame(values))
      pieces[[length(pieces)+1L]] <- frame
    }
  }
  out <- do.call(vctrs::vec_rbind, pieces)
  rownames(out) <- NULL
  structure(out, class = c("emc_trajectories", "data.frame"), level = level)
}

.stream_labels <- function(k) {
  switch(k$type,
    delta = , delta2lr = , delta_decoupled = , rescorlawagner = c("state", "prediction_error"),
    delta2kernel = c("state", "fast", "slow", "fast_error", "slow_error"),
    beta_binomial = , beta_binomial_decay = , beta_binomial_window = , dbm = , tpm =
      c("mean", "mode", "surprise", "log_precision"),
    paste0("output", seq_len(k$n_outputs)))
}

#' @rdname trajectories
#' @param ... Additional arguments for the plot.
#' @export
plot.emc_trajectories <- function(x, ...) {
  if (is.null(x$mean)) stop("Use trajectories() with a level to plot posterior intervals.")
  groups <- c("subjects", "kernel", "output", "input", intersect("row", names(x)))
  by <- split(seq_len(nrow(x)), vctrs::vec_group_id(x[groups]))
  old <- par(mfrow = c(min(3L, length(by)), 1L), mar = c(3.5, 4, 2, 1), mgp = c(2, .6, 0))
  on.exit(par(old))
  for (i in by) {
    z <- x[i, , drop = FALSE]
    ok <- is.finite(z$mean)
    limits <- if (any(ok)) range(z$lower, z$upper, z$mean, finite = TRUE) else c(0, 1)
    title <- c(paste("Participant", z$subjects[1]), z$kernel[1], z$input[1])
    if (!is.null(z$row) && !is.na(z$row[1])) title <- c(title, paste("row", z$row[1]))
    plot(z$trials, z$mean, type = "n", ylim = limits, xlab = "Trial",
         ylab = gsub("_", " ", z$output[1]), main = paste(title, collapse = "   "), ...)
    start <- !ok | ((z$reset %||% FALSE) %in% TRUE)
    for (j in split(which(ok), cumsum(start)[ok])) {
      if (length(j) == 1L) segments(z$trials[j], z$lower[j], z$trials[j], z$upper[j], col = "#80B2C6")
      else polygon(c(z$trials[j], rev(z$trials[j])), c(z$lower[j], rev(z$upper[j])),
                   col = "#CEE3EB", border = NA)
      lines(z$trials[j], z$mean[j], type = "o", pch = 16, cex = .5, col = "#155973")
    }
  }
  invisible(x)
}
