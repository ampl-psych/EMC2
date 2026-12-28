.kernel <- function(parameters = character(), links = rep("identity", length(parameters)),
                    predictions = integer(), outputs = 1L, update = character(),
                    sequential = length(predictions) > 0L, joint = FALSE, missing = sequential) {
  list(default_pars = parameters, transforms = list(func = setNames(as.list(links), parameters)),
       sequential = sequential, joint = joint, predictions = predictions, update = update,
       n_outputs = outputs, NA_allowed = missing)
}
.trend_kernels <- list(
  lin_incr = .kernel(), lin_decr = .kernel(),
  exp_incr = .kernel("d_ei", "exp"), exp_decr = .kernel("d_ed", "exp"),
  slin_incr = .kernel("k_sat", "exp", missing = TRUE),
  slin_decr = .kernel("k_sat", "exp", missing = TRUE),
  pow_incr = .kernel("d_pi", "exp"), pow_decr = .kernel("d_pd", "exp"),
  poly2 = .kernel(paste0("d", 1:2)), poly3 = .kernel(paste0("d", 1:3)),
  poly4 = .kernel(paste0("d", 1:4)),
  delta = .kernel(c("q0", "alpha"), c("identity", "pnorm"),
                  predictions = 1L, outputs = 2L, update = "alpha"),
  delta2lr = .kernel(c("q0", "alphaPos", "alphaNeg"), c("identity", "pnorm", "pnorm"),
                     predictions = 1L, outputs = 2L, update = c("alphaPos", "alphaNeg")),
  delta_decoupled = .kernel(c("q0", "alpha", "lambda"), c("identity", "pnorm", "pnorm"),
                            predictions = 1L, outputs = 2L, update = c("alpha", "lambda")),
  delta2kernel = .kernel(c("q0", "alphaFast", "propSlow", "dSwitch"),
                         c("identity", "pnorm", "pnorm", "pnorm"), predictions = 1:3,
                         outputs = 5L, update = c("alphaFast", "propSlow", "dSwitch")),
  rescorlawagner = .kernel(c("q0", "alpha"), c("identity", "pnorm"),
                           predictions = 1L, outputs = 2L, update = "alpha", joint = TRUE),
  beta_binomial = .kernel(c("a0", "b0"), rep("exp", 2), predictions = c(1, 2, 4), outputs = 4L),
  beta_binomial_decay = .kernel(c("a0", "b0", "decay"), rep("exp", 3),
                                predictions = c(1, 2, 4), outputs = 4L, update = "decay"),
  beta_binomial_window = .kernel(c("a0", "b0", "window"), rep("exp", 3),
                                 predictions = c(1, 2, 4), outputs = 4L),
  dbm = .kernel(c("cp", "mu0", "s0"), c("pnorm", "pnorm", "exp"),
                predictions = c(1, 2, 4), outputs = 4L),
  tpm = .kernel(c("cp", "a0", "b0"), c("pnorm", "exp", "exp"),
                predictions = c(1, 2, 4), outputs = 4L)
)

#' Define a trend kernel
#' @noRd
#' @export
make_kernel <- function(cov_names, type, par_input = NULL, kernel_args = NULL,
                        at = "trial", at_mode = "filter", reset = NULL) {
  info <- trend_help(type)
  if (is.null(info)) stop("Unknown trend kernel: ", type)
  if (!is.null(reset) && (!info$sequential || !is.character(reset) || length(reset) != 1L ||
                          is.na(reset) || !nzchar(reset) || .response_column(reset)))
    stop("For sequential kernels, reset must name a fixed trial column.")
  if (length(kernel_args) && !identical(names(kernel_args), "grid_res"))
    stop("Use kernel_args for grid_res and reset for block starts.")
  if (!at_mode %in% c("filter", "push") || (at_mode == "push" && is.null(at)))
    stop("Use filter, or push with trial or factor boundaries.")
  if (!is.null(at) && (!is.character(at) || length(at) != 1L || is.na(at) || !nzchar(at)))
    stop("Use 'trial', a factor name or NULL for at.")
  structure(list(type = if (is.null(info$source)) type else "custom",
    cov_names = as.character(cov_names), par_input = as.character(par_input), kernel_args = kernel_args,
    at = at, at_mode = at_mode, reset = reset, identity = new.env(parent = emptyenv()),
    generic_pnames = info$default_pars, generic_transforms = unlist(info$transforms$func),
    sequential = info$sequential, joint = info$joint, n_outputs = info$n_outputs,
    predictions = info$predictions, update = match(info$update, info$default_pars),
    NA_allowed = info$NA_allowed, source = info$source), class = "emc2_kernel")
}

#' Apply a kernel to a parameter
#' @noRd
#' @export
make_base <- function(target_parameter, type, kernel, kernel_output = 1L,
                      coding = NULL, phase = "premap") {
  if (!inherits(kernel, "emc2_kernel")) stop("kernel must come from make_kernel()")
  if (!type %in% c("lin", "centered", "add", "identity")) stop("Unknown trend base: ", type)
  if (!phase %in% c("premap", "pretransform", "posttransform")) stop("Unknown trend phase: ", phase)
  if (length(kernel_output) != 1L || is.na(kernel_output) || kernel_output < 1L ||
      kernel_output != as.integer(kernel_output) || kernel_output > kernel$n_outputs)
    stop("kernel_output is not an available kernel stream")
  if (!is.null(coding) && (!is.list(coding) || length(coding) != 1L ||
                          !is.function(coding[[1L]]))) stop("coding must contain one function")
  structure(list(target_parameter = target_parameter, type = type, kernel = kernel,
    kernel_output = as.integer(kernel_output), coding = coding, phase = phase,
    needs_input = !kernel_output %in% kernel$predictions),
    class = "emc2_base")
}

#' Combine trends and share their parameters
#' @noRd
#' @export
make_trend <- function(..., shared = NULL) {
  bases <- list(...)
  if (!length(bases) || !all(vapply(bases, inherits, logical(1), "emc2_base")))
    stop("Supply bases from make_base()")
  kernels <- list()
  for (i in seq_along(bases)) {
    b <- bases[[i]]
    found <- which(vapply(kernels, function(k) identical(k$identity, b$kernel$identity), logical(1)))
    id <- if (length(found)) names(kernels)[found] else paste0("k", length(kernels) + 1L)
    if (!length(found)) {
      k <- b$kernel
      k$pnames <- if (length(k$generic_pnames)) paste(b$target_parameter, k$generic_pnames, sep = ".") else character()
      k$transforms <- setNames(if (length(k$generic_transforms)) unname(k$generic_transforms) else
                                rep("identity", length(k$pnames)), k$pnames)
      k$generic_pnames <- k$generic_transforms <- NULL
      kernels[[id]] <- k
    }
    bases[[i]]$kernel_id <- id
    bases[[i]]$kernel <- NULL
  }
  candidate <- vapply(bases, function(b) if (b$type %in% c("lin", "centered"))
    paste0(b$target_parameter, ".w") else "", character(1))
  duplicates <- unique(candidate[duplicated(candidate)])
  used <- character()
  for (i in seq_along(bases)) {
    name <- candidate[i]
    if (nzchar(name)) {
      if (name %in% duplicates) name <- paste(name, kernels[[bases[[i]]$kernel_id]]$type, sep = "_")
      stem <- name; suffix <- 2L
      while (name %in% used) { name <- paste(stem, suffix, sep = "_"); suffix <- suffix + 1L }
      used <- c(used, name)
    }
    bases[[i]]$pnames <- if (nzchar(name)) name else character()
    bases[[i]]$transforms <- setNames(rep("identity", length(bases[[i]]$pnames)), bases[[i]]$pnames)
  }
  for (id in names(kernels)) kernels[[id]]$identity <- NULL
  result <- list(kernels = kernels, bases = bases)
  declared <- get_trend_pnames(result)
  if (length(shared) && (is.null(names(shared)) || any(!nzchar(names(shared))) ||
      any(!unlist(shared) %in% declared) || anyDuplicated(unlist(shared)))) stop("Invalid shared trend parameters")
  rename <- function(x) {
    for (name in names(shared)) x[x %in% shared[[name]]] <- name
    x
  }
  for (part in c("kernels", "bases")) result[[part]] <- lapply(result[[part]], function(x) {
    x$pnames <- rename(x$pnames)
    names(x$transforms) <- rename(names(x$transforms))
    x
  })
  transforms <- do.call(c, unname(lapply(c(result$kernels, result$bases), `[[`, "transforms")))
  if (length(transforms)) {
    for (name in unique(names(transforms)))
      if (length(unique(transforms[names(transforms) == name])) != 1L)
        stop("Shared trend parameter has different transforms: ", name)
  }
  structure(result, class = "emc2_trend")
}

#' Names of the sampled trend parameters
#' @noRd
#' @export
get_trend_pnames <- function(trend) {
  unique(unlist(lapply(c(trend$kernels, trend$bases), `[[`, "pnames"), use.names = FALSE))
}

#' List trend kernels and their parameters
#' @noRd
#' @export
trend_help <- function(kernel = NULL) {
  if (is.null(kernel)) return(names(.trend_kernels))
  if (inherits(kernel, "emc2_custom_kernel")) return(kernel)
  .trend_kernels[[kernel]]
}

.attach_trend <- function(model, trend, bound) {
  # A shared parameter needs to be available at its earliest use.
  prediction <- c(names(model$p_types), colnames(bound$minmax))
  for (b in trend$bases) {
    k <- trend$kernels[[b$kernel_id]]
    update <- if (!b$needs_input) k$update
    prediction <- c(prediction, b$pnames, sub("^(linear|coefficient):", "", k$par_input),
                    k$pnames[!seq_along(k$pnames) %in% update])
  }
  trend$prediction <- unique(prediction)
  pnames <- get_trend_pnames(trend)
  model$p_types <- c(model$p_types, setNames(numeric(length(setdiff(pnames, names(model$p_types)))),
                                            setdiff(pnames, names(model$p_types))))
  transforms <- do.call(c, unname(lapply(c(trend$kernels, trend$bases), `[[`, "transforms")))
  transforms <- transforms[!duplicated(names(transforms))]
  model$transform$func[names(transforms)] <- transforms
  model$trend <- trend
  model
}

.trend_columns <- function(trend, data) {
  inputs <- unlist(lapply(trend$kernels, function(k)
    c(k$cov_names, setdiff(k$at, "trial"), k$reset)), use.names = FALSE)
  union(inputs, names(data)[startsWith(names(data), ".trend_coding_")])
}

.trend_ordered <- function(trend) any(vapply(trend$kernels, function(k)
  k$sequential, logical(1)))

#' Register a native C++ trend kernel
#' @noRd
#' @export
register_kernel <- function(file, parameters = character(), transforms = NULL,
                            predictions = NULL, update = character(), joint = FALSE) {
  if (!is.character(parameters) || anyNA(parameters) || any(!nzchar(parameters)) || anyDuplicated(parameters))
    stop("Supply unique kernel parameter names.")
  links <- setNames(rep("identity", length(parameters)), parameters)
  if (length(transforms)) {
    if (is.null(names(transforms)) || any(!names(transforms) %in% parameters) ||
        any(!transforms %in% c("identity", "exp", "pnorm"))) stop("Invalid custom kernel transforms")
    links[names(transforms)] <- transforms
  }
  source <- readLines(file, warn = FALSE)
  pointer <- .native_pointer(source, "kernel_pointer")
  sequential <- attr(pointer, "sequential")
  outputs <- attr(pointer, "outputs")
  if (is.null(sequential) || is.null(outputs) || outputs < 1L)
    stop("Export kernel_pointer() using emc2::kernel_pointer<T>().")
  if (is.null(predictions)) predictions <- if (sequential) 1L else integer()
  if (!is.numeric(predictions) || any(!predictions %in% seq_len(outputs)) ||
      !is.character(update) || any(!update %in% parameters) ||
      (!sequential && (length(predictions) || length(update))))
    stop("Declare prediction streams and update parameters of a sequential kernel.")
  if (!is.logical(joint) || length(joint) != 1L || is.na(joint)) stop("Use TRUE or FALSE for joint.")
  info <- .kernel(parameters, links, predictions, outputs, update,
                  sequential = sequential, joint = joint, missing = TRUE)
  structure(c(info, list(source = source)), class = "emc2_custom_kernel")
}

.native_kernel_cache <- new.env(parent = emptyenv())
.native_pointer <- function(source, factory) {
  key <- digest::digest(list(source, factory))
  if (is.null(.native_kernel_cache[[key]])) {
    environment <- new.env(parent = baseenv())
    Rcpp::sourceCpp(code = paste(c("// [[Rcpp::plugins(cpp17)]]",
      "// [[Rcpp::depends(RcppEigen, BH, BYOM, EMC2)]]", source), collapse = "\n"),
      env = environment, rebuild = FALSE, showOutput = FALSE)
    if (!exists(factory, environment, inherits = FALSE)) stop("Native source must export ", factory, "()")
    .native_kernel_cache[[key]] <- environment[[factory]]()
  }
  .native_kernel_cache[[key]]
}
.prepare_trend <- function(trend, block, trial_boundaries = FALSE) {
  if (is.null(trend)) return(NULL)
  trend$rows_per_trial <- block
  trend$trial_boundaries <- trial_boundaries
  for (id in names(trend$kernels)) {
    source <- trend$kernels[[id]]$source
    if (!is.null(source)) trend$kernels[[id]]$pointer <- .native_pointer(source, "kernel_pointer")
  }
  trend
}

#' Register native feedback for sequential predictive simulation
#' @param inputs Numeric, logical or factor columns available to the callback.
#' @param outputs Numeric trend-input columns written after each trial.
#' @param file C++ source exporting feedback_pointer() using EMC2/trend.hpp.
#' @noRd
#' @export
register_feedback <- function(inputs, outputs, file) {
  if (!is.character(inputs) || anyNA(inputs) || anyDuplicated(inputs) ||
      !is.character(outputs) || !length(outputs) || anyNA(outputs) || anyDuplicated(outputs) ||
      any(!nzchar(c(inputs, outputs))) || any(.response_column(outputs)))
    stop("Feedback needs unique input and output column names; responses and times are generated by the model")
  structure(list(inputs = inputs, outputs = outputs,
    source = readLines(normalizePath(file, mustWork = TRUE), warn = FALSE)), class = "emc2_feedback")
}

.response_column <- function(x, model = NULL) {
  if (!is.null(model$custom)) return(x %in% model$custom$outcomes)
  grepl("^(R|rt)([2-9]|[1-9][0-9]+)?$", x)
}

.feedback_mode <- function(model, feedback) {
  !is.null(feedback) || any(vapply(model$trend$kernels, function(k)
    any(.response_column(k$cov_names, model)), logical(1)))
}

.check_feedback <- function(design, feedback) {
  if (!is.null(feedback) && !inherits(feedback, "emc2_feedback"))
    stop("feedback must come from register_feedback()")
  post <- c(names(design$rules$after), feedback$outputs)
  dynamic <- function(x) .response_column(x, model) | x %in% post
  model <- design$model()
  predictors <- design$formulas$predictors
  if (any(model$custom$outcomes %in% feedback$outputs))
    stop("Feedback cannot replace a simulated outcome.")
  if (any(model$custom$inputs %in% c(.rule_outputs(design$rules), feedback$outputs)))
    stop("Custom inputs must be fixed. Use a parameter formula for changing predictors.")
  if (any(.response_column(unlist(predictors, use.names = FALSE), model)))
    stop("Use a trial formula to turn a response or RT into feedback.")
  early <- model$trend$prediction %||% names(predictors)
  if (any(unlist(predictors[early], use.names = FALSE) %in% post))
    stop("A response or its feedback cannot predict the same trial. Use lag() in a trial formula.")
  if (!is.null(model$ss_info) && "SSD" %in% c(post, names(design$rules$before)))
    stop("Use adaptive() or make_ssd() for a changing stop-signal delay.")
  kernels <- model$trend$kernels
  boundaries <- unlist(lapply(kernels, function(k) c(k$at, k$reset)), use.names = FALSE)
  m <- model$measurement
  if (!is.null(m) || !is.null(model$hmm)) {
    inputs <- c(design$rules$inputs, boundaries, feedback$inputs, model$custom$inputs,
                unlist(lapply(kernels, `[[`, "cov_names"), use.names = FALSE))
    if (any(c(m$column, m$name, if (!is.null(model$hmm)) "state") %in% inputs))
      stop("Use the latent predictor in parameter formulas. Trial rules and kernels need separate inputs.")
    if (any(vapply(model$trend$bases, function(b) b$target_parameter %in% c(m$parameters, model$hmm$parameters), TRUE)))
      stop("Use trial-level formulas to vary measurement and transition parameters.")
  }
  if (any(model$custom$outcomes %in% boundaries)) stop("Use fixed kernel boundaries.")
  fixed <- c("subjects", "trials", "lR", "lM", "RACE", "onset", "component", boundaries, m$columns)
  clash <- intersect(c(.rule_outputs(design$rules), names(design$rules$static), feedback$outputs), fixed)
  if (length(clash)) stop("Trial rules cannot replace fixed trial metadata: ", paste(clash, collapse = ", "))
  for (b in model$trend$bases) {
    k <- kernels[[b$kernel_id]]
    if (b$needs_input && any(dynamic(k$cov_names)))
      stop(k$type, " output ", b$kernel_output, " needs the current response or feedback. ",
           "Use a prediction or lag the input before using it for ", b$target_parameter, ".")
  }
}

.trend_data <- function(data, trend) {
  for (i in seq_along(trend$bases)) {
    coding <- trend$bases[[i]]$coding
    if (is.null(coding)) next
    prefix <- paste0(".trend_coding_", i, "_")
    if (any(startsWith(names(data), prefix))) next
    values <- as.matrix(coding[[1L]](data))
    if (nrow(values) != nrow(data) || !is.numeric(values) || any(!is.finite(values)))
      stop("Trend coding must return a finite numeric matrix with one row per observation")
    for (j in seq_len(ncol(values))) data[[paste0(prefix, j)]] <- values[,j]
  }
  data
}
