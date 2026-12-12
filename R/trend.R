.kernel <- function(parameters = character(), links = rep("identity", length(parameters)),
                    sequential = FALSE, outputs = 1L, missing = sequential) {
  list(default_pars = parameters, transforms = list(func = setNames(as.list(links), parameters)),
       sequential = sequential, n_outputs = outputs, NA_allowed = missing)
}
.trend_kernels <- list(
  lin_incr = .kernel(), lin_decr = .kernel(),
  exp_incr = .kernel("d_ei", "exp"), exp_decr = .kernel("d_ed", "exp"),
  slin_incr = .kernel("k_sat", "exp", missing = TRUE),
  slin_decr = .kernel("k_sat", "exp", missing = TRUE),
  pow_incr = .kernel("d_pi", "exp"), pow_decr = .kernel("d_pd", "exp"),
  poly2 = .kernel(paste0("d", 1:2)), poly3 = .kernel(paste0("d", 1:3)),
  poly4 = .kernel(paste0("d", 1:4)),
  delta = .kernel(c("q0", "alpha"), c("identity", "pnorm"), TRUE, 2L),
  delta2lr = .kernel(c("q0", "alphaPos", "alphaNeg"), c("identity", "pnorm", "pnorm"), TRUE, 2L),
  delta_decoupled = .kernel(c("q0", "alpha", "lambda"), c("identity", "pnorm", "pnorm"), TRUE, 2L),
  delta2kernel = .kernel(c("q0", "alphaFast", "propSlow", "dSwitch"),
                         c("identity", "pnorm", "pnorm", "pnorm"), TRUE, 5L),
  rescorlawagner = .kernel(c("q0", "alpha"), c("identity", "pnorm"), TRUE, 2L),
  beta_binomial = .kernel(c("a0", "b0"), rep("exp", 2), TRUE, 4L),
  beta_binomial_decay = .kernel(c("a0", "b0", "decay"), rep("exp", 3), TRUE, 4L),
  beta_binomial_window = .kernel(c("a0", "b0", "window"), rep("exp", 3), TRUE, 4L),
  dbm = .kernel(c("cp", "mu0", "s0"), c("pnorm", "pnorm", "exp"), TRUE, 4L),
  tpm = .kernel(c("cp", "a0", "b0"), c("pnorm", "exp", "exp"), TRUE, 4L),
  custom = .kernel(sequential = TRUE)
)

#' Define a trend kernel
#' @export
make_kernel <- function(cov_names, type, par_input = NULL, kernel_args = NULL,
                        custom_kernel = NULL, at = "lR", at_mode = "filter") {
  info <- .trend_kernels[[type]]
  if (is.null(info)) stop("Unknown trend kernel: ", type)
  if (!at_mode %in% c("filter", "push") || (at_mode == "push" && is.null(at)))
    stop("at_mode must be filter, or push with an at column")
  if (type == "custom") {
    if (!inherits(custom_kernel, "emc2_custom_kernel")) stop("Supply a registered native custom kernel")
    info <- custom_kernel
  }
  structure(list(type = type, cov_names = as.character(cov_names),
    par_input = as.character(par_input), kernel_args = kernel_args,
    at = at, at_mode = at_mode, identity = new.env(parent = emptyenv()),
    generic_pnames = info$default_pars, generic_transforms = unlist(info$transforms$func),
    sequential = isTRUE(info$sequential), n_outputs = info$n_outputs,
    NA_allowed = isTRUE(info$NA_allowed), custom = custom_kernel), class = "emc2_kernel")
}

#' Apply a kernel to a parameter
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
    kernel_output = as.integer(kernel_output), coding = coding, phase = phase), class = "emc2_base")
}

#' Combine trends and share their parameters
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
#' @export
get_trend_pnames <- function(trend) {
  unique(unlist(lapply(c(trend$kernels, trend$bases), `[[`, "pnames"), use.names = FALSE))
}

#' List trend kernels and their parameters
#' @export
trend_help <- function(kernel = NULL) {
  if (is.null(kernel)) return(names(.trend_kernels))
  .trend_kernels[[kernel]]
}

.attach_trend <- function(model, trend) {
  pnames <- get_trend_pnames(trend)
  model$p_types <- c(model$p_types, setNames(numeric(length(setdiff(pnames, names(model$p_types)))),
                                            setdiff(pnames, names(model$p_types))))
  transforms <- do.call(c, unname(lapply(c(trend$kernels, trend$bases), `[[`, "transforms")))
  transforms <- transforms[!duplicated(names(transforms))]
  model$transform$func[names(transforms)] <- transforms
  model$trend <- trend
  model
}

.trend_columns <- function(trend) {
  unique(unlist(lapply(trend$kernels, function(k) c(k$cov_names, k$at,
    k$kernel_args$q_reset_column, k$kernel_args$belief_reset_column)), use.names = FALSE))
}

.trend_ordered <- function(trend) any(vapply(trend$kernels, function(k)
  k$sequential, logical(1)))

#' Register a native C++ trend kernel
#' @param kernel_parameters Kernel parameter names before target prefixes.
#' @param file C++ source exporting kernel_pointer() using EMC2/trend.hpp.
#' @param transforms Named identity, exp or pnorm links for kernel parameters.
#' @param sequential Whether rows depend on other rows. FALSE is for row-wise kernels.
#' @export
register_kernel <- function(kernel_parameters, file, transforms = NULL, sequential = TRUE) {
  if (anyDuplicated(kernel_parameters)) stop("Kernel parameters must be unique")
  links <- setNames(rep("identity", length(kernel_parameters)), kernel_parameters)
  if (!is.null(transforms)) {
    if (is.null(names(transforms)) || any(!names(transforms) %in% kernel_parameters) ||
        any(!transforms %in% c("identity", "exp", "pnorm"))) stop("Invalid custom kernel transforms")
    links[names(transforms)] <- transforms
  }
  file <- normalizePath(file, mustWork = TRUE)
  structure(list(default_pars = kernel_parameters, transforms = list(func = links),
    sequential = sequential, n_outputs = 1L, NA_allowed = TRUE,
    source = readLines(file, warn = FALSE)), class = "emc2_custom_kernel")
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
.prepare_trend <- function(trend) {
  for (id in names(trend$kernels)) {
    custom <- trend$kernels[[id]]$custom
    if (is.null(custom)) next
    trend$kernels[[id]]$pointer <- .native_pointer(custom$source, "kernel_pointer")
  }
  trend
}

#' Register native feedback for sequential predictive simulation
#' @param inputs Numeric, logical or factor columns available to the callback.
#' @param outputs Numeric trend-input columns written after each trial.
#' @param file C++ source exporting feedback_pointer() using EMC2/trend.hpp.
#' @export
register_feedback <- function(inputs, outputs, file) {
  if (!is.character(inputs) || anyNA(inputs) || anyDuplicated(inputs) ||
      !is.character(outputs) || !length(outputs) || anyNA(outputs) || anyDuplicated(outputs) ||
      any(!nzchar(c(inputs, outputs))) || any(.response_column(outputs)))
    stop("Feedback needs unique input and output column names; responses and times are generated by the model")
  structure(list(inputs = inputs, outputs = outputs,
    source = readLines(normalizePath(file, mustWork = TRUE), warn = FALSE)), class = "emc2_feedback")
}

.response_column <- function(x) grepl("^(R|rt)([2-9]|[1-9][0-9]+)?$", x)

.feedback_mode <- function(model, feedback) {
  !is.null(feedback) || any(vapply(model$trend$kernels, function(k)
    any(.response_column(k$cov_names)), logical(1)))
}

.check_feedback <- function(design, feedback) {
  if (!is.null(feedback) && !inherits(feedback, "emc2_feedback"))
    stop("feedback must come from register_feedback()")
  dynamic <- function(x) .response_column(x) | x %in% feedback$outputs
  if (any(vapply(design$Flist, function(f) any(dynamic(all.vars(f[[3L]]))), logical(1))))
    stop("Feedback updates trend inputs; observation designs must be specified before simulation")
  kernels <- design$model()$trend$kernels
  fixed <- c("subjects", "trials", "lR", "lM", "RACE", "onset", "component",
    unlist(lapply(kernels, function(k) c(k$at, k$kernel_args$q_reset_column,
                                       k$kernel_args$belief_reset_column)), use.names = FALSE))
  if (any(dynamic(fixed)))
    stop("Feedback cannot replace fixed trial metadata: ", paste(unique(fixed[dynamic(fixed)]), collapse = ", "))
  for (k in kernels)
    if (any(dynamic(k$cov_names)) && !k$sequential)
      stop("A simulated response cannot determine its own parameters through a row-wise kernel")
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
