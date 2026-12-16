#' Define a Custom C++ Likelihood
#'
#' Compile a likelihood for use with [design()], [make_emc()] and [fit()],
#' including joint models and parallel sampling.
#'
#' @param likelihood_file Path to a self-contained C++ source file defining
#'   `double log_likelihood(emc2::Parameters pars, emc2::Data data, double* pointwise)`.
#' @param parameters Character vector of unique parameter names, in the order
#'   used by the likelihood. Parameters are supplied on the sampled scale.
#' @param simulate Optional R function `function(pars, data)` returning a data
#'   frame with simulated outcomes for one participant. `pars` is a named
#'   vector; `data` is the supplied trial template. Participant IDs are retained.
#' @param pointwise Logical. Whether the likelihood can also supply one log
#'   likelihood contribution per data row. Required for WAIC.
#'
#' @details
#' All input columns except `subjects` must be ordinary numeric or integer
#' vectors. They reach C++ in their supplied order, with row order preserved
#' within participants. Categorical coding, missing values, transformations,
#' bounds and any likelihood floor are the responsibility of the likelihood.
#' Custom data are not compressed or rounded. Formulae, trends and automatic
#' parameter mapping are not applied to custom models.
#'
#' The header `EMC2/custom_model.hpp` is included automatically. Its read-only
#' views provide `pars[i]`, `pars.size`, `data(row, column)`, `data.column(column)`,
#' `data.nrow` and `data.ncol`, with zero-based indexing. Evaluation must be
#' deterministic and safe to call concurrently: use no R/Rcpp API, R random
#' numbers or shared mutable state inside `log_likelihood`. Ordinary C++ local
#' variables and standard-library mathematics can be used.
#' `EMC2/wald.hpp` provides `emc2::Wald` with native `log_density(t, boundary, drift)`
#' and `log_survival(t, boundary, drift)` functions for a fixed starting point and
#' unit diffusion. Construct it at file scope so its function pointers are resolved
#' on the R thread when the compiled likelihood is loaded.
#'
#' Always return the total log likelihood, allowing negative infinity for
#' impossible parameters. When `pointwise` is non-null, fill its `data.nrow`
#' entries with contributions summing to that total. Use zero for rows that do
#' not contribute. The pointer is null during ordinary sampling. With
#' `pointwise = FALSE`, it is always null and WAIC is unavailable. Observation
#' units and conditioning must be appropriate for the intended WAIC comparison.
#'
#' Simulation uses the optional R function, outside the threaded sampler.
#' [make_data()] accepts `data` as a template; without it, `n_trials` creates a
#' template containing only `subjects`. Prediction
#' supplies the original data. The simulator controls which outcomes and
#' histories are regenerated and must preserve the template's rows and column order.
#'
#' Compilation requires a C++17 compiler and uses [Rcpp::sourceCpp()]. Source
#' is retained in the model and recompiled on first use in a new R session;
#' no compilation occurs in the sampling loop. External includes must be
#' available through installed packages (use `Rcpp::depends` as needed).
#'
#' @return A model function to pass to `design(model = ...)`.
#' @export
#' @examples
#' \dontrun{
#' model <- custom_model(
#'   system.file("examples", "normal_likelihood.cpp", package = "EMC2"),
#'   parameters = c("mu", "log_sd"), pointwise = TRUE,
#'   simulate = function(pars, data) {
#'     data$y <- rnorm(nrow(data), pars["mu"], exp(pars["log_sd"]))
#'     data
#'   })
#' dat <- data.frame(subjects = rep(1:4, each = 20), y = rnorm(80))
#' des <- design(model = model)
#' samples <- make_emc(dat, des)
#' # samples <- fit(samples, cores_per_chain = 4)
#' }
custom_model <- function(likelihood_file, parameters, simulate = NULL, pointwise = FALSE) {
  if (!is.character(parameters) || !length(parameters) || anyNA(parameters) ||
      any(!nzchar(parameters)) || anyDuplicated(parameters) || any(grepl("|", parameters, fixed = TRUE)))
    stop("parameters must contain unique, nonempty names without '|'")
  if (!is.null(simulate) && !is.function(simulate)) stop("simulate must be a function or NULL")
  if (!is.logical(pointwise) || length(pointwise) != 1L || is.na(pointwise))
    stop("pointwise must be TRUE or FALSE")
  source <- paste(readLines(likelihood_file, warn = FALSE), collapse = "\n")
  spec <- list(type = "CUSTOM", c_name = "CUSTOM",
               p_types = setNames(numeric(length(parameters)), parameters),
               simulate = simulate, pointwise = pointwise)
  pointer <- compile_custom_likelihood(source)
  model <- function() {
    if (!custom_likelihood_valid(pointer)) pointer <<- compile_custom_likelihood(source)
    c(spec, list(likelihood_pointer = pointer))
  }
  class(model) <- c("emc.custom_model", "function")
  model
}

compile_custom_likelihood <- function(source) {
  code <- paste("// [[Rcpp::depends(EMC2)]]", "// [[Rcpp::plugins(cpp17)]]",
    "#include <Rcpp.h>", "#include <EMC2/custom_model.hpp>", source,
    '// [[Rcpp::export]]
    SEXP emc2_likelihood_pointer() {
      return Rcpp::XPtr<emc2::CustomLikelihood>(
        new emc2::CustomLikelihood(&log_likelihood), true,
        Rf_install("emc2_custom_likelihood_v1"));
    }', sep = "\n")
  compiled <- new.env(parent = baseenv())
  Rcpp::sourceCpp(code = code, env = compiled)
  compiled$emc2_likelihood_pointer()
}

is_custom_model <- function(model) inherits(model, "emc.custom_model")

check_custom_data <- function(data) {
  if (!is.data.frame(data) || is.null(data$subjects) || anyNA(data$subjects))
    stop("Custom model data must be a data frame with nonmissing subjects")
  if (anyDuplicated(names(data))) stop("Custom model data must have unique column names")
  inputs <- data[names(data) != "subjects"]
  numeric <- vapply(inputs, function(x) is.numeric(x) && !is.object(x) && is.null(dim(x)), logical(1))
  if (any(!numeric)) stop("Custom model input columns must be numeric or integer: ",
                          paste(names(inputs)[!numeric], collapse = ", "))
  invisible(NULL)
}

# Check capabilities before prediction/comparison allocates or starts workers.
require_model_capability <- function(models, capability, operation) {
  models <- native_models(models)
  for (i in seq_along(models)) {
    model <- models[[i]]
    if (!identical(model$type, "CUSTOM")) next
    available <- if (capability == "pointwise") isTRUE(model$pointwise) else is.function(model$simulate)
    if (available) next
    component <- if (!is.null(names(models)) && nzchar(names(models)[i])) names(models)[i] else i
    reason <- if (capability == "pointwise")
      "the custom model has no pointwise likelihood. Use WAIC = FALSE or provide pointwise output." else
      "no simulator was supplied to custom_model()."
    stop(operation, " is unavailable for component '", component, "': ", reason, call. = FALSE)
  }
  invisible(NULL)
}

simulate_custom_model <- function(parameters, design, data, n_trials) {
  model <- design$model()
  require_model_capability(model, "simulate", "Simulation")
  pnames <- names(model$p_types)
  if (is.data.frame(parameters) && "subjects" %in% names(parameters)) {
    rownames(parameters) <- as.character(parameters$subjects)
    parameters$subjects <- NULL
  } else if (is.data.frame(parameters) && .row_names_info(parameters) < 0L) {
    parameters <- as.matrix(parameters)
    rownames(parameters) <- NULL
  }
  if (is.null(dim(parameters))) {
    if (is.null(names(parameters))) names(parameters) <- pnames
    parameters <- matrix(parameters[pnames], nrow = 1L, dimnames = list(NULL, pnames))
  } else {
    parameters <- as.matrix(parameters)
    if (is.null(colnames(parameters))) colnames(parameters) <- pnames
    if (!all(pnames %in% colnames(parameters))) stop("Simulation parameters do not match the custom model")
    parameters <- parameters[, pnames, drop = FALSE]
  }
  if (anyNA(parameters)) stop("Simulation parameters must not be missing")
  subjects <- if (!is.null(data)) unique(as.character(data$subjects)) else design$Ffactors$subjects
  if (is.null(data) && nrow(parameters) > 1L) {
    subjects <- if (!is.null(rownames(parameters))) rownames(parameters) else
      if (length(subjects) == nrow(parameters)) subjects else seq_len(nrow(parameters))
  }
  if (is.null(subjects)) subjects <- if (!is.null(rownames(parameters))) rownames(parameters) else seq_len(nrow(parameters))
  subjects <- as.character(subjects)
  if (!nrow(parameters) %in% c(1L, length(subjects)))
    stop("Supply one parameter vector or one row per participant")
  if (is.null(data)) {
    if (length(n_trials) != 1L || !is.finite(n_trials) || n_trials < 1 || n_trials != as.integer(n_trials))
      stop("Custom simulation requires data or a positive integer n_trials")
    data <- data.frame(subjects = rep(subjects, each = n_trials))
  }
  check_custom_data(data)
  out <- lapply(seq_along(subjects), function(i) {
    template <- data[as.character(data$subjects) == subjects[i], , drop = FALSE]
    row <- if (nrow(parameters) == 1L) 1L else if (!is.null(rownames(parameters)))
      match(subjects[i], rownames(parameters)) else i
    if (is.na(row)) stop("Simulation parameters are missing participant ", subjects[i])
    result <- model$simulate(setNames(parameters[row, ], pnames), template)
    if (!is.data.frame(result) || nrow(result) != nrow(template) ||
        !identical(names(result)[names(result) %in% names(template)], names(template)))
      stop("The custom simulator must return a data frame preserving the template's rows and column order")
    result$subjects <- template$subjects
    check_custom_data(result)
    result
  })
  result <- do.call(rbind, out)
  rownames(result) <- NULL
  result
}
