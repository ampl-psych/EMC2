#' Gaussian measurement of a latent trial predictor
#'
#' In `design(measurements = list(signal = GaussianNoise("EEG")), ...)`,
#' use `signal` in a regression such as `v ~ condition * signal`. All parameters
#' and accumulators on a trial share one latent value.
#'
#' The signal is normally distributed with parameters `signal.mean` and
#' `signal.sd`. The recording has mean `signal.intercept + signal.loading * signal`
#' and residual SD `signal.error`. Both SDs use log links. The mean and SDs
#' have intercept formulas by default. The recording intercept and loading
#' default to 0 and 1. Give them formulas to estimate them. Choose constraints
#' that identify the latent scale and location. For example, fix the signal
#' mean to 0 and SD to 1 to estimate the intercept and a positive loading.
#' With a single recording, separating signal and error variance also
#' requires information from the response model, constraints or a prior.
#'
#' EMC2 evaluates the joint density of recording and response. It integrates the
#' response likelihood over the conditional signal distribution given the recording.
#' Mapped fixed and combined draws evaluate the parameter at the expected
#' signal given the recording and the coefficients. This is a reference value
#' on the latent scale. For nonlinear links it differs from averaging the
#' transformed parameter over possible signals.
#'
#' Use `prior_template()` to see the coefficient names for regressions involving
#' the signal. Other parameters accept priors in their usual units.
#' The signal can affect several trial parameters and interact with fixed
#' predictors. Each trial has its own signal. Learning that carries that
#' signal into subsequent trials would require joint integration across trials.
#'
#' For a parameter with a hard bound, use a link that stays within it.
#' For example, `transform = list(lower = c(t0 = .05))` gives
#' `t0 = .05 + exp(eta)`. This changes the interpretation of its coefficients.
#'
#' @param column Name of the numeric measurement column.
#' @param error_sd Known positive measurement SD, either a number or a column name.
#'   Omit to model the error SD with the other parameters.
#' @param nodes Optional fixed number of quadrature nodes. By default a nested
#'   normal integration grid refines from 17 to at most 513 nodes. Each trial
#'   stops when successive log integrals agree within `1e-5`, with an extra
#'   refinement if both initial grids hit the likelihood floor. Use a finer
#'   fixed grid to check accuracy for sharply peaked response likelihoods.
#' @return A measurement specification for [design()].
#' @examples
#' d <- design(model = DDM, factors = list(subjects = 1:4), Rlevels = c("L", "R"),
#'             measurements = list(signal = GaussianNoise("EEG", error_sd = .25)),
#'             formula = list(v ~ signal, a ~ 1, t0 ~ 1), report_p_vector = FALSE)
#'
#' # Fix reliability at 70% with a unit loading.
#' d <- design(model = DDM, factors = list(subjects = 1:4), Rlevels = c("L", "R"),
#'             measurements = list(signal = GaussianNoise("EEG")),
#'             formula = list(v ~ signal, signal.sd ~ 1,
#'               derive(signal.error ~ signal.sd * sqrt(.3 / .7), scale = "natural")),
#'             report_p_vector = FALSE)
#'
#' # Estimate the recording intercept and a positive loading on a standard signal.
#' d <- design(model = DDM, factors = list(subjects = 1:4), Rlevels = c("L", "R"),
#'             measurements = list(signal = GaussianNoise("EEG", error_sd = .25)),
#'             formula = list(v ~ signal, signal.intercept ~ 1, signal.loading ~ 1),
#'             constants = c(signal.mean = 0, signal.sd = 0),
#'             transform = list(func = c(signal.loading = "exp")), report_p_vector = FALSE)
#' @export
GaussianNoise <- function(column, error_sd = NULL, nodes = NULL) {
  label <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  if (!label(column)) stop("Supply the name of the measurement column.")
  if (!is.null(error_sd) && !label(error_sd) &&
      !(is.numeric(error_sd) && length(error_sd) == 1L && is.finite(error_sd) && error_sd > 0))
    stop("Supply a positive error SD or the name of its column.")
  if (is.null(nodes)) {
    # Insert midpoints, retaining each earlier node and likelihood value.
    steps <- 16L * 2^(0:5)
    grid <- lapply(steps, function(n) seq(-8, 8, length.out = n + 1L))
    for (i in 2:length(grid)) grid[[i]] <- grid[[i]][seq(2L, steps[i], 2L)]
    x <- unlist(grid)
    ends <- steps + 1L
  } else {
    if (!is.numeric(nodes) || length(nodes) != 1L || !is.finite(nodes) || nodes < 2 || nodes != floor(nodes))
      stop("Supply an integer quadrature order of at least two.")
    limit <- min(8, sqrt(pi * nodes))
    x <- ((seq_len(nodes) - .5) / nodes * 2 - 1) * limit
    ends <- nodes
  }
  log_weights <- -x^2 / 2
  structure(list(column = column, error = error_sd, nodes = x, ends = ends,
                 log_weights = log_weights, normalizer = log(cumsum(exp(log_weights))[ends])),
            class = "emc_measurement")
}

.attach_measurement <- function(model, measurements, columns) {
  name <- names(measurements)
  if (length(measurements) != 1L || !inherits(measurements[[1L]], "emc_measurement") ||
      is.null(name) || is.na(name) || !nzchar(name) || name != make.names(name))
    stop("Supply one named latent predictor, e.g. measurements = list(signal = GaussianNoise('EEG')).")
  m <- measurements[[1L]]
  m$name <- name
  m$columns <- c(m$column, if (is.character(m$error)) m$error)
  labels <- c(name, m$columns)
  reserved <- c("subjects", "trials", "lR", "lM", "racer", "winner", "component",
                "onset", "postn", ".factor", ".observation", ".data_index", names(model$p_types))
  if (name %in% columns || anyDuplicated(labels) || any(.response_column(labels, model)) ||
      any(labels %in% reserved))
    stop("Use distinct names for the latent predictor, measurement, error SD and responses.")
  if (grepl("MRI", model$type) || isTRUE(model$custom$ordered))
    stop("A trial-specific signal requires a conditionally independent trial likelihood.")
  pars <- c(mean = 0, sd = 0, intercept = 0, loading = 1, if (is.null(m$error)) c(error = 0))
  m$parameters <- paste0(name, ".", names(pars))
  model$p_types[m$parameters] <- pars
  model$transform$func[m$parameters] <- ifelse(names(pars) %in% c("sd", "error"), "exp", "identity")
  model$sampled_by_default <- c(model$sampled_by_default, m$parameters[!names(pars) %in% c("intercept", "loading")])
  model$measurement <- m
  model
}

.check_measurements <- function(m, data, observed = TRUE) {
  for (column in m$columns) {
    if (!observed && column == m$column) next
    x <- data[[column]]
    if (!is.numeric(x) || any(!is.finite(x))) stop("Supply finite numeric values for ", column, ".")
    if (column != m$column && any(x <= 0)) stop("Measurement SDs must be positive.")
  }
}
