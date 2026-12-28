#' Simulate data from a cognitive model
#'
#' Uses the observation design in data, or a balanced grid with n_trials per
#' cell. Coefficient mapping and links are evaluated by BYOM; the cognitive
#' model supplies the random generator.
#' @param parameters Named coefficient vector, matrix with participant row names,
#'   or a fitted EMC2 object whose posterior medians are used. For a crossed
#'   fit, omit `data` and `design` to use the fitted participant and item
#'   combinations. Use `predict()` to simulate from individual posterior draws.
#' @param design An emc.design object.
#' @param n_trials Trials per design cell when data is absent.
#' @param data Optional observation data to reproduce.
#' @param expand Number of repetitions of supplied observation rows.
#' @param functions Named list of functions, formulas and [adaptive()] rules
#'   for this simulation. Declare reusable rules in [design()].
#' @param covariates Covariate values for a balanced simulation grid.
#' @param return_trialwise_parameters Attach mapped observation parameters.
#'   The `trialwise_parameters` attribute includes the named latent signal
#'   with [BYOM::GaussianNoise()] and a `state` column with [BYOM::hmm()].
#'   States are numbered from one in their declared order.
#' @param feedback Native post-trial feedback from register_feedback().
#' @param measurements Generate a new recording and response together, or
#'   condition the response on the observed recording.
#' @param history Use simulated outcomes or advance learning using observed
#'   responses and feedback. Observed history requires recorded trials.
#' @param adaptive Regenerate adaptive trial variables. Use `FALSE` with
#'   simulated history to replay the recorded experimental schedule.
#' @return A data frame of simulated observations.
#' @export
make_data <- function(parameters, design = NULL, n_trials = NULL, data = NULL,
                      expand = 1L, functions = NULL, covariates = NULL,
                      return_trialwise_parameters = FALSE, feedback = NULL,
                      history = c("simulated", "observed"), adaptive = history == "simulated",
                      measurements = c("simulated", "observed")) {
  measurements <- match.arg(measurements)
  history <- match.arg(history)
  units <- NULL
  if (inherits(parameters, "emc")) {
    spec <- parameters$emc
    if (length(spec$components)) stop("Use predict() to simulate a joint fit.")
    if (nlevels(spec$units) > nlevels(spec$data$subjects)) {
      if (!is.null(data) || !is.null(design))
        stop("Use the original data and design when simulating a crossed fit.")
      units <- split(as.integer(spec$units), spec$data$subjects)
    }
    if (is.null(design)) design <- spec$design
    if (is.null(data)) data <- spec$data
    alpha <- coefficient_draws(parameters)
    parameters <- apply(alpha, c(3L, 4L), stats::median)
    rownames(parameters) <- levels(spec$units)
    colnames(parameters) <- sub("^mean:", "", colnames(parameters))
  }
  if (!inherits(design, "emc.design")) stop("design must be an emc.design")
  model <- design$model()
  if (length(functions) || !is.null(feedback)) {
    declared <- design$trial_functions
    declared[names(functions)] <- functions
    design$rules <- .trial_rules(declared, feedback, model)
    functions <- Filter(is.function, functions)
    .check_feedback(design, feedback)
  }
  if (history == "observed") feedback <- NULL
  if (is.null(dim(parameters))) {
    if (is.null(names(parameters))) names(parameters) <- names(sampled_pars(design))
    subjects <- if (is.null(data)) design$Ffactors$subjects else unique(as.character(data$subjects))
    if (is.null(subjects)) subjects <- "1"
    parameters <- matrix(rep(parameters, each = length(subjects)), length(subjects),
                         dimnames = list(subjects, names(parameters)))
  } else {
    parameters <- as.matrix(parameters)
    if (is.null(colnames(parameters))) colnames(parameters) <- names(sampled_pars(design))
    if (is.null(rownames(parameters))) stop("Parameter matrix rows must name participants")
  }
  if (!is.null(data)) data <- .align_responses(data, design, model)
  ids <- if (is.null(units)) rownames(parameters) else names(units)
  subjects <- .prepare_simulation(design, model, data, ids,
                                  n_trials, expand, functions, covariates, history, adaptive, feedback)
  model$custom <- .custom_provider(model)
  simulated <- lapply(names(subjects), function(subject) {
    unit <- units[[subject]]
    rows <- if (is.null(unit)) subject else unique(unit)
    if (!is.null(unit) && expand > 1L) unit <- rep(unit, expand)
    generate <- .subject_simulator(subjects[[subject]], model, feedback, return_trialwise_parameters,
                                   trial_unit = unit, measurements = measurements)
    generate(parameters[rows, , drop = FALSE])[[1L]]
  })
  out <- do.call(rbind, simulated)
  rownames(out) <- NULL
  attr(out, "p_vector") <- parameters
  if (return_trialwise_parameters)
    attr(out, "trialwise_parameters") <- do.call(rbind, lapply(simulated, attr, "trialwise_parameters"))
  if (return_trialwise_parameters && .feedback_mode(model, feedback))
    attr(out, "trialwise_feedback") <- do.call(rbind, lapply(simulated, attr, "trialwise_feedback"))
  out
}

.subject_simulator <- function(rows, model, feedback, keep_parameters = FALSE, outcomes = NULL,
                               trial_unit = NULL, measurements = "simulated") {
  rules <- attr(rows, "rules")
  if (!is.null(trial_unit)) trial_unit <- trial_unit - trial_unit[1L]
  dynamic <- !isTRUE(attr(rows, "observed")) && (length(rules) || .feedback_mode(model, feedback))
  measured <- measurements == "observed"
  if (!is.null(model$measurement)) BYOM::check_measurement(model$measurement, rows, measured)
  batch <- is.null(trial_unit) && !dynamic && is.null(model$measurement) && is.null(model$hmm)
  if (!is.null(model$rfun) && batch) return(function(candidates) {
    mapped <- mapped_parameters(candidates, rows, model)
    lapply(mapped, function(p) .simulate_subject(rows, p, model, keep_parameters, outcomes))
  })
  block <- .rows_per_trial(rows)
  spec <- list(designs = get_designs_expanded(rows), batch = batch, rules = rules %||% list(),
    trial_unit = trial_unit, dynamic = dynamic, block = block,
    hmm = model$hmm, sequence = attr(rows, "sequence"),
    measurement = model$measurement, condition_measurement = measured,
    observed = isTRUE(attr(rows, "observed")),
    likelihood_trials = attr(rows, "likelihood_trials"),
    p_types = names(model$p_types), constants = attr(rows, "constants"), bound = model$bound,
    transform = model$transform, pre_transform = model$pre_transform,
    trend = .prepare_trend(model$trend, block, trial_boundaries = dynamic))
  if (length(attr(rows, "multipliers"))) spec$multipliers <- attr(rows, "multipliers")
  if (!is.null(feedback)) {
    if (!all(feedback$inputs %in% names(rows))) stop("Missing feedback input columns")
    values <- lapply(rows[feedback$inputs], function(x) {
      if (!is.numeric(x) && !is.logical(x) && !is.factor(x)) stop("Feedback inputs must be numeric, logical or factors")
      as.numeric(x)
    })
    feedback$data <- matrix(unlist(values, use.names = FALSE), nrow(rows), length(values))
    feedback$pointer <- .native_pointer(feedback$source, "feedback_pointer")
  }
  coefficients <- attr(rows, "sampled_p_names")
  first <- seq.int(1L, nrow(rows), by = block)
  if (is.null(outcomes)) {
    internal <- c("lR", "lM", "winner", "racer", if (!is.null(model$ss_info)) c("component", "onset"))
    template <- as.data.frame(as.list(rows[first, setdiff(names(rows), internal), drop = FALSE]))
  }
  function(candidates) {
    if (!identical(colnames(candidates), coefficients))
      candidates <- candidates[, coefficients, drop = FALSE]
    native <- simulate_parameters(candidates, rows, spec, model, feedback, block, keep_parameters)
    labels <- attr(native, "responses")
    lapply(native, function(x) {
      out <- if (is.null(outcomes)) template else list()
      for (rank in seq_len(ncol(x$response))) {
        suffix <- if (rank == 1L) "" else as.character(rank)
        code <- x$response[, rank]
        out[[paste0("R", suffix)]] <- if (is.null(outcomes)) factor(code, seq_along(labels), labels) else code
      }
      for (name in colnames(x$continuous)) out[[name]] <- x$continuous[, name]
      for (name in colnames(x$feedback)) out[[name]] <- x$feedback[first, name]
      for (name in colnames(x$variables)) out[[name]] <- x$variables[, name]
      if (!is.null(x$measurement)) out[[model$measurement$column]] <- x$measurement
      if (!is.null(outcomes)) return(out[outcomes])
      if (is.null(model$ss_info) && identical(model$type, "AccumulatR") && length(attr(native, "components")) > 1L)
        out$component <- factor(x$component, seq_along(attr(native, "components")), attr(native, "components"))
      if (is_choice_only_model_type(model)) out$rt <- NULL
      if (keep_parameters) {
        attr(out, "trialwise_parameters") <- x$parameters
        attr(out, "trialwise_feedback") <- x$feedback
      }
      out
    })
  }
}

.prepare_simulation <- function(design, model, data, subjects, n_trials = NULL,
                                 expand = 1L, functions = NULL, covariates = NULL,
                                 history = "simulated", adaptive = TRUE, feedback = NULL,
                                 likelihood_trials = NULL, units = NULL) {
  observed <- history == "observed"
  if (!is.logical(adaptive) || length(adaptive) != 1L || is.na(adaptive))
    stop("Use TRUE or FALSE for adaptive.")
  if (observed && (is.null(data) || adaptive))
    stop("Observed history requires recorded trials and adaptive = FALSE.")
  rules <- design$rules
  if (!adaptive && length(rules$states) && is.null(data))
    stop("Supply recorded trials to keep an adaptive schedule.")
  if (is.null(data)) {
    if (is.null(n_trials)) stop("Supply data or n_trials")
    design$Ffactors$subjects <- subjects
    grid_design <- design
    if (is.character(model$measurement$error)) {
      sd <- model$measurement$error
      if (is.null(covariates[[sd]])) stop("Supply the known measurement SD column ", sd, ".")
      grid_design$Fcovariates <- union(grid_design$Fcovariates, sd)
    }
    if (!is.null(model$ss_info) && is.null(covariates$SSD))
      grid_design$Fcovariates <- setdiff(grid_design$Fcovariates, "SSD")
    grid_design$Fcovariates <- setdiff(grid_design$Fcovariates, c(names(functions), names(design$Ffunctions),
      names(rules$static), .rule_outputs(rules)))
    data <- minimal_design(grid_design, covariates, drop_subjects = FALSE,
                           n_trials = n_trials, add_acc = FALSE, drop_R = FALSE, do_functions = FALSE)
  }
  if (!is.data.frame(data) || !"subjects" %in% names(data))
    stop("Simulation data must contain subjects")
  if (any(!as.character(data$subjects) %in% subjects))
    stop("Parameter matrix must have a row for each participant in data")
  if (length(expand) != 1L || !is.finite(expand) || expand < 1L || expand != floor(expand))
    stop("expand must be a positive integer")
  is_mri <- grepl("MRI", model$type)
  if (is_mri && expand != 1L) stop("MRI simulation requires the original design rows")
  if (expand > 1L) data <- data[rep(seq_len(nrow(data)), expand), , drop = FALSE]
  data$subjects <- factor(data$subjects)
  data <- add_trials(data[order(data$subjects), , drop = FALSE])
  for (name in names(functions)) data[[name]] <- functions[[name]](data)
  use <- likelihood_trials %||% TRUE
  if (model$c_name %in% c("AccumulatR", "DDM") &&
      any(use & !is.na(data$missingness), use & data$LT > 0, use & is.finite(data$UT), na.rm = TRUE))
    stop("Simulation requires an uncensored, untruncated trial design.")
  if (!observed && !is_mri) {
    if (!is.null(model$custom)) {
      for (name in setdiff(model$custom$outcomes, names(data)))
        data[[name]] <- if (name == "R") factor(NA, levels = design$Rlevels) else NA_real_
    } else if (length(model$angles)) {
      for (name in names(model$angles))
        if (is.null(data[[name]]) || is.factor(data[[name]])) data[[name]] <- NA_real_
    } else if (is.null(data$R)) data$R <- factor(NA, levels = design$Rlevels)
    if (is.null(data$rt) && is.null(model$custom) && !is_choice_only_model_type(model)) data$rt <- NA_real_
    for (name in setdiff(feedback$outputs, names(data))) data[[name]] <- 0
  }
  data <- .trial_data(data, design)
  if (!is.null(model$ss_info) && is.null(data$SSD) && adaptive)
    data$SSD <- .signal_schedule(data, design)
  if (!is.null(model$ss_info) && (is.null(data$SSD) || anyNA(data$SSD) || any(data$SSD < 0)))
    stop("Supply SSD in seconds or generate delays with functions = list(SSD = make_ssd()).")
  if (!adaptive) data <- .recorded_rules(data, rules)
  if (observed) rules <- NULL
  if (length(rules)) {
    if (length(rules$static)) {
      rules$inputs <- union(rules$inputs, names(rules$static))
      rules$static <- list()
    }
    if (!adaptive) {
      rules$inputs <- union(rules$inputs, names(rules$states))
      rules$states <- list()
    }
    if (length(.rule_outputs(rules)) && is_mri)
      stop("Simulating trial rules requires a native trialwise simulator.")
    for (name in setdiff(.rule_outputs(rules), names(data))) data[[name]] <- 0
  }
  dynamic <- c(.rule_outputs(rules), feedback$outputs)
  if ("SSD" %in% dynamic && any(is.infinite(data$SSD)) &&
      "SSD" %in% unlist(design$formulas$predictors))
    stop("Use a finite predictor on go trials, e.g. delay = ~ ifelse(is.finite(SSD), SSD, 0).")
  prepared <- if (is_mri) .mri_reporting_rows(data, design, model) else {
    expanded <- model_expand_rows(data, model, design$matchfun, simulate = TRUE)
    design_model(expanded, design, add_acc = FALSE, dynamic = dynamic)
  }
  if (!is.null(units)) attr(prepared, "units") <- rep(units, each = .rows_per_trial(prepared))
  subjects <- dm_list(prepared, simulation = TRUE)
  if (!is.null(likelihood_trials)) {
    selected <- split(likelihood_trials, units %||% data$subjects, drop = TRUE)
    for (key in names(subjects)) attr(subjects[[key]], "likelihood_trials") <- selected[[key]]
  }
  if (observed || length(.rule_outputs(rules))) for (key in names(subjects)) {
    rows <- subjects[[key]]
    if (observed) attr(rows, "observed") <- TRUE
    else {
      block <- .rows_per_trial(rows)
      attr(rows, "rules") <- .rule_plan(rules, rows[seq.int(1L, nrow(rows), block), , drop = FALSE])
    }
    subjects[[key]] <- rows
  }
  subjects
}

.simulate_subject <- function(rows, pars, model, return_trialwise_parameters, outcomes) {
  if (any(!attr(pars, "ok")))
    stop("Mapped parameters fall outside model bounds for participant ", as.character(rows$subjects[1L]))
  if (return_trialwise_parameters) trialwise <- pars
  use <- attr(rows, "likelihood_trials")
  if (grepl("MRI", model$type)) {
    response <- setdiff(names(rows), c("subjects", "run", "time", "trials"))
    fixed <- if (!is.null(use) && model$c_name == "MRI_AR1") ifelse(use, NA_real_, rows[[response]])
    y <- if (is.null(fixed)) model$rfun(pars, rows$run) else model$rfun(pars, rows$run, fixed)
    outcome <- setNames(data.frame(y), response)
  } else {
    outcome <- model$rfun(rows, pars)
  }
  if (!is.null(use)) for (name in names(outcome)) outcome[[name]][!use] <- rows[[name]][!use]
  if (!is.null(outcomes)) return(outcome[outcomes])
  rows <- as.data.frame(as.list(rows))
  for (name in names(outcome)) rows[[name]] <- outcome[[name]]
  if (return_trialwise_parameters) attr(rows, "trialwise_parameters") <- trialwise
  rows
}

# BYOM selects complete joint draws. Compile the trial layout once per prediction
# or calibration study, including when the model has been read from disk.
.simulator_factory <- function(spec, history = "simulated", adaptive = history == "simulated",
                               measurements = "simulated", joint = FALSE) {
  force(spec)
  force(history)
  force(adaptive)
  force(measurements)
  function(refit = FALSE) {
    if (length(spec$components)) return(lapply(spec$components, function(m)
      .simulator_factory(m$emc, history, adaptive, measurements, joint = TRUE)(refit)))
    data <- spec$data
    model <- spec$design$model()
    shared <- nlevels(spec$units) > nlevels(data$subjects) && .trend_ordered(model$trend)
    feedback <- if (history == "simulated") spec$feedback
    # Excluded responses are given history in the likelihood used for refitting.
    use <- if (refit && !all(spec$likelihood_trials)) spec$likelihood_trials
    prepared <- .prepare_simulation(spec$design, model, data, levels(data$subjects),
                                    history = history, adaptive = adaptive, feedback = feedback,
                                    likelihood_trials = use, units = if (!shared) spec$units)
    outcomes <- if (!is.null(model$custom)) model$custom$outcomes else if (grepl("MRI", model$type)) {
      setdiff(names(data), c("subjects", "run", "time", "trials"))
    } else if (length(model$angles)) c("rt", names(model$angles))
    else if (is_choice_only_model_type(model)) "R" else names(data)[.response_column(names(data))]
    rules <- attr(prepared[[1L]], "rules")
    outcomes <- unique(c(outcomes, model$measurement$column, feedback$outputs, .rule_outputs(rules)))
    model$custom <- .custom_provider(model)
    sequence <- integer()
    if (shared) {
      # Units are numbered in order of first appearance within each participant.
      sequence <- as.integer(data$subjects[!duplicated(spec$units)]) - 1L
      units <- split(as.integer(spec$units), data$subjects)
      generators <- Map(function(rows, unit)
        .subject_simulator(rows, model, feedback, outcomes = outcomes, trial_unit = unit, measurements = measurements), prepared, units)
    } else generators <- lapply(prepared, .subject_simulator, model, feedback, outcomes = outcomes, measurements = measurements)
    generate <- function(f, candidates) {
      colnames(candidates) <- spec$coefficients
      generators[[f]](candidates)
    }
    counts <- tabulate(spec$units)
    if (joint) {
      index <- spec$local
      generators <- generators[index]
      counts <- tabulate(spec$index[data$subjects], length(index))
    }
    emc_simulator(generate, outcomes, counts, sequence, if (shared) lapply(units, order) else list())
  }
}
