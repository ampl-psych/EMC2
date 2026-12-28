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
#' @param cores Number of workers for independent participant sequences.
#' @return A data frame of simulated observations.
#' @export
make_data <- function(parameters, design = NULL, n_trials = NULL, data = NULL,
                      expand = 1L, functions = NULL, covariates = NULL,
                      return_trialwise_parameters = FALSE, feedback = NULL,
                      history = c("simulated", "observed"), adaptive = history == "simulated",
                      measurements = c("simulated", "observed"), cores = 1L) {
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
  coefficients <- attr(subjects[[1L]], "sampled_p_names")
  inputs <- lapply(names(subjects), function(subject) {
    rows <- if (is.null(units)) subject else unique(units[[subject]])
    parameters[rows, coefficients, drop = FALSE]
  })
  if (!is.null(units) && expand > 1L) units <- lapply(units, rep, times = expand)
  native <- .simulation_plan(subjects, model, feedback, measurements, coefficients, units,
                             inputs = inputs, keep = return_trialwise_parameters, cores = cores)
  internal <- c("lR", "lM", "winner", "racer", if (!is.null(model$ss_info)) c("component", "onset"))
  template <- lapply(subjects, function(rows) {
    first <- seq.int(1L, nrow(rows), by = .rows_per_trial(rows))
    list2DF(lapply(rows[setdiff(names(rows), internal)], `[`, first))
  })
  out <- do.call(vctrs::vec_rbind, unname(template))
  y <- do.call(rbind, native)
  for (name in colnames(y)) out[[name]] <- y[, name]
  labels <- attr(native[[1L]], "responses")
  if (length(labels)) for (name in grep("^R[0-9]*$", colnames(y), value = TRUE))
    out[[name]] <- structure(as.integer(out[[name]]), levels = labels, class = "factor")
  components <- attr(native[[1L]], "components")
  if (length(components) && "component" %in% colnames(y))
    out$component <- structure(as.integer(out$component), levels = components, class = "factor")
  if (is_choice_only_model_type(model)) out$rt <- NULL
  attr(out, "p_vector") <- parameters
  if (return_trialwise_parameters) {
    attr(out, "trialwise_parameters") <- do.call(rbind, lapply(native, attr, "parameters"))
    if (!is.null(feedback))
      attr(out, "trialwise_feedback") <- do.call(rbind, lapply(native, attr, "feedback"))
  }
  out
}

.simulation_spec <- function(rows, model, feedback, measurements, unit, grouped) {
  rules <- attr(rows, "rules")
  dynamic <- !isTRUE(attr(rows, "observed")) && (length(rules) || .feedback_mode(model, feedback))
  measured <- measurements == "observed"
  if (!is.null(model$measurement)) BYOM::check_measurement(model$measurement, rows, measured)
  block <- .rows_per_trial(rows)
  spec <- list(designs = get_designs_expanded(rows), rules = rules %||% list(),
    trial_unit = if (length(unit)) match(unit, unique(unit)) - 1L,
    position = if (grouped && length(unit)) order(order(unit)) - 1L,
    dynamic = dynamic, block = block,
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
    spec$feedback <- feedback
  }
  spec
}

.simulation_plan <- function(subjects, model, feedback, measurements, coefficients, units = NULL,
                             counts = integer(), sequence = integer(), index = NULL, inputs = NULL,
                             keep = FALSE, cores = 1L) {
  direct <- !is.null(inputs)
  specs <- lapply(names(subjects), function(id)
    .simulation_spec(subjects[[id]], model, feedback, measurements, units[[id]], !direct))
  model$custom <- .custom_provider(model)
  if (!is.null(index)) {
    subjects <- subjects[index]
    specs <- specs[index]
  }
  emc_simulator(subjects, specs, model, coefficients, counts, sequence,
                inputs, keep, cores, if (direct) sample.int(.Machine$integer.max, 1L) else 0)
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
    units <- if (shared) split(as.integer(spec$units), data$subjects)
    sequence <- if (shared) as.integer(data$subjects[!duplicated(spec$units)]) - 1L else integer()
    counts <- if (joint) tabulate(spec$index[data$subjects], length(spec$local)) else tabulate(spec$units)
    .simulation_plan(prepared, model, feedback, measurements, spec$coefficients, units,
                     counts, sequence, if (joint) spec$local)
  }
}
