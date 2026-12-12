#' Simulate data from a cognitive model
#'
#' Uses the observation design in data, or a balanced grid with n_trials per
#' cell. Coefficient mapping and links are evaluated by BYOM; the cognitive
#' model supplies the random generator.
#' @param parameters Named coefficient vector, matrix with participant row names,
#'   or a fitted EMC2 object whose posterior medians are used.
#' @param design An emc.design object.
#' @param n_trials Trials per design cell when data is absent.
#' @param data Optional observation data to reproduce.
#' @param expand Number of repetitions of supplied observation rows.
#' @param functions Named functions creating observation covariates.
#' @param covariates Covariate values for a balanced simulation grid.
#' @param return_trialwise_parameters Attach mapped observation parameters.
#' @param feedback Native post-trial feedback from register_feedback().
#' @return A data frame of simulated observations.
#' @export
make_data <- function(parameters, design = NULL, n_trials = NULL, data = NULL,
                      expand = 1L, functions = NULL, covariates = NULL,
                      return_trialwise_parameters = FALSE, feedback = NULL) {
  if (inherits(parameters, "emc")) {
    if (is.null(design)) design <- parameters$design
    if (is.null(data)) data <- parameters$data
    parameters <- .sampling_median(parameters)
  }
  if (!inherits(design, "emc.design")) stop("design must be an emc.design")
  model <- design$model()
  if (.feedback_mode(model, feedback)) .check_feedback(design, feedback)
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
  subjects <- .prepare_simulation(design, model, data, rownames(parameters),
                                  n_trials, expand, functions, covariates)
  simulated <- lapply(names(subjects), function(subject) {
    rows <- subjects[[subject]]
    .simulate_candidates(parameters[subject, , drop = FALSE], rows, model,
                         return_trialwise_parameters, feedback)[[1L]]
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

.simulate_candidates <- function(candidates, rows, model, keep_parameters, feedback = NULL) {
  if (!.feedback_mode(model, feedback)) {
    mapped <- mapped_parameters(candidates, rows, model)
    return(lapply(mapped, function(p) .simulate_subject(rows, p, model, keep_parameters)))
  }
  block <- max(1L, nlevels(rows$lR))
  if (block > 1L) for (k in model$trend$kernels) if (k$sequential) {
    boundary <- if (is.null(k$at)) rep(TRUE, nrow(rows)) else as.integer(rows[[k$at]]) == 1L
    if (any(boundary & (seq_len(nrow(rows)) - 1L) %% block != 0L))
      stop("Sequential race simulation needs kernel boundaries at trial starts; use at = 'lR'")
  }
  spec <- list(designs = BYOM::parameter_designs(get_designs_expanded(rows), outputs = names(model$p_types)),
    p_types = names(model$p_types), constants = attr(rows, "constants"), bound = model$bound,
    transform = model$transform, pre_transform = model$pre_transform, trend = .prepare_trend(model$trend))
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
  if (!all(coefficients %in% colnames(candidates))) stop("Simulation coefficients do not match the design")
  native <- simulate_parameters(candidates[, coefficients, drop = FALSE], rows, spec, model, feedback, block, keep_parameters)
  first <- seq.int(1L, nrow(rows), by = block)
  template <- as.data.frame(as.list(rows[first, !names(rows) %in% c("lR", "lM", "winner", "racer"), drop = FALSE]))
  lapply(native, function(x) {
    out <- template
    for (rank in seq_len(ncol(x$response))) {
      suffix <- if (rank == 1L) "" else as.character(rank)
      out[[paste0("R", suffix)]] <- factor(x$response[,rank], seq_along(attr(native, "responses")), attr(native, "responses"))
      out[[paste0("rt", suffix)]] <- x$rt[,rank]
    }
    for (name in colnames(x$feedback)) out[[name]] <- x$feedback[first,name]
    if (length(attr(native, "components")) > 1L)
      out$component <- factor(x$component, seq_along(attr(native, "components")), attr(native, "components"))
    if (is_choice_only_model_type(model) && all(is.na(out$rt))) out$rt <- NULL
    if (keep_parameters) {
      attr(out, "trialwise_parameters") <- x$parameters
      attr(out, "trialwise_feedback") <- x$feedback
    }
    out
  })
}

.prepare_simulation <- function(design, model, data, subjects, n_trials = NULL,
                                 expand = 1L, functions = NULL, covariates = NULL) {
  if (is.null(data)) {
    if (is.null(n_trials)) stop("Supply data or n_trials")
    design$Ffactors$subjects <- subjects
    grid_design <- design
    grid_design$Fcovariates <- setdiff(grid_design$Fcovariates, names(functions))
    grid_design$Ffunctions <- Filter(function(f) !uses_accumulator(f), grid_design$Ffunctions)
    data <- minimal_design(grid_design, covariates, drop_subjects = FALSE,
                           n_trials = n_trials, add_acc = FALSE, drop_R = FALSE)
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
  prepared <- if (is_mri) .mri_reporting_rows(data, design, model) else {
    expanded <- model_expand_rows(data, model, design$matchfun, simulate = TRUE,
                                  covariates = design$Fcovariates)
    design_model(expanded, design, add_acc = FALSE, compress = FALSE,
                 verbose = FALSE, rt_check = FALSE, rt_resolution = NULL)
  }
  dm_list(prepared, simulation = TRUE)
}

.simulate_subject <- function(rows, pars, model, return_trialwise_parameters) {
  if (any(!attr(pars, "ok")))
    stop("Mapped parameters fall outside model bounds for participant ", as.character(rows$subjects[1L]))
  if (return_trialwise_parameters) trialwise <- pars
  if (!is.null(model$Ttransform)) {
    pars <- model$Ttransform(pars, rows)
    attr(pars, "ok") <- rep(TRUE, nrow(pars))
  }
  if (grepl("MRI", model$type)) {
    response <- setdiff(names(rows), c("subjects", "run", "time", "trials"))
    outcome <- setNames(data.frame(model$rfun(pars)), response)
  } else {
    outcome <- model$rfun(rows, pars)
    if (identical(model$type, "RACE")) outcome <- outcome[c("R", "rt")]
    if (!is.null(rows$lR)) rows <- rows[rows$lR == levels(rows$lR)[1L], , drop = FALSE]
  }
  rows <- as.data.frame(as.list(rows[, !names(rows) %in% c("lR", "lM", "winner", "racer"), drop = FALSE]))
  for (name in names(outcome)) rows[[name]] <- outcome[[name]]
  if (is_choice_only_model_type(model) && all(is.na(rows$rt))) rows$rt <- NULL
  if (return_trialwise_parameters) attr(rows, "trialwise_parameters") <- trialwise
  rows
}
