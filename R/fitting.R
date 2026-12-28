#' Prepare a cognitive model for BYOM estimation
#'
#' Use [prior_template()] and [prior()] on the returned model, then [fit()].
#' DDM and AccumulatR models with standard designs and links supply likelihood
#' gradients to BYOM. Trends and custom mappings use the value-only sampler.
#' Combine prepared components with [joint_model()] to estimate correlations
#' between participant coefficients across components.
#' Specify random effects in [design()] using [BYOM::mixed()] or bar terms.
#' Crossed models group trials by the combinations actually observed.
#' In a crossed fit, each learner uses the participant's full trial history.
#' Its coefficients must be shared across the participant's items. For example,
#' the learning rate can vary by participant while drift and the weight on the
#' learned value vary by item. Prediction, recovery and SBC follow the same
#' trial order across items. Adaptive rules, lags, native feedback callbacks
#' and ordered likelihoods require one likelihood group per participant.
#'
#' For sequential models, [BYOM::assess()] keeps each participant's history
#' together across items. Use `holdout = ~ subjects` for new participants.
#' Add `method = "lfo"` to predict later trials of the same participants.
#' @param data Trial data containing `subjects`.
#' @param design An EMC2 design.
#' @param prior Optional list with a Gaussian `mean` and `covariance` matrix
#'   on the coefficient scale. The defaults are zero and the identity matrix.
#'   For a hierarchical model, `df` and `scale` set the Huang-Wand prior
#'   (defaults 2 and 0.3). Supply full vectors in coefficient order or by name.
#' @param covariance_blocks Optional partition into independent covariance matrices.
#'   With `mixed()`, name the partition by grouping factor, for example
#'   `list(subjects = list(c("v", "v_SB"), "a"))`.
#' @param covariance BYOM random-effect covariance prior, e.g. [lkj()].
#' @param feedback Optional [register_feedback()] rule for predictive simulation.
#' @return A BYOM model with its cognitive design and trial data.
#' @param likelihood_trials A one-sided formula such as `~ !practice` or a
#'   logical vector in input order. By default all trials contribute to the
#'   likelihood. Learning, feedback and adaptive rules use the full sequence.
#'   Model comparison scores only the selected trials. The selection is fixed
#'   when the model is built. Use a design variable such as a practice flag.
#'   `predict()` simulates every trial. [recovery()] and [sbc()] keep the
#'   recorded responses on excluded trials as given history and simulate
#'   the selected responses before refitting the same trials. With [BYOM::GaussianNoise()],
#'   trial selection applies to the joint likelihood of recording and response.
#'   With [BYOM::hmm()], a skipped trial advances the state without
#'   contributing a response or recording likelihood.
#' @param compress Compress duplicate likelihood rows. The full trial
#'   order is retained for HMMs and sequential trends.
#' @param rt_resolution RT bin width in seconds. The default `1/60` rounds
#'   `rt` down before building the design, even with `compress = FALSE`.
#'   The model stores these rounded times. Use `NULL` to keep exact RTs.
#'   Simulation-based calibration and recovery refit the original simulated
#'   trial times without rounding or compression.
#' @param min_ll Numerical log-likelihood floor per observation. LNR, LBA and RDM also apply it to each competing accumulator contribution.
#' @export
make_emc <- function(data, design, prior = list(),
                     covariance_blocks = NULL, covariance = NULL,
                     compress = TRUE, feedback = NULL,
                     rt_resolution = 1/60, min_ll = log(1e-10),
                     likelihood_trials = NULL) {
  if (!inherits(design, "emc.design") || !is.data.frame(data))
    stop("Supply one emc.design and its trial data frame.")
  model <- design$model()
  if (is.null(model$c_name)) stop("Use custom_model() to register a native model.")
  if (!is.null(model$ss_info) && (is.null(data$SSD) || anyNA(data$SSD) || any(data$SSD < 0)))
    stop("Supply a nonnegative SSD in seconds on signal trials and Inf on go trials.")
  data$subjects <- droplevels(factor(data$subjects))
  data <- .align_responses(data, design, model)
  if (!is.null(model$measurement)) BYOM::check_measurement(model$measurement, data)
  data <- add_trials(data)
  index <- order(data$subjects)
  if (is.logical(likelihood_trials) && is.null(dim(likelihood_trials)) && length(likelihood_trials) == nrow(data))
    likelihood_trials <- likelihood_trials[index]
  data <- data[index, , drop = FALSE]
  if (any(vapply(c("LC", "UC", "LT", "UT"), function(k) !is.null(attr(data, k, exact = TRUE)), TRUE)))
    stop("Supply observation bounds as trial columns.")
  if (!is.null(feedback)) {
    design$rules <- .trial_rules(design$trial_functions, feedback, model)
    .check_feedback(design, feedback)
  }
  if (!is.null(rt_resolution) && !is.null(data[["rt"]])) {
    if (!is.numeric(rt_resolution) || length(rt_resolution) != 1L || !is.finite(rt_resolution) || rt_resolution <= 0)
      stop("Supply a positive RT bin width in seconds or NULL.")
    finite <- is.finite(data$rt)
    bins <- data$rt[finite] / rt_resolution
    # Keep exact bin boundaries stable when reusing get_data().
    data$rt[finite] <- floor(bins + 16 * .Machine$double.eps * abs(bins)) * rt_resolution
  }
  data <- .recorded_rules(.trial_data(data, design), design$rules)
  reporting <- .reporting_rows(data, design, model)
  layout <- attr(reporting, "mixed")
  units <- if (length(layout)) BYOM::likelihood_groups(design$formulas, data, "subjects") else data$subjects
  crossed <- nlevels(units) > nlevels(data$subjects)
  if (crossed && (!is.null(model$hmm) || length(design$rules$states) || length(design$rules$lags) ||
                  !is.null(feedback) || isTRUE(model$custom$ordered) || model$c_name == "MRI_AR1"))
    stop("An ordered likelihood cannot be split across grouping levels within a participant.")
  rows <- .prepare_trials(data, reporting, model, likelihood_trials, compress, units)
  if (!is.null(model$hmm)) reporting <- .state_reporting(data, design, model)
  designs <- get_designs_expanded(reporting)
  attr(designs, "mixed") <- layout
  attr(designs, "multipliers") <- attr(reporting, "multipliers")
  scored <- rows$observations
  if (model$c_name == "DDM" &&
      any(scored$rt < scored$LT, scored$rt > scored$UT, scored$rt < scored$LC, scored$rt > scored$UC, na.rm = TRUE))
    stop("DDM times must lie within the truncation and censoring bounds at the chosen RT resolution.")
  coefficients <- unique(unlist(lapply(designs, colnames), use.names = FALSE))
  coefficients <- setdiff(coefficients, names(design$constants))
  parameters <- names(designs)
  links <- model$transform$func[parameters]
  links[links == "pnorm"] <- "probit"
  offset <- stats::setNames(rep(0, length(parameters)), parameters)
  multiplier <- stats::setNames(rep(1, length(parameters)), parameters)
  linked <- links != "identity"
  offset[linked] <- model$transform$lower[parameters[linked]]
  bounded <- links == "probit"
  multiplier[bounded] <- model$transform$upper[parameters[bounded]] - offset[bounded]
  random <- if (length(layout)) length(layout$blocks) > 0L else nlevels(data$subjects) > 1L
  if (is.null(prior$covariance))
    prior$covariance <- diag(if (length(layout)) length(intersect(coefficients, layout$fixed)) else length(coefficients))
  if (random && is.null(covariance) && is.null(prior$scale)) prior$scale <- .3
  spec <- list2env(list(design = design, data = data, coefficients = coefficients,
                       compress = compress, resolution = rt_resolution, likelihood_trials = rows$trials,
                       min_ll = min_ll, feedback = feedback, units = units), parent = emptyenv())
  if (crossed) spec$restore_order <- order(order(units))
  identity_data <- lapply(rows$prepared, function(d) {
    attr(d, "AccumulatR_bridge") <- NULL
    d
  })
  if (!is.null(rows$history)) attr(identity_data, "history") <- rows$history$data
  if (!all(rows$trials)) attr(identity_data, "likelihood_trials") <- rows$trials
  target_id <- digest::digest(list(identity_data, designs, design$constants,
    model[c("c_name", "spec", "bound", "transform", "pre_transform", "trend",
            if (!is.null(model$custom)) "custom", if (!is.null(model$measurement)) "measurement", if (!is.null(model$hmm)) "hmm")], min_ll), algo = "sha256")
  formulas <- design$formulas
  metadata <- reporting
  if (grepl("MRI", model$type)) {
    formulas <- NULL
    metadata <- reporting[intersect(c("subjects", "run", "time"), names(reporting))]
  } else if (length(model$cuts)) {
    terms <- strsplit(attr(terms(formulas$regressions$cut), "term.labels"), ":", fixed = TRUE)
    predictors <- unique(vapply(terms, function(term)
      paste(setdiff(term, c("lR", "lM")), collapse = ":"), ""))
    formulas$regressions$cut <- NULL
    formulas$predictors$cut <- NULL
    formulas$predictors[model$cuts] <- list(setdiff(unlist(terms), c("lR", "lM")))
    for (name in model$cuts)
      formulas$regressions[[name]] <- stats::reformulate(c("1", predictors[nzchar(predictors)]), response = name)
    formulas$outputs <- parameters
  }
  result <- BYOM::coefficient_model(designs, metadata, formulas = formulas,
    group = if (length(layout)) rep(attr(reporting, "report_units") %||% units, each = rows$block) else if (random) "subjects",
    prior = prior, covariance = covariance, covariance_blocks = covariance_blocks,
    constants = design$constants, links = links, offset = offset, multiplier = multiplier,
    post_transform = model$transform$post_transform,
    target_id = target_id, observation_count = lengths(rows$counts),
    likelihood = .emc_likelihood(spec, rows), simulator = .simulator_factory(spec),
    mapping = .emc_mapping_factory(reporting, model, design$constants, coefficients, units, rows$history))
  result$emc <- spec
  class(result) <- c("emc_model", class(result))
  result
}

.reporting_rows <- function(data, design, model) {
  if (grepl("MRI", model$type)) return(.mri_reporting_rows(data, design, model))
  design_model(data, design)
}

# Posterior parameters are reported conditional on each state.
.state_reporting <- function(data, design, model) {
  k <- length(model$hmm$states)
  index <- rep(seq_len(nrow(data)), each = k)
  grid <- data[index,,drop = FALSE]
  grid$state <- factor(rep_len(model$hmm$states, length(index)), levels = model$hmm$states)
  rows <- design_model(grid, design, state_grid = TRUE)
  attr(rows, "report_units") <- grid$subjects
  rows
}

.prepare_trials <- function(data, reporting, model, likelihood_trials, compress, units) {
  block <- .rows_per_trial(reporting)
  attr(reporting, "units") <- rep(units, each = block)
  expand <- NULL
  if (compress && is.null(model$hmm) && !.trend_ordered(model$trend) && !isTRUE(model$custom$ordered) && !grepl("MRI", model$type)) {
    reporting <- .compress_trials(reporting, model, block)
    expand <- attr(reporting, "expand")
  }
  plan <- BYOM::likelihood_rows(data, likelihood_trials, units, expand, block)
  plan$block <- block
  plan$prepared <- dm_list(reporting, selection = plan)
  if (nlevels(units) > nlevels(data$subjects) && .trend_ordered(model$trend))
    plan$history <- .participant_history(reporting, data, model)
  plan
}

.participant_history <- function(reporting, data, model) {
  # Only coefficients shared across a participant's units can enter a learner.
  varying <- lapply(attr(reporting, "mixed")$blocks, function(b) {
    keys <- union("subjects", strsplit(b$group, ":", fixed = TRUE)[[1L]])
    if (anyDuplicated(data$subjects[!duplicated(data[keys])])) b$columns
  })
  group <- attr(reporting, "units")
  attr(reporting, "units") <- NULL
  full <- dm_list(reporting)
  columns <- union(.trend_columns(model$trend, reporting), model$measurement$columns)
  list(data = lapply(full, function(d) d[columns]),
       designs = lapply(full, get_designs_expanded),
       varying = unlist(varying, use.names = FALSE),
       subject = as.integer(reporting$subjects[!duplicated(group)]),
       rows = split(sequence(vapply(full, nrow, 0L)) - 1L, group))
}

.compress_trials <- function(data, model, block) {
  columns <- unique(c(names(data)[.response_column(names(data), model)],
                      .trend_columns(model$trend, data), model$compression_columns, model$measurement$columns))
  designs <- attr(data, "designs")
  keys <- c(list(attr(data, "units")), as.list(data[intersect(columns, names(data))]), lapply(designs, attr, "expand"))
  names(keys) <- seq_along(keys)
  row <- vctrs::vec_group_id(list2DF(keys))
  trial <- if (block == 1L) row else vctrs::vec_group_id(matrix(row, ncol = block, byrow = TRUE))
  keep <- rep(!duplicated(trial), each = block)
  out <- data[keep, , drop = FALSE]
  attr(out, "units") <- attr(data, "units")[keep]
  attr(out, "expand") <- as.integer(trial)
  attr(out, "designs") <- lapply(designs, function(x) {
    attr(x, "expand") <- attr(x, "expand")[keep]
    x
  })
  out
}

# A new response can change both the compression groups and the trend inputs.
.rebuild_likelihood <- function(spec) {
  force(spec)
  function(simulated = NULL, mapped = FALSE) {
    data <- spec$data
    if (!is.null(simulated)) data <- .replace_outcomes(data, simulated, spec$restore_order)
    model <- spec$design$model()
    rows <- .reporting_rows(data, spec$design, model)
    plan <- .prepare_trials(data, rows, model, spec$likelihood_trials,
                            is.null(simulated) && spec$compress, spec$units)
    if (!is.null(spec$component)) plan$prepared <- plan$prepared[spec$local]
    provider <- .emc_likelihood(spec, plan)
    if (!is.null(spec$component)) provider <- .component_likelihood(provider, spec)
    if (mapped && !is.null(model$hmm)) rows <- .state_reporting(data, spec$design, model)
    if (mapped)
      provider$mapping <- .emc_mapping_factory(rows, model, spec$design$constants,
        spec$coefficients, spec$units, plan$history, dynamic = isTRUE(spec$design$rules$ordered))
    provider
  }
}

# Native pointers live only in the compiled plans. Rebuild them after loading a fit.
.share_kernels <- function(specifications, history, coefficients) {
  varying <- which(coefficients %in% history$varying) - 1L
  template <- Filter(Negate(is.null), specifications)[[1L]]
  template$output_rows <- NULL
  shared <- lapply(names(history$data), function(id) {
    template$designs <- history$designs[[id]]
    emc_shared_kernels(history$data[[id]], template, coefficients, varying)
  })
  for (i in seq_along(specifications)) if (!is.null(specifications[[i]])) {
    specifications[[i]]$trend$shared <- shared[[history$subject[i]]]
    specifications[[i]]$trend$rows <- history$rows[[i]]
  }
  specifications
}

.emc_likelihood <- function(spec, rows) {
  model <- spec$design$model()
  custom <- .custom_provider(model)
  trend <- .prepare_trend(model$trend, rows$block,
    trial_boundaries = .feedback_mode(model, spec$feedback) || length(spec$design$rules$after) > 0L)
  specifications <- lapply(rows$prepared, function(d) {
    if (is.null(d)) return(NULL)
    context <- attr(d, "AccumulatR_bridge")
    if (!is.null(context)) {
      context$native <- model$native_context()
      context$independent_race <- identical(model$type, "RACE")
    }
    list(designs = get_designs_expanded(d), constants = spec$design$constants,
         history = attr(d, "history"), output_rows = attr(d, "output_rows"),
         c_name = model$c_name, bound = model$bound, transform = model$transform,
         pre_transform = model$pre_transform, trend = trend, p_types = names(model$p_types),
         hmm = model$hmm, sequence = attr(d, "sequence"),
         measurement = model$measurement, block = rows$block, multipliers = attr(d, "multipliers"),
         custom = custom, accumulatr_context = context)
  })
  if (!is.null(rows$history))
    specifications <- .share_kernels(specifications, rows$history, spec$coefficients)
  observations <- rows$observations
  responses <- names(observations)[.response_column(names(observations), model)]
  for (name in c(responses, model$measurement$column)) {
    response <- observations[[name]]
    observations[[paste0(".response_", name)]] <- if (is.factor(response)) as.character(response) else response
  }
  if (grepl("MRI", model$type))
    observations$.response <- observations[[setdiff(names(spec$data), c("subjects", "run", "time", "trials"))]]
  if (.trend_ordered(model$trend) || isTRUE(spec$design$rules$ordered) ||
      isTRUE(model$custom$ordered) || identical(model$c_name, "MRI_AR1"))
    attr(observations, "sequence") <- observations$subjects
  else if (!is.null(model$hmm))
    attr(observations, "sequence") <- BYOM::hmm_sequence(model$hmm, spec$data, spec$data$subjects)[rows$trials]
  pointer <- emc_likelihood(rows$prepared, specifications, spec$coefficients, spec$min_ll)
  BYOM::native_likelihood(pointer, observations, .rebuild_likelihood(spec))
}

# Restore the native context only after deserialization.
.restore_emc <- function(x) {
  for (i in seq_along(x$likelihoods)) {
    provider <- x$likelihoods[[i]]
    if (!emc_likelihood_valid(provider$pointer)) x$likelihoods[[i]] <- provider$rebuild()
  }
  x
}

#' Fit a cognitive model
#'
#' @param x A model from [make_emc()] or [joint_model()].
#' @param iterations Minimum number of retained draws per chain.
#' @param ... Options for [BYOM::sample_mcmc()], including `chains`, `cores`,
#'   `warmup`, `adapt`, `rhat`, `ess`, `max_iterations` and `checkpoint`.
#' @return A BYOM fit retaining the EMC2 design and observed trials.
#' @export
fit <- function(x, iterations = 2000L, ...) {
  result <- BYOM::sample_mcmc(.restore_emc(x), iterations = iterations, ...)
  result$emc <- x$emc
  class(result) <- c(if (inherits(x, "emc_joint")) "emc_joint", "emc", class(result))
  result
}

# The closure retains serializable declarations. Each extraction prepares native
# plans once; all draws then use BYOM's C++ executor and existing summary weights.
.emc_mapping_factory <- function(reporting, model, constants, coefficients, units, history, dynamic = FALSE) {
  force(history)
  pretransformed <- any(model$pre_transform$func[coefficients] != "identity", na.rm = TRUE)
  measurement <- model$measurement
  if (!dynamic && !pretransformed && is.null(model$trend) && is.null(measurement)) return(NULL)
  block <- .rows_per_trial(reporting)
  attr(reporting, "units") <- rep(attr(reporting, "report_units") %||% units, each = block)
  if (!is.null(model$hmm))
    attr(reporting, "units") <- interaction(attr(reporting, "units"), reporting$state, drop = TRUE)
  data <- dm_list(reporting)
  rows <- split(seq_len(nrow(reporting)), attr(reporting, "units"))[names(data)]
  specifications <- lapply(data, function(d) list(
    designs = get_designs_expanded(d), multipliers = attr(d, "multipliers"),
    measurement = measurement, block = block, constants = constants,
    p_types = names(attr(d, "designs")), bound = model$bound,
    transform = model$transform, pre_transform = model$pre_transform))
  if (!is.null(model$hmm))
    attr(rows, "groups") <- as.integer(reporting$subjects[vapply(rows, `[`, 0L, 1L)])
  force(coefficients)
  trend <- model$trend
  data <- lapply(data, `[`, union(.trend_columns(trend, reporting), measurement$columns))
  rm(reporting, model, constants)
  function(population = FALSE) {
    if (population) {
      if (pretransformed)
        stop("Mapped population moments with nonidentity coefficient pre_transform are not implemented; use scale = 'coefficient' or selection = 'combined'.")
      return(NULL)
    }
    prepared <- .prepare_trend(trend, block)
    for (i in seq_along(specifications)) specifications[[i]]$trend <- prepared
    if (!is.null(history)) specifications <- .share_kernels(specifications, history, coefficients)
    emc_mapping(data, specifications, coefficients, rows)
  }
}
