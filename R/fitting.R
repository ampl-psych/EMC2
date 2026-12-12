#' Prepare a cognitive model for BYOM estimation
#'
#' EMC2 prepares model-specific observations and likelihoods; BYOM constructs the
#' hierarchy and retains observation designs for prior and posterior reporting.
#' @param data Trial data containing `subjects`.
#' @param design An EMC2 design.
#' @param prior Gaussian/Huang--Wand prior returned by `prior()`.
#' @param group_design Optional population regressions from `group_design()`.
#' @param covariance_blocks Optional named list specifying independent population covariance blocks.
#' @param chains Number of MCMC chains.
#' @param compress Compress duplicate likelihood rows.
#' @param rt_resolution RT bin width in seconds, applied before duplicate
#'   compression even when `compress = FALSE`. The default `1/60` rounds RTs
#'   down and approximates the likelihood; `NULL` keeps recorded precision.
#' @param min_ll Numerical log-likelihood floor per observation. LNR, LBA and RDM also apply it to each competing accumulator contribution.
#' @export
make_emc <- function(data, design, prior = NULL, group_design = NULL,
                     covariance_blocks = NULL, chains = 4L, compress = TRUE,
                     rt_resolution = 1/60, min_ll = log(1e-10)) {
  if (!inherits(design, "emc.design") || !is.data.frame(data))
    stop("Supply one emc.design and its trial data frame.")
  model <- design$model()
  if (is.null(model$c_name)) stop("Use a native BYOM likelihood provider for a custom model.")
  data$subjects <- droplevels(factor(data$subjects))
  data <- add_trials(data)
  data <- data[order(data$subjects), , drop = FALSE]
  # Keep original precision for reporting; likelihood compression is independent.
  reporting <- design_model(data, design, compress = FALSE, verbose = FALSE,
                            rt_resolution = NULL)
  if (model$c_name %in% c("MRI", "MRI_AR1"))
    reporting <- .mri_reporting_rows(reporting, design, model)
  designs <- BYOM::parameter_designs(get_designs_expanded(reporting),
                                      outputs = names(model$p_types))
  attr(reporting, "designs") <- lapply(designs, compress_design)
  likelihood_data <- .likelihood_rows(reporting, design, model, compress, rt_resolution)
  prepared <- dm_list(likelihood_data)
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
  metadata <- unique(c("subjects", names(design$Ffactors), design$Fcovariates,
                       unlist(lapply(design$Flist, function(f) all.vars(f[[3L]])))))
  # Accumulator identity distinguishes separately mapped race parameters.
  metadata <- intersect(unique(c(metadata, "lR", names(attr(group_design, "data")))), names(reporting))
  if (model$c_name %in% c("MRI", "MRI_AR1"))
    metadata <- unique(c(metadata, intersect(c("run", "time"), names(reporting))))
  if (is.null(prior)) prior <- EMC2::prior(design, group_design = group_design)
  identity_data <- lapply(prepared, function(d) {
    attr(d, "AccumulatR_bridge") <- NULL
    d
  })
  target_id <- digest::digest(list(identity_data, designs, design$constants,
    model[c("c_name", "spec", "bound", "transform", "pre_transform", "trend")], min_ll), algo = "sha256")
  byom <- BYOM::coefficient_model(designs, reporting[, metadata, drop = FALSE],
    group = "subjects", mean_designs = group_design, prior = prior, covariance_blocks = covariance_blocks,
    constants = design$constants, links = links, offset = offset, multiplier = multiplier,
    target_id = target_id,
    observation_count = vapply(prepared, .compact_trial_count, integer(1)),
    mapping = .emc_mapping_factory(reporting, model,
      design$constants, coefficients))
  out <- structure(list(model = byom, fit = NULL, design = design,
    data = data, prepared = prepared, prior = prior,
    group_design = group_design, parameter_columns = match(names(sampled_pars(design)), coefficients),
    settings = list(chains = chains, min_ll = min_ll)), class = "emc")
  out$model$likelihoods <- list(.emc_likelihood(out))
  out
}

# Reuse the compiled designs and row expansion; only RT values and duplicate
# likelihood rows differ from the observation rows retained for reporting.
.likelihood_rows <- function(reporting, design, model, compress, rt_resolution) {
  if (model$c_name %in% c("MRI", "MRI_AR1")) return(reporting)
  data <- reporting
  if (!is.null(rt_resolution) && !is.null(data$rt))
    data$rt <- floor(data$rt / rt_resolution) * rt_resolution
  if (!compress || .trend_ordered(model$trend)) return(data)
  columns <- unique(c(names(design$Ffunctions), intersect(.trend_columns(model$trend), names(data)),
                       names(data)[startsWith(names(data), ".trend_coding_")],
                       intersect(model$compression_columns, names(data))))
  out <- compress_dadm(data, designs = attr(data, "designs"),
                       Fcov = design$Fcovariates, Ffun = columns)
  if (!is.null(out$lR)) {
    attr(out, "expand") <- attr(out, "expand_winner")
    attr(out, "expand_winner") <- NULL
  }
  out
}

# Rebuild native contexts after serialization; setup is outside MCMC evaluation.
.emc_likelihood <- function(x, assessment = FALSE) {
  model <- x$design$model()
  specifications <- lapply(x$prepared, function(data) {
    context <- NULL
    if (identical(model$c_name, "AccumulatR")) {
      context <- attr(data, "AccumulatR_bridge")
      context$native <- model$native_context()
      context$independent_race <- identical(model$type, "RACE")
    }
    list(designs = get_designs_expanded(data), constants = x$design$constants,
         c_name = model$c_name, bound = model$bound, transform = model$transform,
         pre_transform = model$pre_transform, trend = .prepare_trend(model$trend), p_types = names(model$p_types),
         accumulatr_context = context)
  })
  subject_rows <- split(seq_len(nrow(x$data)), x$data$subjects)
  observations <- do.call(rbind, lapply(seq_along(x$prepared), function(f) {
    d <- x$prepared[[f]]
    rows <- subject_rows[[names(x$prepared)[f]]]
    out <- x$data[rows, , drop = FALSE]
    expansion <- attr(d, "expand")
    if (is.null(expansion)) expansion <- seq_len(nrow(out))
    if (length(expansion) != nrow(out)) stop("Trial identities do not match likelihood expansion")
    out$.factor <- f
    out$.observation <- expansion
    out$.id <- rows
    for (name in intersect(c("R", "R2", "R3", "rt"), names(out)))
      out[[paste0(".response_", name)]] <- if (is.factor(out[[name]])) as.character(out[[name]]) else out[[name]]
    if ("rt" %in% names(d)) {
      stride <- if ("lR" %in% names(d)) length(unique(d$lR)) else 1L
      out$.response_rt <- d$rt[(expansion - 1L) * stride + 1L]
    }
    if (model$c_name %in% c("MRI", "MRI_AR1")) {
      response <- setdiff(names(out), c("subjects", "run", "time", "trials", ".factor", ".observation", ".id"))[1L]
      out$.response <- out[[response]]
    }
    out
  }))
  rownames(observations) <- NULL
  attr(observations, "ordered") <- .trend_ordered(model$trend) || identical(model$c_name, "MRI_AR1")
  BYOM::native_likelihood(emc_likelihood(x$prepared, specifications,
    x$model$graph$response_names, x$settings$min_ll, assessment), observations)
}

#' Estimate a prepared cognitive model
#' @export
fit <- function(x, ...) UseMethod("fit")

#' @rdname fit
#' @param x An object from `make_emc()`.
#' @param iterations Retained iterations per chain.
#' @param warmup Warm-up iterations per chain.
#' @param seed Random seed.
#' @param checkpoint Optional native checkpoint path.
#' @param resume Resume that checkpoint; iterations is the total retained horizon.
#' @param ... Additional arguments to `BYOM::sample_mcmc()`.
#' @export
fit.emc <- function(x, iterations = 2000L, warmup = 1000L, seed = 20260812,
                    checkpoint = NULL, resume = FALSE, ...) {
  if (!emc_likelihood_valid(x$model$likelihoods[[1L]]$pointer))
    x$model$likelihoods <- list(.emc_likelihood(x))
  x$fit <- BYOM::sample_mcmc(x$model, iterations = iterations, chains = x$settings$chains,
    warmup = warmup, seed = seed, checkpoint = checkpoint, resume = resume, ...)
  x
}

.compact_trial_count <- function(data) {
  bridge <- attr(data, "AccumulatR_bridge")
  if (!is.null(bridge)) return(length(bridge$trial_counts))
  if (!is.null(data$lR)) return(as.integer(nrow(data) / length(unique(data$lR))))
  nrow(data)
}

# The closure retains serializable declarations. Each extraction prepares native
# plans once; all draws then use BYOM's C++ executor and existing summary weights.
.emc_mapping_factory <- function(reporting, model, constants, coefficients) {
  pretransformed <- any(model$pre_transform$func[coefficients] != "identity", na.rm = TRUE)
  if (!pretransformed && is.null(model$trend)) return(NULL)
  data <- dm_list(reporting)
  rows <- split(seq_len(nrow(reporting)), reporting$subjects)[names(data)]
  specifications <- lapply(data, function(d) list(
    designs = BYOM::parameter_designs(get_designs_expanded(d), outputs = names(model$p_types)),
    constants = constants, p_types = names(model$p_types), bound = model$bound,
    transform = model$transform, pre_transform = model$pre_transform))
  force(coefficients)
  trend <- model$trend
  rm(reporting, model, constants)
  function(population = FALSE) {
    if (population) {
      if (pretransformed)
        stop("Mapped population moments with nonidentity coefficient pre_transform are not implemented; use scale = 'coefficient' or selection = 'individual'.")
      return(NULL)
    }
    for (i in seq_along(specifications)) specifications[[i]]$trend <- .prepare_trend(trend)
    emc_mapping(data, specifications, coefficients, rows)
  }
}
