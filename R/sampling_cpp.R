# The R boundary resolves fixed likelihood inputs once per fit.
native_models <- function(model) {
  if (is.function(model) || !is.null(model$c_name) || !is.null(model$log_likelihood)) model <- list(model)
  lapply(model, function(x) if (is.function(x)) x() else x)
}

# Share the parameter-to-likelihood mapping between blocks and likelihoods.
shared_likelihood_index <- function(pmwgs, models = native_models(pmwgs$model)) {
  shared <- attr(pmwgs$data, "shared_ll_idx")
  if (!is.null(shared)) return(shared)
  par_names <- pmwgs$par_names
  if (length(models) > 1L) match(sub("[|].*", "", par_names),
                               unique(sub("[|].*", "", par_names)))
  else rep(1L, length(par_names))
}

native_likelihood_inputs <- function(pmwgs) {
  models <- native_models(pmwgs$model)
  if (any(vapply(models, function(model) is.null(model$c_name), logical(1))))
    stop("Sampling requires a compiled likelihood")
  par_names <- pmwgs$par_names
  shared <- shared_likelihood_index(pmwgs, models)
  if (length(models) > 1L) par_names <- sub(".*[|]", "", par_names)
  # Parameter order is shared by all participants in a component.
  components <- lapply(seq_along(models), function(i) {
    model <- models[[i]]
    columns <- which(shared == i)
    if (identical(model$type, "CUSTOM")) {
      order <- match(names(model$p_types), par_names[columns])
      if (anyNA(order)) stop("Sampled parameters do not match the custom model")
      columns <- columns[order]
    }
    list(model = model, columns = columns, component = i, par_names = par_names[columns])
  })
  lapply(pmwgs$data, function(data) {
    dadms <- if (is.data.frame(data)) list(data) else data
    specs <- vector("list", length(dadms))
    for (i in seq_along(dadms)) {
      dadm <- dadms[[i]]
      if (!is.data.frame(dadm)) next
      spec <- components[[i]]
      designs <- attr(dadm, "designs")
      if (is.numeric(designs)) attr(dadm, "designs") <- attr(dadms[[designs]], "designs")
      spec$data <- dadm
      spec$constants <- attr(dadm, "constants")
      if (is.null(spec$constants)) spec$constants <- NA_real_
      spec$designs <- if (identical(spec$model$type, "CUSTOM")) list() else get_designs_expanded(dadm, spec$model)
      specs[[i]] <- spec
    }
    Filter(Negate(is.null), specs)
  })
}

prepare_native_stage <- function(pmwgs, stage, iter, particles, tune, on_singular) {
  if (pmwgs$type == "SEM") pmwgs <- normalise_SEM_prior(pmwgs)
  tune$components <- attr(pmwgs$data, "components")
  tune$shared_ll_idx <- shared_likelihood_index(pmwgs)
  kernel <- if (is.null(tune$kernel)) stage else tune$kernel
  if (kernel == "burn") kernel <- "adapt"
  tune$history_proposals <- isTRUE(pmwgs$history_proposals) && kernel %in% c("adapt", "sample")
  tune <- check_tune_settings(tune, pmwgs$n_pars, kernel, particles)
  tune$kernel <- kernel
  tune$frozen <- stage == "sample"
  tune$exact <- kernel %in% c("adapt", "sample")
  tune$lik_prec <- pmwgs$lik_prec
  tune$min_local <- if (tune$exact && kernel == "sample" && pmwgs$type != "single") .25 else 0
  tune$do_scale <- pmwgs$type != "single" && kernel %in% scale_move_stages()
  pm_settings <- attr(pmwgs$samples, "pm_settings")
  if (is.null(pm_settings)) {
    pm_settings <- replicate(pmwgs$n_subjects,
      vector("list", length(unique(tune$components))), simplify = FALSE)
  }
  pm_settings <- lapply(pm_settings, check_sampling_settings, stage = kernel,
                        n_pars = pmwgs$n_pars, particles = particles,
                        history_proposals = tune$history_proposals)
  scale_settings <- attr(pmwgs$samples, "scale_move")
  if (tune$do_scale) scale_settings <- scale_move_init(scale_settings, pmwgs$par_names)
  list(sampler = extend_sampler(pmwgs, iter, stage), tune = tune,
       pm_settings = pm_settings, scale_settings = scale_settings,
       on_singular = resolve_on_singular(on_singular))
}

sampler_contexts <- function(emc, n_cores) {
  native_sampler_contexts(native_likelihood_inputs(emc[[1]]), length(emc), n_cores)
}

run_native_chains <- function(emc, stage, iter, particle_factor = 50,
                              search_width = 1, n_cores = 1,
                              cores_for_chains = length(emc), on_singular = NULL,
                              kernel = NULL, verbose = FALSE, verboseProgress = FALSE,
                              context = sampler_contexts(emc, n_cores)) {
  emc <- lapply(emc, function(x) if (x$type == "SEM") normalise_SEM_prior(x) else x)
  if (any(!vapply(emc, function(x) x$init, logical(1))))
    emc <- native_init_chains(emc, context, NULL, NULL, 1000L, FALSE)
  if (!iter) return(emc)
  args <- lapply(emc, function(x) prepare_native_stage(x, stage, iter,
    round(particle_factor * sqrt(x$n_pars)),
    list(search_width = search_width, kernel = kernel), on_singular))
  native_run_chains(args, context, stage, iter, cores_for_chains, verboseProgress)
}
