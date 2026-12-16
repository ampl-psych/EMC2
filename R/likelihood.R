calc_ll_manager <- function(proposals, dadm, model, component = NULL, return_trialwise = FALSE) {
  if (!is.data.frame(dadm))
    return(calc_ll_joint(proposals, dadm, model, component, return_trialwise))

  model <- model()
  if (is.null(model$c_name)) stop("A compiled likelihood is required")
  if (identical(model$type, "CUSTOM")) {
    if (return_trialwise) require_model_capability(model, "pointwise", "Pointwise likelihood")
    pnames <- names(model$p_types)
    if (!identical(colnames(proposals), pnames)) proposals <- proposals[, pnames, drop = FALSE]
    return(calc_ll(proposals, dadm, numeric(), list(), "CUSTOM", list(), list(), list(),
                   names(model$p_types), log(1e-10), return_trialwise = return_trialwise,
                   custom = model$likelihood_pointer, pointwise = model$pointwise))
  }

  designs <- get_designs_expanded(dadm, model)
  constants <- attr(dadm, "constants")
  if (is.null(constants)) constants <- NA_real_

  if (getOption("emc.ll_backend", "multiprocess") == "multithreaded") {
    calc_ll_multithreaded(proposals, dadm, constants, designs, model$c_name,
                          model$bound, model$transform, model$pre_transform,
                          names(model$p_types), log(1e-10), model$trend,
                          return_trialwise, n_threads = getOption("emc.n_threads", 1))
  } else {
    calc_ll(proposals, dadm, constants, designs, model$c_name, model$bound,
            model$transform, model$pre_transform, names(model$p_types),
            log(1e-10), model$trend, return_trialwise)
  }
}

# Joint models prefix coefficients with the component name.
calc_ll_joint <- function(proposals, dadms, model_list, component = NULL, return_trialwise = FALSE) {
  prefix <- sub("[|].*", "", colnames(proposals))
  components <- unique(prefix)
  total <- 0
  trials <- list()
  for (i in seq_along(dadms)) {
    if (!is.null(component) && component != i) next
    dadm <- dadms[[i]]
    if (!is.data.frame(dadm)) next
    # Some fMRI components share the design matrices of an earlier component.
    ref <- attr(dadm, "designs")
    if (is.numeric(ref)) attr(dadm, "designs") <- attr(dadms[[ref]], "designs")
    name <- components[if (length(components) == 1L) 1L else i]
    pars <- proposals[, prefix == name, drop = FALSE]
    colnames(pars) <- sub(".*[|]", "", colnames(pars))
    ll <- calc_ll_manager(pars, dadm, model_list[[i]], return_trialwise = return_trialwise)
    if (return_trialwise) trials[[length(trials) + 1L]] <- ll else total <- total + ll
  }
  if (return_trialwise) do.call(rbind, trials) else total
}
