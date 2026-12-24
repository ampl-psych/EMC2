.race_model <- function(family, defaults, lower, exceptions, identity) {
  bounds <- list(minmax = rbind(unname(lower), Inf))
  dimnames(bounds$minmax) <- list(NULL, names(lower))
  bounds$exception <- exceptions
  links <- setNames(rep("exp", length(defaults)), names(defaults))
  links[identity] <- "identity"
  list(type = "RACE", c_name = "AccumulatR", family = family, p_types = defaults,
       transform = list(func = links), bound = bounds)
}

# Response levels and variable race sizes are known when the design is built.
.race_spec <- function(family, responses, sizes = NULL) {
  responses <- as.character(responses)
  if (!length(responses)) stop("Race models require response levels")
  ids <- paste0("acc", seq_along(responses))
  spec <- AccumulatR::race_spec()
  for (i in seq_along(ids)) {
    spec <- AccumulatR::add_accumulator(spec, ids[i], family)
    spec <- AccumulatR::add_outcome(spec, responses[i], ids[i])
  }
  if (length(sizes)) {
    sizes <- as.character(sizes)
    counts <- match(sizes, as.character(seq_along(ids)))
    if (anyNA(counts)) stop("RACE must give the number of active response options")
    for (i in seq_along(counts))
      spec <- AccumulatR::add_component(spec, sizes[i], ids[seq_len(counts[i])])
  }
  AccumulatR::finalize_model(spec)
}

.bind_race <- function(model, responses, sizes) {
  provider <- AccumulatR_model(.race_spec(model$family, responses, sizes))()
  provider[names(model)] <- model
  provider
}

.accumulatr_profile <- function(model, internal) {
  prep <- model$prep
  if (internal %in% names(prep$shared_triggers)) {
    return(c(default = -Inf, actual = 0, lower = 0, upper = 1,
             bound_min = 0, bound_max = 1, exception = 0, transform = "pnorm"))
  }

  weight_names <- vapply(
    prep$components$attrs,
    function(x) x$weight_param %||% NA_character_,
    character(1)
  )
  if (internal %in% weight_names) {
    weight <- 1 / length(prep$components$ids)
    return(c(default = qnorm(weight), actual = weight, lower = 0, upper = 1,
             bound_min = 0, bound_max = 1, exception = 0, transform = "pnorm"))
  }

  pieces <- strsplit(internal, ".", fixed = TRUE)[[1]]
  accumulator <- prep$accumulators[[pieces[[1]]]]
  parameter <- pieces[[2]]
  if (identical(parameter, "t0")) {
    return(c(default = -Inf, actual = 0, lower = 0, upper = Inf,
             bound_min = 0.05, bound_max = Inf, exception = 0, transform = "exp"))
  }

  positive <- parameter %in% c("s", "sigma", "tau", "shape", "rate", "B", "A", "sv") ||
    identical(tolower(accumulator$dist), "rdm") && identical(parameter, "v")
  if (positive) {
    return(c(default = 0, actual = 1, lower = 0, upper = Inf,
             bound_min = 0, bound_max = Inf,
             exception = if (parameter %in% c("A", "v")) 0 else NA,
             transform = "exp"))
  }
  c(default = 0, actual = 0, lower = -Inf, upper = Inf,
    bound_min = -Inf, bound_max = Inf, exception = NA, transform = "identity")
}

.accumulatr_bridge <- function(model) {
  lookup <- model$prep$parameter_lookup
  public <- unique(unname(lookup))
  profiles <- lapply(public, function(name) {
    mapped <- lapply(names(lookup)[lookup == name], function(internal) {
      .accumulatr_profile(model, internal)
    })
    keys <- vapply(mapped, paste, collapse = "\r", character(1))
    if (length(unique(keys)) != 1L) {
      stop("AccumulatR parameter '", name, "' combines incompatible parameter types")
    }
    mapped[[1]]
  })
  names(profiles) <- public

  field <- function(name, numeric = TRUE) {
    out <- vapply(profiles, `[[`, character(1), name)
    setNames(if (numeric) as.numeric(out) else out, public)
  }
  p_types <- field("default")
  names(p_types) <- public
  minmax <- rbind(field("bound_min"), field("bound_max"))
  colnames(minmax) <- public
  exception <- field("exception")
  names(exception) <- public
  exception <- exception[!is.na(exception)]

  list(
    p_types = p_types,
    transform = list(
      func = field("transform", FALSE),
      lower = field("lower"),
      upper = field("upper")
    ),
    bound = list(minmax = minmax, exception = exception),
    profiles = profiles
  )
}

.accumulatr_runtime_columns <- function(model) {
  prep <- model$prep
  slots <- vapply(names(prep$accumulators), function(id) {
    internals <- names(prep$parameter_lookup)
    sum(startsWith(internals, paste0(id, "."))) - 1L
  }, integer(1))
  weights <- vapply(
    prep$components$attrs,
    function(x) x$weight_param %||% NA_character_,
    character(1)
  )
  c("q", "t0", paste0("p", seq_len(max(slots))), unname(weights[!is.na(weights)]))
}

.accumulatr_runtime_recipe <- function(model, data, bridge) {
  prep <- model$prep
  lookup <- prep$parameter_lookup
  columns <- .accumulatr_runtime_columns(model)
  defaults <- matrix(0, nrow(data), length(columns), dimnames = list(NULL, columns))
  sources <- matrix(NA_character_, nrow(data), length(columns), dimnames = list(NULL, columns))

  shifted <- integer()
  for (id in names(prep$accumulators)) {
    rows <- which(data$racer == id)
    accumulator <- prep$accumulators[[id]]
    internals <- names(lookup)[startsWith(names(lookup), paste0(id, "."))]
    distribution <- setdiff(internals, paste0(id, ".t0"))
    for (slot in seq_along(distribution)) {
      internal <- distribution[[slot]]
      public <- lookup[[internal]]
      defaults[rows, paste0("p", slot)] <- as.numeric(bridge$profiles[[public]][["actual"]])
      sources[rows, paste0("p", slot)] <- public
    }
    t0 <- paste0(id, ".t0")
    if (t0 %in% names(lookup)) {
      public <- lookup[[t0]]
      defaults[rows, "t0"] <- as.numeric(bridge$profiles[[public]][["actual"]])
      if (public %in% names(bridge$lower)) {
        public <- bridge$lower[[public]]
        if (!is.na(public)) shifted <- c(shifted, rows)
      }
      sources[rows, "t0"] <- public
    }
    trigger <- accumulator$shared_trigger_id
    if (!is.null(trigger)) {
      public <- lookup[[trigger]]
      defaults[rows, "q"] <- as.numeric(bridge$profiles[[public]][["actual"]])
      sources[rows, "q"] <- public
    }
    if (!is.null(data$component) && length(accumulator$components)) {
      inactive <- !is.na(data$component[rows]) &
        !data$component[rows] %in% accumulator$components
      # q belongs to the shared trigger, even when its representative is inactive.
      sources[rows[inactive], setdiff(columns, "q")] <- NA_character_
    }
  }

  weights <- intersect(columns, names(lookup))
  for (weight in weights) {
    public <- lookup[[weight]]
    defaults[, weight] <- as.numeric(bridge$profiles[[public]][["actual"]])
    sources[, weight] <- public
  }
  list(defaults = defaults, source_names = sources, shifted = shifted - 1L)
}

.accumulatr_prepare_subject <- function(data, model, bridge, simulation) {
  prepared <- if (simulation) data else AccumulatR::prepare_data(model, data)
  attr(prepared, "AccumulatR_bridge") <- list(
    bridge = .accumulatr_runtime_recipe(model, prepared, bridge)
  )
  prepared
}

#' Use an AccumulatR model in EMC2
#'
#' @param model A finalized AccumulatR model.
#' @param gradient_rtol Relative integration tolerance for proposal gradients.
#'   Use 1e-8 for stricter refinement. Likelihood values are unaffected.
#' @return An EMC2 model function suitable for `design()`.
#' @export
AccumulatR_model <- function(model, gradient_rtol = 3e-4) {
  if (!inherits(model, "model_structure")) {
    stop("AccumulatR_model() requires a finalized AccumulatR model")
  }
  bridge <- .accumulatr_bridge(model)
  context <- new.env(parent = emptyenv())
  native_context <- function() {
    if (!accumulatr_context_valid(context$native)) {
      context$native <- AccumulatR::make_context(model, gradient_rtol = gradient_rtol)$cpp
    }
    context$native
  }
  model_list <- list(
    c_name = "AccumulatR",
    type = "AccumulatR",
    p_types = bridge$p_types,
    transform = bridge$transform,
    pre_transform = NULL,
    bound = bridge$bound,
    spec = model,
    accumulatr_bridge = bridge,
    native_context = native_context,
    compression_columns = c(
      "component", "onset", "LT", "UT", "LC", "UC", "missingness"
    )
  )
  function() model_list
}
