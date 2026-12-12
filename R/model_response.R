model_type <- function(x) {
  if (is.function(x)) return(model_type(x()))
  if (is.list(x) && !is.null(x$type)) return(x$type)
  as.character(x)
}

.model_list <- function(x) {
  if (is.function(x)) return(x())
  x
}

is_ordered_response_type <- function(x) {
  identical(model_type(x), "ORDERED")
}

is_multinomial_response_type <- function(x) {
  identical(model_type(x), "MULTINOMIAL")
}

is_choice_accumulator_type <- function(x) {
  model_type(x) %in% c("ORDERED", "MULTINOMIAL", "RACE")
}

is_choice_only_model_type <- function(x) {
  model_type(x) %in% c("ORDERED", "MULTINOMIAL")
}

.by_trial_index <- function(trials) {
  split(seq_along(trials), trials)
}

model_sampled_by_default <- function(model) {
  model_list <- .model_list(model)
  sampled <- model_list$sampled_by_default
  if (is.null(sampled)) character(0) else sampled
}

model_prepare_design <- function(model, formula, constants, ...) {
  model_list <- .model_list(model)
  if (is.null(model_list$prepare_design)) {
    return(list(formula = formula, constants = constants))
  }
  model_list$prepare_design(formula = formula, constants = constants, ...)
}

model_prepare_dm <- function(model, p_name, form, da) {
  model_list <- .model_list(model)
  if (is.null(model_list$prepare_dm)) {
    return(list(form = form, da = da))
  }
  model_list$prepare_dm(p_name = p_name, form = form, da = da)
}

model_expand_rows <- function(data, model, matchfun = NULL, simulate = FALSE,
                              covariates = NULL) {
  model_list <- .model_list(model)
  if (identical(model_type(model_list), "AccumulatR")) {
    data <- .accumulatr_expand_rows(data, model_list$spec)
    if (!is.null(matchfun)) {
      data$lM <- matchfun(data)
      if (!is.factor(data$lM)) data$lM <- factor(data$lM)
    }
    return(data)
  }
  race <- identical(model_list$type, "RACE") && !is.null(model_list$spec)
  if (race) {
    labels <- names(model_list$spec$prep$outcomes)
    if (!identical(levels(data$R), labels)) {
      if (any(!is.na(data$R) & !data$R %in% labels))
        stop("Observed response outside the design's response levels")
      data$R <- factor(data$R, levels = labels)
    }
  }
  data <- add_accumulators(
    data,
    matchfun = matchfun,
    simulate = simulate,
    type = model_type(model_list),
    Fcovariates = covariates
  )
  if (race) {
    ids <- names(model_list$spec$prep$accumulators)
    data$racer <- factor(ids[as.integer(data$lR)], levels = ids)
    if (!is.null(data$RACE)) data$component <- as.character(data$RACE)
  }
  data
}
