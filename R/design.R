#' Specify a Design and Model
#'
#' This function combines information regarding the data, type of model, and
#' the model specification.
#'
#' @param formula A formula, list of formulas or [BYOM::mixed()] specification.
#'   With ordinary formulas such as `list(v ~ S, a ~ 1)`, [make_emc()] gives
#'   every sampled coefficient a participant deviation when the data contain
#'   several participants. With one participant the coefficients are fixed.
#'   If any formula has a bar term, only the declared random effects are used.
#'   For example, `v ~ S + (1 + S | subjects) + (1 | item)` allows participant
#'   intercepts and slopes and item intercepts. Equivalent section syntax is
#'   `mixed(subjects = v ~ S, item = v ~ 1)`. Use `mixed(fixed = v ~ S)`
#'   to keep all coefficients fixed for several participants.
#'
#'   In `mixed()` each section estimates correlations among its coefficients.
#'   Use `fixed = list(~ ., effect(v, S) ~ age)` to let age predict the effect
#'   of S. Include age in the trial data. See [BYOM::mixed()] for inheritance,
#'   nesting and covariance blocks. Use `summary(model)` after [make_emc()]
#'   to inspect the fixed and random coefficients.
#'
#'   Use `cbind()` to share coefficients across parameters. For example,
#'   `cbind(v.alphaPos, v.alphaNeg) ~ contrast(valence) * condition` gives
#'   each learning rate its own baseline and condition effect. Use [derive()]
#'   to calculate one parameter from others. See [make_trend()] for an example.
#' @param measurements A named list defining a latent predictor from a noisy recording.
#'   See [BYOM::GaussianNoise()]. For example, with
#'   `measurements = list(signal = GaussianNoise("EEG", .25))`, write
#'   `v ~ signal` to predict drift from the underlying signal.
#' @param hmm A [BYOM::hmm()] specification. Use `state` as a factor in
#'   parameter formulas. Each participant starts a new sequence. Use
#'   `sequence = ~ block` to restart within a participant. All accumulators
#'   on one trial share the same state and signal. Use [BYOM::state_probabilities()]
#'   after fitting for the probability of each state on each trial.
#' @param factors A named list containing all the factor variables that span
#' the design cells and that should be taken into account by the model.
#' The name `subjects` must be used to indicate the participant factor variable,
#' also in the data.
#'
#' Example: `list(subjects=levels(dat$subjects), condition=levels(dat$condition))`
#'
#' @param Rlevels Response labels in model order, for example `c("right", "left")`.
#'   [DDM()] requires two levels, lower boundary first.
#'   Defaults to the factor levels of `data$R`. A prebuilt [AccumulatR_model()]
#'   supplies its own outcome order. Fitting and simulation match responses by label.
#' @param model A model function such as [DDM()], [LNR()], [LBA()] or [RDM()].
#'   Use [custom_model()] for a C++ likelihood and simulator.
#' @param data A data frame. `data` can be used to automatically detect
#'  `factors`, `Rlevels` and `covariates` in a dataset. Use a factor named
#'  `R` for categorical responses. Response columns, response times
#'  and `trials` are excluded from the automatically detected predictors.
#' @param contrasts Named list of contrast functions or matrices for factors
#'   and comparisons between parameters. Treatment coding uses the first
#'   level as reference. For the example above, `list(valence = contr.sum)`
#'   uses sum coding for the two rates. The order follows `cbind()`.
#' @param matchfun A function. Only needed for race models. Specifies whether a
#' response was correct or not. Example: `function(d)d$S==d$lR` where lR refers
#' to the latent response factor.
#' @param constants A named vector that sets constants. Any parameter in
#' `sampled_pars` can be set constant.
#' @param covariates Names of numeric covariates.
#' @param functions Named list of trial variables. Use a formula such as
#'   `correct = ~ R == target` to calculate a value for the current trial.
#'   Use [adaptive()] for values that carry over between trials and [make_ssd()]
#'   for a stop-signal staircase. Ordinary R functions run once during preparation.
#' @param report_p_vector Boolean. If TRUE (default), it returns the vector of
#' parameters to be estimated.
#' @param trend A trend specification from make_trend().
#' @param pre_transform Optional coefficient links applied before design mapping.
#'   The Gaussian prior remains on the untransformed coefficients. Nonidentity
#'   links support fitting, simulation and combined draws. Mapped population
#'   moments are unavailable for these links.
#' @param transform A list with custom transformations to be applied to the parameters of the model,
#' if the conventional transformations aren't desired.
#' See `DDM()` for an example of such transformations
#' @param bound A list with custom bounds to be applied to the parameters of the model,
#' if the conventional bound aren't desired.
#' see `DDM()` for an example of such bounds. Bounds are used to set limits to
#' the likelihood landscape that cannot reasonable be achieved with `transform`
#' @return A design list.
#' @examples
#'
#' # The two drifts share a threshold. Fatigue predicts the switch into distraction.
#' attention <- design(model = DDM, factors = list(subjects = 1:4),
#'   Rlevels = c("L", "R"), covariates = "fatigue", report_p_vector = FALSE,
#'   hmm = hmm(c("engaged", "distracted")),
#'   formula = list(v ~ state, a ~ 1, t0 ~ 1,
#'                  transition(engaged, distracted) ~ fatigue))
#'
#' # load example dataset
#' dat <- forstmann
#'
#' # create a function that takes the latent response (lR) factor (d) and returns a logical
#' # defining the correct response for each stimulus. Here the match is simply
#' # such that the S factor equals the latent response factor
#' matchfun <- function(d)d$S==d$lR
#'
#' # When working with lM and lR, it can be useful to design  an
#' # "average and difference" contrast matrix. For binary responses, it has a
#' # simple canonical form
#' ADmat <- matrix(c(-1/2,1/2),ncol=1,dimnames=list(NULL,"diff"))
#'
#' # Create a design for a linear ballistic accumulator model (LBA) that allows
#' # thresholds to be a function of E and lR. The final result is a 9 parameter model.
#' design_LBABE <- design(data = dat,model=LBA,matchfun=matchfun,
#'                             formula=list(v~lM,sv~lM,B~E+lR,A~1,t0~1),
#'                             contrasts=list(v=list(lM=ADmat)),
#'                             constants=c(sv=log(1)))
#' @export
#'
#'
design <- function(formula = NULL,factors = NULL,Rlevels = NULL,model,data=NULL,
                   contrasts=NULL,matchfun=NULL,constants=NULL,covariates=NULL,
                   functions=NULL,report_p_vector=TRUE,
                   transform = NULL, bound = NULL,
                   pre_transform=NULL, trend=NULL, measurements=NULL, hmm=NULL){
  model_list <- .model_list(model)
  if (!is.function(model)) model <- .model_function(model_list)

  if(any(names(factors) %in% c("trial", "R", "rt", "lR", "lM"))){
    stop("Please do not use any of the following names within factors argument: trial, R, rt, lR, lM")
  }

  if(any(grepl("_", names(factors)))){
    stop("_ in variable names detected. Please refrain from using any underscores.")
  }

  if (!is.null(model_list$spec)) {
    outcomes <- names(model_list$spec$prep$outcomes)
    if (!is.null(Rlevels) && !identical(Rlevels, outcomes))
      stop("Use the response order defined by the AccumulatR model or omit Rlevels.")
    Rlevels <- outcomes
  }
  if (!is.null(data)) {
    if(!"subjects" %in% colnames(data)) stop("make sure subjects identifier is present in data")
    data$subjects <- factor(data$subjects)
    Rlevels <- Rlevels %||% levels(data[["R"]])
    predictors <- names(data)[!.response_column(names(data), model_list) & names(data) != "trials"]
    if (identical(model_list$type, "DDM"))
      predictors <- setdiff(predictors, model_list$compression_columns)
    factors <- Filter(Negate(is.null), lapply(data[predictors], levels))
    other <- setdiff(predictors, names(factors))
    if (length(other)) covariates <- other
  }

  if (identical(model_list$type, "DDM") &&
      (length(Rlevels) != 2L || anyNA(Rlevels) || anyDuplicated(Rlevels)))
    stop("DDM requires exactly two distinct response levels, lower boundary first.")
  if (!is.null(model_list$family) && identical(model_list$type, "RACE")) {
    model_list <- .bind_race(model_list, Rlevels, factors$RACE %||% sort(unique(data$RACE)))
    model <- .model_function(model_list)
  }
  if (!is.null(model_list$ss_info)) {
    if (!is.null(functions$lI)) {
      trigger <- functions$lI(data.frame(lR = factor(Rlevels, levels = Rlevels)))
      model_list$ss_info$signal <- Rlevels[as.integer(trigger) == 1L]
    }
    lower <- intersect(c("exg_lb", "exgS_lb", "normS_lb"), names(constants))
    if (length(lower) && any(!is.finite(constants[lower]) | constants[lower] < 0))
      stop("AccumulatR requires nonnegative finite lower bounds on finishing times.")
    model_list <- .bind_stop(model_list, Rlevels)
    model <- .model_function(model_list)
  }
  if ((!is.null(hmm) || !is.null(measurements)) &&
      (grepl("MRI", model_list$type) || isTRUE(model_list$custom$ordered)))
    stop("Latent predictors require a conditional likelihood per trial.")
  if (!is.null(hmm)) {
    formula <- BYOM::hmm_formulas(formula, hmm)
    model_list$hmm <- hmm
    model_list$p_types[hmm$parameters] <- 0
    model_list$sampled_by_default <- c(model_list$sampled_by_default, hmm$parameters)
  }
  if (!is.null(measurements)) {
    model_list <- .attach_measurement(model_list, measurements, c(names(data), names(factors), covariates))
    covariates <- setdiff(covariates, model_list$measurement$column)
  }
  if (!is.null(trend)) model_list <- .attach_trend(model_list, trend, bound)
  if (inherits(formula, "formula")) formula <- list(formula)
  plan <- if (length(formula)) BYOM::design_formulas(formula)
  if (length(plan$mixed)) formula <- plan$mixed$formulas
  if (!all(vapply(formula, function(f) inherits(f, "formula") && length(f) == 3L, TRUE)))
    stop("Supply formulas with a parameter on the left.")
  lhs <- unlist(lapply(formula, function(f) all.vars(f[[2L]])), use.names = FALSE)
  definitions <- Filter(function(f) !is.null(attr(f, "derive")), formula)
  inputs <- unique(unlist(lapply(definitions, function(f) all.vars(f[[3L]]))))
  auxiliary <- setdiff(lhs, names(model_list$p_types))
  unknown <- setdiff(auxiliary, inputs)
  if (length(unknown)) stop("Unknown model parameters: ", paste(unknown, collapse = ", "))
  if (length(auxiliary)) model_list$p_types[auxiliary] <- 0
  omitted <- setdiff(names(model_list$p_types), lhs)
  fixed <- setdiff(omitted, c(model_list$sampled_by_default, get_trend_pnames(trend), names(constants)))
  constants <- c(constants, model_list$p_types[fixed])
  for (name in omitted) formula[[name]] <- as.formula(paste(name, "~ 1"), env = baseenv())
  if (is.null(plan)) plan <- BYOM::design_formulas(formula)
  else if (length(omitted)) {
    plan$regressions <- c(plan$regressions, formula[omitted])
    plan$outputs <- c(plan$outputs, omitted)
    if (length(plan$mixed)) plan$mixed$fixed <- c(plan$mixed$fixed, unname(formula[omitted]))
  }
  if (!is.null(hmm) || !is.null(measurements))
    BYOM::check_latent(plan, model_list$measurement, hmm)
  calculated <- c(names(plan$linear), names(plan$derived), unlist(plan$groups, use.names = FALSE))
  if (any(names(constants) %in% calculated)) stop("Set constants on the coefficients of a joint or calculated parameter.")
  if (is_ordered_response_type(model_list) &&
      (is.null(plan$regressions$cut) || "cut" %in% inputs))
    stop("Specify ordinal thresholds in their own cut formula.")
  if (!is.null(contrasts) && !is.list(contrasts)) stop("contrasts must be a list")
  names(formula) <- vapply(formula, function(f) deparse1(f[[2L]]), "")
  if (!is.null(model_list$ss_info)) {
    lower <- model_list$accumulatr_bridge$lower
    lower[lower %in% names(constants)[constants == 0]] <- NA_character_
    model_list$accumulatr_bridge$lower <- lower
  }
  if ("R" %in% model_list$custom$outcomes && !length(Rlevels))
    stop("Specify Rlevels for a categorical custom model.")
  rules <- .trial_rules(functions, model = model_list)
  trial_functions <- Filter(Negate(is.function), functions)
  functions <- Filter(is.function, functions)
  model <- .model_function(model_list)
  design <- list(Flist = formula, formulas = plan, contrasts = contrasts,
                 Ffactors = factors, Rlevels = Rlevels,
                 matchfun = matchfun, constants = constants, Fcovariates = covariates,
                 Ffunctions = functions, trial_functions = trial_functions, rules = rules, model = model)
  .check_feedback(design, NULL)
  class(design) <- "emc.design"

  p_vector <- if (is_ordered_response_type(model_list)) {
    .ordered_parameters(design, data)
  } else sampled_pars(design, data = data)
  model_list$transform <- fill_transform(transform,model)
  model_list$bound <- fill_bound(bound,model)
  model_list$pre_transform <- fill_transform(pre_transform, model = model, p_vector = p_vector, is_pre = TRUE)
  if (is_ordered_response_type(model_list)) model_list <- .ordered_channels(model_list, Rlevels)
  if (length(plan$derived)) {
    natural <- vapply(plan$derived, `[[`, TRUE, "natural")
    model_list$transform$func[names(natural)[natural]] <- "identity"
    model_list$transform$derived <- plan$derived
  }
  design$model <- .model_function(model_list)
  attr(design,"p_vector") <- p_vector
  if (report_p_vector) {
    summary(design, data = data)
  }
  return(design)
}

#' Contrast Enforcing Equal Prior Variance on each Level
#'
#' Typical contrasts impose different levels of marginal prior variance for the different levels.
#' This contrast can be used to ensure that each level has equal marginal priors (Rouder, Morey, Speckman, & Province; 2012).
#'
#' @param n An integer. The number of items for which to create the contrast
#'
#' @return A contrast matrix.
#' @export
#' @examples{
#' design_DDMaE <- design(data = forstmann,model=DDM, contrasts = list(E = contr.bayes),
#' formula =list(v~S,a~E, t0~1, s~1, Z~1, sv~1, SZ~1),
#' constants=c(s=log(1)))
#' }
contr.bayes <- function(n) {
  if (length(n) <= 1L) {
    if (is.numeric(n) && length(n) == 1L && n > 1L)
      levels <- seq_len(n)
    else stop("not enough degrees of freedom to define contrasts")
  }
  else levels <- n
  levels <- as.character(levels)
  n <- length(levels)
  cont <- diag(n)
  a <- n
  I_a <- diag(a)
  J_a <- matrix(1, nrow = a, ncol = a)
  Sigma_a <- I_a - J_a/a
  cont <- eigen(Sigma_a)$vectors[,seq_len(a-1), drop = FALSE]
  return(cont)
}


#' Contrast Enforcing Increasing Estimates
#'
#' Each level will be estimated additively from the previous level
#'
#' @param n an integer. The number of items for which to create the contrast.
#'
#' @return a contrast matrix.
#' @export
#' @examples{
#' design_DDMaE <- design(data = forstmann,model=DDM, contrasts = list(E = contr.increasing),
#' formula =list(v~S,a~E, t0~1, s~1, Z~1, sv~1, SZ~1),
#' constants=c(s=log(1)))
#' }
contr.increasing <- function(n)
{
  if (length(n) <= 1L) {
    if (is.numeric(n) && length(n) == 1L && n > 1L)
      levels <- seq_len(n)
    else stop("not enough degrees of freedom to define contrasts")
  }
  else levels <- n
  levels <- as.character(levels)
  n <- length(levels)
  contr <- matrix(0,nrow=n,ncol=n-1,dimnames=list(NULL,2:n))
  contr[lower.tri(contr)] <- 1
  contr
}

#' Contrast Enforcing Decreasing Estimates
#'
#' Each level will be estimated as a reduction from the previous level
#'
#' @param n an integer. The number of items for which to create the contrast.
#'
#' @return a contrast matrix.
#' @export
#' @examples{
#' design_DDMaE <- design(data = forstmann,model=DDM, contrasts = list(E = contr.decreasing),
#' formula =list(v~S,a~E, t0~1, s~1, Z~1, sv~1, SZ~1),
#' constants=c(s=log(1)))
#' }
contr.decreasing <- function(n) {
  out <- contr.increasing(n)
  out[nrow(out):1, , drop = FALSE]
}

#' Anova Style Contrast Matrix
#'
#' Similar to `contr.helmert`, but then scaled to estimate differences between conditions. Use in `design()`.
#'
#' @param n An integer. The number of items for which to create the contrast
#'
#' @return A contrast matrix.
#' @export
#' @examples{
#' design_DDMaE <- design(data = forstmann,model=DDM, contrasts = list(E = contr.anova),
#' formula =list(v~S,a~E, t0~1, s~1, Z~1, sv~1, SZ~1),
#' constants=c(s=log(1)))
#' }

contr.anova <- function(n) {
  if (length(n) <= 1L) {
    if (is.numeric(n) && length(n) == 1L && n > 1L)
       levels <- seq_len(n) else
         stop("not enough degrees of freedom to define contrasts")
  } else levels <- n
  levels <- as.character(levels)
  n <- length(levels)
  contr <- stats::contr.helmert(levels)
  contr/rep(2*apply(abs(contr),2,max),each=dim(contr)[1])
}

uses_accumulator <- function(f) {
  grepl("\\b(lR|lM)\\b", paste(deparse(body(f)), collapse = " "), perl = TRUE)
}


design_model <- function(data, design, add_acc = TRUE, add_da = FALSE, dynamic = character(), reference = FALSE, state_grid = FALSE)
{
  model <- design$model
  model_info <- model()
  if(grepl("MRI", model_type(model_info))){
    dadm <- data
    attr(dadm, "design_matrix") <- attr(design, "design_matrix")
    p_names <- names(model_info$p_types)
    attr(dadm,"p_names") <- p_names
    sampled_p_names <- p_names[!(p_names %in% names(design$constants))]
    attr(dadm,"sampled_p_names") <- sampled_p_names
    return(dadm)
  }
  if (any(names(model_info$p_types) %in% names(data)))
    stop("Data cannot have columns with the same names as model parameters")
  if (!is.factor(data$subjects)) {
    data$subjects <- factor(data$subjects)
    warning("subjects column was converted to a factor")
  }

  if (!any(names(data)=="trials")) data$trials <- 1:dim(data)[1]
  if (!add_acc) {
    da <- data
  } else {
    da <- model_expand_rows(data, model_info, design$matchfun)
  }
  if (is.unsorted(da$subjects)) da <- da[order(da$subjects), , drop = FALSE]

  if (!is.null(design$Ffunctions)) for (i in names(design$Ffunctions)) {
    if(i %in% names(da)) next  # SM don't overwrite existing columns
    da[[i]] <- design$Ffunctions[[i]](da)
  }

  da <- .trend_data(da, model_info$trend)
  # The minimal grid only needs numeric columns to identify coefficients.
  for (key in c(names(design$rules$static), .rule_outputs(design$rules))) {
    if (is.null(da[[key]])) da[[key]] <- design$rules$states[[key]]$initial %||% 0
    else if (is.logical(da[[key]])) da[[key]] <- as.numeric(da[[key]])
  }

  plan <- design$formulas
  if (is_ordered_response_type(model_info)) {
    # Only the cut regression uses K - 1 response levels.
    cuts <- .ordered_cut_data(da)
    cut <- .ordered_cut_formula(plan$regressions$cut, cuts)
    plan$regressions$cut <- NULL
    plan$outputs <- setdiff(plan$outputs, "cut")
  }
  latent <- model_info$measurement$name
  if (!is.null(latent) && !reference) {
    if (latent %in% names(da)) stop("The latent predictor must have a distinct name.")
    dynamic <- c(dynamic, latent)
  }
  states <- if (!reference && !state_grid) model_info$hmm$states
  matrices <- BYOM::design_matrices(plan, da, design$contrasts, dynamic, states)
  layout <- attr(matrices, "mixed")
  multipliers <- attr(matrices, "multipliers")
  if (is_ordered_response_type(model_info)) {
    cut_design <- BYOM::design_matrices(cut, cuts, design$contrasts, dynamic,
      if ("state" %in% all.vars(cut)) states)
    if (length(layout)) {
      old <- colnames(matrices$cut)
      replace_cut <- function(cols) {
        if (!any(old %in% cols)) return(cols)
        if (!all(old %in% cols)) stop("Specify the same cut formula in each section that includes cut.")
        c(setdiff(cols, old), colnames(cut_design$cut))
      }
      layout$fixed <- replace_cut(layout$fixed)
      for (i in seq_along(layout$blocks))
        layout$blocks[[i]]$columns <- replace_cut(layout$blocks[[i]]$columns)
    }
    matrices$cut <- cut_design$cut
    cut_products <- attr(cut_design, "multipliers")
    codes <- cbind(attr(multipliers, "states"), attr(cut_products, "states"))
    multipliers <- c(multipliers, cut_products)
    if (length(codes)) attr(multipliers, "states") <- codes
    matrices <- matrices[design$formulas$outputs]
  }
  p_names <- unique(unlist(lapply(matrices, colnames), use.names = FALSE))
  sampled_p_names <- setdiff(p_names, names(design$constants))
  out <- lapply(names(matrices), function(name) {
    vars <- intersect(setdiff(plan$predictors[[name]], "subjects"), names(da))
    labels <- if (add_da && length(vars)) da[vars]
    compress_design(matrices[[name]], labels)
  })
  names(out) <- names(matrices)
  if (length(states) && !length(attr(multipliers, "states")))
    stop("No observation parameters vary with state.")
  if ((!is.null(latent) || !is.null(model_info$hmm)) && .rows_per_trial(da) > 1L)
    .check_trial_designs(out, c(model_info$measurement$parameters, model_info$hmm$parameters),
                         plan$derived, .rows_per_trial(da))
  dadm <- da
  attr(dadm, "designs") <- out
  if (length(model_info$cuts)) dadm <- .ordered_rows(da, out, model_info$cuts)
  attr(dadm, "multipliers") <- multipliers
  attr(dadm, "mixed") <- layout
  attr(dadm,"p_names") <- p_names
  attr(dadm,"sampled_p_names") <- sampled_p_names

  attr(dadm,"model") <- model
  attr(dadm,"constants") <- design$constants
  dadm
}

.check_trial_designs <- function(designs, parameters, derived, responses) {
  # Definitions are in dependency order. Follow them back to the actual designs.
  for (name in rev(names(derived)))
    if (name %in% parameters)
      parameters <- union(parameters, all.vars(derived[[name]]$expr))
  for (name in parameters) {
    # Identical design rows share a compressed row ID.
    id <- attr(designs[[name]], "expand")
    if (any(id != rep(id[seq.int(1L, length(id), by = responses)], each = responses)))
      stop(name, " must be the same for all responses within a trial.", call. = FALSE)
  }
}

compress_design <- function(dm, labels = NULL) {
  keys <- if (!ncol(dm) && is.null(labels)) rep.int(1L, nrow(dm)) else
    vctrs::vec_group_id(if (is.null(labels)) dm else cbind(labels, as.data.frame(dm)))
  keep <- !duplicated(keys)
  out <- dm[keep, , drop = FALSE]
  if (!is.null(labels)) out <- cbind(labels[keep, , drop = FALSE], out)
  attr(out, "assign") <- c(rep(NA_integer_, if (is.null(labels)) 0L else ncol(labels)),
                            seq_len(ncol(dm)))
  attr(out, "expand") <- as.integer(keys)
  out
}

# Keep only the distinct design rows used here, in order of first appearance.
.slice_design <- function(x, rows) {
  expansion <- attr(x, "expand")
  if (is.null(expansion)) return(x[rows, , drop = FALSE])
  id <- expansion[rows]
  keep <- unique(id)
  out <- x[keep, , drop = FALSE]
  attr(out, "assign") <- attr(x, "assign")
  attr(out, "expand") <- match(id, keep)
  out
}

# data generation

# Used in make_data and make_emc
add_trials <- function(dat) {
  dat$trials <- stats::ave(seq_len(nrow(dat)), dat$subjects, FUN = seq_along)
  dat
}

dm_list <- function(dadm, simulation = FALSE, selection = NULL) {
  model <- attr(dadm, "model")()
  designs <- attr(dadm, "designs")
  subject_rows <- split(seq_len(nrow(dadm)), attr(dadm, "units") %||% dadm$subjects, drop = TRUE)
  sequential <- .trend_ordered(model$trend) || !is.null(model$hmm)
  out <- setNames(vector("list", length(subject_rows)), names(subject_rows))
  for (subject in names(subject_rows)) {
    rows <- subject_rows[[subject]]
    history <- output <- scored <- NULL
    selected <- selection$rows[[subject]]
    if (!is.null(selection) && length(selected) < length(rows)) {
      if (!length(selected)) next
      # AR(1) uses the previous residual. Trends use the full mapping history.
      if (model$c_name == "MRI_AR1" || isTRUE(model$custom$ordered)) {
        scored <- selected
      } else if (sequential) {
        history <- dadm[rows, names(dadm), drop = FALSE]
        output <- selected - 1L
      } else rows <- rows[selected]
    }
    data <- if (is.null(history)) dadm[rows, , drop = FALSE] else history[selected, , drop = FALSE]
    data$subjects <- droplevels(data$subjects)
    if ((simulation || !is.null(selection)) && identical(model$c_name, "AccumulatR"))
      data <- .accumulatr_prepare_subject(data, model$spec, model$accumulatr_bridge, simulation)
    if (!is.null(model$hmm) && (!is.null(selection) || simulation)) {
      d <- history %||% data
      first <- seq.int(1L, nrow(d), by = .rows_per_trial(dadm))
      attr(data, "sequence") <- BYOM::hmm_sequence(model$hmm, d[first, model$hmm$sequence, drop = FALSE])
    }
    attr(data, "history") <- history
    attr(data, "output_rows") <- output
    attr(data, "scored") <- scored
    for (name in c("p_names", "sampled_p_names", "constants", "multipliers"))
      attr(data, name) <- attr(dadm, name)
    attr(data, "trial_counts") <- selection$counts[[subject]]
    attr(data, "designs") <- lapply(designs, .slice_design, rows = rows)
    attr(data, "model") <- attr(data, "expand") <- attr(data, "units") <- attr(data, "mixed") <- NULL
    out[[subject]] <- data
  }
  out
}

#' Inspect a cognitive model's mapped parameter specification
#' @param x An emc.design object.
#' @param p_vector Named coefficients, or NULL to print design equations.
#' @param digits Decimal places for displayed mapped values.
#' @param remove_subjects Use the first participant in the design grid.
#' @param covariates Optional numerical covariate values for the grid.
#'   For a latent predictor, supply its value directly, e.g. `list(signal = .3)`.
#'   Its default reference value is zero.
#' @export
mapped_pars <- function(x, p_vector = NULL, digits = 3L,
                        remove_subjects = TRUE, covariates = NULL) {
  UseMethod("mapped_pars")
}

#' @rdname mapped_pars
#' @export
mapped_pars.emc.design <- function(x, p_vector = NULL, digits = 3L,
                                   remove_subjects = TRUE, covariates = NULL) {
  if (is.null(p_vector)) return(verbal_dm(x))
  if (remove_subjects) x$Ffactors$subjects <- x$Ffactors$subjects[1L]
  grid_design <- x
  if (!is.null(x$model()$hmm)) grid_design$Ffactors$state <- x$model()$hmm$states
  latent <- x$model()$measurement$name
  if (!is.null(latent)) {
    grid_design$Fcovariates <- c(grid_design$Fcovariates, latent)
    if (is.null(covariates[[latent]])) covariates[[latent]] <- 0
  }
  grid_design$Ffunctions <- Filter(function(f) !uses_accumulator(f), grid_design$Ffunctions)
  grid <- minimal_design(grid_design, covariates, verbose = FALSE,
                         drop_R = FALSE, add_acc = FALSE, drop_subjects = FALSE)
  data <- design_model(grid, x, reference = TRUE)
  metadata <- !names(data) %in% c("subjects", "trials", "R", "rt", "winner")
  model <- x$model()
  out <- cbind(data[, metadata, drop = FALSE],
               round(mapped_parameters(p_vector, data, model)[[1L]], digits))
  if (!is.null(model$ss_info)) out <- out[out$racer != "stop", , drop = FALSE]
  if (model$type == "DDM") out <- out[, !names(out) %in% c("lR", "lM"), drop = FALSE]
  if ("RACE" %in% names(out))
    out <- out[as.numeric(out$lR) <= as.numeric(as.character(out$RACE)), , drop = FALSE]
  out
}

#' Get Model Parameters from a Design
#'
#' Makes a vector with zeroes, with names and length corresponding to the
#' model parameters of the design.
#'
#' @param x A design, prepared model or fitted model.
#' @param component Name supplied to [joint_model()]. Omit for all coefficients
#'   with their component prefixes.
#' @param ... Arguments passed to the design method.
#' @param doMap logical. If `TRUE` will also include an attribute `map`
#' with the design matrices that perform the mapping back to the design
#' @param add_da Boolean. Whether to include the relevant data columns in the map attribute
#' @param data A data frame to be included for accurate covariate mapping in summary.design
#'
#'
#' @return Named vector.
#' @examples
#' # First define a design
#' design_DDMaE <- design(data = forstmann,model=DDM,
#'                            formula =list(v~0+S,a~E, t0~1, s~1, Z~1, sv~1, SZ~1),
#'                            constants=c(s=log(1)))
#' # Then for this design get which cognitive model parameters are sampled:
#' sampled_pars(design_DDMaE)
#'
#' @export
sampled_pars <- function(x, ...) UseMethod("sampled_pars")

#' @rdname sampled_pars
#' @export
sampled_pars.emc.design <- function(x, doMap = FALSE,
                                    add_da = FALSE, data = NULL, ...) {
  if (...length()) stop("Unused arguments to sampled_pars(): ", paste(names(list(...)), collapse = ", "))
  if (grepl("MRI", x$model()$type)) {
    names <- setdiff(names(x$model()$p_types), names(x$constants))
    out <- setNames(numeric(length(names)), names)
  } else if (!doMap && !is.null(attr(x, "p_vector"))) {
    out <- attr(x, "p_vector")
  } else {
    x$Ffactors$subjects <- 1
    if (length(x$formulas$mixed)) {
      vars <- unlist(x$formulas$predictors, use.names = FALSE)
      ids <- setdiff(unlist(strsplit(vapply(x$formulas$mixed$blocks, function(b) b$group, ""), ":")), vars)
      for (name in intersect(names(x$Ffactors), ids)) x$Ffactors[[name]] <- x$Ffactors[[name]][1L]
    }
    grid <- minimal_design(x, drop_subjects = FALSE, drop_R = FALSE,
                           verbose = FALSE, data = data, do_functions = FALSE)
    dadm <- design_model(grid, x, add_acc = FALSE, add_da = add_da)
    names <- attr(dadm, "sampled_p_names")
    out <- setNames(numeric(length(names)), names)
    if (doMap) {
      attr(out, "map") <- attr(dadm, "designs")
      attr(out, "multipliers") <- attr(dadm, "multipliers")
    }
  }
  out
}

unique_rows_by_index <- function(df, columns) {
  columns <- intersect(columns, names(df))
  if (!length(columns)) return(df[1, , drop = FALSE])
  df[!duplicated(df[, columns, drop = FALSE]), , drop = FALSE]
}

#' Summary method for emc.design objects
#'
#' Prints a summary of the design object, including sampled parameters and design matrices.
#' For continuous covariates just prints one row, instead of all covariates.
#'
#' @param object An object of class `emc.design` containing the design to summarize
#' @param ... Additional arguments (not used)
#' @return Invisibly returns the design matrices
#' @export
summary.emc.design <- function(object, ...){
  p_vector <- sampled_pars(object)
  cat("\n Sampled Parameters: \n")
  print(names(p_vector))
  cat("\n Design Matrices: \n")
  map_out <- sampled_pars(object,add_da = TRUE, doMap = TRUE, data = list(...)$data)
  tables <- lapply(attr(map_out, "map"), unique_rows_by_index,
                   c(names(object$Ffactors), names(object$Ffunctions), 'lM', 'lR'))
  for (name in names(object$formulas$derived)) tables[[name]] <- .formula_label(object$Flist[[name]])
  print(tables, row.names = FALSE)
  if (length(attr(map_out, "multipliers"))) {
    cat("\n Latent predictors multiplying the columns above: \n")
    print(attr(map_out, "multipliers"))
  }
  return(invisible(map_out))
}

.formula_label <- function(formula) {
  scale <- attr(formula, "derive")
  if (is.null(scale)) deparse1(formula) else
    sprintf('derive(%s, scale = "%s")', deparse1(formula), scale)
}

#' @export
print.emc.design <- function(x, ...) {
  p <- x$formulas$mixed
  show <- function(label, fs) {
    for (f in fs) cat(label, .formula_label(f), "\n", sep = "")
  }
  if (is.null(p)) show("", x$Flist)
  else {
    show("fixed  ", c(p$fixed, p$selectors))
    for (b in p$blocks) {
      label <- paste(c(b$group, b$id, if (isTRUE(b$independent)) "independent"), collapse = " ")
      show(paste0(label, "  "), b$formulas)
    }
  }
  invisible(x)
}

#' Plot method for emc.design objects
#'
#' Makes design illustration by plotting simulated data based on the design
#'
#' @param x An object of class `emc.design` containing the design to plot
#' @param p_vector A named vector of parameter values to use for data generation
#' @param data Optional data frame to overlay on the design plot. If NULL, data will be simulated.
#' @param factors Character vector. Factors to use for varying parameters in the plot
#' @param plot_factor Optional character. Make separate plots for each level of this factor
#' @param n_data_sim Integer. If data is NULL, number of simulated datasets to generate for the plot. Default is 10.
#' @param functions Optional named list of functions that create additional columns in the data
#' @param ... Additional arguments passed to `make_design_plot`
#' @return No return value, called for side effect of plotting
#' @export
plot.emc.design <- function(x, p_vector, data = NULL, factors = NULL, plot_factor = NULL, n_data_sim = 10,
                            functions = NULL, ...){
  x$Ffunctions <- c(x$Ffunctions, functions)
  # Get a mapped parameter for each cell of the design
  pars <- mapped_pars(x, p_vector)
  model <- x$model()
  if (!is.null(model$family) && model$family %in% c("RDM", "LBA")) pars$b <- pars$A + pars$B
  if(is.null(data)){
    data <- vector("list", n_data_sim)
    # If no data is supplied generate some data sets
    for(i in 1:n_data_sim){
      data[[i]] <- make_data(p_vector, design = x, n_trials = 50)
    } # and bind them back together
    data <- do.call(rbind, data)
  }
  data <- data[!is.na(data$rt) & !is.infinite(data$rt),]
  data <- design_model(data, x)

  if(is.null(x$model()$c_name)) stop("Current design type not supported for plotting")
  type <- ifelse(x$model()$c_name == "DDM", "DDM", ifelse(identical(model$family, "lognormal"), "LNR", "race"))
  within_noise <- !identical(model$family, "LBA")
  # Split only relevant for DDM
  dots <- add_defaults(list(...), split = "R", within_noise = within_noise, plot_legend = TRUE)
  if(type != "DDM"){
    dots$split = NULL
    data <- data[data$winner,]
  }
  do.call(make_design_plot, c(list(data = data, pars = pars, factors = factors, main = dots$main,
                   plot_factor = plot_factor,
                   type = type), fix_dots(dots, make_design_plot)))
}


get_designs_expanded <- function(dadm) {
  lapply(attr(dadm, "designs"), function(x) {
    expansion <- attr(x, "expand")
    if (is.null(expansion)) return(x)
    x[expansion, , drop = FALSE]
  })
}

.model_function <- function(model) {
  force(model)
  function() model
}
