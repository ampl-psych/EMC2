#' Summarize posterior parameters
#' @param object A fitted EMC2 model.
#' @param probs Quantiles to report.
#' @param selection,scale,formula See [BYOM::draws()]. By default summarize fixed
#'   coefficients, or fixed linear predictors when a formula is supplied.
#' @param ... Additional arguments to [BYOM::draws()].
#' @export
summary.emc <- function(object, selection = "fixed",
                        scale = if (is.null(formula)) "coefficient" else "linear",
                        formula = NULL, ..., probs = c(.025, .5, .975)) {
  posterior::summarise_draws(parameters(object, selection, scale, formula, ...),
    "mean", "sd", quantiles = function(z) stats::quantile(z, probs = probs),
    "rhat", "ess_bulk", "ess_tail")
}

#' @export
plot.emc <- function(x, ...) plot_posterior(x, ...)

#' Trial data and design of an EMC2 model
#' @param x An EMC2 model or fit.
#' @param component Name supplied to [joint_model()]. Omit for all components.
#' @return The trial data at the model's RT resolution or the cognitive design.
#'   Joint models return a named list unless one component is selected.
#' @export
get_data <- function(x, component = NULL) .model_field(x, component, "data")

#' @rdname get_data
#' @export
get_design <- function(x, component = NULL) .model_field(x, component, "design")

.model_field <- function(x, component, field) {
  spec <- .component(x, component)$emc
  if (length(spec$components)) lapply(spec$components, function(m) m$emc[[field]])
  else spec[[field]]
}

#' @rdname sampled_pars
#' @export
sampled_pars.emc <- function(x, ..., component = NULL) {
  design <- get_design(x, component)
  if (inherits(design, "emc.design")) sampled_pars(design, ...)
  else unlist(lapply(design, sampled_pars, ...))
}

#' @export
sampled_pars.emc_model <- sampled_pars.emc

#' @export
sampled_pars.emc_joint_prior <- sampled_pars.emc

#' Simulate responses on the original trials
#'
#' With crossed effects, each participant carries their learning history
#' across items. For example, feedback on item A can change the prediction
#' for item B on the next trial. Item effects can change drift or the weight
#' given to learning. The learning rate and initial state are shared across items.
#'
#' @param object An EMC2 fit, a model for prior prediction or prior draws from
#'   a joint model.
#' @param n_post Number of replicated data sets. With joint prior draws,
#'   the default uses each draw once.
#' @param seed Random seed.
#' @param regenerate Grouping factors to regenerate, e.g. `"subjects"`
#'   for new participants with the same items or `"item"` for new items.
#' @param cores Number of workers for independent sequences and draws. A fixed
#'   seed gives the same results across worker counts.
#' @param measurements Generate recordings and responses jointly, or condition on the observed recordings.
#' @param history With `"simulated"`, generated responses and feedback drive
#'   subsequent learning. With `"observed"`, each response is generated from
#'   the recorded history and experimental schedule.
#' @param adaptive Update experimental variables such as SSD using simulated
#'   outcomes. Set to `FALSE` to simulate learning with the recorded schedule.
#' @param component Name supplied to [joint_model()]. When specified, simulate
#'   only this component.
#' @param ... Reserved for the generic.
#' @return The replicated trials with a `postn` column and a `draw_indices`
#'   attribute identifying the joint draws used.
#'   A [joint_model()] returns a named list unless one component is selected.
#'   Each component keeps its own participant and trial order. Match draws
#'   across components by `postn` and participant label.
#' @export
predict.emc <- function(object, n_post = 50L, regenerate = NULL, seed = NULL, cores = 1L,
                        history = c("simulated", "observed"), adaptive = history == "simulated",
                        component = NULL, measurements = c("simulated", "observed"), ...) {
  measurements <- match.arg(measurements)
  history <- match.arg(history)
  if (...length()) stop("Use predict(model) for prior draws and make_data() for a new design.")
  .predict_trials(object, n_post, regenerate, seed, cores, history, adaptive, component, measurements)
}

#' @rdname predict.emc
#' @export
predict.emc_model <- function(object, n_post = 50L, seed = NULL, cores = 1L,
                              history = c("simulated", "observed"), adaptive = history == "simulated",
                              component = NULL, measurements = c("simulated", "observed"), ...) {
  measurements <- match.arg(measurements)
  history <- match.arg(history)
  if (...length()) stop("Use make_data() for a new design.")
  if (!is.null(seed)) set.seed(seed)
  p <- sample_prior(object, n_post, seed = sample.int(.Machine$integer.max, 1L))
  p$emc <- object$emc
  .predict_trials(p, NULL, NULL, NULL, cores, history, adaptive, component, measurements)
}

#' @rdname predict.emc
#' @param simulator Native simulator supplied by BYOM during recovery and SBC.
#' @export
predict.emc_joint_prior <- function(object, n_post = NULL, ..., simulator = NULL) {
  # Recovery and SBC supply their own simulator and consume BYOM's raw rows.
  if (!is.null(simulator)) return(NextMethod())
  predict.emc(object, n_post = n_post, ...)
}

.predict_trials <- function(x, n_post, regenerate, seed, cores, history, adaptive, component, measurements) {
  m <- .component(x, component)
  simulator <- .simulator_factory(m$emc, history, adaptive, measurements)()
  if (!is.null(component)) simulator <- setNames(list(simulator), component)
  class(x) <- if (inherits(x, "byom_prior")) "byom_prior" else "byom_fit"
  simulated <- predict(x, n_post = n_post, regenerate = regenerate, seed = seed,
                       cores = cores, simulator = simulator)
  components <- m$emc$components
  # A selected component already uses its own participant order.
  if (!length(components)) return(.trial_frame(m$emc, simulated, restore = is.null(component)))
  Map(function(model, data) .trial_frame(model$emc, data), components, simulated)
}

.trial_frame <- function(spec, simulated, restore = TRUE) {
  data <- spec$data
  rows <- vctrs::vec_rep(data, nrow(simulated) %/% nrow(data))
  out <- .replace_outcomes(rows, simulated, if (restore) spec$restore_order)
  out$postn <- simulated$postn
  rownames(out) <- NULL
  attr(out, "draw_indices") <- attr(simulated, "draw_indices")
  out
}

.replace_outcomes <- function(data, simulated, restore) {
  # Providers return outcomes by likelihood group. Restore trial order.
  if (!is.null(restore)) {
    n <- length(restore)
    rows <- rep(seq(0L, nrow(simulated)-1L, by = n), each = n) + restore
  }
  for (name in setdiff(names(simulated), c("postn", ".data_index", ".factor", ".observation"))) {
    value <- simulated[[name]]
    if (!is.null(restore)) value <- value[rows]
    if (is.factor(data[[name]]))
      value <- structure(as.integer(value), levels = levels(data[[name]]), class = class(data[[name]]))
    data[[name]] <- value
  }
  data
}
