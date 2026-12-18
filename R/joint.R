#' Fit several components with a shared participant distribution
#'
#' Give each component a short name. Participants are matched by the labels in
#' `subjects`, even when their order differs or a component is missing. Conditional
#' on the participant coefficients, the components have independent likelihoods.
#' For example, `joint_model(speed = ddm, choice = lba)` estimates the
#' correlation between `speed.v` and `choice.v` when both have a drift intercept.
#'
#' Set fixed priors before combining components. The joint prior keeps
#' each fixed covariance matrix and makes the fixed coefficients independent
#' across components. By default, one Huang-Wand prior covers all participant
#' coefficients with the original scales and common degrees of freedom.
#' @param ... Named models from [make_emc()] with participant deviations on
#'   every sampled coefficient, or fixed models for a single participant.
#' @param covariance Optional joint covariance prior, e.g. [lkj()].
#' @param covariance_blocks Optional named partition of the prefixed coefficient
#'   names into independent covariance matrices.
#' @return A model for [fit()]. [draws()] reports parameters jointly.
#'   [predict()] returns one data frame per component. Matching values of
#'   `postn` identify the same joint draw across data frames.
#' @examples
#' trials <- data.frame(subjects = rep(1:2, each = 4),
#'                      R = factor(rep(c("left", "right"), 4)), rt = .6)
#' d <- design(v ~ 1, model = DDM, data = trials)
#' first <- make_emc(trials, d)
#' second <- make_emc(transform(trials, rt = rt + .1), d)
#' both <- joint_model(first = first, second = second)
#' p <- sample_prior(both, iterations = 10)
#' draws(p, "correlation")$subjects[1, 1, "first.v", "second.v"]
#' draws(p, component = "second")
#' draws(p, "mean", "natural", ~ 1, component = "first")
#' @export
joint_model <- function(..., covariance = NULL, covariance_blocks = NULL) {
  components <- list(...)
  keys <- names(components)
  if (length(components) < 2L || is.null(keys) || anyNA(keys) || anyDuplicated(keys) ||
      any(!grepl("^[A-Za-z][A-Za-z0-9_]*$", keys)) ||
      !all(vapply(components, function(m) inherits(m, "emc_model") && is.null(m$emc$components), TRUE)))
    stop("Supply at least two named make_emc() models, e.g. speed = ddm, choice = lba.")
  subjects <- lapply(components, function(m) levels(m$emc$data$subjects))
  ids <- unique(unlist(subjects, use.names = FALSE))
  hierarchy <- vapply(components, function(m) length(m$graph$random) > 0L, TRUE)
  if (any(!hierarchy) && (length(ids) > 1L || any(hierarchy)))
    stop("Give each component participant effects using mixed(subjects = ...).")
  prefix <- function(key, x) paste(key, x, sep = ".")
  for (m in components) {
    if (any(vapply(m$graph$random, function(b) !identical(b$grouping_variables, "subjects"), TRUE)) ||
        !length(m$graph$fixed) || !identical(m$emc$coefficients, m$graph$fixed[[1L]]$coefficient_names) ||
        (length(m$graph$random) && !setequal(m$emc$coefficients, unlist(lapply(m$graph$random, function(b) b$coefficient_names)))))
      stop("Joint components require participant effects on every sampled coefficient.")
  }
  prior <- .joint_prior(components, is.null(covariance) && all(hierarchy))
  blocks <- counts <- list()
  for (k in keys) {
    m <- components[[k]]
    spec <- list2env(as.list(m$emc), parent = emptyenv())
    spec$component <- k
    spec$index <- match(subjects[[k]], ids)
    spec$local <- match(ids, subjects[[k]])
    if (is.unsorted(spec$index))
      spec$restore_order <- order(order(spec$index[spec$data$subjects]))
    count <- integer(length(ids))
    count[spec$index] <- vapply(m$graph$factors, function(f) f$observation_count, 0L)
    counts[[k]] <- count
    provider <- m$likelihoods[[1L]]
    if (identical(spec$local, seq_along(ids)) && emc_likelihood_valid(provider$pointer))
      provider <- .component_likelihood(provider, spec)
    else provider <- .rebuild_likelihood(spec)()
    blocks[[k]] <- list(model = m, likelihood = provider)
    components[[k]] <- list(emc = spec)
  }
  spec <- new.env(parent = emptyenv())
  target <- lapply(blocks, function(b) b$model$graph$target_id)
  out <- BYOM::coefficient_model(data = data.frame(subjects = factor(ids, ids)),
    group = if (all(hierarchy)) "subjects", prior = prior,
    covariance = covariance, covariance_blocks = covariance_blocks,
    likelihood_blocks = blocks, observation_count = counts, simulator = .simulator_factory(spec),
    target_id = digest::digest(target, algo = "sha256"))
  spec$components <- components
  out$emc <- spec
  class(out) <- c("emc_joint", "emc_model", class(out))
  out
}

.joint_prior <- function(components, inherit_covariance) {
  fixed <- lapply(components, function(m) m$graph$fixed[[1L]])
  mu <- unlist(lapply(fixed, function(b) b$prior_mean), use.names = FALSE)
  V <- matrix(0, length(mu), length(mu))
  start <- 0L
  for (b in fixed) {
    j <- start + seq_along(b$prior_mean)
    V[j, j] <- b$prior_covariance
    start <- max(j)
  }
  out <- list(mean = mu, covariance = V)
  if (inherit_covariance) {
    terms <- lapply(components, function(m) {
      t <- m$graph$random
      if (length(t) != 1L || !is.null(t[[1L]]$eta) || !is.null(t[[1L]]$covariance_model))
        stop("Specify the joint covariance prior, e.g. covariance = lkj(2).")
      t[[1L]]
    })
    out$df <- unique(vapply(terms, function(t) t$df, 0))
    if (length(out$df) > 1L) stop("Components have different degrees of freedom. Specify the joint covariance prior.")
    out$scale <- unlist(Map(function(t, m)
      t$scale[match(m$emc$coefficients, t$coefficient_names)], terms, components), use.names = FALSE)
  }
  out
}

.component_likelihood <- function(provider, spec) {
  obs <- provider$observations
  obs$.component <- spec$component
  obs$.id <- paste(spec$component, obs$.id, sep = ":")
  obs$.factor <- spec$index[obs$.factor]
  provider$observations <- obs
  provider$rebuild <- .rebuild_likelihood(spec)
  provider
}

.component <- function(x, component) {
  if (is.null(component)) return(x)
  models <- x$emc$components
  if (!length(models)) stop("Use component only with a joint model.")
  if (!is.character(component) || length(component) != 1L || !component %in% names(models))
    stop("Choose a component from ", paste(names(models), collapse = ", "))
  models[[component]]
}

#' @export
sample_prior.emc_joint <- function(model, ...) {
  p <- NextMethod()
  p$emc <- model$emc
  class(p) <- c("emc_joint", "emc_joint_prior", class(p))
  p
}

#' Extract parameters from a joint model
#'
#' [draws()] uses each component's own design and prefixes parameter names
#' with the component name. Population moments include each distinct mapping
#' of a parameter once. For example, a drift rate in two conditions and a
#' questionnaire score for five items give a 7 by 7 correlation matrix per
#' draw. Each entry describes variation across participants.
#'
#' Use `formula = ~ 1` to average each parameter over its conditions before
#' calculating correlations. A formula applies to every component. Select a
#' single component to use predictors specific to its design.
#'
#' For combined and random draws on mapped scales, numbers in brackets refer
#' to rows of that component's design. A formula groups these draws by
#' participant. Coefficient draws also include participants with no trials
#' in a component.
#' @param x Posterior or prior draws from a [joint_model()].
#' @param selection,scale,formula,... As in [BYOM::draws()].
#' @param component Name supplied to [joint_model()]. Omit for the whole model.
#' @return Joint draws with chain and iteration as the first two dimensions.
#'   Population variances, covariances and correlations are under `$subjects`.
#'   Selecting one component returns its usual [BYOM::draws()] result.
#' @export
draws.emc_joint <- function(x, selection = "combined", scale = "natural",
                            formula = NULL, ..., component = NULL) {
  class(x) <- setdiff(class(x), "emc_joint")
  if (!is.null(component)) {
    .component(x, component)
    x$reports <- unname(x$reports[component])
  }
  selection <- match.arg(selection, c("combined", "fixed", "random", "mean",
                                      "variance", "covariance", "correlation"))
  if (!missing(scale)) scale <- match.arg(scale, c("natural", "linear", "coefficient"))
  if (missing(scale) && selection == "random")
    scale <- if (is.null(formula)) "coefficient" else "linear"
  a <- draws(x, selection, scale, formula, ...)
  if (!is.null(component) && scale == "coefficient") .component_coefficients(a, component, selection) else a
}

.component_coefficients <- function(a, component, selection) {
  prefix <- paste0(component, ".")
  paired <- selection %in% c("covariance", "correlation")
  subset <- function(x) {
    axis <- length(dim(x)) - paired
    labels <- dimnames(x)[[axis]]
    keep <- startsWith(sub("^mean:", "", labels), prefix)
    if (!any(keep)) return(NULL)
    if (paired) x[, , keep, keep, drop = FALSE]
    else if (axis == 4L) x[, , , keep, drop = FALSE]
    else x[, , keep, drop = FALSE]
  }
  if (is.array(a)) subset(a) else Filter(Negate(is.null), lapply(a, subset))
}
