.ordered_parameters <- function(design, data) {
  model <- design$model()
  if (is.null(data)) {
    data <- minimal_design(design, drop_subjects = FALSE, drop_R = FALSE,
                           add_acc = FALSE, do_functions = FALSE, verbose = FALSE)
  } else {
    data <- .align_responses(data, design, model)
  }
  rows <- .reporting_rows(data, design, model)
  designs <- attr(rows, "designs")
  responses <- nlevels(rows$lR)
  first <- seq.int(1L, nrow(rows), by = responses)
  parameters <- c("location", "scale")
  # Definitions are in dependency order. Follow them back to the actual designs.
  for (name in rev(names(design$formulas$derived)))
    if (name %in% parameters)
      parameters <- union(parameters, all.vars(design$formulas$derived[[name]]$expr))
  for (name in parameters) {
    # Identical design rows share a compressed row ID.
    id <- attr(designs[[name]], "expand")
    if (any(id != rep(id[first], each = responses)))
      stop("Ordinal ", name, " must be the same for all responses within a trial. ",
           "Only cut points can vary by response.", call. = FALSE)
  }
  coefficients <- attr(rows, "sampled_p_names")
  setNames(numeric(length(coefficients)), coefficients)
}

.ordered_cut_formula <- function(form, da) {
  lhs <- as.character(stats::terms(form)[[2]])
  rhs_terms <- attr(stats::terms(form), "term.labels")
  has_intercept <- attr(stats::terms(form), "intercept") != 0
  if (length(rhs_terms) == 0 && has_intercept && nlevels(da$lR) > 1L) {
    new_form <- stats::as.formula(paste0(lhs, " ~ 0 + lR"), env = environment(form))
    return(new_form)
  }
  form
}

.ordered_cut_data <- function(da) {
  lR_levels <- levels(da$lR)
  if (length(lR_levels) < 2) {
    stop("Ordered models require at least two response levels.")
  }

  cut_levels <- lR_levels[-length(lR_levels)]
  lR_values <- as.character(da$lR)
  lR_values[lR_values == lR_levels[length(lR_levels)]] <- cut_levels[length(cut_levels)]
  da$lR <- factor(lR_values, levels = cut_levels)
  da
}

# Each trial has one latent distribution and K - 1 finite thresholds.
.ordered_channels <- function(model, levels) {
  n <- length(levels) - 1L
  model$cuts <- if (n == 1L) "cut" else paste0("cut", seq_len(n))
  if (n == 1L) return(model)
  cuts <- model$cuts
  if (model$transform$func["cut"] != "identity")
    stop("Ordered thresholds use a free first cut and log gaps.")
  split_cut <- function(x) {
    if ("cut" %in% names(x))
      x <- c(x[names(x) != "cut"], setNames(rep(x["cut"], n), cuts))
    x
  }
  model$p_types <- split_cut(model$p_types)
  model$transform <- lapply(model$transform, split_cut)
  model$transform$func[cuts[-1L]] <- "exp"
  model$transform$lower[cuts[-1L]] <- 0
  A <- diag(n)
  A[lower.tri(A)] <- 1
  dimnames(A) <- list(cuts, cuts)
  model$transform$post_transform <- A
  limits <- model$bound$minmax
  limits <- limits[, c(setdiff(colnames(limits), "cut"), rep("cut", n)), drop = FALSE]
  colnames(limits)[colnames(limits) == "cut"] <- cuts
  model$bound$minmax <- limits
  model$bound$exception <- split_cut(model$bound$exception)
  model
}

# The formula still uses the response factor for contrasts and coefficient names.
# After building it, keep just one row per trial and one design per threshold.
.ordered_rows <- function(data, designs, cuts) {
  first <- seq.int(1L, nrow(data), by = length(cuts) + 1L)
  take <- function(x, offset = 0L) {
    id <- attr(x, "expand")[first + offset]
    keep <- unique(id)
    out <- x[keep, , drop = FALSE]
    attr(out, "assign") <- attr(x, "assign")
    attr(out, "expand") <- match(id, keep)
    out
  }
  thresholds <- lapply(seq_along(cuts), function(i) take(designs$cut, i - 1L))
  others <- lapply(designs[names(designs) != "cut"], take)
  data <- data[first, setdiff(names(data), c("lR", "lM", "winner")), drop = FALSE]
  attr(data, "rows_per_trial") <- 1L
  attr(data, "designs") <- append(others, setNames(thresholds, cuts), match("cut", names(designs)) - 1L)
  data
}

.ordered_model <- function(link = c("probit", "logit")) {
  link <- match.arg(link)

  list(
    type = "ORDERED",
    c_name = switch(link, probit = "ORDERED_PROBIT", logit = "ORDERED_LOGIT"),
    p_types = c("location" = 0, "scale" = log(1), "cut" = 0),
    sampled_by_default = "cut",
    transform = list(func = c(location = "identity", scale = "exp", cut = "identity")),
    bound = list(minmax = cbind(location = c(-Inf, Inf), scale = c(0, Inf), cut = c(-Inf, Inf)))
  )
}

#' Ordered Probit Response Model
#'
#' Ordered responses based on a latent Gaussian evidence variable. Binary
#' response models are the 2-category special case.
#'
#' Model parameters are:
#'    location (unbounded),
#'    scale (log scale), and
#'    cut (first threshold free, remaining thresholds modeled as positive increments).
#'
#' With `cut ~ 1`, there are `K - 1` thresholds for `K` categories in
#' response level order. For three categories, `draws(fit, scale = "linear")`
#' gives the first threshold and the log gap. On the natural scale,
#' `cut1` and `cut2` are the thresholds themselves. For example, coefficients
#' of `-0.5` and `log(1.5)` give thresholds of `-0.5` and `1`.
#' Binary models have one threshold named `cut`.
#'
#' @return A model list with all the necessary functions to sample
#' @examples
#' dord <- design(
#'   Rlevels = c("left", "right"),
#'   factors = list(subjects = 1, S = c("left", "right")),
#'   formula = list(location ~ 0 + S, scale ~ 1, cut ~ 1),
#'   matchfun = function(d) d$S == d$lR,
#'   constants = c(scale = log(1)),
#'   model = ordered_probit
#' )
#' @export
ordered_probit <- function() {
  .ordered_model("probit")
}

#' Ordered Logit Response Model
#'
#' Ordered responses based on a latent logistic evidence variable. Binary
#' response models are the 2-category special case.
#'
#' The `scale` parameter is the latent logistic scale. As in [ordered_probit()],
#' `draws()` reports the thresholds on the natural scale and the first
#' threshold followed by log gaps on the linear scale.
#'
#' @return A model list with all the necessary functions to sample
#' @examples
#' dord <- design(
#'   Rlevels = c("left", "right"),
#'   factors = list(subjects = 1, S = c("left", "right")),
#'   formula = list(location ~ 0 + S, scale ~ 1, cut ~ 1),
#'   matchfun = function(d) d$S == d$lR,
#'   constants = c(scale = log(1)),
#'   model = ordered_logit
#' )
#' @export
ordered_logit <- function() {
  .ordered_model("logit")
}
