#' Update an experimental variable between trials
#'
#' In the `functions` list of [design()] or [make_data()], use a formula
#' to calculate a value for the current trial. Use `adaptive()` when a value
#' carries over from one trial to the next.
#'
#' @param initial Starting value for each participant, group and replication.
#' @param update Formula for the next value. The variable's name in the
#'   formula refers to its current value.
#' @param when Optional one-sided formula. Update only when it evaluates to true.
#' @param by Optional grouping formula. For example, `~ condition` tracks a
#'   separate value for each condition.
#' @return A rule for a numeric trial variable.
#' @details
#' EMC2 evaluates each formula as soon as its inputs are available.
#' In the example below, EMC2 can calculate `intensity` from the current
#' `difficulty` alone. To calculate `correct`, it needs to compare the response
#' `R` with the `target`.
#'
#' Ordinary R functions run once during data preparation. Formulas produce
#' numeric columns. Comparisons match factors by label and return 1 or 0.
#'
#' Expressions support arithmetic, comparisons, `&`, `|`, `!`, `ifelse()`,
#' `is.na()`, `is.finite()`, two-argument `min()` and `max()`, and the
#' mathematical functions in [BYOM::derive()]. Use `lag(x, n = 1, default = 0)` for the
#' previous trial's value with an initial value of zero. The default is one
#' trial back and a missing initial value. Lags follow participant trial order.
#'
#' Recorded columns are used when fitting. Missing columns are reconstructed
#' from recorded outcomes. See [predict.emc()] for prediction options.
#' @examples
#' rules <- list(
#'   difficulty = adaptive(
#'     initial = 3,
#'     update = ~ difficulty + ifelse(correct, 1, -1)
#'   ),
#'   intensity = ~ difficulty * 2,
#'   correct = ~ R == target
#' )
#' # Trial 1 starts at difficulty 3 and intensity 6.
#' # If the response is correct, trial 2 starts at difficulty 4 and intensity 8.
#' @export
adaptive <- function(initial, update, when = NULL, by = NULL) {
  if (!is.numeric(initial) || length(initial) != 1L || !is.finite(initial))
    stop("Supply one finite initial value.")
  for (f in list(update, when, by))
    if (!is.null(f) && (!inherits(f, "formula") || length(f) != 2L))
      stop("Use one-sided formulas in adaptive().")
  if (is.null(update)) stop("Supply an update formula.")
  structure(list(initial = initial, update = update, when = when, by = all.vars(by)),
            class = "emc_adaptive")
}

# Resolve dependencies once. Current outcomes are available to updates and
# feedback, previous outcomes are available before generating a response.
.trial_rules <- function(functions, feedback = NULL, model = NULL) {
  rules <- Filter(Negate(is.function), functions)
  if (!length(rules)) return(NULL)
  if (!all(vapply(rules, inherits, TRUE, what = c("formula", "emc_adaptive"))))
    stop("Use a function, a one-sided formula or adaptive() for each trial variable.")
  keys <- names(rules)
  if (is.null(keys) || any(!nzchar(keys)) || anyDuplicated(names(functions)) ||
      any(.response_column(keys, model)) || any(keys %in% feedback$outputs))
    stop("Give each trial rule a unique name distinct from the response and feedback columns.")
  states <- Filter(function(x) inherits(x, "emc_adaptive"), rules)
  formulas <- rules[setdiff(keys, names(states))]
  lags <- list()
  rewrite <- function(x) {
    if (!is.call(x)) return(x)
    if (identical(x[[1L]], quote(lag))) {
      args <- match.call(function(x, n, default) NULL, x)
      if (!is.name(args$x)) stop("Use lag(column, number of trials, initial value).")
      k <- args$n %||% 1
      initial <- args$default %||% NA_real_
      if (is.call(initial) && identical(initial[[1L]], quote(`-`)) &&
          length(initial) == 2L && is.numeric(initial[[2L]])) initial <- -initial[[2L]]
      if (!is.numeric(k) || !is.finite(k) || k < 1 || k > .Machine$integer.max || k != floor(k) ||
          !(is.numeric(initial) || is.logical(initial)))
        stop("Use a positive integer lag and a numeric initial value.")
      name <- paste0(".lag", length(lags) + 1L)
      lags[[name]] <<- list(source = as.character(args$x), k = k, initial = initial)
      return(as.name(name))
    }
    as.call(c(list(x[[1L]]), lapply(as.list(x)[-1L], rewrite)))
  }
  formulas <- lapply(formulas, function(f) {
    if (length(f) != 2L) stop("Use one-sided formulas for trial variables.")
    rewrite(f[[2L]])
  })
  for (name in names(states)) {
    s <- states[[name]]
    s$update <- rewrite(s$update[[2L]])
    if (!is.null(s$when)) s$when <- rewrite(s$when[[2L]])
    states[[name]] <- s
  }
  vars <- function(x) unique(unlist(lapply(x, all.vars), use.names = FALSE))
  history <- c(vars(lapply(states, `[[`, "update")), vars(lapply(states, `[[`, "when")),
               vapply(lags, `[[`, "", "source"))
  used <- unique(c(vars(formulas), history))
  post <- c(used[.response_column(used, model)], feedback$outputs)
  if (any(vapply(states, function(s) !is.null(s$schedule), TRUE) & names(states) != "SSD"))
    stop("Use SSD as the name of a stop-signal staircase.")
  changing <- c(names(states), names(lags))
  before <- after <- static <- list()
  while (length(formulas)) {
    ready <- names(formulas)[vapply(formulas, function(x)
      !any(all.vars(x) %in% names(formulas)), TRUE)]
    if (!length(ready)) stop("Cyclic trial formulas: ", paste(names(formulas), collapse = ", "))
    for (name in ready) {
      expr <- formulas[[name]]
      inputs <- all.vars(expr)
      if (any(inputs %in% post)) {
        after[[name]] <- expr
        post <- c(post, name)
      } else if (any(inputs %in% changing)) {
        before[[name]] <- expr
        changing <- c(changing, name)
      } else static[[name]] <- expr
    }
    formulas[ready] <- NULL
  }
  by <- unique(unlist(lapply(states, `[[`, "by")))
  if (any(by %in% c(changing,post) | .response_column(by, model)))
    stop("Group adaptive variables by fixed trial columns.")
  if (any(names(lags) %in% keys))
    stop("Names beginning with .lag are reserved for trial lags.")
  list(states = states, before = before, after = after, static = static, lags = lags,
       inputs = setdiff(used, c(keys, names(lags))), ordered = any(history %in% post))
}

# Comparisons between factors use labels, even when their level orders differ.
# Translate labels once. Native responses use the order declared in Rlevels.
.rule_plan <- function(rules, data) {
  inputs <- rules$inputs
  missing <- setdiff(inputs, names(data))
  if (length(missing)) stop("Missing trial inputs: ", paste(missing, collapse = ", "))
  labels <- unique(c(levels(data$R), unlist(lapply(data[inputs], function(x)
    if (is.factor(x)) levels(x) else if (is.character(x)) unique(x)), use.names = FALSE)))
  labels <- labels[!is.na(labels)]
  translate <- function(x) {
    if (is.character(x)) {
      # A label may be absent for one participant.
      if (!x %in% labels) labels <<- c(labels, x)
      return(match(x, labels))
    }
    if (!is.call(x)) return(x)
    as.call(c(list(x[[1L]]), lapply(as.list(x)[-1L], translate)))
  }
  values <- lapply(data[inputs], function(x) {
    if (is.factor(x) || is.character(x)) match(as.character(x), labels)
    else as.numeric(x)
  })
  for (key in c("static", "before", "after")) rules[[key]] <- lapply(rules[[key]], translate)
  for (name in names(rules$states)) {
    s <- rules$states[[name]]
    s$update <- translate(s$update)
    if (!is.null(s$when)) s$when <- translate(s$when)
    if (!all(s$by %in% names(data)) || anyNA(data[s$by]))
      stop("Supply complete grouping columns for ", name)
    s$group <- if (length(s$by)) vctrs::vec_group_id(data[s$by]) else rep.int(1L, nrow(data))
    if (name == "SSD" && !is.null(data$SSD)) s$group[is.infinite(data$SSD)] <- 0L
    rules$states[[name]] <- s
  }
  rules$data <- matrix(as.numeric(unlist(values, use.names = FALSE)), nrow(data), length(values))
  rules
}

.rule_outputs <- function(rules) c(names(rules$states), names(rules$before), names(rules$after))

# A fitted column takes precedence over reconstructing it from recorded trials.
.recorded_rules <- function(data, rules) {
  outputs <- c(names(rules$static), .rule_outputs(rules))
  missing <- setdiff(outputs, names(data))
  if (!length(missing)) return(data)
  rules$inputs <- union(rules$inputs, intersect(outputs, names(data)))
  for (key in c("static", "before", "after", "states"))
    rules[[key]] <- rules[[key]][intersect(names(rules[[key]]), missing)]
  # Both callers order the trials by participant before building the design.
  rows <- split(seq_len(nrow(data)), data$subjects, drop = TRUE)
  values <- do.call(rbind, lapply(rows, function(i)
    replay_trials(.rule_plan(rules, data[i, , drop = FALSE]))))
  data[colnames(values)] <- as.data.frame(values)
  data
}

# Run ordinary functions needed by trial rules before expanding accumulators.
# Static formulas are computed only once, including during prediction.
.trial_data <- function(data, design) {
  rules <- design$rules
  if (!length(rules)) return(data)
  use <- unique(c(rules$inputs, unlist(lapply(rules$states, `[[`, "by"))))
  for (name in intersect(names(design$Ffunctions), setdiff(use, names(data))))
    data[[name]] <- design$Ffunctions[[name]](data)
  if (length(rules$static)) {
    rules$states <- rules$lags <- rules$before <- rules$after <- list()
    rules$inputs <- setdiff(unique(unlist(lapply(rules$static, all.vars))), names(rules$static))
    data <- .recorded_rules(data, rules)
  }
  data
}
