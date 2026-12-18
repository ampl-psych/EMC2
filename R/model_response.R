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

is_choice_only_model_type <- function(x) {
  model_type(x) %in% c("ORDERED", "MULTINOMIAL")
}

# Reorder by label before storing trials or interpreting numeric simulation codes.
.align_responses <- function(data, design, model) {
  labels <- design$Rlevels
  if (!is.null(model$custom)) {
    for (name in setdiff(model$custom$outcomes, "R")) {
      y <- data[[name]]
      if (!is.null(y) && !is.numeric(y) && !is.logical(y))
        stop("Use numeric data for ", name, " or R for a categorical response.")
    }
    if (!"R" %in% model$custom$outcomes) return(data)
  }
  if (is.null(labels) || model$type == "CDM") return(data)
  responses <- names(data)[.response_column(names(data))]
  if (!is.null(model$custom)) responses <- intersect("R", responses)
  for (name in responses[startsWith(responses, "R")]) {
    x <- data[[name]]
    if (identical(levels(x), labels) && !is.ordered(x)) next
    y <- factor(x, levels = labels, ordered = FALSE)
    if (any(is.na(y) & !is.na(x))) stop("Unknown response in ", name, ". Check Rlevels.")
    data[[name]] <- y
  }
  data
}

.rows_per_trial <- function(data) attr(data, "rows_per_trial", exact = TRUE) %||% 1L

# One design row per active or potential response.
model_expand_rows <- function(data, model, matchfun = NULL, simulate = FALSE) {
  model <- .model_list(model)
  choice <- is_choice_only_model_type(model)
  if (!choice && is.null(model$spec)) return(data)
  labels <- levels(data$R)
  if (!length(labels)) stop("Specify response levels.")
  custom <- identical(model$type, "AccumulatR")
  ids <- if (choice) labels else names(model$spec$prep$accumulators)
  rows <- rep(seq_len(nrow(data)), each = length(ids))
  data <- data[rows, , drop = FALSE]
  attr(data, "rows_per_trial") <- length(ids)
  rownames(data) <- NULL
  if (!choice) data$racer <- factor(rep_len(ids, nrow(data)), levels = ids)
  if (custom && is.null(model$ss_info)) {
    data$lR <- data$racer
  } else {
    # The stop parameters use the first response's design.
    options <- if (custom) c(labels, labels[1L]) else labels
    data$lR <- factor(rep_len(options, nrow(data)), levels = labels)
    if (custom) {
      delay <- data$SSD %||% Inf
      data$component <- ifelse(is.finite(delay), "signal", "go")
      delayed <- data$racer == "stop" | data$lR %in% model$ss_info$signal
      data$onset <- ifelse(delayed & is.finite(delay), delay, 0)
    } else if (!choice && !is.null(data$RACE)) data$component <- as.character(data$RACE)
    if (!simulate) data$winner <- data$lR == data$R & !is.na(data$R)
    if (any(startsWith(names(data), "lS"))) {
      columns <- paste0("lS", labels)
      if (!all(columns %in% names(data))) stop("Provide one lS column per response.")
      data$lSmagnitude <- numeric(nrow(data))
      for (label in labels) {
        take <- data$lR == label
        data$lSmagnitude[take] <- as.numeric(as.character(data[[paste0("lS", label)]][take]))
      }
    }
  }
  if (!is.null(matchfun)) {
    data$lM <- matchfun(data)
    if (!is.factor(data$lM)) data$lM <- factor(data$lM)
  }
  if ((choice || simulate) && is.null(data$rt)) data$rt <- NA_real_
  data
}
