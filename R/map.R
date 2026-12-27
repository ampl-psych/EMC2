fill_transform <- function(transform, model, p_vector,
                           supported = c("identity", "exp", "pnorm"),
                           has_lower = c("exp", "pnorm"), has_upper = c("exp", "pnorm"),
                           is_pre = FALSE) {
  model <- model()
  parameters <- if (is_pre) names(p_vector) else names(model$p_types)
  fields <- c("func", "lower", "upper")
  declared <- unique(unlist(lapply(transform[fields], names), use.names = FALSE))
  if (any(!declared %in% parameters))
    stop("Unknown transform parameter: ", paste(setdiff(declared, parameters), collapse = ", "))
  if (any(!transform$func %in% supported))
    stop("Only ", paste(supported, collapse = ", "), " transforms supported")
  out <- setNames(rep(list(setNames(rep(NA, length(parameters)), parameters)), length(fields)), fields)
  defaults <- if (is_pre) model$pre_transform else model$transform
  for (specification in list(defaults, transform)) for (field in fields)
    out[[field]][names(specification[[field]])] <- specification[[field]]
  out$func[is.na(out$func)] <- "identity"
  out$lower[is.na(out$lower) & out$func %in% has_lower] <- 0
  out$upper[is.na(out$upper) & out$func %in% has_upper] <- 1
  out$lower[is.na(out$lower)] <- -Inf
  out$upper[is.na(out$upper)] <- Inf
  out
}

fill_bound <- function(bound, model) {
  model <- model()
  out <- model$bound
  if (is.null(bound)) return(out)
  if (is.null(bound$minmax)) stop("bound must contain a minmax matrix")
  declared <- union(colnames(bound$minmax), names(bound$exception))
  if (any(!declared %in% names(model$p_types)))
    stop("Unknown bound parameter: ", paste(setdiff(declared, names(model$p_types)), collapse = ", "))
  added <- setdiff(colnames(bound$minmax), colnames(out$minmax))
  if (length(added)) out$minmax <- cbind(out$minmax, bound$minmax[, added, drop = FALSE])
  out$minmax[, colnames(bound$minmax)] <- bound$minmax
  out$exception[names(bound$exception)] <- bound$exception
  out
}

mapped_parameters <- function(p, data, model) {
  coefficient_names <- attr(data, "sampled_p_names")
  if (is.null(dim(p))) {
    if (is.null(names(p))) names(p) <- coefficient_names
    p <- matrix(p, 1L, dimnames = list(NULL, names(p)))
  } else p <- as.matrix(p)
  if (is.null(colnames(p)) && ncol(p) == length(coefficient_names))
    colnames(p) <- coefficient_names
  if (!all(coefficient_names %in% colnames(p)))
    stop("Parameters must contain coefficients: ", paste(coefficient_names, collapse = ", "))
  designs <- get_designs_expanded(data)[names(model$p_types)]
  block <- .rows_per_trial(data)
  map_parameters(p[, coefficient_names, drop = FALSE], designs,
                 attr(data, "constants"), model$bound, model$transform,
                 model$pre_transform, data, .prepare_trend(model$trend, block), block)
}

verbal_dm <- function(design) {
  pars <- sampled_pars(design, add_da = TRUE, doMap = TRUE)
  maps <- attr(pars, "map")
  multipliers <- attr(pars, "multipliers")
  model <- design$model()
  for (name in names(maps)) {
    if (name %in% names(design$formulas$derived)) {
      cat(.formula_label(design$Flist[[name]]), "\n")
      next
    }
    map <- maps[[name]]
    coefficients <- colnames(map)[!is.na(attr(map, "assign"))]
    labels <- setdiff(colnames(map), coefficients)
    equations <- vapply(seq_len(nrow(map)), function(i) {
      weights <- as.numeric(map[i, coefficients, drop = TRUE])
      terms <- coefficients
      for (j in seq_along(terms)) {
        link <- model$pre_transform$func[terms[j]]
        if (length(link) && !is.na(link) && link != "identity")
          terms[j] <- paste0(link, "(", terms[j], ")")
        if (length(multipliers[[coefficients[j]]]))
          terms[j] <- paste(c(terms[j], multipliers[[coefficients[j]]]), collapse = " * ")
      }
      equation <- paste(paste0(format(weights[weights != 0], digits = 3), " * ",
                                terms[weights != 0]), collapse = " + ")
      if (!nzchar(equation)) equation <- "0"
      link <- model$transform$func[name]
      if (length(link) && !is.na(link) && link != "identity")
        equation <- paste0(link, "(", equation, ")")
      if (name %in% model$cuts[-1L])
        equation <- paste(model$cuts[match(name, model$cuts) - 1L], "+", equation)
      equation
    }, character(1L))
    cat("$", name, "\n", sep = "")
    print(data.frame(map[, labels, drop = FALSE], equation = equations), row.names = FALSE)
  }
  invisible(maps)
}
