fill_transform <- function(transform, model, p_vector,
                           supported=c("identity","exp","pnorm"),
                           has_lower=c("exp","pnorm"),has_upper=c("pnorm"),
                           is_pre = FALSE){
  if(!is.null(transform)){
    if (!all(transform$func %in% supported)){
      stop("Only ", paste(supported, collapse = ", "), " transforms supported")
    }
    if(!is_pre){
      if (!all(names(transform$func) %in% names(model()$p_types)))stop("func transform on parameter not in the model p_types")
      if (!all(names(transform$lower) %in% names(model()$p_types)))stop("lower transform on parameter not in the model p_types")
      if (!all(names(transform$upper) %in% names(model()$p_types)))stop("upper transform on parameter not in the model p_types")
    } else{
      if (!all(names(transform$func) %in% names(p_vector))) stop("pre_transform on parameter not in the sampled_pars")
      if (!all(names(transform$lower) %in% names(p_vector))) stop("pre_transform lower on parameter not in the model p_types")
      if (!all(names(transform$upper) %in% names(p_vector))) stop("pre_transform upper on parameter not in the model p_types")
    }
  }
  model_list <- model()
  p_names <- names(model_list$p_types)
  if(is_pre){
    p_names <- names(p_vector)
  }
  filled_func <- filled_lower <- filled_upper <- setNames(rep(NA, length(p_names)), p_names)
  # First update from the model
  if(is_pre){
    filled_func[names(model_list$pre_transform$func)] <- model_list$pre_transform$func
    filled_lower[names(model_list$pre_transform$lower)] <- model_list$pre_transform$lower
    filled_upper[names(model_list$pre_transform$upper)] <- model_list$pre_transform$upper
  } else{
    filled_func[names(model_list$transform$func)] <- model_list$transform$func
    filled_lower[names(model_list$transform$lower)] <- model_list$transform$lower
    filled_upper[names(model_list$transform$upper)] <- model_list$transform$upper
  }
  # Now updates from the user transform (they override the model)
  filled_func[names(transform$func)] <- transform$func
  filled_lower[names(transform$lower)] <- transform$lower
  filled_upper[names(transform$upper)] <- transform$upper

  # Now fill in remainers
  filled_func[is.na(filled_func)] <- "identity"
  filled_lower[is.na(filled_lower) & (filled_func %in% has_lower)] <- 0
  filled_upper[is.na(filled_upper) & (filled_func %in% has_upper)] <- 1
  # Remainers must be identity and have no bounds
  filled_lower[is.na(filled_lower)] <- -Inf
  filled_upper[is.na(filled_upper)] <- Inf
  return(list(func=filled_func,lower=filled_lower,upper=filled_upper))
}

fill_bound <- function(bound, model) {
  filled_bound <- model()$bound
  if (!is.null(bound)) {
    if (names(bound)[1] != "minmax")
      stop("first entry of bound must be named minmax")
    if (!all(colnames(bound$minmax) %in% names(model()$p_types)))
      stop("minmax column names must correspond to parameter types")
    if (!is.null(bound$exception) && (!all(names(bound$exception) %in% names(model()$p_types)))) {
      stop("exception names must correspond to parameter types")
    }
    ## minmax
    mm_filled <- filled_bound$minmax  # existing default
    mm_bound  <- bound$minmax         # user-specified
    new_cols <- setdiff(colnames(mm_bound), colnames(mm_filled))
    if (length(new_cols)) {
      mm_filled <- cbind(mm_filled,
                         mm_bound[, new_cols, drop = FALSE])
    }
    # overlapping columns: overwrite defaults with user values
    common_cols <- intersect(colnames(mm_bound), colnames(mm_filled))
    if (length(common_cols)) {
      mm_filled[, common_cols] <- mm_bound[, common_cols, drop = FALSE]
    }

    filled_bound$minmax <- mm_filled
    # exceptions
    if (!is.null(bound$exception)) {
      fe <- filled_bound$exception
      be <- bound$exception
      # override or append: user values win
      fe[names(be)] <- be
      filled_bound$exception <- fe
    }

    filled_bound
  }
  filled_bound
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
  designs <- BYOM::parameter_designs(get_designs_expanded(data), outputs = names(model$p_types))
  map_parameters(p[, coefficient_names, drop = FALSE], designs,
                 attr(data, "constants"), model$bound, model$transform,
                 model$pre_transform, max(1L, nlevels(data$lR)))
}

verbal_dm <- function(design) {
  maps <- attr(sampled_pars(design, add_da = TRUE, doMap = TRUE), "map")
  numeric_maps <- attr(sampled_pars(design, doMap = TRUE), "map")
  model <- design$model()
  for (name in names(maps)) {
    map <- maps[[name]]
    coefficients <- colnames(numeric_maps[[name]])
    labels <- setdiff(colnames(map), coefficients)
    equations <- vapply(seq_len(nrow(map)), function(i) {
      weights <- as.numeric(map[i, coefficients, drop = TRUE])
      terms <- coefficients
      for (j in seq_along(terms)) {
        link <- model$pre_transform$func[terms[j]]
        if (length(link) && !is.na(link) && link != "identity")
          terms[j] <- paste0(link, "(", terms[j], ")")
      }
      equation <- paste(paste0(format(weights[weights != 0], digits = 3), " * ",
                                terms[weights != 0]), collapse = " + ")
      if (!nzchar(equation)) equation <- "0"
      link <- model$transform$func[name]
      if (length(link) && !is.na(link) && link != "identity")
        equation <- paste0(link, "(", equation, ")")
      equation
    }, character(1L))
    cat("$", name, "\n", sep = "")
    print(data.frame(map[, labels, drop = FALSE], equation = equations), row.names = FALSE)
  }
  invisible(maps)
}
