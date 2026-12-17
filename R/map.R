# do_transform <- function(pars, transform)
# {
#   isexp    <- transform$func[colnames(pars)] == "exp"
#   isprobit <- transform$func[colnames(pars)] == "pnorm"
#
#   ## exp link:  lower + exp(real)
#   pars[, isexp] <- sweep(
#     exp(pars[, isexp, drop = FALSE]), 2,
#     transform$lower[colnames(pars)[isexp]], "+")
#
#   ## probit link: lower + (upper‑lower) * pnorm(real)
#   pars[, isprobit] <- sweep(
#     sweep(pnorm(pars[, isprobit, drop = FALSE]), 2,
#           transform$upper[colnames(pars)[isprobit]] -
#             transform$lower[colnames(pars)[isprobit]], "*"),
#     2, transform$lower[colnames(pars)[isprobit]], "+")
#   pars
# }



do_pre_transform <- function(p_vector, transform)
{
  isexp    <- transform$func[names(p_vector)] == "exp"
  isprobit <- transform$func[names(p_vector)] == "pnorm"

  ## exp link
  p_vector[isexp] <- transform$lower[names(p_vector)[isexp]] + exp(p_vector[isexp])

  ## probit link
  p_vector[isprobit] <- transform$lower[names(p_vector)[isprobit]] +
    (transform$upper[names(p_vector)[isprobit]] -
       transform$lower[names(p_vector)[isprobit]]) *
    pnorm(p_vector[isprobit])
  p_vector
}


# This form used in random number generation
do_bound <- function(pars,bound, lR = NULL) {
  tpars <- t(pars[,colnames(bound$minmax),drop=FALSE])
  ok <- tpars > bound$minmax[1,] & tpars < bound$minmax[2,]
  if (!is.null(bound$exception)) ok[names(bound$exception),] <-
    ok[names(bound$exception),] |
    (tpars[names(bound$exception),] == bound$exception)
  bound <- colSums(ok) == nrow(ok)
  if(!is.null(lR)){
    lvl <- length(unique(lR))
    bound <- rep(colSums(matrix(bound, lvl)) == lvl, each = lvl)
  }
  return(bound)
}

# This form used in make_data
fix_bound <- function(pars,bound, lR = NULL,fix=FALSE) {
  # SM: Only consider bounds of parameters that are actually in pars
  # When we move to the oo_refactor we can apply the full bound to all parameters
  bound$minmax <- bound$minmax[,colnames(bound$minmax) %in% colnames(pars), drop=FALSE]
  tpars <- t(pars[,colnames(bound$minmax),drop=FALSE])
  oklo <- tpars >= bound$minmax[1,]
  okhi <- tpars <= bound$minmax[2,]
  if (!is.null(bound$exception)) {
    # SM: Only consider bounds of parameters that are actually in pars
    # When we move to the oo_refactor we can apply the full bound to all parameters
    bound$exception <- bound$exception[names(bound$exception) %in% colnames(pars)]
    exception <- tpars[names(bound$exception),] == bound$exception
    oklo[names(bound$exception),] <- oklo[names(bound$exception),] | exception
    okhi[names(bound$exception),] <- okhi[names(bound$exception),] | exception
  }
  bounds <- colSums(oklo&okhi) == nrow(oklo)

  if (fix) {
    for (i in colnames(bound$minmax)) {
      pars[!oklo[i,],i] <- bound$minmax[1,i]
      pars[!okhi[i,],i] <- bound$minmax[2,i]
    }
    bounds[] <- TRUE
  }

  if(!is.null(lR)){
    lvl <- length(unique(lR))
    bounds <- rep(colSums(matrix(bounds, lvl)) == lvl, each = lvl)
  }
  attr(pars,"ok") <- bounds
  return(pars)
}

# This form used in get_pars
add_bound <- function(pars,bound, lR = NULL) {
  attr(pars, "ok") <- do_bound(pars,bound, lR = lR)
  pars
}


#### Functions to look at parameters ----

#### Functions to look at parameters ----

make_pmat <- function(p_vector,design)
  # puts vector form of p_vector into matrix form
{
  ss <- design$Ffactors$subjects
  out <- matrix(rep(p_vector,each=length(ss)),nrow=length(ss),
         dimnames=list(ss,names(p_vector)))
  if(is.null(colnames(out))){
    colnames(out) <- names(sampled_pars(design))
  }
  return(out)
}

add_constants <- function(p,constants)
{
  if (is.null(constants)) return(p)
  if (is.matrix(p)) {
    nams <- c(dimnames(p)[[2]],names(constants))
    p <- cbind(p,matrix(rep(constants,each=dim(p)[1]),nrow=dim(p)[1]))
    dimnames(p)[[2]] <- nams
    return(p)
  } else{
    return(c(p,constants))
  }

}

add_recalculated_pars <- function(pmat, model, cnams){
  modifiers <- unlist(lapply(strsplit(cnams,"_"),function(x){paste0(x[-1], collapse = "_")}))
  par_names <- colnames(pmat)
  unq_pars <- unique(par_names)
  par_table <- table(par_names)
  counts <- lapply(par_table, function(x) return(1:x))
  combn <- do.call(expand.grid, counts)
  colnames(combn) <- names(par_table)

  out <- list()
  modfs <- list()
  for(r in 1:nrow(combn)){
    pmat_in <- matrix(NA, nrow = nrow(pmat), ncol = length(unq_pars))
    colnames(pmat_in) <- unq_pars
    cur_modifiers <- setNames(numeric(length(unq_pars)), unq_pars)
    for(par in unq_pars){
      pmat_in[,par] <- pmat[,which(colnames(pmat) == par)[combn[r,par]]]
      cur_modifiers[par] <- modifiers[which(colnames(pmat) == par)[combn[r,par]]]
    }
    added <- model()$Ttransform(pmat_in)
    added <- added[, !(colnames(added) %in% colnames(pmat_in)), drop = F]
    attr(added, "ok") <- NULL
    out[[r]] <- added
    modfs[[r]] <- cur_modifiers
  }
  m_out <- matrix(0, nrow = nrow(pmat), ncol = 0)
  if(ncol(out[[1]]) == 0) return(NULL)
  for(i in 1:ncol(out[[1]])){
    cur_par <- lapply(out, function(x) x[,i, drop = F])
    not_dups <- !duplicated(cur_par)
    cur_combn <- combn[not_dups,]
    pars_vary <- colnames(cur_combn)[colMeans(cur_combn) != 1]
    to_add <- do.call(cbind, cur_par[not_dups])
    cur_modfs <- modfs[not_dups]
    fnams <- sapply(cur_modfs, function(x) paste0(unique(unlist(strsplit(x[pars_vary], split = "_"))), collapse = "_"))
    if(!all(fnams == "")) colnames(to_add) <- paste0(colnames(to_add)[1], "_", fnams)
    m_out <- cbind(m_out, to_add)
  }
  return(m_out)
}

get_p_types <- function(nams, reverse = FALSE){
  if(reverse){
    out <- unlist(lapply(strsplit(nams,"_"),function(x){x[[-1]]}))
  } else{
    out <- unlist(lapply(strsplit(nams,"_"),function(x){x[[1]]}))
  }
  return(out)
}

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



generate_design_equations <- function(design_matrix,
                                      factor_cols = NULL,
                                      numeric_cols = NULL,
                                      transform,
                                      pre_transform,
                                      trend) {
  # 1. If user hasn't specified which columns are factors or numeric, guess:
  if (is.null(factor_cols)) {
    # We'll assume anything that is a factor or character is a "factor column"
    factor_cols <- names(design_matrix)[
      sapply(design_matrix, function(x) is.factor(x) || is.character(x))
    ]
  }
  if (is.null(numeric_cols)) {
    # We'll assume everything that is numeric is for the design (contrast) columns
    numeric_cols <- names(design_matrix)[
      sapply(design_matrix, is.numeric)
    ]
  }

  formatted_trends <- verbal_trend(trend)
  for (j in rev(seq_along(trend$bases))) {
    base <- trend$bases[[j]]
    if (base$phase != "premap") next
    colnames(design_matrix)[colnames(design_matrix) == base$target_parameter] <- names(formatted_trends)[j]
    numeric_cols[numeric_cols == base$target_parameter] <- names(formatted_trends)[j]
  }

  # 2. Build the "equation" strings from numeric cols
  make_equation_string <- function(row_i) {
    eq_terms <- c()
    for (colname in numeric_cols) {
      new_name <- colname
      if(colname %in% names(pre_transform)){
        cur_trans <- pre_transform[colname]
        if(cur_trans != "identity"){
          new_name <- paste0(cur_trans, "(", colname, ")")
        }
      }
      val <- as.numeric(row_i[[colname]])
      # Skip zeros
      if (abs(val) < 1e-15) next

      # If val is exactly +1 or -1, skip numeric part:
      if (abs(val - 1) < 1e-15) {
        # val == +1
        term_str <- paste0("+ ", new_name)
      } else if (abs(val + 1) < 1e-15) {
        # val == -1
        term_str <- paste0("- ", new_name)
      } else {
        # Some other numeric coefficient => e.g. "+ 0.5 * col"
        sign_str <- ifelse(val >= 0, "+ ", "- ")
        term_str <- paste0(sign_str, format(abs(val), digits = 3), " * ", new_name)
      }
      eq_terms <- c(eq_terms, term_str)
    }

    if (length(eq_terms) == 0) {
      # If everything was zero
      return("0")
    }

    # Combine eq_terms
    eq_string <- paste(eq_terms, collapse = " ")
    # Remove the leading '+ ' if present
    sub("^\\+ ", "", eq_string)
  }
  # 3. Compute the equation string for each row
  eq_strings <- apply(design_matrix, 1, make_equation_string)

  # 4. Determine the widths needed for each factor column
  #    so everything lines up in columns nicely.
  col_widths <- sapply(factor_cols, function(fc) {
    # The width must accommodate either the column name or the largest factor level
    max(nchar(fc), max(nchar(as.character(design_matrix[[fc]])), na.rm = TRUE))
  })

  # We'll label the final column as "Equation"
  eq_header <- ""

  # 5. Print the header row
  #    E.g. if factor_cols = c("S", "E"), we do:
  #    " S     E    : Equation"
  factor_header_str <- paste(mapply(function(fc, w) {
    sprintf("%-*s", w, fc)   # left-justify the column name
  }, factor_cols, col_widths),
  collapse = "  ")

  cat("  ", factor_header_str, "  ", eq_header, "\n", sep="")

  # Premap terms are already in the design matrix.
  for (phase in c("pretransform", "posttransform")) {
    if (phase == "posttransform" && transform != "identity")
      eq_strings <- paste0(transform, "(", eq_strings, ")")
    for (j in seq_along(trend$bases)) {
      base <- trend$bases[[j]]
      if (base$phase != phase) next
      term <- names(formatted_trends)[j]
      eq_strings <- if (base$type == "identity") rep(term, length(eq_strings)) else
        paste0(eq_strings, " + ", term)
    }
  }

  # 6. Print each row: factor columns in their spaces, then ": <equation>"
  for (i in seq_len(nrow(design_matrix))) {
    row_factor_str <- paste(mapply(function(fc, w) {
      # Each factor value is left-justified in the same width as the header
      sprintf("%-*s", w, as.character(design_matrix[[fc]][i]))
    }, factor_cols, col_widths),
    collapse = "  ")

    if(row_factor_str == '') row_factor_str = 'intercept'

    cat(" ", row_factor_str, "  : ", eq_strings[i], "\n", sep="")
  }

  if(length(formatted_trends)>0) {
    cat(" Trends: ", '\n', sep='')
    for(formatted_trend in formatted_trends) {
      cat(" ", formatted_trend, '\n', sep='')
    }
  }
}


add_transforms_to_trend_pnames <- function(trend, transforms, pre_transforms) {
  decorate <- function(pnames) {
    for (i in seq_along(pnames)) {
      pname <- pnames[i]
      # pre_transform first
      if (pname %in% names(pre_transforms)) {
        cur <- pre_transforms[[pname]]
        if (!is.null(cur) && cur != "identity") {
          new_pname <- paste0(cur, "(", pname, ")")
          # also update the transform key so the outer transform wraps correctly
          if (pname %in% names(transforms))
            names(transforms)[names(transforms) == pname] <<- new_pname
          pnames[i] <- new_pname
          pname     <- new_pname
        }
      }
      # then transform
      if (pname %in% names(transforms)) {
        cur <- transforms[[pname]]
        if (!is.null(cur) && cur != "identity")
          pnames[i] <- paste0(cur, "(", pname, ")")
      }
    }
    pnames
  }

  for (kid in names(trend$kernels))
    trend$kernels[[kid]]$pnames <- decorate(trend$kernels[[kid]]$pnames)
  for (i in seq_along(trend$bases))
    trend$bases[[i]]$pnames <- decorate(trend$bases[[i]]$pnames)

  trend
}


verbal_dm <- function(design){
  map <- attr(sampled_pars(design, add_da = TRUE, doMap = TRUE), "map")
  map_no_da <- attr(sampled_pars(design, doMap = TRUE), "map")
  model <- design$model()
  transforms <- model$transform$func
  pre_transforms <- model$pre_transform$func
  trend_all <- model$trend

  if(!is.null(trend_all)) trend_all <- add_transforms_to_trend_pnames(trend_all, transforms=transforms, pre_transforms=pre_transforms)

  for(i in 1:length(map)){
    m <- map[[i]]
    mnd <- map_no_da[[i]]
    matching_bases <- Filter(function(b) b$target_parameter %in% colnames(mnd), trend_all$bases)
    if (ncol(m) == 1 && !length(matching_bases)) next

    cat(paste0("$", names(map)[i]), "\n")
    trends_to_pass <- trend_all
    trends_to_pass$bases <- matching_bases
    par_idx <- colnames(m) %in% colnames(mnd)
    generate_design_equations(m, colnames(m)[!par_idx], colnames(m)[par_idx],
                              transform = transforms[names(map)[i]],
                              pre_transform = pre_transforms,
                              trend = trends_to_pass)
    cat("\n")
  }
}
