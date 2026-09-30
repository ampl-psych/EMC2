#' Population regressions for participant coefficients
#'
#' Each formula names a participant coefficient on the left and participant-level
#' covariates on the right. The formula controls the intercept in the usual way.
#' @export
group_design <- function(formula, data, subject_design, contrasts = NULL) {
  if (inherits(formula, "formula")) formula <- list(formula)
  parameters <- names(sampled_pars(subject_design))
  out <- list()
  used <- unique(c("subjects", unlist(lapply(formula, function(f) all.vars(f[[3L]])))))
  if (any(vapply(formula, function(f) grepl("|", deparse(f), fixed = TRUE), logical(1))))
    stop("Additional population random terms are not supported by the EMC2 front end; use BYOM directly.")
  rows <- unique(data[, used, drop = FALSE])
  if (anyDuplicated(rows$subjects)) stop("Population covariates must have one value per participant.")
  for (f in formula) {
    name <- as.character(f[[2L]])
    if (!name %in% parameters) stop("Unknown participant coefficient: ", name)
    dm <- make_full_dm(f, contrasts, rows)
    rownames(dm) <- as.character(rows$subjects)
    out[[name]] <- dm
  }
  structure(out, class = "emc.group_design", Flist = formula, data = rows)
}

add_group_par_names <- function(pars, group_des) {
  unlist(lapply(pars, function(p) if (is.null(group_des[[p]])) p else colnames(group_des[[p]])), use.names = FALSE)
}

#' @export
sampled_pars.emc.group_design <- function(x, ...) {
  n <- unlist(lapply(x, colnames), use.names = FALSE)
  stats::setNames(numeric(length(n)), n)
}

#' @export
print.emc.group_design <- function(x, ...) {
  print(lapply(unclass(x), colnames))
  invisible(x)
}

#' @export
summary.emc.group_design <- function(object, ...) lapply(unclass(object), colnames)
