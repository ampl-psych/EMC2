minimal_design <- function(design, covariates = NULL, drop_subjects = TRUE,
                           n_trials = 1L, add_acc = TRUE, drop_R = TRUE,
                           drop_R_levels = TRUE, do_functions = TRUE,
                           data = NULL, verbose = TRUE) {
  factors <- design$Ffactors
  factors$R <- design$Rlevels
  if (drop_subjects) factors$subjects <- NULL
  else if (is.null(factors$subjects)) factors$subjects <- 1L
  if (n_trials > 1L) factors <- c(list(trials = seq_len(n_trials)), factors)
  out <- do.call(expand.grid, factors)
  out[] <- lapply(out, as.factor)
  if (n_trials > 1L) {
    out$trials <- if (drop_subjects) seq_len(nrow(out)) else
      as.integer(ave(as.character(out$subjects), out$subjects, FUN = seq_along))
  }
  for (name in design$Fcovariates) {
    values <- if (!is.null(data)) data[[name]] else covariates[[name]]
    if (is.null(values)) {
      if (verbose) message("Imputing ", name, " with random values")
      values <- rnorm(nrow(out))
    }
    out[[name]] <- rep(values, length.out = nrow(out))
  }
  if (add_acc) out <- model_expand_rows(out, design$model, design$matchfun)
  if (!is.null(out$R) && drop_R_levels)
    out <- out[out$R == unique(out$R)[1L], , drop = FALSE]
  if (drop_R) out <- out[, !names(out) %in% c("R", "winner"), drop = FALSE]
  if (do_functions) for (name in names(design$Ffunctions))
    out[[name]] <- design$Ffunctions[[name]](out)
  out
}
