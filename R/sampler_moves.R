# Optional invariant kernels are selected during adapt, then frozen with the
# particle proposals. Counts, scales and the search are internal sampler state.
move_draws <- function(emc, n) {
  fields <- intersect(c("alpha", "theta_mu", "theta_var", "theta_u", "theta_s",
                        "lambda", "eta", "epsilon_inv", "psi", "delta", "delta_inv", "B", "K", "G"),
                      names(emc[[1]]$samples))
  chains <- lapply(emc, function(x) {
    it <- seq.int(x$samples$idx - n + 1L, x$samples$idx)
    parts <- lapply(fields, function(field) {
      a <- filter_obj(x$samples[[field]], it)
      a <- matrix(a, ncol = n)
      if(field == "theta_var") {
        p <- dim(x$samples[[field]])[1]
        sd <- sqrt(a[seq.int(1L, p*p, p+1L), , drop = FALSE])
        ij <- which(upper.tri(matrix(0, p, p)), arr.ind = TRUE)
        rho <- a[ij[,1] + p*(ij[,2]-1L), , drop = FALSE] /
          (sd[ij[,1], , drop = FALSE] * sd[ij[,2], , drop = FALSE])
        a <- rbind(sd, rho)
      }
      t(a)
    })
    do.call(cbind, parts)
  })
  array(unlist(chains, use.names = FALSE), c(n, ncol(chains[[1]]), length(chains)))
}

move_ess <- function(X) {
  # Multi-chain ESS penalises chains in separate regions. Within-chain ESS alone
  # would favour kernels that move quickly inside a region without leaving it.
  ess <- apply(X, 2L, posterior::ess_basic)
  if(all(is.finite(ess))) min(ess) else 0
}

move_efficiency <- function(emc, n, variance, elapsed) {
  # Include the shared starting state in the first jump only, never in ESS.
  X <- move_draws(emc, n + 1L)
  varying <- is.finite(variance) & variance > 0
  if(!any(varying)) return(c(ess = 0, esjd = 0))
  draws <- X[-1L, varying, , drop = FALSE]
  jumps <- draws - X[seq_len(n), varying, , drop = FALSE]
  # Sum over the n transitions before dividing by the time for the whole run.
  esjd <- rowMeans(colSums(jumps^2)) / variance[varying]
  c(ess = move_ess(draws), esjd = if(all(is.finite(esjd))) min(esjd) else 0) / elapsed
}

move_available <- function(emc) {
  x <- emc[[1]]
  coupled <- all(vapply(emc, function(x) length(x$lik_prec) > 0L &&
    any(!vapply(x$lik_prec, is.null, logical(1))), logical(1)))
  rotation <- !x$type %in% c("single", "SEM", "infnt_factor", "diagonal-gamma") &&
    any(table(x$par_group[x$is_blocked]) > 1L)
  c(coupled, rotation)
}

move_setup <- function(emc, available, geometry = NULL) {
  anchors <- NULL
  if(available[1]) {
    # Learn small anchor sets from posterior dependence, across all parameters.
    covariance <- Reduce(`+`, emc[[1]]$chains_var) / emc[[1]]$n_subjects
    p <- nrow(covariance)
    labels <- if(p == 1L) 1L else stats::cutree(stats::hclust(
      stats::as.dist(pmax(1-abs(stats::cov2cor(covariance)), 0))), k = max(2L, ceiling(p/3)))
    anchors <- unname(split(seq_len(p), labels))
  }
  for(i in seq_along(emc)) {
    attr(emc[[i]]$samples, "extra_moves") <- list(counts = as.integer(available), anchors = anchors,
      step = .3, uses = 0, log_step_sum = 0, measure = TRUE)
    if(!is.null(geometry)) attr(emc[[i]]$samples, "extra_moves")$geometry <- geometry[[i]]
  }
  emc[[1]]$move_tuning <- list(current = c(0L, 0L), available = available,
                              calibration = TRUE, pair = list())
  emc
}

# Compare the frozen sample kernels from the same chain states and geometry.
# The reference trial is discarded; keep the candidate draws as warmup.
# Reverse evaluation order in the next batch to balance timing effects.
run_move_windows <- function(emc, iter, run) {
  tuning <- emc[[1]]$move_tuning
  candidate <- if(tuning$calibration) as.integer(tuning$available) else tuning$queue[[1]]
  schedules <- list(tuning$current, candidate)
  order <- if(length(tuning$pair) %% 2L) 2:1 else 1:2
  observations <- vector("list", 2L)
  for(k in 1:2) {
    j <- order[k]
    trial <- emc
    for(i in seq_along(trial)) attr(trial[[i]]$samples, "extra_moves")$counts <- as.integer(schedules[[j]])
    started <- proc.time()[["elapsed"]]
    trial <- run(trial, iter)
    elapsed <- max(proc.time()[["elapsed"]] - started, .Machine$double.eps)
    if(tuning$calibration) {
      seconds <- Reduce(pmax, lapply(trial, function(x) attr(x$samples, "extra_moves")$seconds))
      observations[[j]] <- list(time = elapsed / iter, seconds = seconds / iter)
    } else {
      rates <- move_efficiency(trial, iter, tuning$variance, elapsed)
      observations[[j]] <- log(c(pmax(rates, .Machine$double.eps), time = elapsed))
    }
    if(j == 2L) proposed <- trial
  }
  emc <- proposed
  if(tuning$calibration) {
    # Aim for 10% of the baseline iteration per move, including extra group draws.
    cost <- observations[[2]]$seconds[-1L] + observations[[1]]$seconds[1L]
    count <- integer(2L)
    count[tuning$available] <- pmax(1L, floor(
      .1 * observations[[1]]$time / cost[tuning$available]))
    count <- as.integer(count)
    tuning$queue <- unique(list(count, c(count[1], 0L), c(0L, count[2])))
    tuning$queue <- Filter(function(x) any(x), tuning$queue)
    tuning$calibration <- FALSE
  } else {
    tuning$pair[[length(tuning$pair)+1L]] <- observations[[2]] - observations[[1]]
    if(length(tuning$pair) == 2L) {
      comparison <- rowMeans(do.call(cbind, tuning$pair))
      # Both rates must improve beyond the 5% tolerance to justify extra cost.
      cheaper <- any(tuning$current) && comparison[["time"]] < 0
      gain <- min(comparison[["ess"]], comparison[["esjd"]])
      if(gain > -log(.95) || (cheaper && gain >= log(.95)))
        tuning$current <- as.integer(candidate)
      tuning$queue <- tuning$queue[-1L]
      tuning$queue <- Filter(function(x) !identical(as.integer(x), tuning$current), tuning$queue)
      tuning$pair <- list()
    }
  }
  for(i in seq_along(emc)) attr(emc[[i]]$samples, "extra_moves")$counts <- tuning$current
  tuning$done <- !length(tuning$queue)
  emc[[1]]$move_tuning <- tuning
  emc
}

prepare_move_tuning <- function(emc, n_cores) {
  if(!is.null(emc[[1]]$move_tuning)) return(emc)
  n <- chain_n(emc)[1,"adapt"]
  if(n < 200L) return(emc)
  window <- min(n, kernel_window)
  X <- move_draws(emc, window)
  varying <- apply(X, 2L, function(x) diff(range(x)) > 0)
  if(!any(varying)) return(emc)
  X <- X[, varying, , drop = FALSE]
  rhat <- split_rhat(X)
  # Already efficient fits do not allocate or try the additional kernels.
  if(all(is.finite(rhat) & rhat <= 1.1) && move_ess(X) >= .1 * window * length(emc))
    return(emc)
  # Independent fits do not otherwise need likelihood curvature. Build it only
  # after a mixing problem warrants trying the coupled kernel.
  geometry <- NULL
  if(all(vapply(emc, function(x) is.null(x$lik_prec), logical(1)))) {
    prepared <- create_lik_prec(emc, n_cores)
    geometry <- lapply(prepared, `[[`, "lik_prec")
    available <- move_available(prepared)
  } else available <- move_available(emc)
  if(!any(available)) {
    emc[[1]]$move_tuning <- list(current = c(0L, 0L), done = TRUE)
    return(emc)
  }
  move_setup(emc, available, geometry)
}

select_moves <- function(emc, verbose, fileName, particle_factor, search_width,
                         cores_per_chain, cores_for_chains, on_singular, context) {
  emc <- restore_sample_kernel(emc)
  if(isTRUE(emc[[1]]$move_tuning$calibration)) {
    # Freeze one pooled variance per parameter for all schedules and restarts.
    emc[[1]]$move_tuning$variance <- apply(move_draws(emc, kernel_window), 2L, function(x) var(c(x)))
    for(i in seq_along(emc)) {
      x <- attr(emc[[i]]$samples, "extra_moves")
      n <- x$uses - 20
      if(n >= 10) x$step <- exp(x$log_step_sum / n)
      attr(emc[[i]]$samples, "extra_moves") <- x
    }
  }
  run <- function(x, n) {
    x <- run_native_chains(x, stage = "sample", iter = n, particle_factor = particle_factor,
                          search_width = search_width, n_cores = cores_per_chain,
                          cores_for_chains = cores_for_chains, on_singular = on_singular,
                          context = context)
    # These are selection draws, not posterior samples, despite using the frozen kernel.
    for(i in seq_along(x)) x[[i]]$samples$stage[x[[i]]$samples$stage == "sample"] <- "adapt"
    class(x) <- "emc"
    x
  }
  while(!isTRUE(emc[[1]]$move_tuning$done)) {
    sub_emc <- subset(emc, filter = chain_n(emc)[1,"adapt"] - 1L, stage = "adapt")
    sub_emc <- run_move_windows(sub_emc, 50L, run)
    emc <- concat_emc(emc, sub_emc, 50L, "adapt")
    if(verbose) message("Move selection: coupled=", emc[[1]]$move_tuning$current[1],
                        ", rotation=", emc[[1]]$move_tuning$current[2],
                        "; schedules remaining=", length(emc[[1]]$move_tuning$queue))
    if(!is.null(fileName)) {
      emc <- strip_duplicates(emc)
      save(emc, file = fix_fileName(fileName))
      emc <- restore_sample_kernel(restore_duplicates(emc))
    }
  }
  finish_move_tuning(emc)
}

finish_move_tuning <- function(emc) {
  tuning <- emc[[1]]$move_tuning
  for(i in seq_along(emc)) {
    x <- attr(emc[[i]]$samples, "extra_moves")
    if(is.null(x)) next
    if(!is.null(tuning)) x$counts <- tuning$current
    if(!any(x$counts)) x <- NULL
    else {
      x$measure <- x$seconds <- NULL
      if(!x$counts[1]) x$anchors <- x$geometry <- NULL
    }
    attr(emc[[i]]$samples, "extra_moves") <- x
  }
  emc[[1]]$move_tuning <- NULL
  emc
}
