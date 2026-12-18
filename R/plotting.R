plot_roc <- function(data,signalFactor="S",zROC=FALSE,qfun=NULL,main="",lim=NULL)

{
  ctab <- .choice_roc_coords(data, signalFactor = signalFactor, zROC = zROC,
                             qfun = if (is.null(qfun)) qnorm else qfun)
  if (!zROC) {
    if (!is.null(lim)) {xlim <- lim; ylim <- lim} else
    {xlim <- c(0,1); ylim <- c(0,1)}
    plot(ctab[, "x"],ctab[, "y"],xlab="p(FA)",ylab="p(H)",xlim=xlim,ylim=ylim,main=main)
    lines(ctab[, "x"],ctab[, "y"])
    abline(a=0,b=1,lty=3)
  } else {
    if (is.null(lim)) lim <- c(min(ctab),max(ctab))
    plot(ctab[, "x"],ctab[, "y"],main=main,
         xlab="z(FA)",ylab="z(H)",xlim=lim,ylim=lim)
    lines(ctab[, "x"],ctab[, "y"])
    abline(a=0,b=1,lty=3)
  }
  invisible(ctab)
}

#' Plot dependence between jointly sampled parameters
#' @inheritParams parameters
#' @param selection,scale,formula See [BYOM::draws()].
#' @param variables Optional parameter names to retain.
#' @param N Maximum number of joint draws to plot.
#' @param do_plot Whether to display the pairs plot.
#' @param ... Arguments passed to graphics::pairs.
#' @return Invisibly returns the empirical correlation matrix.
#' @export
pairs_posterior <- function(x, selection = "mean", scale = "natural", formula = NULL,
                            variables = NULL, N = 500L, do_plot = TRUE, ..., component = NULL) {
  values <- parameters(x, selection, scale, formula, component = component)
  if (!is.null(variables)) values <- posterior::subset_draws(values, variable = variables)
  values <- posterior::as_draws_matrix(values)
  if (nrow(values) > N) values <- values[sample.int(nrow(values), N), , drop = FALSE]
  if (do_plot) graphics::pairs(values, ...)
  invisible(stats::cor(values))
}

order_pp <- function(df) {
  df[order(df$subjects, df$postn, df$trials), ]
}

## Returns a function that interpolates power at common frequencies
make_interpolator <- function(freqs, power) {
  approxfun(x = freqs, y = power, rule = 2)
}

## Given a list of (freq, power) per subject, align in common frequency space
interpolate_to_common_grid <- function(freqs_list, power_list) {
  # use the subject with fewest frequency bins
  idx_min <- which.min(lengths(freqs_list))
  common_f <- freqs_list[[idx_min]]

  interpolators <- mapply(make_interpolator, freqs_list, power_list, SIMPLIFY = FALSE)
  interpolated  <- t(sapply(interpolators, function(f) f(common_f)))

  list(freq = common_f, power = interpolated)
}

#' Compute Power Spectra With Optional Subject-Level Aggregation
#'
#' Computes power spectral density estimates using \code{\link{spectrum}},
#' optionally aggregated across subjects or posterior predictive samples.
#' All arguments intended for the underlying spectral estimator should be
#' supplied through \code{spectrum.args}.
#'
#' @param data A data frame with reaction time data. Must contain
#'   \code{subjects} and \code{rt}, and for posterior predictive data
#'   optionally \code{postn} and \code{trials}.
#'
#' @param by.postn Logical. If \code{TRUE}, compute a separate spectrum
#'   for each posterior predictive draw and each posterior sample index.
#'
#' @param spectrum.args A named list of arguments passed directly to
#'   \code{\link{spectrum}}. These override the defaults internally used
#'   in this function. Useful for customizing smoothing spans, detrending,
#'   tapering, and so on.
#'   Defaults: `list(spans=c(3, 5), detrend=FALSE, demean=TRUE, log=FALSE, taper=0)`.
#'   By default, we run `spectrum` without `log`, and log-transform while plotting
#'
#' @details
#' The function organizes the data by subject (and optionally posterior
#' sample index), computes spectra individually, interpolates spectra to
#' a common frequency grid if needed, and averages them appropriately.
#'
#' @importFrom utils modifyList
#' @importFrom stats spec.pgram
#' @return
#' Either a data frame with columns \code{freq} and \code{power}, or (if
#' \code{by.postn = TRUE}) a list with frequency vector and a matrix of
#' spectra across posterior samples.
#'
#' @export
get_power_spectra <- function(data,
                              by.postn = FALSE,
                              spectrum.args = list()) {

  # Default spectrum parameters (user may override any of them)
  # Default from Wagenmakers et al., (2004), except detrend,
  # which we set to FALSE to capture the power of linear trends.
  # We don't get the log, we transform the log later.
  default_spec_args <- list(
    spans   = c(3, 5),
    detrend = FALSE,
    demean  = TRUE,
    log     = FALSE,
    taper   = 0,
    fast    = TRUE
  )

  spec_args <- modifyList(default_spec_args, spectrum.args)

  # Helper to compute a spectrum for vector x
  compute_spec <- function(x, spec_args) {
    spec.pgram(
      x = x,
      demean = spec_args$demean,
      spans   = spec_args$spans,
      taper   = spec_args$taper,
      detrend = spec_args$detrend,
      log     = spec_args$log,
      plot    = FALSE,
      fast    = spec_args$fast   # FFT acceleration
    )
  }

  if (by.postn) {
    pp <- data[order(data$subjects, data$postn, data$trials), ]
    subjects <- unique(pp$subjects)

    spectra_by_subj <- lapply(subjects, function(s) {
      lapply(unique(pp[pp$subjects == s, "postn"]),
             function(pn) compute_spec(pp[pp$subjects == s & pp$postn == pn, "rt"], spec_args=spec_args))
    })

    # Extract frequencies (one per subject)
    freq_by_subj <- lapply(spectra_by_subj, function(lst) lst[[1]]$freq)
    power_by_subj <- lapply(spectra_by_subj,
                            function(lst) lapply(lst, function(s) s$spec))

    n_postn <- length(power_by_subj[[1]])
    n_subj  <- length(power_by_subj)

    # Interpolate if subjects differ in trial count
    min_len <- min(sapply(freq_by_subj, length))
    freq_grid <- freq_by_subj[[which.min(sapply(freq_by_subj, length))]]

    interp <- function(freqs, powers) {
      sapply(powers, function(pwr) approxfun(freqs, pwr)(freq_grid))
    }

    power_interp <- lapply(1:n_subj, function(i) {
      interp(freq_by_subj[[i]], power_by_subj[[i]])
    })

    mean_power <- do.call(rbind,
                          lapply(1:n_postn, function(pn) {
                            colMeans(do.call(rbind, lapply(power_interp,
                                                           function(m) m[, pn])))
                          }))

    return(list(freq = freq_grid, power = mean_power))
  }

  # --------------------------
  # Case 3: Simple subject-averaged spectrum
  # --------------------------
  spectra <- lapply(unique(data$subjects),
                    function(s) compute_spec(data[data$subjects == s, "rt"], spec_args=spec_args))

  freqs <- lapply(spectra, function(s) s$freq)
  specs <- lapply(spectra, function(s) s$spec)

  # Interpolate to common frequency grid (shortest)
  res <- interpolate_to_common_grid(freqs, specs)

  freq_grid  <- res$freq
  interp_mat <- res$power         # matrix: subjects × freq bins
  mean_power <- colMeans(interp_mat)

  return(data.frame(freq = freq_grid, power = mean_power))
}



#' Plot Empirical and Posterior Predictive Power Spectra
#'
#' Computes and plots the empirical power spectrum, with optional overlay
#' of spectra from posterior predictive simulations. All customization of
#' the spectral estimator is done through \code{spectrum.args}, while plot
#' appearance is controlled via \code{...}.
#'
#' @param dat A data frame containing empirical reaction time data, with
#'   at least columns \code{subjects} and \code{rt}.
#'
#' @param pp Optional posterior predictive data in the same format as
#'   \code{dat}, including \code{subjects}, \code{postn}, and \code{trials}.
#'
#' @param plot.log Logical. Whether to log-transform frequencies and
#'   power before plotting. This does not affect the call to
#'   \code{\link{spectrum}}: use \code{spectrum.args$list(log = TRUE)}
#'   to request log spectral density from the estimator itself.
#'
#' @param spectrum.args A named list of arguments forwarded directly to
#'   \code{\link{spectrum}} inside \code{\link{get_power_spectra}}.
#'
#' @param trial_duration Optional duration of a trial in seconds. If
#'   supplied, the x-axis is labeled in human-readable time units. Otherwise
#'   the x-axis is in (log) frequencies of 1/trial.
#'
#' @param ... Additional graphical parameters passed to \code{\link{plot}}.
#'
#' @importFrom graphics axis
#' @return Invisibly returns a list containing the empirical spectrum
#'   and, if posterior predictive data is supplied, the posterior
#'   predictive spectra and their mean.
#'
#' @export
plot_spectrum <- function(dat, pp = NULL,
                          plot.log = TRUE,
                          spectrum.args = list(),
                          trial_duration = NULL,
                          ...) {

  # Compute spectrum
  sp_dat <- get_power_spectra(dat, spectrum.args = spectrum.args)

  f <- if (plot.log) log else identity
  freq_t <- f(sp_dat$freq)
  pow_t  <- f(sp_dat$power)

  if(plot.log) {
    dots <- add_defaults(list(...),
                         'xlab'='Log frequency (1/trial)',
                         'ylab'='Log power',
                         'type'='n')
  } else {
    dots <- add_defaults(list(...),
                         'xlab'='Frequency (1/trial)',
                         'ylab'='Power',
                         'type'='n')
  }

  # Base plot
  if (is.null(trial_duration)) {

    plot_args <- dots
    plot_args$x <- freq_t
    plot_args$y <- pow_t
    do.call(plot, plot_args)

  } else {
    ticks_sec <- c(7200, 3600, 1800, 900, 300, 120, 60, 30, 5, 1)
    ticks_rel <- (1 / ticks_sec) * trial_duration
    tick_x    <- f(ticks_rel)

    labels <- c("2 hr", "1 hr", "30 m", "15 m", "5 m",
                "2 m", "1 m", "30 s", "5 s", "1 s")

    if(!'xaxt' %in% names(dots)) dots$xaxt <- 'n'
    plot_args <- dots
    plot_args$x <- freq_t
    plot_args$y <- pow_t
    if(!'xlab' %in% names(list(...))) plot_args$xlab = 'Period'
    do.call(plot, plot_args)

    axis(1,
         at     = tick_x,
         labels = labels,
         las    = 2)
  }
  result <- list(dat = sp_dat)

  # Overlay posterior predictive spectra
  if (!is.null(pp)) {
    sp_pp <- get_power_spectra(pp, by.postn = TRUE,
                               spectrum.args = spectrum.args)

    freqs_pp <- f(sp_pp$freq)
    power_pp <- sp_pp$power

    # Individual PP spectra
    for (i in 1:nrow(power_pp)) {
      lines(freqs_pp, f(power_pp[i, ]),
            col = adjustcolor("darkgreen", alpha.f = 0.1))
    }

    # Posterior predictive mean
    lines(freqs_pp, f(colMeans(power_pp)),
          col = "darkgreen")

    result$pp      <- sp_pp
    result$pp_mean <- data.frame(freq = sp_pp$freq,
                                 power = colMeans(sp_pp$power))
  }

  # Empirical spectrum trace
  lines(freq_t, pow_t, col = par()$col)

  invisible(result)
}

#' Stop-signal inhibition and response time curves
#'
#' At each delay, `plot_ss_if()` shows the probability of responding and
#' `plot_ss_srrt()` the mean RT of responses on signal trials. Participants
#' contribute equally within each bin. Blue intervals summarize predictions
#' across draws. Go trials have `SSD = Inf` and are excluded.
#' @param input A fit or a data frame with `subjects`, `SSD`, `R` and `rt`.
#' @param post_predict Optional predictions with a `postn` column.
#' @param probs Quantile boundaries for the observed delays, shared across
#'   participants and predictions. Use `NULL` for one point per distinct delay.
#' @param n_post Number of predictive draws to generate for a fit.
#' @param ... Additional graphical arguments to [graphics::plot()].
#' @return Invisibly, the plotted means and optional 95 percent predictive intervals.
#' @export
plot_ss_if <- function(input, post_predict = NULL, probs = 0:4 / 4, n_post = 50L, ...) {
  .stop_curve(input, post_predict, probs, n_post, FALSE, ...)
}

#' @rdname plot_ss_if
#' @export
plot_ss_srrt <- function(input, post_predict = NULL, probs = 0:4 / 4, n_post = 50L, ...) {
  .stop_curve(input, post_predict, probs, n_post, TRUE, ...)
}

.stop_curve <- function(input, predicted, probs, n_post, rt, ...) {
  if (inherits(input, "emc")) {
    if (is.null(predicted)) predicted <- predict(input, n_post = n_post)
    input <- get_data(input)
  }
  observed <- input[is.finite(input$SSD), , drop = FALSE]
  if (!nrow(observed)) stop("Supply signal trials with finite SSDs.")
  delays <- sort(unique(observed$SSD))
  bin <- if (is.null(probs) || length(delays) < length(probs)) {
    function(x) match(x, delays)
  } else {
    cuts <- unique(quantile(observed$SSD, probs))
    function(x) cut(x, cuts, include.lowest = TRUE, labels = FALSE)
  }
  by_draw <- function(d) {
    value <- if (rt) d$rt else !is.na(d$R)
    means <- aggregate(list(value = value),
      list(bin = bin(d$SSD), subject = d$subjects, draw = d$postn %||% rep(1, nrow(d))),
      mean, na.rm = TRUE)
    aggregate(means["value"], means[c("bin", "draw")], mean, na.rm = TRUE)
  }
  ssd <- tapply(observed$SSD, bin(observed$SSD), mean)
  out <- data.frame(SSD = as.numeric(ssd), observed = by_draw(observed)$value)
  if (!is.null(predicted)) {
    values <- by_draw(predicted[is.finite(predicted$SSD), , drop = FALSE])
    intervals <- t(vapply(split(values$value, factor(values$bin, levels = names(ssd))),
                          quantile, numeric(3), probs = c(.025, .5, .975), na.rm = TRUE))
    colnames(intervals) <- c("lower", "median", "upper")
    out <- cbind(out, intervals)
  }
  ylim <- if (rt) range(out[-1L], finite = TRUE) else c(0, 1)
  if (!all(is.finite(ylim))) stop("No signal responses with a recorded RT.")
  args <- add_defaults(list(...), xlab = "SSD (s)", ylab = if (rt) "Signal-respond RT (s)" else "Pr(response)",
                       ylim = ylim, type = "b", pch = 16)
  do.call(plot, c(list(out$SSD, out$observed), args))
  if (!is.null(predicted)) {
    segments(out$SSD, out$lower, out$SSD, out$upper, col = "#3178A7")
    lines(out$SSD, out$median, type = "b", col = "#3178A7")
  }
  invisible(out)
}
