#### Staircase ----
#' Assign Stop-Signal Delays (SSDs) to trials
#'
#' @description
#' This function assigns stop-signal delays (SSDs) to trials based on specified probabilities.
#'
#' @param d A data frame containing trial data with a response factor column 'lR'
#' @param SSD A vector of stop-signal delays to be assigned to trials
#' @param pSSD A vector of probabilities for each SSD value. If length is one less than SSD,
#'             the remaining probability is calculated automatically. Default is 0.25.
#'
#' @return A vector of SSDs with the same length as the number of rows in 'd'.
#'         Trials without a stop signal are assigned Inf.
SSD_function <- function(d,SSD=NA,pSSD=.25) {
  if (sum(pSSD)>1) stop("pSSD sum cannot exceed 1.")
  if (length(pSSD)==length(SSD)-1) pSSD <- c(pSSD,1-sum(pSSD))
  if (length(pSSD)!=length(SSD))
    stop("pSSD must be the same length or 1 less than the length of SSD")
  n_acc <- length(levels(d$lR))
  n_trial <- nrow(d)
  out <- rep(Inf,n_trial)
  trials <- c(1:n_trial)
  for (i in 1:length(pSSD)) {
    pick <- sample(trials,floor(pSSD[i]*n_trial))
    out[pick] <- SSD[i]
    trials <- trials[!(trials %in% pick)]
  }
  return(out)
}

# ---- Staircase step logic shared by the vectorised (rfun) and the
# trial-by-trial (make_data_unconditional) simulation paths ----

# Clamp an SSD to the staircase limits.
staircase_clamp <- function(SSD, staircase) {
  if (SSD < staircase$stairmin) SSD <- staircase$stairmin
  if (SSD > staircase$stairmax) SSD <- staircase$stairmax
  SSD
}

# Direction ("up"/"down") of the step after a stop trial.
#  label:   response label (a level of lR) or NA for no response
#  stopped: TRUE if the stop process won (no go response)
#  late:    TRUE if the response was slower than the deadline (unobserved)
staircase_step_dir <- function(staircase, label, stopped, late = FALSE) {
  rules <- staircase$rules
  if (is.null(rules)) rules <- list(up = NULL, down = NULL)
  match_rule <- function(label, rule) {
    if (is.null(rule) || !length(rule)) return(FALSE)
    if (is.na(label)) {
      any(is.na(rule))
    } else {
      label %in% rule[!is.na(rule)]
    }
  }
  # Under a deadline (staircase$UC, set by make_data) a response slower than
  # UC is not observed in the experiment, so the staircase treats it as a
  # non-response.
  if (late) label <- NA_character_
  step_dir <- NULL
  if (!is.null(rules$up) || !is.null(rules$down)) {
    success <- match_rule(label, rules$up)
    failure <- match_rule(label, rules$down)
    if (!is.null(rules$down) && !is.null(rules$up) && success && failure) {
      stop("`staircase_up` and `staircase_down` overlap for label ", label)
    }
    if (is.null(rules$down) && !is.null(rules$up)) {
      failure <- !success
    }
    if (success) {
      step_dir <- "up"
    } else if (failure) {
      step_dir <- "down"
    }
  }
  if (is.null(step_dir)) {
    if (stopped || late) step_dir <- "up" else step_dir <- "down"
  }
  step_dir
}

# SSD for the next stop trial given the step direction.
staircase_next_ssd <- function(SSD, step_dir, staircase) {
  if (identical(step_dir, "up")) {
    round(SSD + staircase$stairstep, 3)
  } else if (identical(step_dir, "down")) {
    round(SSD - staircase$stairstep, 3)
  } else SSD
}

staircase_function <- function(dts,staircase) {
  ns <- ncol(dts)
  SSD <- sR <- srt <- numeric()
  SSD[1] <- staircase$SSD0
  labels <- staircase$labels
  accST <- staircase$accST
  iSSD <- 1
  if (!is.null(accST)) iSSD <- c(iSSD, accST)
  for (i in 1:ns) {
    SSD[i] <- staircase_clamp(SSD[i], staircase)
    trial <- dts[,i]
    trial[iSSD] <- trial[iSSD] + SSD[i]
    if (all(is.infinite(trial[-1]))) {
      Ri <- 1
    } else {
      Ri <- which.min(trial)
    }
    if (Ri==1) {
      if (!is.null(accST) && length(accST) > 0 && any(is.finite(trial[accST]))) {
        st_cols <- accST
        st_finish <- trial[st_cols]
        st_idx <- st_cols[which.min(st_finish)]
        sR[i] <- st_idx - 1
        srt[i] <- st_finish[which.min(st_finish)]
        label <- if (!is.null(labels) && (st_idx-1) <= length(labels)) labels[st_idx-1] else NA_character_
      } else {
        sR[i] <- srt[i] <- NA
        label <- NA_character_
      }
    } else {
      sR[i] <- Ri-1
      if (Ri==1) {
        srt[i] <- NA
      } else {
        srt[i] <- trial[Ri]
      }
      label <- if (!is.null(labels) && (Ri-1) <= length(labels)) labels[Ri-1] else NA_character_
    }
    late <- !is.null(staircase$UC) && is.finite(staircase$UC) &&
      !is.na(srt[i]) && srt[i] > staircase$UC
    step_dir <- staircase_step_dir(staircase, label, stopped = (Ri == 1), late = late)
    if (i<ns) SSD[i+1] <- staircase_next_ssd(SSD[i], step_dir, staircase)
  }
  list(sR=sR,srt=srt,SSD=SSD)
}


apply_staircase_trials <- function(dts, staircase, accST = NULL) {
  if (inherits(staircase, "emc_staircase") && !is.null(staircase$specs)) {
    return(apply_grouped_staircase(dts, staircase, accST))
  }

  stair_fun <- attr(staircase, "staircase_function")
  if (length(accST) > 0) {
    staircase$accST <- 1 + accST
  }
  if (is.null(stair_fun)) {
    stair_fun <- staircase_function
  }
  stair_fun(dts, staircase)
}


apply_grouped_staircase <- function(dts, staircase, accST = NULL) {
  specs <- staircase$specs
  group_id <- staircase$group_id
  data_meta <- staircase$data
  if (is.null(staircase$rules)) staircase$rules <- attr(specs, "rules")
  if (is.null(specs) || is.null(group_id)) {
    stop("Grouped staircase specifications are incomplete.")
  }
  if (length(group_id) != ncol(dts)) {
    stop("Grouped staircase information does not match the number of staircase trials.")
  }

  res <- list(
    sR = rep(NA_real_, ncol(dts)),
    srt = rep(NA_real_, ncol(dts)),
    SSD = rep(NA_real_, ncol(dts))
  )

  base_fun <- attr(staircase, "staircase_function")
  specs_fun <- attr(specs, "staircase_function")

  for (lvl in names(specs)) {
    idx <- which(group_id == lvl)
    if (!length(idx)) next
    spec <- specs[[lvl]]
    if (is.null(spec$rules)) spec$rules <- staircase$rules
    if (is.null(spec$labels)) spec$labels <- staircase$labels
    stair_fun <- spec$staircase_function
    if (is.null(stair_fun)) stair_fun <- attr(spec, "staircase_function")
    if (is.null(stair_fun)) stair_fun <- specs_fun
    if (is.null(stair_fun)) stair_fun <- base_fun
    if (length(accST) > 0) {
      spec$accST <- 1 + accST
    }
    if (is.null(stair_fun)) {
      stair_fun <- staircase_function
    }
    if (!is.null(data_meta)) {
      spec$data <- data_meta[idx, , drop = FALSE]
    }
    res_group <- stair_fun(dts[, idx, drop = FALSE], spec)
    if (!is.null(res_group$SSD) && length(res_group$SSD)) {
      SSD0 <- spec$SSD0
      if (is.null(SSD0)) {
        SSD0 <- attr(specs, "base_spec")$SSD0
      }
      if (!is.null(SSD0)) {
        res_group$SSD[1] <- SSD0
      }
    }
    if (!is.null(res_group$sR)) res$sR[idx] <- res_group$sR
    if (!is.null(res_group$srt)) res$srt[idx] <- res_group$srt
    if (!is.null(res_group$SSD)) res$SSD[idx] <- res_group$SSD
  }

  res
}

ss_backends <- list(
  exgaussian = c(exgaussian = "SSEXG", lognormal = "SSLNORM",
                 weibull = "SSWEIBULL", normal = "SSNORM"),
  racing_diffusion = c(exgaussian = "SSRDEX", lognormal = "SSRDLNORM",
                       weibull = "SSRDWEIBULL", normal = "SSRDNORM")
)

ss_stop_spec <- function(stop) {
  switch(stop,
    exgaussian = list(
      p_types = c(muS = log(.3), sigmaS = log(.025), tauS = log(.05)),
      transform = c(muS = "exp", sigmaS = "exp", tauS = "exp"),
      minmax = cbind(muS = c(0, Inf), sigmaS = c(1e-4, Inf), tauS = c(1e-4, Inf)),
      tail_p_types = c(exgS_lb = 0),
      tail_transform = c(exgS_lb = "identity"),
      tail_minmax = cbind(exgS_lb = c(-Inf, Inf)),
      tail_exception = c(exgS_lb = -Inf),
      rfun = function(pars, rows) {
        rtexG(length(rows), pars[rows, "muS"], pars[rows, "sigmaS"],
              pars[rows, "tauS"], pars[rows, "exgS_lb"])
      }
    ),
    lognormal = list(
      p_types = c(meanlogS = log(.3), sdlogS = log(.25)),
      transform = c(meanlogS = "identity", sdlogS = "exp"),
      minmax = cbind(meanlogS = c(-Inf, Inf), sdlogS = c(1e-4, 3)),
      rfun = function(pars, rows) {
        stats::rlnorm(length(rows), pars[rows, "meanlogS"], pars[rows, "sdlogS"])
      }
    ),
    weibull = list(
      p_types = c(shapeS = log(2), scaleS = log(.25)),
      transform = c(shapeS = "exp", scaleS = "exp"),
      minmax = cbind(shapeS = c(1e-4, Inf), scaleS = c(1e-4, Inf)),
      rfun = function(pars, rows) {
        stats::rweibull(length(rows), pars[rows, "shapeS"], pars[rows, "scaleS"])
      }
    ),
    normal = list(
      p_types = c(muS = log(.25), sigmaS = log(.05)),
      transform = c(muS = "exp", sigmaS = "exp"),
      minmax = cbind(muS = c(0, Inf), sigmaS = c(1e-4, Inf)),
      tail_p_types = c(normS_lb = 0),
      tail_transform = c(normS_lb = "identity"),
      tail_minmax = cbind(normS_lb = c(-Inf, Inf)),
      tail_exception = c(normS_lb = -Inf),
      rfun = function(pars, rows) {
        mu <- pars[rows, "muS"]
        sigma <- pars[rows, "sigmaS"]
        lower <- pnorm(pars[rows, "normS_lb"], mu, sigma)
        qnorm(runif(length(rows), lower, 1), mu, sigma)
      }
    )
  )
}

ss_go_spec <- function(go) {
  switch(go,
    exgaussian = list(
      p_types = c(mu = log(.4), sigma = log(.05), tau = log(.1)),
      transform = c(mu = "exp", sigma = "exp", tau = "exp"),
      minmax = cbind(mu = c(0, Inf), sigma = c(1e-4, Inf), tau = c(1e-4, Inf)),
      tail_p_types = c(exg_lb = 0),
      tail_transform = c(exg_lb = "identity"),
      tail_minmax = cbind(exg_lb = c(-Inf, Inf)),
      tail_exception = c(exg_lb = -Inf),
      rfun = function(pars, rows) {
        rtexG(length(rows), pars[rows, "mu"], pars[rows, "sigma"],
              pars[rows, "tau"], pars[rows, "exg_lb"])
      }
    ),
    racing_diffusion = list(
      p_types = c(v = log(1), B = log(1), A = log(0), t0 = log(0), s = log(1)),
      transform = c(v = "exp", B = "exp", A = "exp", t0 = "exp", s = "exp"),
      minmax = cbind(
        v = c(1e-3, Inf), B = c(0, Inf), A = c(1e-4, Inf),
        t0 = c(0.05, Inf), s = c(0, Inf)
      ),
      exception = c(v = 0, A = 0),
      rfun = function(pars, rows) {
        s <- pars[rows, "s"]
        pars[rows, "t0"] + rWald(length(rows), pars[rows, "B"] / s,
                                 pars[rows, "v"] / s, pars[rows, "A"] / s)
      }
    )
  )
}

ss_model_ttransform <- function(go, model_label) {
  force(go)
  force(model_label)
  function(pars, dadm) {
    if (is.null(dadm$SSD)) {
      stop(model_label, " requires an `SSD` column. Use `make_ssd()` when simulating, or include `SSD` in fitted data.")
    }
    if (is.null(dadm$lI)) {
      dadm$lI <- factor(rep(2, nrow(dadm)), levels = 1:2)
    }
    if (go == "racing_diffusion") {
      pars <- cbind(pars, b = pars[, "B"] + pars[, "A"])
    }
    pars <- cbind(pars, SSD = dadm$SSD)
    pars <- cbind(pars, lI = as.numeric(dadm$lI))
    pars
  }
}


#' Stop-signal race model
#'
#' Creates a stop-signal race model by combining a go runner with a stop runner.
#'
#' @param go Character string. Go-runner family. Currently only `"exgaussian"`
#'   is supported.
#' @param stop Character string. Stop-runner family: `"exgaussian"`,
#'   `"lognormal"`, `"weibull"`, or `"normal"`. The default is `"exgaussian"`.
#'
#' @details
#'
#' The default model is `stop_signal(go = "exgaussian", stop = "exgaussian")`,
#' which is equivalent to `SSEXG()`.
#'
#' A stop-signal model is represented as a race between stochastic finishing
#' times. On go trials, only the go runner is triggered. On stop trials, the go
#' runner is triggered by the choice stimulus and the stop runner is triggered
#' after the stop-signal delay. If the stop runner finishes before the go runner,
#' the response is inhibited; otherwise a response is observed. The go runner
#' family controls the finish-time distribution for response execution. The
#' stop runner family controls the finish-time distribution for response
#' inhibition.
#'
#' The go runner can be:
#'
#' | **Family** | **Parameters** | **Interpretation** |
#' |-----------|----------------|--------------------|
#' | `"exgaussian"` | `mu`, `sigma`, `tau`, `exg_lb` | Descriptive ex-Gaussian go finish-time distribution. `mu` is the mean of the Gaussian component, `sigma` is the standard deviation of the Gaussian component, `tau` is the mean of the exponential component, and `exg_lb` is the lower bound used for truncation. See `SSEXG()` for the full parameter description. |
#'
#' The stop runner can be:
#'
#' In the mean formulas below, parameters refer to their mapped values, after
#' applying the model transformations. For example, `sdlogS` denotes the
#' standard deviation of log finishing times, rather than the logarithm of
#' that standard deviation.
#'
#' | **Family** | **Parameters** | **Interpretation** |
#' |-----------|----------------|--------------------|
#' | `"exgaussian"` | `muS`, `sigmaS`, `tauS`, `exgS_lb` | Descriptive ex-Gaussian stop finish-time distribution. `muS` is the mean of the Gaussian component, `sigmaS` is the standard deviation of the Gaussian component, `tauS` is the mean of the exponential component, and `exgS_lb` is the lower bound used for truncation. See `SSEXG()` and `SSRDEX()` for the ex-Gaussian stop-parameter description. |
#' | `"lognormal"` | `meanlogS`, `sdlogS` | Lognormal stop finish-time distribution. `meanlogS` is the mean of the associated normal distribution on the log-seconds scale. `sdlogS` is the standard deviation of the associated normal distribution on the log-seconds scale. It is estimated on the log scale and mapped with `exp`. The mapped lognormal standard deviation is bounded above at `3` as a numerical guardrail. The stop mean is `exp(meanlogS + sdlogS^2 / 2)`. |
#' | `"weibull"` | `shapeS`, `scaleS` | Weibull stop finish-time distribution. `shapeS` and `scaleS` are estimated on the log scale and mapped with `exp`. `shapeS` controls the shape of the hazard and distribution skew; `scaleS` controls the time scale. The stop mean is `scaleS * gamma(1 + 1 / shapeS)`. |
#' | `"normal"` | `muS`, `sigmaS`, `normS_lb` | Lower-truncated normal stop finish-time distribution. `muS` and `sigmaS` are estimated on the log scale and mapped with `exp`. `muS` is the location of the underlying normal distribution, `sigmaS` is its standard deviation, and `normS_lb` is the lower truncation point. The default lower bound is `0`, so generated stop finishing times are non-negative. |
#'
#' For an untruncated ex-Gaussian stop distribution, the mean is `muS + tauS`,
#' using parameters on their natural scale. By default, the distribution is
#' truncated below zero (`exgS_lb = 0`), so its mean generally differs from this
#' sum. Use [ssrt_summary()] for posterior SSRT summaries that account for
#' truncation.
#'
#' All stop-signal models include `tf` and `gf`. `tf` is the attentional lapse
#' rate for the stop process ("trigger failure") and `gf` is the attentional
#' lapse rate for the go process ("go failure"). Both are estimated on the
#' probit scale and transformed to probabilities.
#'
#' Default values are used for parameters that are not explicitly listed in the
#' `formula` argument of [design()]. They can be inspected with, for example,
#' `stop_signal()$p_types`, `stop_signal(stop = "lognormal")$p_types`, or
#' `stop_signal(stop = "weibull")$p_types`.
#'
#' @return A model list with all the necessary functions to sample.
#' @export
stop_signal <- function(
    go = "exgaussian",
    stop = c("exgaussian", "lognormal", "weibull", "normal")
) {
  ss_model(match.arg(go), stop)
}

ss_model <- function(
    go = c("exgaussian", "racing_diffusion"),
    stop = c("exgaussian", "lognormal", "weibull", "normal")
) {
  go <- match.arg(go)
  stop <- match.arg(stop)
  go_spec <- ss_go_spec(go)
  stop_spec <- ss_stop_spec(stop)
  p_types <- c(go_spec$p_types, stop_spec$p_types, tf = qnorm(0), gf = qnorm(0),
               go_spec$tail_p_types, stop_spec$tail_p_types)
  transform <- c(go_spec$transform, stop_spec$transform, tf = "pnorm", gf = "pnorm",
                 go_spec$tail_transform, stop_spec$tail_transform)
  minmax <- cbind(go_spec$minmax, stop_spec$minmax, tf = c(.001, .999), gf = c(.001, .999),
                  go_spec$tail_minmax, stop_spec$tail_minmax)
  exception <- c(go_spec$exception, tf = 0, gf = 0,
                 go_spec$tail_exception, stop_spec$tail_exception)

  list(
    type = "RACE",
    c_name = ss_backends[[go]][[stop]],
    p_types = p_types,
    transform = list(func = transform),
    bound = list(minmax = minmax, exception = exception),
    Ttransform = ss_model_ttransform(go, sprintf('stop_signal(go = "%s", stop = "%s")', go, stop)),
    rfun = function(data = NULL, pars) {
      rSS(data, pars, go_spec$rfun, stop_spec$rfun)
    },
    ss_info = list(
      go_family = go, stop_family = stop,
      go_parameters = names(go_spec$p_types),
      stop_parameters = names(stop_spec$p_types)
    )
  )
}

#### Stop-signal simulation ----

# Truncated (lower) ex-Gaussian sampler matching likelihood's lower bound handling
rtexG <- function(n, mu, sigma, tau, lb) {
  # Vectorized over parameters; draws from exG truncated at lb
  # n should equal length(mu)==length(sigma)==length(tau)==length(lb)
  out <- numeric(n)
  need <- rep(TRUE, n)
  if (length(mu) != n || length(sigma) != n || length(tau) != n || length(lb) != n)
    stop("rtexG parameter lengths must equal n")
  while (any(need)) {
    k <- sum(need)
    x <- rnorm(k, mean = mu[need], sd = sigma[need]) + rexp(k, rate = 1/tau[need])
    ok <- x > lb[need]
    if (any(ok)) {
      idx <- which(need)[ok]
      out[idx] <- x[ok]
      need[idx] <- FALSE
    }
  }
  out
}

# Go and stop-triggered responses share a distribution. Only the latter
# start at the signal and can still finish after successful inhibition.
rSS <- function(data, pars, go_sampler, stop_sampler) {
  labels <- levels(data$lR)
  nacc <- length(labels)
  first <- seq.int(1L, nrow(pars), by = nacc)
  n <- length(first)
  ssd <- pars[first, "SSD"]
  is_st <- pars[, "lI"] == 1
  acc_st <- which(is_st[seq_len(nacc)])

  # One go failure and one trigger failure decision per trial.
  go_failed <- pars[first, "gf"] > runif(n)
  go <- which(!rep(go_failed, each = nacc) & !is_st)
  dt <- matrix(Inf, nrow = nacc, ncol = n)
  if (length(go)) dt[go] <- go_sampler(pars, go)

  # A missing SSD denotes a staircase trial. An infinite SSD denotes a go trial.
  signals <- which(!is.infinite(ssd))
  triggered <- logical(n)
  triggered[signals] <- pars[first[signals], "tf"] < runif(length(signals))
  if (length(acc_st)) {
    st <- which(is_st & rep(triggered, each = nacc))
    if (length(st)) dt[st] <- go_sampler(pars, st)
  }
  dt <- rbind(Inf, dt)
  if (any(triggered)) dt[1L, triggered] <- stop_sampler(pars, first[triggered])

  response <- rt <- rep(NA_real_, n)
  stair <- is.na(ssd)
  if (any(stair)) {
    staircase <- attr(data, "staircase")
    if (is.null(staircase)) stop("When SSD has NAs a staircase list must be supplied!")
    result <- apply_staircase_trials(dt[, stair, drop = FALSE], staircase, acc_st)
    response[stair] <- result$sR
    rt[stair] <- result$srt
    ssd[stair] <- result$SSD
  }

  fixed <- which(!stair)
  if (length(fixed)) {
    delayed <- c(1L, 1L + acc_st)
    dt[delayed, fixed] <- sweep(dt[delayed, fixed, drop = FALSE], 2, ssd[fixed], "+")
    winner <- apply(dt[, fixed, drop = FALSE], 2, which.min)
    # When inhibition wins, only a stop-triggered response can be observed.
    if (length(acc_st)) {
      stopped <- which(winner == 1L)
      if (length(stopped)) {
        st_times <- dt[1L + acc_st, fixed[stopped], drop = FALSE]
        winner[stopped] <- 1L + acc_st[apply(st_times, 2, which.min)]
      }
    }
    times <- dt[cbind(winner, fixed)]
    observed <- winner != 1L & is.finite(times)
    response[fixed[observed]] <- winner[observed] - 1L
    rt[fixed[observed]] <- times[observed]
  }

  out <- data.frame(R = factor(response, levels = seq_len(nacc), labels = labels), rt = rt)
  if (any(stair)) out$SSD <- ssd
  out
}

# Saved stop-dist fits call these names with an extra 'ok' argument.
ss_saved_rfun <- function(go, stop = "exgaussian") {
  simulate <- ss_model(go, stop)$rfun
  function(data, pars, ok = NULL) simulate(data, pars)
}

rSSexGaussian        <- ss_saved_rfun("exgaussian")
rSSexGaussianLNormal <- ss_saved_rfun("exgaussian", "lognormal")
rSSexGaussianNormal  <- ss_saved_rfun("exgaussian", "normal")
rSSexGaussianWeibull <- ss_saved_rfun("exgaussian", "weibull")
rSShybrid            <- ss_saved_rfun("racing_diffusion")
rSShybridLNormal     <- ss_saved_rfun("racing_diffusion", "lognormal")
rSShybridNormal      <- ss_saved_rfun("racing_diffusion", "normal")
rSShybridWeibull     <- ss_saved_rfun("racing_diffusion", "weibull")

#' The ex-Gaussian race model of the stop signal task
#'
#' Model file to estimate the ex-Gaussian race model of stop signal task data in EMC2.
#'
#' Model files are almost exclusively used in `design()`.
#'
#' @details
#'
#' Default values are used for all parameters that are not explicitly listed in the `formula`
#' argument of `design()`.They can also be accessed with `SSEXG()$p_types`.
#'
#' | **Parameter** | **Transform** | **Natural scale** | **Default**   | **Mapping**                    | **Interpretation**                                            |
#' |-----------|-----------|---------------|-----------|----------------------------|-----------------------------------------------------------|
#' | *mu*       | log         | \[0, Inf\]     | log(.4)         |                            | Mean of Gaussian component of ex-Gaussian go finish time distribution              |
#' | *sigma*       | log       | \[0, Inf\]        | log(.05)    |                            | Standard deviation of Gaussian component of ex-Gaussian go finish time distribution                                        |
#' | *tau*      | log       | \[0, Inf\]        | log(.1)    |                            | Mean (inverse rate) of exponential component of ex-Gaussian go finish time distribution                                          |
#' | *muS*       | log       | \[0, Inf\]        | log(.3)    |                            | Mean of Gaussian component of ex-Gaussian stop finish time distribution           |
#' | *sigmaS*       | log    | \[0, Inf\]        | log(.025)|                   | Standard deviation of Gaussian component of ex-Gaussian stop finish time distribution                              |
#' | *tauS*      | log    | \[0, Inf\]        | log(.05)  |  | Mean (inverse rate) of exponential component of ex-Gaussian stop finish time distribution       |
#' | *tf*      | probit       | \[0, 1\]        | qnorm(0)    |                            | Attentional lapse rate for stop process ("trigger failure")           |
#' | *gf*     | probit       | \[0, 1\]        | qnorm(0)    |                            | Attentional lapse rate for go process ("go failure")    |
#' | *exg_lb*      | -       | \[-Inf, Inf\]        | 0    |                            | Lower bound of ex-Gaussian go finish time distribution           |
#' | *exgS_lb*     | -       | \[-Inf, Inf\]        | 0    |                            | Lower bound of ex-Gaussian stop finish time distribution    |
#'
#' Because the ex-Gaussian stop signal model is a race model, it has one accumulator per response option.
#' EMC2 automatically constructs a factor representing the accumulators `lR` (i.e., the
#' latent response) with level names taken from the `R` column in the data.
#'
#' For race models, the `design()` argument `matchfun` can be provided, a
#' function that takes the `lR` factor (defined in the augmented data (d)
#' in the following function) and returns a logical defining the correct response.
#' In the example below, the match is simply such that the `S` factor equals the
#' latent response factor: `matchfun=function(d)d$S==d$lR`. Then `matchfun` is
#' used to automatically create a latent match (`lM`) factor with
#' levels `FALSE` (i.e., the stimulus does not match the accumulator) and `TRUE`
#' (i.e., the stimulus does match the accumulator). This is added internally
#' and can also be used in model formula.
#'
#' The race model of the stop signal task was first introduced by Logan & Cowan (1984), who modeled task performance as a race between two stochastic processes: a go process for response execution (triggered by the choice stimulus), and a stop process for response inhibition (triggered by the stop signal).
#' Several review papers provide further background on the task paradigm and modelling framework (e.g., Matzke et al., 2018; Verbruggen et al., 2019; Colonius et al., 2023).
#'
#' Early work on the ex-Gaussian distribution as a descriptive model of RT data includes Ratcliff & Murdock (1976), Ratcliff (1979), and Heathcote et al. (1991).
#' Matzke et al. (2013) introduced the ex-Gaussian distribution as a parametric model of the finish time distributions of the go and stop processes.
#' This work was extended in Matzke et al. (2019) to allow for an arbitrary number of go processes.
#' Lastly, attentional lapse rate parameters for the stop process and go process, termed "trigger failure" (`tf`) and "go failure" (`gf`) respectively, were introduced in Matzke et al. (2017) and Matzke et al. (2019).
#'
#' Note that the ex-Gaussian parameters `mu`, `sigma`, and `tau` do not have clear psychological interpretations (Matzke & Wagenmakers, 2009).
#' Inference is typically based on the mean of the ex-Gaussian distribution. For an untruncated go distribution, this is `mu + tau`, using parameters on their natural scale.
#' The mean of the stop process finish time distribution is taken as the stop signal reaction time (SSRT), which is typically the primary modelling outcome of interest.
#'
#' For an untruncated ex-Gaussian stop distribution, the mean is `muS + tauS`,
#' using parameters on their natural scale. By default, the distribution is
#' truncated below zero (`exgS_lb = 0`), so its mean generally differs from this
#' sum. Use [ssrt_summary()] for posterior SSRT summaries that account for
#' truncation.
#'
#' The ex-Gaussian distribution has support on the real line \eqn{\left(-\infty, \infty\right)}.
#' To prevent evaluation of impossible (i.e., negative) or implausibly fast finish times, lower truncation is applied to both the go and stop finish time distributions, using the parameters `exg_lb` and `exgS_lb`, respectively.
#' The default value of `exg_lb` is also `0`.
#' If strict replication of the "original" ex-Gaussian race models (e.g., Matzke et al., 2013; 2019) is desired, both `exg_lb` and `exgS_lb` should be set to `-Inf`, using the `constants` argument of the [design()] function.
#'
#' @references
#' Colonius, H., & Diederich, A. (2023). Modeling response inhibition in the stop signal task. *F. G. Ashby, H. Colonius, & E. N. Dzhafarov (Eds.), New Handbook of Mathematical Psychology*, *3*, 311-356. \doi{10.1017/9781108902724.008}
#'
#' Heathcote, A., Popiel, S. J., & Mewhort, D. J. (1991). Analysis of response time distributions: an example using the Stroop task. *Psychological Bulletin*, *109*(2), 340. \doi{10.1037/0033-2909.109.2.340}
#'
#' Logan, G. D., & Cowan, W. B. (1984). On the ability to inhibit thought and action: A theory of an act of control. *Psychological Review*, *91*(3), 295. \doi{10.1037/0033-295X.91.3.295}
#'
#' Matzke, D., & Wagenmakers, E. J. (2009). Psychological interpretation of the ex-Gaussian and shifted Wald parameters: A diffusion model analysis. *Psychonomic Bulletin & Review*, *16*, 798-817. \doi{10.3758/PBR.16.5.798}
#'
#' Matzke, D., Dolan, C. V., Logan, G. D., Brown, S. D., & Wagenmakers, E. J. (2013). Bayesian parametric estimation of stop-signal reaction time distributions. *Journal of Experimental Psychology: General*, *142*(4), 1047. \doi{10.1037/a0030543}
#'
#' Matzke, D., Love, J., & Heathcote, A. (2017). A Bayesian approach for estimating the probability of trigger failures in the stop-signal paradigm. *Behavior Research Methods*, *49*, 267-281. \doi{10.3758/s13428-015-0695-8}
#'
#' Matzke, D., Verbruggen, F., & Logan, G. (2018). The stop-signal paradigm. *Stevens’ handbook of experimental psychology and cognitive neuroscience*, *5*, 383-427. \doi{10.1002/9781119170174.epcn510}
#'
#' Matzke, D., Curley, S., Gong, C. Q., & Heathcote, A. (2019). Inhibiting responses to difficult choices. *Journal of Experimental Psychology: General*, *148*(1), 124. \doi{10.1037/xge0000525}
#'
#' Ratcliff, R., & Murdock, B. B. (1976). Retrieval processes in recognition memory. *Psychological Review*, *83*(3), 190. \doi{10.1037/0033-295X.83.3.190}
#'
#' Ratcliff, R. (1979). Group reaction time distributions and an analysis of distribution statistics. *Psychological Bulletin*, *86*(3), 446. \doi{10.1037/0033-2909.86.3.446}
#'
#' Schmolesky, M. T., Wang, Y., Hanes, D. P., Thompson, K. G., Leutgeb, S., Schall, J. D., & Leventhal, A. G. (1998). Signal timing across the macaque visual system. *Journal of Neurophysiology*, *79*(6), 3272-3278. \doi{10.1152/jn.1998.79.6.3272}
#'
#' Tanis, C. C., Heathcote, A., Zrubka, M., & Matzke, D. (2024). A hybrid approach to dynamic cognitive psychometrics: Dynamic cognitive psychometrics. *Behavior Research Methods*, *56*(6), 5647-5666. \doi{10.3758/s13428-023-02295-y}
#'
#' Verbruggen, F., Aron, A. R., Band, G. P., Beste, C., Bissett, P. G., Brockett, A. T., ... & Boehler, C. N. (2019). A consensus guide to capturing the ability to inhibit actions and impulsive behaviors in the stop-signal task. *elife*, *8*, e46323. \doi{10.7554/eLife.46323}
#'
#' @return A model list with all the necessary functions to sample
#' @export
SSEXG <- function() {
  stop_signal(go = "exgaussian", stop = "exgaussian")
}

#' The hybrid Wald / ex-Gaussian race model of the stop signal task
#'
#' Model file to estimate the hybrid Wald / ex-Gaussian race model of stop signal task data in EMC2.
#'
#' Model files are almost exclusively used in `design()`.
#'
#' @details
#'
#' Default values are used for all parameters that are not explicitly listed in the `formula`
#' argument of `design()`.They can also be accessed with `SSRDEX()$p_types`.
#'
#' | **Parameter** | **Transform** | **Natural scale** | **Default**   | **Mapping**                    | **Interpretation**                                            |
#' |-----------|-----------|---------------|-----------|----------------------------|-----------------------------------------------------------|
#' | *v*       | log       | \[0, Inf\]      | log(1)    |                  | Evidence-accumulation rate (drift rate) of the go process                       |
#' | *A*       | log       | \[0, Inf\]      | log(0)    |                  | Between-trial variation (range) in start point of the go process                |
#' | *B*       | log       | \[0, Inf\]      | log(1)    | *b* = *B* + *A*      | Distance from *A* to *b* (response threshold) of the go process                  |
#' | *t0*      | log       | \[0, Inf\]      | log(0)    |                  | Non-decision time of the go process                                            |
#' | *s*       | log       | \[0, Inf\]      | log(1)    |                  | Within-trial standard deviation of drift rate of the go process                |
#' | *muS*       | log       | \[0, Inf\]        | log(.3)    |                            | Mean of Gaussian component of ex-Gaussian stop finish time distribution           |
#' | *sigmaS*       | log    | \[0, Inf\]        | log(.025)|                   | Standard deviation of Gaussian component of ex-Gaussian stop finish time distribution                              |
#' | *tauS*      | log    | \[0, Inf\]        | log(.05)  |  | Mean (inverse rate) of exponential component of ex-Gaussian stop finish time distribution       |
#' | *tf*      | probit       | \[0, 1\]        | qnorm(0)    |                            | Attentional lapse rate for stop process ("trigger failure")           |
#' | *gf*     | probit       | \[0, 1\]        | qnorm(0)    |                            | Attentional lapse rate for go process ("go failure")    |
#' | *exgS_lb*     | -       | \[-Inf, Inf\]        | 0    |                            | Lower bound of ex-Gaussian stop finish time distribution    |
#'
#' All parameters are estimated on the log scale, with the exception of `tf` and `gf` which are estimated on the probit scale, and `exgS_lb` which is estimated on the natural scale.
#'
#' The parameterization *b* = *B* + *A* ensures that the response threshold *b* is
#' always higher than the between trial variation in start point.
#'
#' Conventionally, `s` is fixed to 1 to satisfy scaling constraints.
#'
#' Because the ex-Gaussian stop signal model is a race model, it has one accumulator per response option.
#' EMC2 automatically constructs a factor representing the accumulators `lR` (i.e., the
#' latent response) with level names taken from the `R` column in the data.
#'
#' For race models, the `design()` argument `matchfun` can be provided, a
#' function that takes the `lR` factor (defined in the augmented data (d)
#' in the following function) and returns a logical defining the correct response.
#' In the example below, the match is simply such that the `S` factor equals the
#' latent response factor: `matchfun=function(d)d$S==d$lR`. Then `matchfun` is
#' used to automatically create a latent match (`lM`) factor with
#' levels `FALSE` (i.e., the stimulus does not match the accumulator) and `TRUE`
#' (i.e., the stimulus does match the accumulator). This is added internally
#' and can also be used in model formula.
#'
#' This hybrid race model of the stop signal task was introduced in Tanis et al. (2024).
#'
#' Note that, in contrast to the parameters of the go process, the ex-Gaussian stop process parameters `muS`, `sigmaS`, and `tauS` do not have clear psychological interpretations (Matzke & Wagenmakers, 2009).
#' Matzke et al. (2020) showed that evidence accumulation models of the stop process have poor psychometric properties.
#' Thus, this hybrid race model - with an evidence accumulation account of _going_ and a descriptive account of _stopping_ - represents a compromise between process realism and practically useful measurement properties (Tanis et al., 2024).
#'
#' The mean of the stop distribution is taken as the stop signal reaction time (SSRT).
#'
#' For an untruncated ex-Gaussian stop distribution, the mean is `muS + tauS`,
#' using parameters on their natural scale. By default, the distribution is
#' truncated below zero (`exgS_lb = 0`), so its mean generally differs from this
#' sum. Use [ssrt_summary()] for posterior SSRT summaries that account for
#' truncation.
#'
#' The ex-Gaussian distribution has support on the real line \eqn{\left(-\infty, \infty\right)}.
#' To prevent evaluation of impossible (i.e., negative) or implausibly fast stop finish times, lower truncation is applied to the stop finish time distribution using the parameter `exgS_lb`.
#'
#' @references
#'
#' Matzke, D., & Wagenmakers, E. J. (2009). Psychological interpretation of the ex-Gaussian and shifted Wald parameters: A diffusion model analysis. *Psychonomic Bulletin & Review*, *16*, 798-817. \doi{10.3758/PBR.16.5.798}
#'
#' Matzke, D., Logan, G. D., & Heathcote, A. (2020). A cautionary note on evidence-accumulation models of response inhibition in the stop-signal paradigm. *Computational Brain & Behavior*, *3*(3), 269-288. \doi{10.1007/s42113-020-00075-x}
#'
#' Tanis, C. C., Heathcote, A., Zrubka, M., & Matzke, D. (2024). A hybrid approach to dynamic cognitive psychometrics: Dynamic cognitive psychometrics. *Behavior Research Methods*, *56*(6), 5647-5666. \doi{10.3758/s13428-023-02295-y}
#'
#' @return A model list with all the necessary functions to sample
#' @export
SSRDEX <- function() {
  ss_model(go = "racing_diffusion", stop = "exgaussian")
}
