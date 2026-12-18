#' Ex-Gaussian race
#'
#' Each accumulator has a positive ex-Gaussian finishing time with Gaussian
#' location `mu`, standard deviation `sigma` and exponential mean `tau`.
#' A nondecision time `t0` shifts the finishing time.
#' @export
REXG <- function() {
  .race_model("exgauss", c(mu = log(.4), sigma = log(.05), tau = log(.1), t0 = -Inf),
              c(mu = 0, sigma = 1e-6, tau = 1e-6, t0 = 0), c(t0 = 0), NULL)
}

#' Stop-signal races
#'
#' Each GO response has an accumulator that starts at time zero. On signal
#' trials the stop accumulator starts at `SSD` seconds and inhibits GO responses.
#' Use `Inf` on go trials. `gf` is the probability that no GO process starts.
#' `tf` is the probability that the stop process fails to start.
#' The Gaussian and ex-Gaussian times are conditioned on exceeding their
#' nonnegative lower bounds in seconds. These default to zero. Set `exg_lb`
#' for GO and `exgS_lb` or `normS_lb` for stopping in [design()].
#'
#' @param go GO distribution. `exgaussian` uses `mu`, `sigma` and `tau`.
#'   `racing_diffusion` uses the parameters of [RDM()].
#' @param stop Stop distribution. The positive ex-Gaussian uses `muS`,
#'   `sigmaS` and `tauS`. The positive normal uses `muS` and `sigmaS`.
#'   For the lognormal use `meanlogS` and `sdlogS` in log seconds.
#' @param signal Responses that start with the stop signal, e.g. `"change"`.
#'   They share the stop trigger and can finish even if stopping succeeds.
#'   The remaining responses start at time zero.
#' @return A model specification for [design()]. `SSEXG` and `SSRDEX`
#'   use ex-Gaussian stopping with ex-Gaussian and diffusion GO times respectively.
#' @export
stop_signal <- function(go = c("exgaussian", "racing_diffusion"),
                        stop = c("exgaussian", "lognormal", "normal"), signal = character()) {
  go <- match.arg(go)
  stop <- match.arg(stop)
  m <- if (go == "exgaussian") {
    .race_model("exgauss", log(c(mu = .4, sigma = .05, tau = .1)),
                c(mu = 0, sigma = 1e-4, tau = 1e-4), NULL, NULL)
  } else RDM()
  defaults <- switch(stop, exgaussian = log(c(muS = .3, sigmaS = .025, tauS = .05)),
    normal = log(c(muS = .25, sigmaS = .05)), lognormal = log(c(meanlogS = .3, sdlogS = .25)))
  limits <- switch(stop, exgaussian = cbind(muS = c(0, Inf), sigmaS = c(1e-4, Inf), tauS = c(1e-4, Inf)),
    normal = cbind(muS = c(0, Inf), sigmaS = c(1e-4, Inf)),
    lognormal = cbind(meanlogS = c(-Inf, Inf), sdlogS = c(1e-4, 3)))
  lower <- c(if (go == "exgaussian") "exg_lb",
             switch(stop, exgaussian = "exgS_lb", normal = "normS_lb"))
  m$type <- "AccumulatR"
  m$ss_info <- list(go_family = go, stop_family = stop, stop_parameters = names(defaults), signal = signal)
  m$p_types <- c(m$p_types, defaults, tf = -Inf, gf = -Inf)
  m$transform$func <- c(m$transform$func,
    setNames(ifelse(names(defaults) == "meanlogS", "identity", "exp"), names(defaults)),
    tf = "pnorm", gf = "pnorm")
  m$bound$minmax <- cbind(m$bound$minmax, limits, tf = c(.001, .999), gf = c(.001, .999))
  m$bound$exception <- c(m$bound$exception, tf = 0, gf = 0)
  for (name in lower) {
    m$p_types[name] <- 0
    m$transform$func[name] <- "identity"
    m$bound$minmax <- cbind(m$bound$minmax, matrix(c(0, Inf), dimnames = list(NULL, name)))
    m$bound$exception[name] <- 0
  }
  m
}

#' @rdname stop_signal
#' @export
SSEXG <- function() stop_signal()

#' @rdname stop_signal
#' @export
SSRDEX <- function() stop_signal("racing_diffusion")

stop_signal_race <- function(responses, go_dist = c("exgauss", "RDM"),
                             stop_dist = c("exgauss", "lognormal", "normal"), signal = character()) {
  go_dist <- match.arg(go_dist)
  stop_dist <- match.arg(stop_dist)
  ids <- paste0("go", seq_along(responses))
  change <- responses %in% signal
  go <- ids[!change]
  if (!length(go) || !all(signal %in% responses)) stop("Supply at least one GO response and valid signal labels.")
  spec <- AccumulatR::race_spec()
  for (id in ids) spec <- AccumulatR::add_accumulator(spec, id, go_dist)
  spec <- AccumulatR::add_accumulator(spec, "stop", stop_dist)
  for (i in seq_along(ids)) {
    rule <- if (change[i]) ids[i] else AccumulatR::inhibit(ids[i], "stop")
    spec <- AccumulatR::add_outcome(spec, responses[i], rule)
  }
  spec <- AccumulatR::add_trigger(spec, "gf", go)
  spec <- AccumulatR::add_trigger(spec, "tf", c("stop", ids[change]))
  spec <- AccumulatR::add_component(spec, "go", go)
  spec <- AccumulatR::add_component(spec, "signal", c(ids, "stop"))
  shared <- switch(stop_dist,
    exgauss = list(muS = "stop.mu", sigmaS = "stop.sigma", tauS = "stop.tau"),
    normal = list(muS = "stop.mu", sigmaS = "stop.sigma"),
    lognormal = list(meanlogS = "stop.m", sdlogS = "stop.s"))
  shared$stop_delay <- "stop.t0"
  rename <- if (go_dist == "RDM" && stop_dist == "lognormal") c("rdm.s" = "s")
  spec <- AccumulatR::set_parameters(spec, share = shared, rename = rename)
  AccumulatR::finalize_model(spec)
}

.bind_stop <- function(model, responses) {
  family <- model$ss_info$stop_family
  spec <- stop_signal_race(responses, model$family,
    if (family == "exgaussian") "exgauss" else family, model$ss_info$signal)
  provider <- AccumulatR_model(spec)()
  provider[names(model)] <- model
  provider$accumulatr_bridge$lower <- c(
    if (model$family == "exgauss") c(t0 = "exg_lb"),
    stop_delay = switch(family, exgaussian = "exgS_lb", normal = "normS_lb", NA_character_))
  provider
}

#' Assign stop-signal delays for simulated trials
#'
#' Use `functions = list(SSD = make_ssd())` in [design()] or [make_data()].
#' Predictions keep the recorded go and signal trials. After a successful
#' stop, the next delay increases by `stairstep` seconds. After a response it
#' decreases. Each participant starts a new staircase. Supplying `values`
#' instead draws fixed delays independently. For a custom staircase, use
#' `SSD = adaptive(.25, ~ max(0, SSD + ifelse(is.na(R), .05, -.05)),`
#' `when = ~ trial_type == "stop")`. With no recorded SSD column, the
#' condition selects the signal trials.
#' @param values Fixed delays in seconds.
#' @param p Probabilities of each fixed delay. The remaining probability gives
#'   go trials. A single probability is shared equally among the delays.
#' @param SSD0,stairstep,stairmin,stairmax Initial delay, step and limits in seconds.
#' @param p_stop Probability of a signal trial when `p` is omitted.
#' @param factors Column names defining separate staircases within participants.
#' @return An [adaptive()] rule or a function sampling fixed delays.
#'   Go trials use `Inf`. For regression on delay use a finite predictor such
#'   as `delay = ~ ifelse(is.finite(SSD), SSD, 0)` in the same list.
#' @export
make_ssd <- function(values = NULL, p = NULL, SSD0 = .25, stairstep = .05,
                     stairmin = 0, stairmax = Inf, p_stop = .25, factors = NULL) {
  delays <- values %||% SSD0
  prob <- p %||% p_stop
  if (length(prob) == 1L) prob <- rep(prob / length(delays), length(delays))
  if (!length(delays) || any(!is.finite(delays) | delays < 0) ||
      length(prob) != length(delays) || any(prob < 0) || sum(prob) > 1)
    stop("Supply nonnegative delays and probabilities with a total of at most one.")
  generate <- function(d) c(delays, Inf)[sample.int(length(delays) + 1L, nrow(d),
    replace = TRUE, prob = c(prob, 1 - sum(prob)))]
  if (is.null(values)) {
    if (stairmin < 0 || SSD0 < stairmin || SSD0 > stairmax || stairstep <= 0)
      stop("Use a positive step and an initial SSD within the staircase limits.")
    update <- substitute(~ min(hi, max(lo, SSD + ifelse(is.na(R), step, -step))),
                         list(hi = stairmax, lo = stairmin, step = stairstep))
    rule <- adaptive(SSD0, as.formula(update, env = baseenv()))
    rule$by <- factors
    rule$schedule <- generate
    return(rule)
  }
  generate
}

# A staircase changes the delay. The go/signal sequence is fixed before
# simulation, either by the recorded SSDs, a sampling rule or a condition.
.signal_schedule <- function(data, design) {
  state <- design$rules$states$SSD
  schedule <- state$schedule %||% design$Ffunctions$SSD
  if (!is.null(schedule)) return(schedule(data))
  if (is.null(state)) stop("Supply SSD in seconds or a rule such as SSD = make_ssd().")
  if (is.null(state$when)) return(state$initial)
  inputs <- all.vars(state$when)
  if (any(.response_column(inputs)) || any(inputs %in% .rule_outputs(design$rules)))
    stop("Specify go and signal trials before generating responses.")
  plan <- list(static = list(signal = state$when), inputs = inputs, states = list(),
               before = list(), after = list(), lags = list())
  signal <- replay_trials(.rule_plan(plan, data))[, 1L]
  ifelse(signal, state$initial, Inf)
}

#' Stop-signal reaction times
#'
#' Summarize the time from the signal to completion of a triggered stop process.
#' Results are in seconds, separately for each design cell affecting stopping.
#' `combined` uses each fitted participant. `fixed` sets all deviations to zero.
#' `population` uses [draws()] to generate one new participant per observed
#' participant per draw, retaining population predictors. Within each draw it
#' combines within-participant variance and variance between participant means.
#' @param x A fitted stop-signal model.
#' @param level One of `combined`, `population` or `fixed`.
#' @param probs Posterior quantiles.
#' @param seed Random seed for population draws.
#' @return Posterior summaries of the SSRT mean and standard deviation.
#' @export
ssrt_summary <- function(x, level = c("combined", "population", "fixed"),
                         probs = c(.025, .5, .975), seed = 20260812) {
  level <- match.arg(level)
  design <- get_design(x)
  info <- design$model()$ss_info
  if (is.null(info)) stop("Supply a fitted stop-signal model.")
  variables <- unique(unlist(design$formulas$predictors[c(info$stop_parameters, "exgS_lb", "normS_lb")]))
  if (length(intersect(variables, c("lR", "lM", "racer"))) ||
      !is.null(design$model()$trend))
    stop("SSRT summaries require stop parameters defined by trial conditions.")
  formula <- if (length(variables)) stats::reformulate(variables) else ~ 1
  by_subject <- draws(x, if (level == "fixed") "fixed" else "combined", "natural",
                      formula, regenerate = if (level == "population") "subjects", seed = seed)
  moments <- lapply(by_subject, function(values) {
    p <- function(name) matrix(values[,,,name], ncol = dim(values)[3], dimnames = list(NULL, dimnames(values)[[3]]))
    if (info$stop_family == "lognormal") {
      v <- p("sdlogS")^2
      m <- exp(p("meanlogS") + v / 2)
      return(list(m = m, v = m^2 * expm1(v)))
    }
    exg <- info$stop_family == "exgaussian"
    b <- p(if (exg) "exgS_lb" else "normS_lb")
    s <- p("sigmaS")
    a <- (b - p("muS")) / s
    tail <- pnorm(a, lower.tail = FALSE, log.p = TRUE)
    ratio <- exp(stats::dnorm(a, log = TRUE) - tail)
    m <- s * (ratio - a)
    v <- s^2 * (1 - ratio * (ratio - a))
    if (!exg) return(list(m = b + m, v = v))
    # If the normal part falls below b, the exponential residual is memoryless.
    tau <- p("tauS")
    r <- s / tau
    w <- stats::plogis(tail - r * (r / 2 - a) - pnorm(a - r, log.p = TRUE))
    list(m = b + tau + w * m, v = tau^2 + w * (v + (1 - w) * m^2))
  })
  if (level == "population") {
    cells <- unique(unlist(lapply(moments, function(x) colnames(x$m))))
    pooled <- lapply(cells, function(cell) {
      group <- Filter(function(x) cell %in% colnames(x$m), moments)
      means <- do.call(cbind, lapply(group, function(x) x$m[,cell]))
      within <- Reduce("+", lapply(group, function(x) x$v[,cell])) / length(group)
      m <- rowMeans(means)
      list(m = m, v = within + rowMeans((means - m)^2))
    })
    names(pooled) <- cells
    moments <- list(population = list(m = do.call(cbind, lapply(pooled, `[[`, "m")),
                                      v = do.call(cbind, lapply(pooled, `[[`, "v"))))
  }
  tables <- lapply(names(moments), function(group) {
    x <- moments[[group]]
    stats <- function(v) c(mean = mean(v), sd = sd(v), quantile(v, probs))
    data.frame(group = group, condition = rep(colnames(x$m), 2),
      parameter = rep(c("ssrt_mean", "ssrt_sd"), each = ncol(x$m)),
      rbind(t(apply(x$m, 2, stats)), t(apply(sqrt(x$v), 2, stats))), check.names = FALSE, row.names = NULL)
  })
  do.call(rbind, tables)
}
