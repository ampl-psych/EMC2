dat <- data.frame(subjects = factor(1), S = factor(c(1, 1, 2, 2)),
                  R = factor(c(1, 2, 1, 2)), rt = c(.45, .6, .8, 1.1),
                  x = c(0, .25, .6, 1), y = c(.4, .1, .8, .3))
base_pars <- c(m = -.6, m_lMTRUE = -.4, s = log(.5), t0 = log(.2))

trend_model <- function(trend) {
  des <- design(data = dat, model = LNR, matchfun = function(d) d$S == d$lR,
                formula = list(m ~ lM, s ~ 1, t0 ~ 1), trend = trend,
                report_p_vector = FALSE)
  make_emc(dat, des, type = "single", compress = FALSE, n_chains = 1,
           rt_resolution = 1e-12)
}

# The winning accumulator contributes its density and the loser its survival.
check_trend <- function(trend, pars, m = -.6, effect = -.4, s = .5, t0 = .2, advantage = 0) {
  emc <- trend_model(trend)
  match <- dat$S == dat$R
  winner <- m + match * effect + advantage
  loser <- m + (!match) * effect - advantage
  expected <- dlnorm(dat$rt - t0, winner, s, log = TRUE) +
    plnorm(dat$rt - t0, loser, s, lower.tail = FALSE, log.p = TRUE)
  actual <- calc_ll_manager(rbind(c(base_pars, pars)), emc[[1]]$data[[1]], emc[[1]]$model,
                            return_trialwise = TRUE)
  expect_equal(as.numeric(actual), expected, tolerance = 1e-8)
}

test_that("trends act on coefficients, linear predictors and transformed values in order", {
  trend <- make_trend(
    make_base("m_lMTRUE", "lin", make_kernel("x", "lin_incr")),
    make_base("s", "lin", make_kernel("x", "exp_decr"), phase = "pretransform"),
    make_base("t0", "lin", make_kernel("y", "pow_incr"), phase = "posttransform"))
  pars <- c(s.d_ed = log(2), t0.d_pi = log(1.5), m_lMTRUE.w = .2, s.w = -.1, t0.w = .08)
  check_trend(trend, pars, effect = -.4 + .2 * dat$x,
              s = .5 * exp(-.1 * exp(-2 * dat$x)),
              t0 = .2 + .08 * (1 - (1 + dat$y)^(-1.5)))
})

test_that("shared trend weights act on the requested scale", {
  for (phase in c("premap", "posttransform")) {
    trend <- make_trend(
      make_base("m", "lin", make_kernel("x", "lin_incr"), phase = phase),
      make_base("s", "lin", make_kernel("y", "lin_incr"), phase = phase),
      shared = list(weight = list("m.w", "s.w")))
    s <- if (phase == "premap") .5 * exp(.2 * dat$y) else .5 + .2 * dat$y
    check_trend(trend, c(weight = .2), m = -.6 + .2 * dat$x, s = s)
  }
})

test_that("multiple trends combine centered covariates and parameter inputs", {
  trend <- make_trend(
    make_base("m", "centered", make_kernel(c("x", "y"), "exp_incr"), phase = "pretransform"),
    make_base("m", "lin", make_kernel(NULL, "lin_incr", par_input = "t0"), phase = "pretransform"))
  pars <- c(m.d_ei = log(2), m.w_exp_incr = .15, m.w_lin_incr = -.1)
  centered <- 1 - exp(-2 * dat$x) - exp(-2 * dat$y)
  check_trend(trend, pars, m = -.6 + .15 * centered - .1 * log(.2))
})

test_that("covariate coding applies opposite effects to competing accumulators", {
  difference <- function(dadm, covs) {
    sign <- ifelse(dadm$lR == "1", 1, -1)
    out <- cbind(sign, -sign)
    colnames(out) <- covs
    out
  }
  trend <- make_trend(make_base("m", "lin", make_kernel(c("x", "y"), "lin_incr"),
                                coding = list(diff = difference)))
  advantage <- ifelse(dat$R == "1", 1, -1) * (dat$x - dat$y)
  check_trend(trend, c(m.w_diff = .3), advantage = .3 * advantage)
})

test_that("sequential simulation uses RT feedback", {
  withr::local_seed(123, .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion")
  trend <- make_trend(make_base("m", "lin", make_kernel("rt", "delta"), phase = "pretransform"))
  des <- design(factors = list(subjects = 1, S = 1:2), Rlevels = 1:2,
                covariates = "rt", trend = trend, formula = list(m ~ 1, s ~ 1, t0 ~ 1),
                model = LNR, report_p_vector = FALSE)
  p <- c(m = -.5, s = log(.3), t0 = log(.2), m.w = .5, m.q0 = 0, m.alpha = qnorm(.2))
  simulated <- make_data(p, des, n_trials = 10, covariates = data.frame(rt = rep(NA_real_, 20)),
                         conditional_on_data = FALSE, return_trialwise_parameters = TRUE)
  q <- numeric(nrow(simulated))
  for (i in 2:length(q)) q[i] <- q[i - 1] + .2 * (simulated$rt[i - 1] - q[i - 1])
  expect_equal(attr(simulated, "trialwise_parameters")$m,
               rep(-.5 + .5 * q, each = 2), tolerance = 1e-8)
})
