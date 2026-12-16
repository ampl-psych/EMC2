# Separate intervals resolve the Gaussian rise and exponential tail.
exg_integral_reference <- function(p, survivor, upper = Inf) {
  mu <- p["muS"]; sigma <- p["sigmaS"]; tau <- p["tauS"]
  lower <- p["exgS_lb"]
  if (upper <= lower) return(0)
  integrand <- function(t) {
    exg_reference(t, mu, sigma, tau, lower, density = TRUE) * survivor(t + p["SSD"])
  }
  cuts <- c(mu + sigma * c(-12, -4, 0, 4, 12), mu + tau * c(1, 5, 20))
  cuts <- sort(unique(c(lower, cuts[cuts > lower & cuts < upper], upper)))
  sum(vapply(seq_len(length(cuts) - 1L), function(i)
    integrate(integrand, cuts[i], cuts[i + 1L], abs.tol = 1e-12,
              rel.tol = 1e-10, subdivisions = 500L)$value, 0.0))
}

# Integrate over stop probability, not the coordinates used by the C++ kernel.
# R's quantiles also resolve very narrow stops without sharing the C++ integral.
ss_reference_stop_probability <- function(family, p, survivor, upper = Inf) {
  if (family == "exgaussian") return(exg_integral_reference(p, survivor, upper))
  if (family == "normal") {
    log_tail <- pnorm(p["normS_lb"], p["muS"], p["sigmaS"],
                      lower.tail = FALSE, log.p = TRUE)
    quantile <- function(u) qnorm(log_tail + log1p(-u), p["muS"], p["sigmaS"],
                                  lower.tail = FALSE, log.p = TRUE)
    mass <- if (upper <= p["normS_lb"]) 0 else
      -expm1(pnorm(upper, p["muS"], p["sigmaS"],
                    lower.tail = FALSE, log.p = TRUE) - log_tail)
  } else if (family == "lognormal") {
    quantile <- function(u) qlnorm(u, p["meanlogS"], p["sdlogS"])
    mass <- plnorm(upper, p["meanlogS"], p["sdlogS"])
  } else {
    quantile <- function(u) qweibull(u, p["shapeS"], p["scaleS"])
    mass <- pweibull(upper, p["shapeS"], p["scaleS"])
  }
  if (mass == 0) return(0)
  integrate(function(u) survivor(quantile(u) + p["SSD"]), 0, mass,
            abs.tol = 1e-10, rel.tol = 1e-9, subdivisions = 500L)$value
}

test_that("stop probabilities resolve narrow peaks, long tails and deadlines", {
  check <- function(go, stop, params, upper = Inf) {
    if (go == "exgaussian") {
      g <- c(mu = .5, sigma = .1, tau = .04, exg_lb = 0)
      survivor <- function(t) exg_reference(t, .5, .1, .04, 0)^2
    } else {
      # A=0 gives two ordinary inverse-Gaussian go runners, with a known CDF.
      g <- c(v = 3, B = 1.2, A = 0, t0 = .15, s = 1)
      survivor <- function(t) {
        dt <- pmax(t - .15, .Machine$double.eps)
        (pnorm((1.2 - 3 * dt) / sqrt(dt)) -
           exp(2 * 3 * 1.2) * pnorm(-(1.2 + 3 * dt) / sqrt(dt)))^2
      }
    }
    p <- c(g, params, SSD = .2)
    type <- stop_signal(go, stop)$c_name
    expected <- ss_reference_stop_probability(stop, p, survivor, upper)
    actual <- ss_stop_probability(rbind(p, p), 2L, type, upper)
    tolerance <- if (stop == "exgaussian") 1.2e-7 else 1e-7
    expect_lt(abs(actual - expected), tolerance, label = paste(type, upper))
  }

  # Resolve the sharp rise, the full tail and a lower bound beyond the rise.
  narrow <- c(muS = .2, sigmaS = .00013, tauS = .05)
  check("exgaussian", "exgaussian", c(narrow, exgS_lb = 0), .2001)
  check("exgaussian", "exgaussian", c(narrow, exgS_lb = 0))
  check("racing_diffusion", "exgaussian", c(narrow, exgS_lb = .21), .28)

  # A cutoff in the far normal tail requires stable conditional probabilities.
  check("exgaussian", "normal", c(muS = .2, sigmaS = .001, normS_lb = .25))
  check("racing_diffusion", "normal", c(muS = .25, sigmaS = .1, normS_lb = 0), .28)
  check("exgaussian", "lognormal", c(meanlogS = log(.25), sdlogS = 3), .28)
  check("racing_diffusion", "lognormal", c(meanlogS = log(.25), sdlogS = .001))
  check("exgaussian", "weibull", c(shapeS = .4, scaleS = .3))
  check("racing_diffusion", "weibull", c(shapeS = 50, scaleS = .3), .28)
})

test_that("stop-triggered responses require stop and go to remain unfinished", {
  withr::local_options(emc.ll_backend = "multiprocess")
  model <- stop_signal(stop = "normal")
  des <- design(model = model, factors = list(subjects = 1, S = "stimulus"),
                Rlevels = c("go", "change"),
                functions = list(lI = function(d)
                  factor(ifelse(d$lR == "change", 1, 2), levels = 1:2)),
                formula = list(mu ~ 1, sigma ~ 1, tau ~ 1, muS ~ 1, sigmaS ~ 1,
                               gf ~ 1, tf ~ 1), constants = c(exg_lb = 0),
                report_p_vector = FALSE)
  p <- ss_test_pars(des, sigma = log(.1), tau = log(.04), muS = log(.24), sigmaS = log(.06))
  dat <- data.frame(subjects = factor(1), S = factor("stimulus"), trials = 1:3,
                    R = factor("change", levels = c("go", "change")),
                    rt = c(.35, .55, .8), SSD = .2)
  emc <- make_emc(dat, des, type = "single", n_chains = 1, compress = FALSE, verbose = FALSE)
  actual <- as.numeric(calc_ll_manager(rbind(p),
                                        emc[[1]]$data[[1]], emc[[1]]$model,
                                        return_trialwise = TRUE))
  survivor <- function(t) exg_reference(t, .5, .1, .04, 0)
  ps <- vapply(dat$rt - .2, function(upper) ss_reference_stop_probability(
    "normal", c(muS = .24, sigmaS = .06, normS_lb = 0, SSD = .2), survivor, upper), 0.0)
  stop_survivor <- pnorm(dat$rt - .2, .24, .06, lower.tail = FALSE) /
    pnorm(0, .24, .06, lower.tail = FALSE)
  st_density <- exg_reference(dat$rt - .2, .5, .1, .04, 0, density = TRUE)
  expected <- log(.9 * st_density * (.05 + .95 * (ps + stop_survivor * survivor(dat$rt))))
  expect_equal(actual, expected, tolerance = 1e-7)
})
