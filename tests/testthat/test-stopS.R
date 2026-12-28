# Integrate the two GO densities independently of the AccumulatR race.
stop_probabilities <- function(dat, go, stop, p) {
  race <- function(t, match, density = FALSE) {
    if (go == "exgaussian")
      return(exg_reference(t, exp(p["mu"] + match * p["mu_lMTRUE"]), exp(p["sigma"]),
                           exp(p["tau"]), 0, density))
    x <- t - exp(p["t0"])
    b <- exp(p["B"])
    v <- exp(p["v"] + match * p["v_lMTRUE"])
    z <- (b - v * x) / sqrt(pmax(x, 1e-100))
    if (density) return(ifelse(x > 0, b * dnorm(z) / x^1.5, 0))
    ifelse(x > 0, pnorm(z) - exp(2 * b * v) * pnorm(-(b + v * x) / sqrt(pmax(x, 1e-100))), 1)
  }
  inhibition <- function(t) switch(stop,
    exgaussian = exg_reference(t, exp(p["muS"]), exp(p["sigmaS"]), exp(p["tauS"]), 0),
    lognormal = plnorm(t, p["meanlogS"], exp(p["sdlogS"]), lower.tail = FALSE),
    normal = pnorm(pmax(t, 0), exp(p["muS"]), exp(p["sigmaS"]), lower.tail = FALSE) /
      pnorm(0, exp(p["muS"]), exp(p["sigmaS"]), lower.tail = FALSE))
  gf <- pnorm(p["gf"])
  tf <- pnorm(p["tf"])
  response <- function(t, match, delay) {
    (1 - gf) * race(t, match, TRUE) * race(t, !match) * (tf + (1 - tf) * inhibition(t - delay))
  }
  mapply(function(t, match, delay) {
    if (is.finite(t)) return(response(t, match, delay))
    if (is.infinite(delay)) return(gf)
    1 - integrate(function(x) response(x, TRUE, delay) + response(x, FALSE, delay),
                  0, Inf, rel.tol = 1e-9)$value
  }, dat$rt, dat$S == dat$R, dat$SSD, USE.NAMES = FALSE)
}

test_that("GO and stop families agree with integrated trial probabilities", {
  dat <- ss_test_data()
  for (go in c("exgaussian", "racing_diffusion")) {
    for (stop in c("exgaussian", "lognormal", "normal")) {
      des <- ss_test_design(go, stop)
      m <- make_emc(dat, des, rt_resolution = NULL)
      p <- ss_test_pars(des, A = -1000)
      ll <- model_likelihood(m, p, trialwise = TRUE)
      expected <- log(stop_probabilities(dat, go, stop, p))
      expect_lt(max(abs(as.numeric(ll) - expected)), 1e-5, label = paste(go, stop))
      expect_equal(as.numeric(model_likelihood(m, p)), sum(ll), tolerance = 1e-10)
    }
  }
})

test_that("each subject starts a separate staircase", {
  withr::local_seed(123, .rng_kind = "L'Ecuyer-CMRG")
  des <- ss_test_design(subjects = 1:3)
  run <- function(cores) {
    set.seed(123)
    make_data(ss_test_pars(des), des, n_trials = 4, functions = list(SSD = make_ssd(p_stop = 1)),
              cores = cores, return_trialwise_parameters = TRUE)
  }
  dat <- run(1)
  expect_identical(dat, run(3))
  expect_equal(dat$SSD[!duplicated(dat$subjects)], rep(.25, 3))
  i <- which(duplicated(dat$subjects))
  expect_equal(dat$SSD[i], pmax(0, dat$SSD[i - 1] + ifelse(is.na(dat$R[i - 1]), .05, -.05)))
})

test_that("stop-triggered responses require stop and go to remain unfinished", {
  model <- stop_signal(stop = "normal")
  des <- design(model = model, factors = list(subjects = 1, S = "stimulus"),
                Rlevels = c("go", "change"),
                functions = list(lI = function(d)
                  factor(ifelse(d$lR == "change", 1, 2), levels = 1:2)),
                formula = list(mu ~ 1, sigma ~ 1, tau ~ 1, muS ~ 1, sigmaS ~ 1,
                               gf ~ 1, tf ~ 1),
                report_p_vector = FALSE)
  p <- ss_test_pars(des, sigma = log(.1), tau = log(.04), muS = log(.24), sigmaS = log(.06))
  dat <- data.frame(subjects = factor(1), S = factor("stimulus"), trials = 1:3,
                    R = factor("change", levels = c("go", "change")),
                    rt = c(.35, .55, .8), SSD = .2)
  emc <- make_emc(dat, des, rt_resolution = NULL)
  actual <- as.numeric(model_likelihood(emc, p, trialwise = TRUE))
  survivor <- function(t) exg_reference(t, .5, .1, .04, 0)
  ps <- vapply(dat$rt - .2, function(upper) integrate(function(t)
    dnorm(t, .24, .06) * survivor(t + .2) / pnorm(0, .24, .06, lower.tail = FALSE),
    0, upper, rel.tol = 1e-10)$value, 0.0)
  stop_survivor <- pnorm(dat$rt - .2, .24, .06, lower.tail = FALSE) /
    pnorm(0, .24, .06, lower.tail = FALSE)
  st_density <- exg_reference(dat$rt - .2, .5, .1, .04, 0, density = TRUE)
  expected <- log(.9 * st_density * (.05 + .95 * (ps + stop_survivor * survivor(dat$rt))))
  expect_equal(actual, expected, tolerance = 1e-7)
})
