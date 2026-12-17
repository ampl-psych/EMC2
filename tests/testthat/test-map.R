test_that("DDM maps stimulus effects and simulates one row per trial", {
  withr::local_seed(123)
  des <- design(factors = list(subjects = 1, S = c("left", "right")),
                Rlevels = c("left", "right"), model = DDM,
                formula = list(v ~ S, a ~ 1, Z ~ 1, t0 ~ 1), report_p_vector = FALSE)
  p <- c(v = -1, v_Sright = 2, a = log(1.2), Z = qnorm(.45), t0 = log(.3))
  dat <- make_data(p, des, n_trials = 5)
  expect_equal(nrow(dat), 10)
  mapped <- mapped_pars(des, p_vector = p)
  expect_equal(mapped$v, ifelse(mapped$S == "left", -1, 1))
  expect_equal(mapped$z, rep(1.2 * .45, 2))
})

test_that("race models map accumulator functions but simulate one row per trial", {
  withr::local_seed(123)
  des <- design(factors = list(subjects = 1, S = c("left", "right")),
                Rlevels = c("left", "right"), model = LNR,
                matchfun = function(d) d$S == d$lR,
                functions = list(FF = function(d) factor(ifelse(d$lR == "left", "a", "b"))),
                formula = list(m ~ FF, s ~ 1, t0 ~ 1), report_p_vector = FALSE)
  p <- c(m = -.5, m_FFb = .2, s = log(.3), t0 = log(.2))
  dat <- make_data(p, des, n_trials = 5)
  expect_equal(nrow(dat), 10)
  mapped <- mapped_pars(des, p_vector = p)
  expect_equal(mapped$m[mapped$lR == "left"], rep(-.5, 2))
  expect_equal(mapped$m[mapped$lR == "right"], rep(-.3, 2))
})

test_that("mapped group intervals summarise subject averages on the model scale", {
  alpha <- get_pars(samples_LNR, selection = "alpha", merge_chains = TRUE, return_mcmc = FALSE)
  draws <- rbind(m_lMFALSE = colMeans(alpha["m",,] - .5 * alpha["m_lMd",,]),
                 m_lMTRUE = colMeans(alpha["m",,] + .5 * alpha["m_lMd",,]),
                 s = colMeans(exp(alpha["s",,])), t0 = colMeans(exp(alpha["t0",,])))
  expected <- t(apply(draws, 1, quantile, probs = c(.025, .5, .975)))
  actual <- credint(samples_LNR, selection = "mu", map = TRUE, digits = 10)$mu
  expect_equal(actual[rownames(expected), ], expected, tolerance = 1e-8)
})
