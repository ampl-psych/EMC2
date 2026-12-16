# Fixed draws isolate SSRT calculations from sampler convergence. The stop
# location is on the log scale, while the exponential mean is already in seconds.
ssrt_test_fit <- function(model, location = muS ~ 1, lower = -Inf, type = "standard") {
  des <- design(model = model, factors = list(subjects = 1:2, S = c("left", "right")),
                Rlevels = c("left", "right"), matchfun = function(d) d$S == d$lR,
                formula = list(location, sigmaS ~ 1, tauS ~ 1),
                constants = c(exgS_lb = lower), transform = list(func = c(tauS = "identity")),
                report_p_vector = FALSE)
  dat <- ss_test_data()
  fit <- make_emc(rbind(dat, transform(dat, subjects = factor(2))), des, type = type,
                  n_chains = 1, compress = FALSE, verbose = FALSE)
  pars <- names(sampled_pars(des, doMap = FALSE))
  alpha <- array(0, c(length(pars), 2, 3), dimnames = list(pars, c("1", "2"), NULL))
  alpha["sigmaS", , ] <- log(.03)
  alpha["tauS", , ] <- .05
  mu <- outer(c(1, 1.5), c(.16, .20, .24))
  if ("muS" %in% pars) {
    alpha["muS", , ] <- log(mu)
    if ("muS_Sright" %in% pars) alpha["muS_Sright", , ] <- log(1.5)
  } else {
    alpha["muS_Sleft", , ] <- log(mu)
    alpha["muS_Sright", , ] <- log(mu * 1.5)
  }
  # With zero population variance the population matches the first subject.
  fit[[1]]$samples <- list(alpha = alpha, theta_mu = alpha[, 1, ],
    theta_var = array(0, c(length(pars), length(pars), 3), dimnames = list(pars, pars, NULL)),
    stage = rep("sample", 3), idx = 3L)
  fit
}

expect_ssrt_moments <- function(summary, means, sds = rep(sqrt(.03^2 + .05^2), 3)) {
  stats <- function(x) c(mean(x), sd(x), quantile(x, c(.025, .5, .975)))
  rows <- match(c("ssrt_mean", "ssrt_sd"), summary$parameter)
  actual <- as.matrix(summary[rows, c("mean", "sd", "2.5%", "50%", "97.5%")])
  expect_equal(unname(actual), unname(rbind(stats(means), stats(sds))), tolerance = 1e-10)
}

test_that("individual and population SSRT use the fitted transformations", {
  fit <- ssrt_test_fit(SSEXG)
  ind <- ssrt_summary(fit, level = "individual")
  expect_ssrt_moments(ind[ind$subject == "2", ], 1.5 * c(.16, .20, .24) + .05)
  pop <- ssrt_summary(fit, n_population = 8, seed = 1)
  expect_ssrt_moments(pop, c(.16, .20, .24) + .05)

  fit[[1]]$samples$theta_var["muS", "muS", ] <- .04
  varying <- ssrt_summary(fit, n_population = 8, seed = 1, details = TRUE)
  expect_gt(varying$mean[varying$parameter == "between_subject_sd"], 0)
})

test_that("condition SSRT maps the selected subject and population to each stimulus", {
  for (formula in list(muS ~ S, muS ~ 0 + S)) {
    fit <- ssrt_test_fit(SSRDEX, formula)
    dat <- get_data(fit)
    ind <- ssrt_summary(fit, level = "condition", condition_level = "individual",
                        subject = "2", data = dat[nrow(dat):1, ])
    pop <- ssrt_summary(fit, level = "condition", n_population = 8, seed = 1)
    for (cell in c("left", "right")) {
      mu <- if (cell == "left") c(.16, .20, .24) else c(.24, .30, .36)
      expect_ssrt_moments(ind[ind$S == cell, ], 1.5 * mu + .05)
      expect_ssrt_moments(pop[pop$S == cell, ], mu + .05)
    }
  }
})

test_that("lower-truncated SSRT moments agree with numerical integration", {
  fit <- ssrt_test_fit(SSEXG, lower = .25, type = "single")
  ind <- ssrt_summary(fit)
  reference <- vapply(c(.16, .20, .24), function(mu) {
    moment <- function(k) integrate(function(t) {
      t^k * exg_reference(t, mu, .03, .05, density = TRUE)
    }, .25, Inf, rel.tol = 1e-10)$value
    mass <- moment(0)
    mean <- moment(1) / mass
    c(mean, sqrt(moment(2) / mass - mean^2))
  }, numeric(2))
  expect_ssrt_moments(ind[ind$subject == "1", ], reference[1, ], reference[2, ])
})

test_that("population diagnostics distinguish invalid draws from a large finite tail", {
  dat <- data.frame(subjects = factor(rep(1:2, 2)), S = rep(c("A", "B"), each = 2))
  pars <- array(0, c(4, 100, 2), dimnames = list(NULL, NULL, c("meanlogS", "sdlogS")))
  pars[, , "meanlogS"] <- log(.25)
  pars[, , "sdlogS"] <- .1
  pars[1, 1, "meanlogS"] <- NA_real_
  pars[1:2, 2, "meanlogS"] <- NA_real_
  pars[1:2, 3, "meanlogS"] <- Inf
  pars[1:2, 100, "meanlogS"] <- log(1000)
  out <- ssrt_summary_condition_population(dat, pars, stop_signal(stop = "lognormal")$ss_info,
                                            c(.025, .5, .975), "S", 2)
  means <- out[out$parameter == "ssrt_mean", ]
  expect_equal(means$omitted_draws, c(1, 0))
  expect_equal(means$partial_draws, c(1, 0))
  expect_equal(means$infinite_draws, c(1, 0))
  expect_equal(means$tail_dominated, c(TRUE, FALSE))
})
