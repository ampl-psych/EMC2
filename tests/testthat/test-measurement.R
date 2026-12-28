test_that("a race integrates one shared signal and scores its recording once", {
  dat <- data.frame(subjects = factor(1), R = factor(c("A", "B", "A", "A")),
                    rt = c(.56, .43, .56, .56), EEG = c(.1, -.29, .1, .99))
  d <- design(list(m ~ z, s ~ 1, z.intercept ~ 1, z.loading ~ 1), data = dat, model = LNR,
              measurements = list(z = GaussianNoise("EEG")), report_p_vector = FALSE)
  p <- c(m = -.3, m_z = .6, s = log(.45), z.mean = .12, z.sd = log(.4),
         z.error = log(.3), z.intercept = .03, z.loading = -1.4)
  ref <- vapply(seq_len(nrow(dat)), function(i) {
    t <- dat$rt[i] - .05
    log(integrate(function(z) {
      dnorm(z, .12, .4) * dnorm(dat$EEG[i], .03 - 1.4 * z, .3) *
        dlnorm(t, -.3 + .6 * z, .45) * plnorm(t, -.3 + .6 * z, .45, lower.tail = FALSE)
    }, -Inf, Inf, rel.tol = 1e-10)$value)
  }, 0)
  m <- make_emc(dat, d, rt_resolution = NULL)
  expect_equal(drop(model_likelihood(m, p, TRUE)), ref, tolerance = 1e-8)
  expect_equal(as.numeric(model_likelihood(m, p)), sum(ref), tolerance = 1e-8)
  expect_error(design(list(m ~ z, z.mean ~ lR), data = dat, model = LNR,
                      measurements = list(z = GaussianNoise("EEG"))), "same for all responses")
})

test_that("trial-specific uncertainty matches the analytic normal-probit integral", {
  dat <- data.frame(subjects = factor(1), R = factor(c("A", "B", "A", "B")),
                    EEG = c(-.1, .6, .3, .8), SE = c(.01, .5, .3, .9))
  d <- design(location ~ z, data = dat, model = ordered_probit, constants = c(cut = 0),
              measurements = list(z = GaussianNoise("EEG", "SE")), report_p_vector = FALSE)
  m <- make_emc(dat, d)
  p <- c(location = .1, location_z = .8, z.mean = .2, z.sd = log(.7))
  h <- sqrt(.7^2 + dat$SE^2)
  mu <- .2 + (.7 / h)^2 * (dat$EEG - .2)
  sd <- .7 * dat$SE / h
  prob <- pnorm(ifelse(dat$R == "B", 1, -1) * (.1 + .8 * mu) / sqrt(1 + (.8 * sd)^2))
  ref <- dnorm(dat$EEG, .2, h, log = TRUE) + log(prob)
  expect_equal(drop(model_likelihood(m, p, TRUE)), ref, tolerance = 1e-7)
  expect_equal(predict(m, 1, measurements = "observed", seed = 12)$EEG, dat$EEG)
  expect_error(make_emc(transform(dat, SE = 0), d), "positive")
})

test_that("simulation draws a shared signal before generating responses", {
  withr::local_seed(432)
  d <- design(list(m ~ z, z.sd ~ 1, derive(z.error ~ z.sd * sqrt(.3/.7), scale = "natural")),
              factors = list(subjects = 1), Rlevels = c("A", "B"), model = LNR,
              measurements = list(z = GaussianNoise("EEG")), report_p_vector = FALSE)
  p <- c(m = -.1, m_z = .4, z.mean = .2, z.sd = log(sqrt(.7)))
  out <- make_data(p, d, n_trials = 16000, return_trialwise_parameters = TRUE)
  a <- attr(out, "trialwise_parameters")
  z <- a[seq(1, nrow(a), 2), "z"]
  expect_equal(a[, "m"], rep(-.1 + .4 * z, each = 2))
  expect_equal(var(z), .7, tolerance = .04)
  expect_equal(var(out$EEG - z), .3, tolerance = .04)
  obs <- make_data(p, d, data = out, measurements = "observed", return_trialwise_parameters = TRUE)
  expect_equal(obs$EEG, out$EEG)
  residual <- attr(obs, "trialwise_parameters")[seq(1, nrow(a), 2), "z"] - (.2 + .7 * (out$EEG - .2))
  expect_lt(abs(mean(residual)), .03)
  expect_equal(var(residual), .21, tolerance = .06)
})

test_that("recovery rebuilds the mapping using simulated recordings", {
  dat <- data.frame(subjects = factor(1), R = factor(rep(c("A", "B"), 6)), EEG = .5, rt = .7)
  d <- design(m ~ z, model = LNR, data = dat, measurements = list(z = GaussianNoise("EEG", .5)),
              report_p_vector = FALSE)
  m <- make_emc(dat, d, likelihood_trials = ~ trials > 1, rt_resolution = NULL)
  folder <- withr::local_tempdir()
  recovery(m, truth = c(.1, .8, .25, log(.5)), iterations = 18, chains = 2,
           warmup = 12, adapt = 12, rhat = NULL, samples_folder = folder, seed = 44)
  r <- BYOM::read_replication(m, folder, 1)
  saved <- unserialize(serialize(r$fit, NULL))
  expect_identical(saved$likelihoods[[1]]$rebuild()$observations, r$fit$likelihoods[[1]]$observations)
  expect_equal(r$data$EEG[1], .5)
  expect_true(all(r$data$EEG[-1] != .5))
  mapped <- draws(r$truth, "fixed", "natural")[,,,"m"]
  expect_equal(unname(mapped), rep(.1 + .8 * (.25 + r$data$EEG) / 2, each = 2))
})

test_that("refinement finds a narrow peak between coarse nodes", {
  dat <- data.frame(subjects = factor(1), R = factor(c("A", "B")),
                    EEG = 0, rt = .05 + exp(c(.075, -.55)))
  p <- c(m = -.55, m_z = 4, s = log(.08), z.mean = 0, z.sd = 0)
  score <- function(nodes = NULL) {
    d <- design(list(m ~ z, s ~ 1), model = LNR, data = dat,
                measurements = list(z = GaussianNoise("EEG", .8, nodes)),
                report_p_vector = FALSE)
    model_likelihood(make_emc(dat, d, rt_resolution = NULL), p, TRUE)
  }
  expect_lt(max(abs(score() - score(2048))), 2e-5)
})
