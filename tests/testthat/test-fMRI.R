test_that("fMRI likelihood matches the Gaussian model for independent AR(1) runs", {
  events <- data.frame(subjects = 1, run = rep(1:2, each = 4), onset = c(0, 8, 16, 24),
                       condition = c("A", "B"), rt = c(.4, .7, .8, .5))
  long <- reshape_events(events, event_types = c("condition", "rt"),
                         duration = list(condition = .5, rt = function(x) x$rt))
  ts <- data.frame(subjects = 1, run = rep(1:2, each = 32), time = 0:31,
                   ROI1 = cos(1:64 / 4))
  dm <- convolve_design_matrix(ts, long, covariates = "rt",
                               factors = list(cond = c("condition_A", "condition_B")),
                               contrasts = list(cond = matrix(c(-1, 1))), high_pass = FALSE)
  emc <- make_emc(ts, design_fmri(dm), type = "single", n_chains = 1, compress = FALSE)
  beta <- c(cond1 = .4, rt = -.3, constant = .2)
  params <- rbind(c(beta, rho = qnorm(.6), sd = log(.8)))
  residual <- ts$ROI1 - as.matrix(dm[[1]][, names(beta)]) %*% beta
  covariance <- .8^2 * .6^abs(outer(0:31, 0:31, "-"))
  expected <- sum(vapply(split(c(residual), ts$run), function(x)
    mvtnorm::dmvnorm(x, sigma = covariance, log = TRUE), numeric(1)))
  expect_equal(as.numeric(model_likelihood(emc, params)), expected, tolerance = 1e-8)
})
