test_that("joint likelihood applies each task's coefficients to its own trials", {
  a <- data.frame(subjects = factor(1:2), R = factor(1), rt = c(.4, .7))
  b <- transform(a, rt = c(1.1, .5))
  des <- design(data = a, model = LNR, formula = list(m ~ 1),
                constants = c(s = log(.5), t0 = log(.2)), report_p_vector = FALSE)
  joint <- make_emc(list(a = a, b = b), list(a = des, b = des), type = "single",
                    n_chains = 1, rt_resolution = 1e-12)
  pars <- likelihood_parameters(c("a|m" = -1.1, "b|m" = -.4))
  expected <- vapply(1:2, function(i) {
    dlnorm(a$rt[i] - .2, pars[, "a|m"], .5, log = TRUE) +
      dlnorm(b$rt[i] - .2, pars[, "b|m"], .5, log = TRUE)
  }, numeric(nrow(pars)))
  expect_equal(unname(model_likelihood(joint, pars)), expected, tolerance = 1e-8)
})
