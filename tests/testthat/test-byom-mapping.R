test_that("BYOM integrates the retained condition design and population variance", {
  data <- data.frame(subjects = factor(rep(1:2, each = 2)),
                     S = factor(rep(c("left", "right"), 2)),
                     R = factor(rep(c("left", "right"), 2)), rt = c(.6, .8, .7, .9))
  des <- design(data = data, model = DDM,
                formula = list(v ~ S, a ~ 1, t0 ~ 1), report_p_vector = FALSE)
  model <- make_emc(data, des, prior = prior(des, covariance = .2, scale = .05))
  prior <- BYOM::sample_prior(model$model, iterations = 8, seed = 14)
  coefficients <- draws(prior, "mean", "coefficient")
  variances <- draws(prior, "variance", "coefficient")[[1L]]
  linear <- draws(prior, "mean", "linear", ~ 1)[[1L]]
  natural <- draws(prior, "mean", "natural", ~ 1)[[1L]]
  expect_equal(as.numeric(linear[1, , 1, "v"]),
    as.numeric(coefficients[1, , "mean:v"] + coefficients[1, , "mean:v_Sright"] / 2))
  expect_equal(as.numeric(natural[1, , 1, "a"]),
    as.numeric(exp(coefficients[1, , "mean:a"] + variances[1, , "a"] / 2)))
})
