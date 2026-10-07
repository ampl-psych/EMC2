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

test_that("compressed parameter bounds retain row and trial support", {
  design <- cbind(intercept = 1, effect = c(0, 1, 0, 1, 1, 1))
  candidates <- rbind(c(.2, .3), c(.2, 2), c(0, .3), c(-1, 1.5), c(NaN, .3))
  colnames(candidates) <- colnames(design)
  bounds <- list(minmax = matrix(c(0, 1), 2, dimnames = list(NULL, "v")),
                 exception = c(v = 0))
  mapped <- EMC2:::map_parameters(candidates, list(v = design), NULL, bounds,
                                  list(), list(), responses = 2L)
  for (i in seq_len(nrow(candidates))) {
    value <- as.vector(design %*% candidates[i, ])
    valid <- !is.na(value) & ((value > 0 & value < 1) | value == 0)
    valid <- rep(vapply(split(valid, rep(1:3, each = 2)), all, logical(1)), each = 2)
    expect_equal(as.vector(mapped[[i]]), value)
    expect_identical(unname(attr(mapped[[i]], "ok")), unname(valid))
  }
})
