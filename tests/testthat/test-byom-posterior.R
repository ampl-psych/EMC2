test_that("BYOM selects complete joint draws before simulating EMC2 trials", {
  d <- data.frame(subjects = factor(rep(1:2, each = 4)), R = factor(rep(c("L", "R"), 4)), rt = .6)
  des <- design(data = d, model = DDM, formula = list(v ~ 1, a ~ 1, t0 ~ 1),
                report_p_vector = FALSE)
  m <- make_emc(d, des, prior = list(mean = c(v = 1, a = 0, t0 = log(.2)),
                                    covariance = diag(.01, 3), scale = .01))
  fit <- fit(m, iterations = 12, chains = 2, warmup = 12, adapt = 12, max_iterations = 12)
  y <- predict(fit, n_post = 4, seed = 14)
  expect_equal(nrow(y), 4 * nrow(d))
  expect_equal(levels(y$R), levels(d$R))
  index <- attr(y, "draw_indices")
  alpha <- coefficient_draws(fit)
  for (i in seq_len(4)) {
    expect_true(all(y$rt[y$postn == i] > rep(exp(alpha[index$.chain[i], index$.iteration[i], , "t0"]), each = 4)))
  }
  expect_identical(y, predict(unserialize(serialize(fit, NULL)), n_post = 4, seed = 14, cores = 2))
  expect_equal(as.numeric(parameters(fit, "fixed", "coefficient")[2, 1, ]), as.numeric(fit$draws$fixed[1, 2, ]))
})

test_that("component designs follow participant labels within a joint draw", {
  d <- data.frame(subjects = factor(rep(1:2, each = 2)), R = factor(rep(c("L", "R"), 2)), rt = .6)
  other <- transform(d, subjects = factor(c(3, 3, 1, 1), levels = c(3, 1)))
  des <- design(v ~ 1, data = d, model = DDM, report_p_vector = FALSE)
  model <- joint_model(speed = make_emc(d, des), choice = make_emc(other, des))
  p <- sample_prior(model, 4)
  choice <- draws(p, component = "choice")
  expect_equal(draws(p)[, , "choice.v[1]"], choice[, , 1, "v"])
  expect_equal(choice[, , 1, "v"], coefficient_draws(p)[, , "3", "choice.v"])
  expect_equal(choice[, , 3, "v"], coefficient_draws(p)[, , "1", "choice.v"])
  r <- draws(p, "correlation", "coefficient")$subjects
  expect_equal(dim(r), c(1, 4, 2, 2))
  expect_equal(draws(p, "correlation")$subjects[, , "speed.v", "choice.v"],
               r[, , "speed.v", "choice.v"])
  y <- predict(p, seed = 7)
  expect_identical(attr(y$speed, "draw_indices"), attr(y$choice, "draw_indices"))
  expect_equal(y$choice$subjects, rep(other$subjects, 4))
  expect_equal(predict(p, component = "choice", seed = 7)$subjects, rep(other$subjects, 4))
})
