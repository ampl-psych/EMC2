test_that("crossed DDM scores use each trial's participant and item", {
  d <- data.frame(subjects = factor(rep(c("z", "a"), each = 8), levels = c("z", "a")),
                  item = c(2,1,1,2,2,1,1,2,1,2,1,2,2,1,2,1),
                  condition = rep(c(1,1,-1,-1), 4), rt = .55, R = factor(rep(c("A","B"), 8)))
  d$known <- with(d, .1 + .2 * condition + ifelse(subjects == "z", .1 + .2 * condition,
                   .3 + .4 * condition) + ifelse(item == 2, .5, .6))
  build <- function(f) design(f, model = DDM, data = d, report_p_vector = FALSE)
  ref <- make_emc(d, build(v ~ 0 + known), rt_resolution = NULL)
  expected <- model_likelihood(ref, c(v = 1), trialwise = TRUE)
  des <- build(mixed(subjects = v ~ condition, item = v ~ 1))
  for (compress in c(FALSE, TRUE)) {
    m <- make_emc(d, des, compress = compress, rt_resolution = NULL, likelihood_trials = ~ trials > 1)
    x <- sample_prior(m, 2)
    x$draws$fixed[] <- rep(c(.1, .2), each = 2)
    x$draws$effects[] <- rep(.1 * (1:6), each = 2)
    expect_equal(unname(draws(x, "combined", "linear")[1, 1, , "v"]), d$known)
    x$likelihoods <- m$likelihoods
    obs <- BYOM:::.assessment_observations(x)
    plans <- lapply(seq_len(nrow(obs)), function(i) BYOM:::.assessment_plan(x, obs, i, integrate = FALSE))
    p <- BYOM:::.assessment_draws(x)
    ll <- BYOM:::.assessment_call(x, p, plans, p, 2L, 1L, 1L)$log_likelihood
    expect_equal(ll[1, ], expected[obs$.id])
    expect_equal(nrow(obs), 14L)
  }
  fit1 <- fit(m, 10, chains = 2, cores = 2, warmup = 10, adapt = 10, rhat = NULL, store_predictors = TRUE)
  expect_equal(unname(fit1$draws$predictors), unname(coefficient_draws(fit1)))
  expect_equal(predict(fit1, 2, seed = 6)$item, rep(d$item, 2))
  cv <- assess(fit1, method = "kfold", holdout = ~ item, folds = 2, integration_draws = 16)
  expect_true(all(is.finite(cv$pointwise$kfold)))
})

test_that("crossed effects can act on a learned value but cannot change its history", {
  d <- data.frame(subjects = factor(rep(1:2, each = 8)), item = rep(1:2, 8),
                  R = factor(rep(c("A", "B"), 8)), rt = .6, reward = rep(0:1, 8))
  build <- function(f, kernel) {
    trend <- make_trend(make_base("v", "lin", make_kernel("reward", kernel), phase = "pretransform"))
    make_emc(d, design(f, model = DDM, data = d, trend = trend, report_p_vector = FALSE),
             covariance = lkj(2, half_normal(.1)))
  }
  a <- build(mixed(subjects = v ~ 1), "delta")
  b <- build(v ~ 1 + (1 | subjects), "delta")
  expect_equal(draws(sample_prior(a, 2)), draws(sample_prior(b, 2)))
  expect_equal(predict(a, 2, seed = 1), predict(b, 2, seed = 1))
  f <- mixed(subjects = v ~ 1, item = v ~ 1)
  expect_error(build(mixed(subjects = v ~ 1, item = v.alpha ~ 1), "delta"), "v.alpha")
  expect_equal(predict(build(f, "delta"), 2, seed = 2)$item, rep(d$item, 2))
  expect_equal(nrow(predict(build(f, "lin_incr"), 2, seed = 2)), 2 * nrow(d))
})

test_that("crossed fitting uses feedback across items and replays retained draws", {
  d <- data.frame(subjects = factor(rep(c("S", "B"), each = 8), levels = c("S", "B")),
                  item = rep(c(2,2,1,3,2,3,2,1), 2), R = factor(rep(c("A","B"), 8)), rt = .6,
                  reward = rep(c(1,NA,1,0,1,0,0,1), 2), restart = rep(1:8, 2) == 4)
  trend <- make_trend(make_base("v", "lin", make_kernel("reward", "delta", reset = "restart"),
                                phase = "pretransform"))
  f <- mixed(subjects = list(v ~ 1, v.alpha ~ 1), item = list(v ~ 1, v.w ~ 1))
  des <- design(f, model = DDM, data = d, trend = trend, report_p_vector = FALSE)
  m <- make_emc(d, des, rt_resolution = NULL, likelihood_trials = ~ trials > 1 & item != 1)
  x <- fit(m, 10, chains = 2, cores = 2, warmup = 10, adapt = 10, rhat = NULL, seed = 17)
  x <- .restore_emc(unserialize(serialize(x, NULL)))
  p <- coefficient_draws(x)[, , as.integer(m$emc$units), ]
  q <- p[, , , "v.q0"]
  for (i in 2:nrow(d)) {
    j <- i - 1L
    if (d$restart[i] || d$subjects[i] != d$subjects[j]) next
    q[, , i] <- q[, , j]
    if (!is.na(d$reward[j]))
      q[, , i] <- q[, , i] + pnorm(p[, , j, "v.alpha"]) * (d$reward[j] - q[, , j])
  }
  v <- p[, , , "v"] + p[, , , "v.w"] * q
  expect_equal(unname(draws(x, "combined", "linear")[, , , "v"]), unname(v))
  expect_equal(trajectories(x, output = "state")$mean, apply(q, 3, mean), ignore_attr = TRUE)

  # An ordinary DDM with the hand-computed drift must give the same scores.
  ref <- make_emc(d, design(v ~ 1, data = d, model = DDM, report_p_vector = FALSE), rt_resolution = NULL)
  ll <- model_likelihood(ref, cbind(v = as.vector(v)), trialwise = TRUE)
  saved <- matrix(x$draws$log_likelihood, nrow = length(v) / nrow(d))
  expected <- vapply(seq_len(nrow(d)), function(i)
    ll[i, seq_len(nrow(saved)) + (i - 1L) * nrow(saved)], numeric(nrow(saved)))
  use <- m$emc$likelihood_trials
  for (k in seq_len(ncol(saved)))
    expect_equal(saved[, k], rowSums(expected[, use & as.integer(m$emc$units) == k, drop = FALSE]))
})

test_that("crossed predictions follow each participant across items and resets", {
  skip_on_cran()
  # Return the drift itself so every prediction can be checked without simulation noise.
  file <- tempfile(fileext = ".cpp")
  on.exit(unlink(file))
  writeLines(c("double log_likelihood(Row p, Row x, Row y) { return -.5*(y[0]-p[0])*(y[0]-p[0]); }",
               "void simulate(Row p, Row x, double* y, byom::RNG& rng) { y[0] = p[0]; }"), file)
  d <- data.frame(subjects = factor(rep(c("B", "A"), c(6, 4)), levels = c("B", "A")),
                  item = c(2, 1, 3, 2, 3, 1, 1, 2, 1, 2), score = rep(c(-1, 1), 5),
                  restart = 1:10 == 4)
  trend <- make_trend(make_base("v", "lin", make_kernel("reward", "delta", reset = "restart"),
                                phase = "pretransform"))
  f <- mixed(subjects = list(v ~ 1, v.alpha ~ 1), item = list(v ~ 1, v.w ~ 1))
  des <- design(f, model = custom_model(file, "v", "score"), data = d, trend = trend,
                functions = list(reward = ~ score > 0), report_p_vector = FALSE)
  m <- make_emc(d, des, likelihood_trials = ~ trials > 1)
  x <- fit(m, 33, chains = 2, cores = 2, warmup = 10, adapt = 10, rhat = NULL, seed = 12)
  expect_error(assess(x, method = "kfold", holdout = ~ item, folds = 2), "splits a shared history")
  expect_error(assess(x, method = "loo", holdout = ~ subjects:item), "splits a shared history")
  cv <- assess(x, method = "lfo", holdout = ~ subjects, initial = 2, horizon = 3,
               integration_draws = 16)
  expect_equal(cv$observations$trials[cv$results$folds[[1]]$train], c(2, 3, 2, 3))
  p <- coefficient_draws(x)[, , as.integer(m$emc$units), ]
  for (history in c("simulated", "observed")) {
    y <- predict(x, n_post = NULL, history = history, seed = 5, cores = 2)
    expect_identical(y, predict(x, n_post = NULL, history = history, seed = 5))
    q <- p[, , , "v.q0"]
    v <- p[, , , "v"]
    for (i in seq_len(nrow(d))) {
      j <- i - 1L
      if (j && !d$restart[i] && d$subjects[i] == d$subjects[j]) {
        previous <- if (history == "observed") d$score[j] else v[, , j]
        q[, , i] <- q[, , j] + pnorm(p[, , j, "v.alpha"]) * ((previous > 0) - q[, , j])
      }
      v[, , i] <- v[, , i] + p[, , i, "v.w"] * q[, , i]
    }
    expect_equal(y$score, as.vector(aperm(v, c(3, 1, 2))))
  }
})
