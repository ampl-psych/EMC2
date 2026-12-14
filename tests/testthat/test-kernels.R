kernel_model <- function(type, x, base = "lin", reset = NULL) {
  inputs <- as.data.frame(as.matrix(x))
  names(inputs) <- paste0("x", seq_len(ncol(inputs)))
  args <- NULL
  if (!is.null(reset)) {
    args <- if (type %in% c("delta", "rescorlawagner")) list(q_reset_column = "reset") else
      list(belief_reset_column = "reset")
  }
  kernel <- make_kernel(names(inputs), type, kernel_args = args)
  inputs$reset <- reset
  dat <- data.frame(subjects = factor(1), S = factor(1), R = factor(1), rt = 1, inputs)
  des <- design(data = dat, model = LNR, formula = list(m ~ 1, s ~ 1, t0 ~ 1),
                trend = make_trend(make_base("m", base, kernel)), report_p_vector = FALSE)
  make_emc(dat, des, type = "single", n_chains = 1, compress = FALSE)
}

x <- c(-.5, 0, .5, 1, 2)
curves <- list(
  lin_incr = list(NULL, x),
  lin_decr = list(NULL, -x),
  exp_decr = list(c(m.d_ed = 1), exp(-exp(1) * x)),
  exp_incr = list(c(m.d_ei = 1), 1 - exp(-exp(1) * x)),
  pow_decr = list(c(m.d_pd = 1), (1 + x)^(-exp(1))),
  pow_incr = list(c(m.d_pi = 1), 1 - (1 + x)^(-exp(1)))
)
for (type in names(curves)) {
  test_that(paste(type, "matches the analytic curve"), {
    case <- curves[[type]]
    expect_equal(c(apply_kernel(case[[1]], kernel_model(type, x))), case[[2]], tolerance = 1e-8)
  })
}

test_that("saturating kernels cap finite inputs and ignore missing delays", {
  delays <- c(0, .1, .3, 1, Inf, NA)
  expected <- c(0, .2, .6, 1, 0, 0)
  p <- c(m.k_sat = log(2))
  expect_equal(c(apply_kernel(p, kernel_model("slin_incr", delays))), expected)
  expect_equal(c(apply_kernel(p, kernel_model("slin_decr", delays))), -expected)
})

test_that("polynomial weights multiply the corresponding powers", {
  for (degree in 2:4) {
    p <- c(m.d1 = .8, m.d2 = -.3, m.d3 = .2, m.d4 = .1)[seq_len(degree)]
    model <- kernel_model(paste0("poly", degree), x, base = "add")
    expected <- outer(x, seq_len(degree), "^") %*% p
    expect_equal(c(apply_kernel(p, model)), c(expected), tolerance = 1e-8)
  }
})

test_that("delta rules update after observed trials and reset before prediction", {
  p <- c(m.q0 = .5, m.alpha = qnorm(.2))
  model <- kernel_model("delta", c(NA, 1, NA, 1, NA))
  expect_equal(c(apply_kernel(p, model)), c(.5, .5, .6, .6, .68))
  model <- kernel_model("delta", rep(1, 5), reset = 1:5 == 3)
  expect_equal(c(apply_kernel(p, model)), c(.5, .6, .5, .6, .68))
  model <- kernel_model("delta2lr", c(NA, 1, NA, 0, NA))
  p <- c(m.q0 = .5, m.alphaPos = qnorm(.5), m.alphaNeg = qnorm(.25))
  expect_equal(c(apply_kernel(p, model)), c(.5, .5, .75, .75, .5625))
})

test_that("Rescorla-Wagner uses the summed expectation of active cues", {
  cues <- rbind(c(NA, NA, 1, 1), c(1, 1, NA, NA), c(NA, 0, 0, NA),
                c(1, NA, NA, 1), c(1, 1, 1, 1), c(0, 0, 0, 0))
  model <- kernel_model("rescorlawagner", cues, base = "add", reset = 1:6 == 5)
  expected <- rbind(c(0, 0, 0, 0), c(0, 0, .2, .2), rep(.2, 4),
                    c(.2, .12, .12, .2), rep(0, 4), rep(.2, 4))
  expect_equal(unname(apply_kernel(c(m.q0 = 0, m.alpha = qnorm(.2)), model)), expected)
})

observations <- c(0, 1, 0, 0, 0, 0, 1, NA, 0, 0, 0, 1, 0, 0, 1,
                  0, 0, 1, 0, 0, 1, 0, 1, 0, 0, NA, 0, 1, 0, 0)
reset <- seq_along(observations) == 15
mu <- mean(observations, na.rm = TRUE)
shapes <- c(m.a0 = mu * 10, m.b0 = (1 - mu) * 10)

# Compute each prediction directly from preceding observations. A missed trial
# still ages past evidence for the decay and sliding-window models.
beta_predictions <- function(a = 1, b = 1, decay = Inf, window = Inf, restart = NULL) {
  resets <- which(as.logical(restart))
  vapply(seq_along(observations), function(i) {
    past <- seq_len(i - 1)
    start <- max(1, resets[resets <= i], i - window)
    past <- past[past >= start & !is.na(observations[past])]
    weights <- exp(-(i - past) / decay)
    (a + sum(weights * observations[past])) / (a + b + sum(weights))
  }, numeric(1))
}

test_that("beta-binomial predictions use the prior and the available evidence", {
  uniform <- c(m.a0 = 0, m.b0 = 0)
  basic <- kernel_model("beta_binomial", observations)
  expect_equal(c(apply_kernel(uniform, basic)), beta_predictions())
  expect_equal(c(apply_kernel(log(shapes), basic)), beta_predictions(shapes[[1]], shapes[[2]]))
  decay <- kernel_model("beta_binomial_decay", observations)
  expect_equal(c(apply_kernel(c(uniform, m.decay = log(4)), decay)), beta_predictions(decay = 4))
  for (restart in list(NULL, reset)) {
    window <- kernel_model("beta_binomial_window", observations, reset = restart)
    expect_equal(c(apply_kernel(c(uniform, m.window = log(6)), window)),
                 beta_predictions(window = 6, restart = restart))
  }
  restarted <- kernel_model("beta_binomial", observations, reset = reset)
  expect_equal(c(apply_kernel(uniform, restarted)), beta_predictions(restart = reset))
})

test_that("dynamic beliefs range from cumulative learning to a fixed prior", {
  model <- kernel_model("dbm", observations)
  params <- function(cp) c(m.cp = qnorm(cp), m.mu0 = qnorm(mu), m.s0 = log(10))
  expect_equal(c(apply_kernel(params(1e-12), model)),
               beta_predictions(shapes[[1]], shapes[[2]]), tolerance = 1e-6)
  expect_equal(c(apply_kernel(params(1 - 1e-12), model)),
               rep(mu, length(observations)), tolerance = 1e-5)

  grid <- (0:100) / 100
  prior <- dbeta(grid, shapes[[1]], shapes[[2]])
  prior <- prior / sum(prior)
  for (restart in list(NULL, reset)) {
    if (!is.null(restart)) model <- kernel_model("dbm", observations, reset = restart)
    posterior <- prior
    expected <- numeric(length(observations))
    for (i in seq_along(observations)) {
      if (isTRUE(restart[i])) posterior <- prior
      predictive <- .8 * posterior + .2 * prior
      expected[i] <- sum(grid * predictive)
      y <- observations[i]
      posterior <- if (is.na(y)) predictive else predictive * dbinom(y, 1, grid)
      posterior <- posterior / sum(posterior)
    }
    expect_equal(c(apply_kernel(params(.2), model)), expected)
  }
})

test_that("transition forecasts agree with the MATLAB ideal observer", {
  # Meyniel & Maheu, github.com/florentmeyniel/MinimalTransitionProbsModel
  # Transition HMM, jump probability .2, uniform 100 x 100 prior. The reference
  # is 1 - out.p1_mean for the next trial. EMC2 predicts the current trial.
  sequence <- c(0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 1,
                0, 0, 1, 0, 0, 1, 0, 1, 0, 0, 1, 0, 1, 0, 0)
  reference <- c(.5000, .5000, .6088, .4374, .3561, .3108, .4541, .4895, .3863,
                 .3364, .3051, .4382, .4741, .3767, .3971, .5030, .4020, .3810,
                 .5145, .4139, .3721, .5201, .3392, .5822, .4502, .3565, .5490,
                 .3248, .5993, .4633)
  p <- c(m.cp = qnorm(.2), m.a0 = 0, m.b0 = 0)
  predicted <- c(apply_kernel(p, kernel_model("tpm", sequence)))
  expect_equal(predicted[-1], head(reference, -1), tolerance = 1e-3)
})
