test_that("BYOM integrates the retained condition design and population variance", {
  data <- data.frame(subjects = factor(rep(1:2, each = 2)),
                     S = factor(rep(c("left", "right"), 2)),
                     R = factor(rep(c("left", "right"), 2)), rt = c(.6, .8, .7, .9))
  des <- design(data = data, model = DDM,
                formula = list(v ~ S, a ~ 1, t0 ~ 1), report_p_vector = FALSE)
  model <- make_emc(data, des, prior = list(covariance = diag(.2, 4), scale = .05))
  prior <- sample_prior(model, iterations = 8, seed = 14)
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
                                  list(), list(), data.frame(row = seq_len(nrow(design))), responses = 2L)
  for (i in seq_len(nrow(candidates))) {
    value <- as.vector(design %*% candidates[i, ])
    valid <- !is.na(value) & ((value > 0 & value < 1) | value == 0)
    valid <- rep(vapply(split(valid, rep(1:3, each = 2)), all, logical(1)), each = 2)
    expect_equal(as.vector(mapped[[i]]), value)
    expect_identical(unname(attr(mapped[[i]], "ok")), unname(valid))
  }
})

test_that("sequential simulation feeds generated outcomes into the fitting kernels", {
  data <- data.frame(subjects = factor("1"), S = factor(rep(c("left", "right"), 10)),
                     R = factor(rep(c("left", "right"), 10)), rt = .7)
  kernel <- make_kernel("R", "delta")
  des <- design(data = data, model = LNR, formula = list(m ~ 1, s ~ 1, t0 ~ 1),
    trend = make_trend(make_base("m", "lin", kernel, phase = "pretransform")),
    matchfun = function(d) d$S == d$lR, report_p_vector = FALSE)
  p <- sampled_pars(des)
  p[] <- 0
  p[c("m", "s", "t0", "m.w")] <- c(-1, log(.3), log(.15), .2)
  set.seed(41)
  generated <- make_data(p, des, data = data, return_trialwise_parameters = TRUE)
  rows <- EMC2:::design_model(generated, des)
  replay <- EMC2:::mapped_parameters(p, rows, des$model())[[1L]]
  expect_equal(as.vector(attr(generated, "trialwise_parameters")), as.vector(replay))
  data$R <- rev(data$R)
  data$rt <- 10
  set.seed(41)
  repeated <- make_data(p, des, data = data, return_trialwise_parameters = TRUE)
  expect_identical(generated$R, repeated$R)
  expect_identical(generated$rt, repeated$rt)
  expect_identical(attr(generated, "trialwise_parameters"), attr(repeated, "trialwise_parameters"))
})

test_that("custom learners use the same feedback in simulation and likelihood evaluation", {
  skip_on_cran()
  file <- tempfile(fileext = ".cpp")
  on.exit(unlink(file))
  writeLines('
#include <EMC2/trend.hpp>
struct Learner : emc2::SequentialKernel {
  double q;
  Learner() : SequentialKernel(2) {}
  void reset(Row p) override { q = p[0]; }
  void predict(Row) override { value() = q; }
  void update(Row p, Row x) override {
    value(2) = x[0] - q;
    q += p[1] * value(2);
  }
};
// [[Rcpp::export]]
SEXP kernel_pointer() { return emc2::kernel_pointer<Learner>(); }
', file)
  learner <- register_kernel(file, c("q0", "alpha"), c(alpha = "pnorm"), update = "alpha")
  data <- data.frame(subjects = factor(1), target = factor(rep(c("A", "B"), 8)),
                     R = factor(rep(c("A", "B"), each = 8)), rt = .55,
                     block_start = 1:16 == 9, second = rep(0:1, each = 8))
  build <- function(type, stream = 1L) {
    kernel <- make_kernel("correct", type, reset = "block_start")
    design(data = data, model = DDM, formula = list(v ~ 1, v.q0 ~ second, v.alpha ~ correct),
           functions = list(correct = ~ R == target), report_p_vector = FALSE,
           trend = make_trend(make_base("v", "lin", kernel, stream, phase = "pretransform")))
  }
  custom <- build(learner)
  builtin <- build("delta")
  p <- sampled_pars(custom)
  p[c("v.w", "v.q0", "v.q0_second", "v.alpha_correct")] <- c(1, .5, .3, .6)
  simulate <- function(des) {
    set.seed(41)
    make_data(p, des, data = data, return_trialwise_parameters = TRUE)
  }
  generated <- simulate(custom)
  trajectory <- attr(generated, "trialwise_parameters")
  expect_equal(unname(trajectory[c(1, 9), "v"]), c(.5, .8))
  replay <- mapped_parameters(p, design_model(generated, custom), custom$model())[[1L]]
  expect_equal(unname(replay[, "v"]), unname(trajectory[, "v"]))
  expect_equal(generated, simulate(builtin))
  score <- function(des) model_likelihood(make_emc(generated, des), p, trialwise = TRUE)
  expect_equal(score(custom), score(builtin))
  expect_error(build(learner, 2L), "feedback cannot predict|needs the current response")
})

test_that("learning rates share a design in fitting, replay and simulation", {
  data <- data.frame(subjects = factor(rep(1:2, each = 8)), condition = factor(rep(1:2, 8)),
                     R = factor(rep(c("R", "L"), 8)), rt = .7, reward = rep(0:1, 8))
  tr <- make_trend(make_base("v", "lin", make_kernel("reward", "delta2lr"), phase = "pretransform"))
  codes <- matrix(c(-.5, .5), dimnames = list(c("v.alphaNeg", "v.alphaPos"), "gap"))
  build <- function(...) design(data = data, model = DDM, trend = tr, report_p_vector = FALSE,
    formula = list(v ~ 1, a ~ 1, t0 ~ 1, ...), contrasts = list(valence = codes))
  joint <- build(cbind(v.alphaPos, v.alphaNeg) ~ contrast(valence) * condition)
  separate <- build(v.alphaPos ~ condition, v.alphaNeg ~ condition)
  defined <- build(centre ~ condition, difference ~ condition,
                   derive(v.alphaPos ~ centre + difference / 2),
                   derive(v.alphaNeg ~ centre - difference / 2))
  parameters <- function(des, values) {
    p <- sampled_pars(des)
    p[c("v.w", "v.q0", "t0")] <- c(1, .5, log(.2))
    p[names(values)] <- values
    p
  }
  p <- parameters(joint, c(valence = -.5, valence_gap = .6, valence_condition2 = .25,
                           "valence_gap:condition2" = .2))
  q <- parameters(separate, c(v.alphaPos = -.2, v.alphaPos_condition2 = .35,
                              v.alphaNeg = -.8, v.alphaNeg_condition2 = .15))
  s <- parameters(defined, c(centre = -.5, centre_condition2 = .25,
                             difference = .6, difference_condition2 = .2))
  model <- make_emc(data, joint)
  reference <- model_likelihood(make_emc(data, separate), q, trialwise = TRUE)
  expect_equal(model_likelihood(model, p, trialwise = TRUE), reference)
  expect_equal(model_likelihood(make_emc(data, defined), s, trialwise = TRUE), reference)
  expect_true(all(reference > log(1e-10)))

  # Natural inputs are already linked. Calculate the other rate on that scale.
  bounded <- build(v.alphaNeg ~ condition, gap ~ 1,
                   derive(v.alphaPos ~ v.alphaNeg + (1 - v.alphaNeg) * pnorm(gap), scale = "natural"))
  r <- parameters(bounded, c(v.alphaNeg = -.8, v.alphaNeg_condition2 = .15, gap = -.1))
  check <- function(des, p, expected) {
    model <- make_emc(data, des)
    prior <- sample_prior(model, 1)
    prior$draws$fixed[] <- p
    prior$draws$effects[] <- 0
    mapped <- draws(prior)[1, 1, , ]
    generated <- make_data(p, des, data = data, return_trialwise_parameters = TRUE)
    subjects <- dm_list(design_model(generated, des))
    replay <- do.call(rbind, lapply(subjects, function(rows) mapped_parameters(p, rows, des$model())[[1L]]))
    cols <- c("v", "v.alphaPos", "v.alphaNeg")
    expect_equal(unname(mapped[, "v.alphaPos"]), expected)
    expect_equal(unname(mapped[, cols]), unname(attr(generated, "trialwise_parameters")[, cols]))
    expect_equal(unname(replay[, cols]), unname(mapped[, cols]))
  }
  check(joint, p, pnorm(-.2 + .35 * data$reward))
  negative <- pnorm(-.8 + .15 * data$reward)
  check(bounded, r, negative + (1 - negative) * pnorm(-.1))
})
