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
  rows <- EMC2:::design_model(generated, des, compress = FALSE, verbose = FALSE, rt_resolution = NULL)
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
