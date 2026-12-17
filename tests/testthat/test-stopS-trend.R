ss_trend_design <- function(go = "exgaussian", covariate = "SSD", ...) {
  ss_test_design(go, ...,
    trend = make_trend(
      make_base("muS", "lin", make_kernel(covariate, "slin_incr"), phase = "posttransform"),
      make_base("tf", "lin", make_kernel("SSD", "slin_incr"), phase = "pretransform")
    ),
    transform = list(func = c(muS.w = "exp")))
}

ss_trend_pars <- function(des) {
  ss_test_pars(des, muS = log(.12), muS.k_sat = log(5), muS.w = log(.2),
               tf.k_sat = log(4), tf.w = -1)
}

test_that("stop trends use the correct scale and trial-specific parameters", {
  # Identical SSDs and go parameters can still give different stop probabilities.
  dat <- data.frame(subjects = factor(1), S = factor("left", levels = c("left", "right")),
                    R = factor(c("left", NA, NA, "right", NA, "left"), levels = c("left", "right")),
                    rt = c(.5, NA, NA, .65, NA, .55), SSD = c(Inf, .2, .2, .2, .4, Inf),
                    x = c(0, .1, .4, .4, .1, 0))
  dat <- make_missing(dat, UC = .8, rt_resolution = NULL)
  for (go in c("exgaussian", "racing_diffusion")) {
    des <- ss_trend_design(go, "x", covariates = "x")
    emc <- make_emc(dat, des, type = "single", n_chains = 1, compress = FALSE)
    dadm <- emc[[1]]$data[[1]]
    model <- des$model()
    model$trend <- NULL
    p <- ss_trend_pars(des)
    pm <- rbind(p, p)
    pm[2, "muS.w"] <- log(.35)
    expected <- apply(pm, 1, function(draw) {
      pars <- get_pars_matrix_oo(draw, dadm, model)
      pars[, "muS"] <- .12 + exp(draw[["muS.w"]]) * pmin(1, 5 * dadm$x)
      pars[, "tf"] <- pnorm(draw[["tf"]] - ifelse(is.finite(dadm$SSD), pmin(1, 4 * dadm$SSD), 0))
      log(ss_response_probs(dadm, pars, model))
    })
    ll <- calc_ll_manager(pm, dadm, des$model, return_trialwise = TRUE)
    expect_equal(unname(ll), unname(expected), tolerance = 1e-8)
  }
})

test_that("SSD trends follow separate staircases and deadline outcomes", {
  withr::local_seed(21, .rng_kind = "L'Ecuyer-CMRG")
  des <- ss_trend_design(TC = list(UC = .55), functions = list(SSD =
    make_ssd(SSD0 = .2, stairstep = .05, p_stop = 1, factors = "S", UC = .55)))
  dat <- suppressMessages(make_data(ss_trend_pars(des), des, n_trials = 12,
                                    return_trialwise_parameters = TRUE))
  for (st in split(dat, dat$S)) {
    expect_equal(st$SSD[1], .2)
    next_ssd <- pmax(0, head(st$SSD, -1) + ifelse(is.na(head(st$R, -1)), .05, -.05))
    expect_equal(tail(st$SSD, -1), next_ssd, tolerance = 1e-12)
  }
  tw <- attr(dat, "trialwise_parameters")
  tw <- tw[!duplicated(tw[, c("subject", "trial")]), , drop = FALSE]
  expect_equal(unname(tw[, "muS"]), .12 + .2 * pmin(1, 5 * dat$SSD), tolerance = 1e-12)
})

test_that("stop-trend prediction reuses observed SSDs or regenerates the staircase", {
  withr::local_seed(24, .rng_kind = "L'Ecuyer-CMRG")
  des <- ss_trend_design(functions = list(SSD = make_ssd(p_stop = 1)))
  dat <- data.frame(subjects = factor(1), S = factor(rep(c("left", "right"), 4)),
                    R = factor("left", levels = c("left", "right")), rt = .6, SSD = .1)
  emc <- make_emc(dat, des, type = "single", n_chains = 1, compress = FALSE)
  p <- ss_trend_pars(des)[emc[[1]]$par_names]
  # Fixed posterior draws isolate prediction from sampler convergence.
  emc[[1]]$samples <- list(alpha = array(c(p, p + .01), c(length(p), 1, 2),
                                        dimnames = list(names(p), "1", NULL)),
                           stage = rep("sample", 2), idx = 2L)
  conditional <- predict(emc, n_post = 1, n_cores = 1, conditional_on_data = TRUE)
  unconditional <- suppressMessages(predict(emc, n_post = 1, n_cores = 1))
  expect_equal(conditional$SSD, dat$SSD)
  expect_equal(nrow(unconditional), nrow(dat))
  expect_equal(unconditional$SSD[1], .25)
})
