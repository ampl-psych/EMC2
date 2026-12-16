fixed_ssd <- make_ssd(staircase = FALSE, values = c(.2, .3, .4))
for (go in c("exgaussian", "racing_diffusion")) {
  test_that(paste(go, "censoring and likelihoods agree with response probabilities"), {
    des <- ss_test_design(go)
    p <- ss_test_pars(des)
    lower <- if (go == "exgaussian") .45 else .35
    simulate <- function(tc) {
      withr::local_seed(2, .rng_kind = "L'Ecuyer-CMRG")
      make_data(p, des, n_trials = 40, functions = list(SSD = fixed_ssd), TC = tc)
    }
    raw <- simulate(NULL)
    deadline <- simulate(list(UC = .65))
    both <- simulate(list(LC = lower, UC = .65))
    late <- !is.na(raw$rt) & raw$rt > .65
    expect_true(any(late) && any(is.na(raw$rt)))
    expect_equal(is.na(deadline$rt), is.na(raw$rt) | late)
    expect_equal(deadline$missingness %in% 2L, is.na(deadline$rt))
    expect_equal(raw$missingness %in% 2L, is.na(raw$rt))
    expect_true(any(both$missingness %in% 1L))
    model <- des$model()
    for (dat in list(raw, deadline, both)) {
      emc <- make_emc(dat, des, type = "single", n_chains = 1, compress = FALSE)
      dadm <- emc[[1]]$data[[1]]
      probs <- ss_response_probs(dadm, get_pars_matrix_oo(p, dadm, model), model)
      ref <- sum(log(pmax(probs, 1e-10)))
      tolerance <- if (any(dat$missingness %in% 1L)) 1e-6 else 1e-8
      expect_equal(as.numeric(model_likelihood(emc, rbind(p))), as.numeric(ref), tolerance = tolerance)
    }
  })
}

test_that("censoring before fitting and specifying a deadline in the design agree", {
  raw <- ss_test_data()
  dat <- make_missing(raw, UC = .7, rt_resolution = NULL)
  des <- ss_test_design(data = dat)
  timed <- ss_test_design(data = raw, TC = list(UC = .7))
  a <- make_emc(dat, des, type = "single", n_chains = 1, compress = FALSE)
  b <- make_emc(raw, timed, type = "single", n_chains = 1, compress = FALSE)
  pm <- likelihood_parameters(ss_test_pars(des))
  expect_equal(model_likelihood(a, pm), model_likelihood(b, pm), tolerance = 1e-10)
  truncated <- make_missing(raw, UT = .7, rt_resolution = NULL)
  expect_error(make_emc(truncated, des, type = "single", n_chains = 1), "[Tt]runcat")
})

test_that("staircase delays and exact response times reach both likelihood backends", {
  withr::local_seed(4, .rng_kind = "L'Ecuyer-CMRG")
  for (go in c("exgaussian", "racing_diffusion")) {
    des <- ss_test_design(go)
    p <- ss_test_pars(des)
    dat <- make_data(p, des, n_trials = 30, functions = list(SSD = make_ssd()), TC = list(UC = .9))
    fit <- make_emc(dat, des, type = "single", n_chains = 1, compress = TRUE, rt_resolution = .05)
    dadm <- fit[[1]]$data[[1]]
    first <- dadm$lR == levels(dadm$lR)[1]
    expect_equal(dadm$SSD[first], dat$SSD)
    expect_equal(dadm$rt[first], dat$rt)

    pm <- likelihood_parameters(p)
    withr::local_options(emc.ll_backend = "multiprocess")
    serial <- calc_ll_manager(pm, dadm, des$model, return_trialwise = TRUE)
    withr::local_options(emc.ll_backend = "multithreaded", emc.n_threads = 2)
    threaded <- suppressWarnings(calc_ll_manager(pm, dadm, des$model, return_trialwise = TRUE))
    expect_identical(threaded, serial)
  }
})
