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

test_that("censored RDM likelihood is compression invariant and matches Wald probabilities", {
  withr::local_seed(5, .rng_kind = "L'Ecuyer-CMRG")
  des <- design(model = RDM, factors = list(subjects = 1, S = c("left", "right")),
                Rlevels = c("left", "right"), matchfun = function(d) d$S == d$lR, report_p_vector = FALSE,
                formula = list(v ~ lM, B ~ 1, A ~ 1, t0 ~ 1))
  p <- c(v = log(3), v_lMTRUE = 0, B = 0, A = log(.5), t0 = log(.2))
  dat <- make_data(p, des, n_trials = 60)
  mdat <- make_missing(dat, LC = 0.4, UC = 0.85, rt_resolution = 1/60)
  expect_true(any(mdat$missingness %in% 1L) && any(mdat$missingness %in% 2L))
  ll_of <- function(compress) {
    emc <- make_emc(mdat, des, type = "single", rt_resolution = 1/60, n_chains = 1,
                    compress = compress, verbose = FALSE)
    dadm <- emc[[1]]$data[[1]]
    pm <- matrix(p, nrow = 1, dimnames = list(NULL, names(p)))
    list(ll = as.numeric(calc_ll_manager(pm, dadm, des$model)), dadm = dadm)
  }
  llF <- ll_of(FALSE); llT <- ll_of(TRUE)
  expect_equal(llF$ll, llT$ll, tolerance = 1e-10)
  # Both runners have the same fixed Wald parameters in this design.
  dadm <- llF$dadm
  rows <- seq(1L, nrow(dadm), by = 2L)
  rt <- dadm$rt[rows]
  missing <- dadm$missingness[rows]
  observed <- rt[is.na(missing)]
  v <- rep(3, length(observed))
  B <- rep(1, length(observed))
  A <- rep(.5, length(observed))
  t0 <- rep(.2, length(observed))
  ll_r <- log(dWald(observed, v, B, A, t0)) + log1p(-pWald(observed, v, B, A, t0))
  early <- 1 - (1 - pWald(.4, 3, 1, .5, .2))^2
  late <- (1 - pWald(.85, 3, 1, .5, .2))^2
  ll_r <- c(ll_r, rep(log(early), sum(missing %in% 1L)), rep(log(late), sum(missing %in% 2L)))
  expect_equal(sum(pmax(ll_r, log(1e-10))), llF$ll, tolerance = 1e-10)
})
