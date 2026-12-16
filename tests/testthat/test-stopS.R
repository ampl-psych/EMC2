ss_matchfun <- function(d) d$S == d$lR

ss_design <- function(model, subjects = 1, ...) {
  design(model = model, factors = list(subjects = subjects, S = c("left", "right")),
         Rlevels = c("left", "right"), matchfun = ss_matchfun, report_p_vector = FALSE, ...)
}

exg_formula <- list(mu ~ lM, sigma ~ 1, tau ~ 1, muS ~ 1, sigmaS ~ 1, tauS ~ 1, gf ~ 1, tf ~ 1)
exg_p <- c(log(.5), .2, log(.05), log(.1), log(.2), log(.03), log(.05), qnorm(.05), qnorm(.1))
rdex_formula <- list(v ~ lM, B ~ 1, A ~ 1, t0 ~ 1, muS ~ 1, sigmaS ~ 1, tauS ~ 1, gf ~ 1, tf ~ 1)
rdex_p <- c(log(2), .5, log(1), log(.3), log(.15), log(.2), log(.03), log(.05), qnorm(.05), qnorm(.1))

p_vec <- function(des, values) {
  p <- sampled_pars(des, doMap = FALSE)
  p[] <- values
  p
}

designSSexG <- ss_design(SSEXG, formula = exg_formula)
p_vector <- p_vec(designSSexG, c(log(.6), log(.8), log(.05), log(.2), log(.2),
                                log(.03), log(.05), qnorm(.1), qnorm(.1)))
dat <- data.frame(
  subjects = factor(1),
  S = factor(rep(c("left", "right"), each = 4)),
  R = factor(c("left", "right", NA, "left", "right", "left", NA, "right"),
             levels = c("left", "right")),
  rt = c(.65, .9, NA, .75, .7, 1.1, NA, .85),
  SSD = c(Inf, Inf, .2, .3, Inf, Inf, .25, .35)
)
emc <- make_emc(dat, designSSexG, type = "single", compress = FALSE, n_chains = 1)

test_that("exG likelihood", {
  parameters <- likelihood_parameters(p_vector)
  expect_snapshot(round(model_likelihood(emc, parameters), 6))
})

test_that("staircase resets per subject", {
  withr::local_seed(123, .rng_kind = "L'Ecuyer-CMRG")
  des <- ss_design(SSEXG, subjects = 1:3, formula = exg_formula)
  dat <- make_data(p_vector, des, n_trials = 4, functions = list(SSD = make_ssd(p_stop = 1)))
  first <- !duplicated(dat$subjects)
  expect_equal(dat$SSD[first], rep(.25, 3))
})

fixed_ssd <- make_ssd(staircase = FALSE, values = c(.2, .3, .4))
for (name in c("SSEXG", "SSRDEX")) {
  test_that(paste(name, "censoring codes and likelihoods agree with response probabilities"), {
    des <- if (name == "SSEXG") ss_design(SSEXG, formula = exg_formula) else
      ss_design(SSRDEX, formula = rdex_formula)
    p <- p_vec(des, if (name == "SSEXG") exg_p else rdex_p)
    lower <- if (name == "SSEXG") .45 else .35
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

test_that("staircase likelihoods agree across compression and parallel backends", {
  withr::local_seed(4, .rng_kind = "L'Ecuyer-CMRG")
  des <- ss_design(SSEXG, formula = exg_formula)
  p <- p_vec(des, exg_p)
  dat <- make_data(p, des, n_trials = 60, functions = list(SSD = make_ssd()), TC = list(UC = .9))
  expect_gt(length(unique(dat$SSD[is.finite(dat$SSD)])), 1)
  plain <- make_emc(dat, des, type = "single", n_chains = 1, compress = FALSE)
  compressed <- make_emc(dat, des, type = "single", n_chains = 1, compress = TRUE)
  dadm <- plain[[1]]$data[[1]]
  expect_equal(dadm$SSD[dadm$lR == levels(dadm$lR)[1]], dat$SSD)
  pm <- likelihood_parameters(p)
  withr::local_options(emc.ll_backend = "multiprocess")
  total <- model_likelihood(plain, pm)
  expect_equal(model_likelihood(compressed, pm), total, tolerance = 1e-10)
  trials <- calc_ll_manager(pm, dadm, des$model, return_trialwise = TRUE)
  expect_equal(colSums(trials), as.numeric(total), tolerance = 1e-10)
  withr::local_options(emc.ll_backend = "multithreaded", emc.n_threads = 2)
  expect_equal(suppressWarnings(model_likelihood(plain, pm)), total, tolerance = 0)
  expect_equal(suppressWarnings(calc_ll_manager(pm, dadm, des$model, return_trialwise = TRUE)),
               trials, tolerance = 0)
})

test_that("pre-censoring the data and specifying a deadline in the design agree", {
  raw <- data.frame(subjects = factor(1), S = factor(c("left", "right")),
                    R = factor(c("left", NA, "right", "left")), rt = c(.5, NA, .8, .6),
                    SSD = c(Inf, .2, .3, Inf))
  dat <- make_missing(raw, UC = .7, rt_resolution = NULL)
  des <- design(model = SSEXG, data = dat, matchfun = ss_matchfun, formula = exg_formula,
                report_p_vector = FALSE)
  timed <- design(model = SSEXG, data = raw, matchfun = ss_matchfun, formula = exg_formula,
                  TC = list(UC = .7), report_p_vector = FALSE)
  a <- make_emc(dat, des, type = "single", n_chains = 1)
  b <- make_emc(raw, timed, type = "single", n_chains = 1)
  pm <- likelihood_parameters(p_vec(des, exg_p))
  expect_equal(model_likelihood(a, pm), model_likelihood(b, pm), tolerance = 1e-10)
  truncated <- make_missing(raw, UT = .7, rt_resolution = NULL)
  expect_error(make_emc(truncated, des, type = "single", n_chains = 1), "[Tt]runcat")
})
