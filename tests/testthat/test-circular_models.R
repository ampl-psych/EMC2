make_circular_design <- function(model, parameters) {
  design(
    model = model,
    factors = list(subjects = 1),
    Rlevels = "resp",
    formula = lapply(parameters, function(p) as.formula(paste0(p, "~ 1"))),
    report_p_vector = FALSE
  )
}

cdm_design <- make_circular_design(CDM, c("v", "theta", "a", "t0", "s", "sv"))
sdm_design <- make_circular_design(SDM, c("v", "theta1", "theta2", "a", "t0", "s", "sv"))
hsdm_design <- make_circular_design(HSDM, c("v", "theta1", "theta2", "theta3", "a", "t0", "s", "sv"))
psdm_design <- make_circular_design(PSDM, c("v", "theta", "a", "t0", "s", "sv"))
phsdm_design <- make_circular_design(PHSDM, c("v", "theta1", "theta2", "a", "t0", "s", "sv"))

cdm_pars <- c(v = log(1.1), theta = qnorm(0.55), a = log(1.0), t0 = log(0.2), s = log(1.0), sv = log(0.1))
sdm_pars <- c(v = log(1.1), theta1 = qnorm(0.35), theta2 = qnorm(0.6), a = log(1.0), t0 = log(0.2), s = log(1.0), sv = log(0.1))
hsdm_pars <- c(v = log(1.0), theta1 = qnorm(0.32), theta2 = qnorm(0.57), theta3 = qnorm(0.66), a = log(1.0), t0 = log(0.2), s = log(1.0), sv = log(0.1))
psdm_pars <- c(v = log(1.0), theta = qnorm(0.38), a = log(1.0), t0 = log(0.2), s = log(1.0), sv = log(0.1))
phsdm_pars <- c(v = log(1.0), theta1 = qnorm(0.33), theta2 = qnorm(0.58), a = log(1.0), t0 = log(0.2), s = log(1.0), sv = log(0.1))

RNGkind("L'Ecuyer-CMRG")
set.seed(123)


test_that("CDM simulates", {
  cdm_data <- make_data(cdm_pars, cdm_design, n_trials = 4)
  expect_true(all(is.finite(cdm_data$rt) & cdm_data$rt > 0))
})

test_that("SDM simulates", {
  sdm_data <- make_data(sdm_pars, sdm_design, n_trials = 4)
  expect_true(all(is.finite(sdm_data$rt) & sdm_data$rt > 0))
})

test_that("HSDM simulates", {
  hsdm_data <- make_data(hsdm_pars, hsdm_design, n_trials = 4)
  expect_true(all(is.finite(hsdm_data$rt) & hsdm_data$rt > 0))
})

test_that("PSDM simulates", {
  RNGkind("L'Ecuyer-CMRG")
  set.seed(123)
  psdm_data <- make_data(psdm_pars, psdm_design, n_trials = 4)
  expect_true(all(is.finite(psdm_data$rt) & psdm_data$rt > 0))
})

test_that("PHSDM simulates", {
  phsdm_data <- make_data(phsdm_pars, phsdm_design, n_trials = 4)
  expect_true(all(is.finite(phsdm_data$rt) & phsdm_data$rt > 0))
})
