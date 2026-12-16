test_that("a compiled normal likelihood agrees with R before and after resuming a fit", {
  withr::local_seed(42)
  # Source tests use the checkout's headers. Rcpp finds installed headers itself.
  include <- file.path(find.package("EMC2"), "inst", "include")
  if (dir.exists(include))
    withr::local_envvar(c(PKG_CPPFLAGS = paste0("-I", shQuote(include))), action = "prefix")

  source <- system.file("examples", "normal_likelihood.cpp", package = "EMC2", mustWork = TRUE)
  model <- custom_model(source, c("mu", "log_sd"), pointwise = TRUE)
  dat <- data.frame(subjects = factor(rep(1:2, 4)), y = c(-1.2, .3, -.7, .8, -.7, 1.1, .4, 2))
  des <- design(model = model, report_p_vector = FALSE)
  emc <- make_emc(dat, des, type = "single", n_chains = 2)
  observations <- split(dat$y, dat$subjects)
  log_density <- function(y, pars) {
    vapply(y, function(x) dnorm(x, pars[, "mu"], exp(pars[, "log_sd"]), log = TRUE),
           numeric(nrow(pars)))
  }
  # Proposals can arrive in a different column order from the C++ parameters.
  pars <- cbind(log_sd = log(c(.3, 1.2)), mu = c(-.5, 1))
  for (i in seq_along(observations)) {
    expected <- log_density(observations[[i]], pars)
    data <- emc[[1]]$data[[i]]
    expect_equal(c(calc_ll_manager(pars, data, model)), rowSums(expected), tolerance = 1e-10)
    expect_equal(calc_ll_manager(pars, data, model, return_trialwise = TRUE), t(expected),
                 tolerance = 1e-10)
  }

  criteria <- list(preburn = list(iter = 10), burn = list(iter = 10),
                   adapt = list(iter = 20, min_unique = 5), sample = list(iter = 10))
  fitted <- fit(emc, stop_criteria = criteria, cores_for_chains = 1, particle_factor = 10,
                step_size = 20, verbose = FALSE)
  path <- withr::local_tempfile()
  saveRDS(fitted, path)
  resumed <- fit(readRDS(path), stop_criteria = list(iter = 10), cores_for_chains = 1,
                 particle_factor = 10, verbose = FALSE)
  for (chain in resumed) {
    s <- chain$samples
    keep <- which(s$stage == "sample")
    expect_length(keep, 20)
    for (i in seq_along(observations)) {
      expected <- log_density(observations[[i]], t(s$alpha[, i, keep]))
      expect_equal(unname(s$subj_ll[i, keep]), rowSums(expected), tolerance = 1e-10)
    }
  }
})
