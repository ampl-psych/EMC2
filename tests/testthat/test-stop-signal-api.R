test_that("stop_signal accepts the supported model combinations", {
  go_families <- c("exgaussian", "racing_diffusion")
  stop_families <- c("exgaussian", "lognormal", "weibull", "normal")

  for (go in go_families) {
    for (stop in stop_families) {
      model <- stop_signal(go = go, stop = stop)

      expect_type(model, "list")
      expect_identical(model$ss_info$go_family, go)
      expect_identical(model$ss_info$stop_family, stop)
      expect_true(all(c("tf", "gf") %in% names(model$p_types)))
      expect_true(all(c("tf", "gf") %in% names(model$transform$func)))
      expect_true(is.function(model$rfun))
    }
  }
})

test_that("stop_signal rejects unsupported model families", {
  expect_error(stop_signal(go = "wald"), "'arg' should be one of")
  expect_error(stop_signal(stop = "wald"), "'arg' should be one of")
})

test_that("stop_signal exposes the expected parameter names", {
  expect_named(
    stop_signal(go = "exgaussian", stop = "exgaussian")$p_types,
    c(
      "mu", "sigma", "tau", "muS", "sigmaS", "tauS", "tf", "gf",
      "exg_lb", "exgS_lb"
    )
  )
  expect_named(
    stop_signal(go = "exgaussian", stop = "lognormal")$p_types,
    c(
      "mu", "sigma", "tau", "meanlogS", "sdlogS", "tf", "gf",
      "exg_lb"
    )
  )
  expect_named(
    stop_signal(go = "exgaussian", stop = "weibull")$p_types,
    c(
      "mu", "sigma", "tau", "shapeS", "scaleS", "tf", "gf",
      "exg_lb"
    )
  )
  expect_named(
    stop_signal(go = "exgaussian", stop = "normal")$p_types,
    c(
      "mu", "sigma", "tau", "muS", "sigmaS", "tf", "gf",
      "exg_lb", "normS_lb"
    )
  )
  expect_named(
    stop_signal(go = "racing_diffusion", stop = "exgaussian")$p_types,
    c(
      "v", "B", "A", "t0", "s", "muS", "sigmaS", "tauS", "tf", "gf",
      "exgS_lb"
    )
  )
  expect_named(
    stop_signal(go = "racing_diffusion", stop = "lognormal")$p_types,
    c("v", "B", "A", "t0", "s", "meanlogS", "sdlogS", "tf", "gf")
  )
  expect_named(
    stop_signal(go = "racing_diffusion", stop = "weibull")$p_types,
    c("v", "B", "A", "t0", "s", "shapeS", "scaleS", "tf", "gf")
  )
  expect_named(
    stop_signal(go = "racing_diffusion", stop = "normal")$p_types,
    c("v", "B", "A", "t0", "s", "muS", "sigmaS", "tf", "gf", "normS_lb")
  )
})

test_that("lognormal stop sdlog has a numerical upper guardrail", {
  expect_equal(
    stop_signal(go = "exgaussian", stop = "lognormal")$bound$minmax[, "sdlogS"],
    c(1e-4, 3)
  )
  expect_equal(
    stop_signal(go = "racing_diffusion", stop = "lognormal")$bound$minmax[, "sdlogS"],
    c(1e-4, 3)
  )
})

test_that("stop_signal routes only existing C++ stop-signal backends", {
  expect_identical(stop_signal(go = "exgaussian", stop = "exgaussian")$c_name, "SSEXG")
  expect_identical(stop_signal(go = "exgaussian", stop = "lognormal")$c_name, "SSLNORM")
  expect_identical(stop_signal(go = "exgaussian", stop = "weibull")$c_name, "SSWEIBULL")
  expect_identical(stop_signal(go = "exgaussian", stop = "normal")$c_name, "SSNORM")
  expect_identical(stop_signal(go = "racing_diffusion", stop = "exgaussian")$c_name, "SSRDEX")
  expect_identical(stop_signal(go = "racing_diffusion", stop = "lognormal")$c_name, "SSRDLNORM")
  expect_identical(stop_signal(go = "racing_diffusion", stop = "weibull")$c_name, "SSRDWEIBULL")
  expect_identical(stop_signal(go = "racing_diffusion", stop = "normal")$c_name, "SSRDNORM")
})

test_that("SSEXG and SSRDEX use zero lower bounds by default", {
  expect_identical(SSEXG()$p_types[c("exg_lb", "exgS_lb")],
                   c(exg_lb = 0, exgS_lb = 0))
  expect_identical(SSRDEX()$p_types["exgS_lb"], c(exgS_lb = 0))
})

test_that("direct and wrapped stop-signal constructors agree through fitting", {
  withr::local_options(emc.ll_backend = "multiprocess")
  for (go in c("exgaussian", "racing_diffusion")) {
    constructor <- if (go == "exgaussian") SSEXG else SSRDEX
    direct <- stop_signal(go = go)
    wrapped <- constructor()
    for (field in c("c_name", "p_types", "transform", "bound", "ss_info"))
      expect_identical(wrapped[[field]], direct[[field]], info = paste(go, field))

    designs <- list(
      ss_test_design(go, model = direct),
      ss_test_design(go, model = function() stop_signal(go = go)),
      ss_test_design(go, model = constructor)
    )
    p <- make_stop_cpp_p(designs[[1]])
    likelihoods <- lapply(designs, function(des) {
      expect_true(is.function(des$model))
      expect_identical(sampled_pars(des, doMap = FALSE),
                       sampled_pars(designs[[1]], doMap = FALSE))
      emc <- make_emc(ss_test_data(), des, type = "single", n_chains = 1,
                      compress = FALSE, verbose = FALSE)
      calc_ll_manager(rbind(p, p + .01), emc[[1]]$data[[1]], emc[[1]]$model,
                       return_trialwise = TRUE)
    })
    expect_true(all(is.finite(likelihoods[[1]])))
    expect_identical(likelihoods[[1]], likelihoods[[2]])
    expect_identical(likelihoods[[1]], likelihoods[[3]])
  }
})
