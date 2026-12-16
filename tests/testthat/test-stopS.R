test_that("go and stop families give the expected trial and total likelihoods", {
  withr::local_options(emc.ll_backend = "multiprocess")
  dat <- ss_test_data()
  for (go in c("exgaussian", "racing_diffusion")) {
    for (stop in c("exgaussian", "lognormal", "weibull", "normal")) {
      des <- ss_test_design(go, stop)
      fit <- make_emc(dat, des, type = "single", n_chains = 1, compress = FALSE)
      dadm <- fit[[1]]$data[[1]]
      model <- des$model()
      p <- ss_test_pars(des)
      proposals <- rbind(baseline = p, go_changed = p, stop_changed = p)
      go_par <- if (go == "exgaussian") "mu" else "v"
      stop_par <- switch(stop, lognormal = "meanlogS", weibull = "shapeS", "muS")
      proposals[2, go_par] <- p[go_par] + .1
      proposals[3, stop_par] <- p[stop_par] + .1

      expected <- apply(proposals, 1, function(draw) {
        pars <- get_pars_matrix_oo(draw, dadm, model)
        log(ss_response_probs(dadm, pars, model))
      })
      ll <- calc_ll_manager(proposals, dadm, des$model, return_trialwise = TRUE)
      expect_lt(max(abs(ll - expected)), 1e-5, label = paste(go, stop))
      total <- model_likelihood(fit, proposals)
      expect_equal(unname(colSums(ll)), as.numeric(total), tolerance = 1e-10)
      go_only <- is.infinite(dat$SSD)
      expect_gt(max(abs(ll[go_only, 2] - ll[go_only, 1])), 1e-8)
      expect_gt(max(abs(ll[!go_only, 3] - ll[!go_only, 1])), 1e-8)

      if (stop == "exgaussian") {
        constructor <- if (go == "exgaussian") SSEXG else SSRDEX
        bounds <- if (go == "exgaussian") c("exg_lb", "exgS_lb") else "exgS_lb"
        expect_true(all(constructor()$p_types[bounds] == 0))
        wrapped <- ss_test_design(go, model = constructor)
        alias <- make_emc(dat, wrapped, type = "single", n_chains = 1, compress = FALSE)
        expect_equal(model_likelihood(alias, proposals), total)
      }
    }
  }
})

test_that("mapping preserves accumulator-specific stop triggers", {
  des <- ss_test_design(functions = list(lI = function(d)
    factor(ifelse(d$lR == "left", 1, 2), levels = 1:2)))
  mapped <- mapped_pars(des, ss_test_pars(des))
  expect_equal(as.numeric(as.character(mapped$lI)), ifelse(mapped$lR == "left", 1, 2))
})

test_that("each subject starts a separate staircase", {
  withr::local_seed(123, .rng_kind = "L'Ecuyer-CMRG")
  des <- ss_test_design(subjects = 1:3)
  dat <- make_data(ss_test_pars(des), des, n_trials = 4, functions = list(SSD = make_ssd(p_stop = 1)))
  expect_equal(dat$SSD[!duplicated(dat$subjects)], rep(.25, 3))
})

test_that("stop-signal plots summarise responses and latencies by delay", {
  withr::local_pdf(NULL)
  dat <- data.frame(subjects = factor(rep(1:2, each = 4)), SSD = rep(c(.1, .2, .3, .4), 2),
                    R = factor(c("L", NA, "L", "L", NA, "L", "L", "L")),
                    rt = c(.3, NA, .4, .5, NA, .4, .6, .7))
  predicted <- dat
  predicted$R[2] <- "L"
  predicted$rt[2] <- .3
  post <- do.call(rbind, lapply(1:3, function(i) transform(predicted, postn = i, rt = rt + .01 * i)))
  inhibition <- plot_ss_if(dat, post_predict = post, probs = c(0, .5, 1))
  expect_equal(inhibition$value[inhibition$source == "data"], c(.5, 1))
  expect_equal(inhibition$median[inhibition$source == "posterior"], c(.75, 1))

  # A draw with no response at one delay must not shift subsequent bins.
  absent <- post$postn == 2 & post$SSD == .2
  post$rt[absent] <- NA
  post$R[absent] <- NA
  latency <- suppressMessages(plot_ss_srrt(dat, post_predict = post, ssd_binning = "value"))
  by_delay <- latency[latency$source == "posterior", ]
  expect_equal(by_delay$x_plot, c(.1, .2, .3, .4))
  expect_equal(by_delay$n_draws, c(3, 2, 3, 3))
  expect_equal(by_delay$median, c(.32, .37, .52, .62))
})
