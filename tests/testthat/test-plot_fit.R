test_that("chain and parameter plots render for a fitted model", {
  withr::local_pdf(NULL)
  expect_no_error(plot(samples_LNR, selection = "mu"))
  expect_no_error(plot_pars(samples_LNR, selection = "sigma2", plot_prior = FALSE))
})

test_that("predictive plots summarise simulated statistics across draws", {
  withr::local_seed(123)
  withr::local_pdf(NULL)
  dat <- get_data(samples_LNR)
  post <- predict(samples_LNR, n_post = 5, n_cores = 1)
  expect_no_error(plot_cdf(dat, post_predict = post, factors = "S"))
  difference <- function(d) diff(tapply(d$rt, d$S, mean))
  result <- plot_stat(dat, post_predict = post, stat_fun = difference, stat_name = "RT difference")
  expected <- vapply(split(post, post$postn), difference, numeric(1))
  expect_equal(as.numeric(result$data), unname(difference(dat)))
  expect_equal(as.numeric(result$posterior), unname(quantile(expected, c(.025, .5, .975))))
})

test_that("stop-signal plots summarise response probability and RT by delay", {
  withr::local_pdf(NULL)
  dat <- data.frame(subjects = factor(rep(1:2, each = 4)), SSD = rep(c(.1, .2, .3, .4), 2),
                    R = factor(c("L", NA, "L", "L", NA, "L", "L", "L")),
                    rt = c(.3, NA, .4, .5, NA, .4, .6, .7))
  predicted <- dat
  predicted$R[2] <- "L"
  predicted$rt[2] <- .3
  post <- do.call(rbind, lapply(1:3, function(i) transform(predicted, postn = i, rt = rt + .01 * i)))
  inhibition <- plot_ss_if(dat, post_predict = post, probs = c(0, .5, 1))
  latency <- plot_ss_srrt(dat, post_predict = post, probs = c(0, .5, 1))
  expect_equal(inhibition$value[inhibition$source == "data"], c(.5, 1))
  expect_equal(inhibition$median[inhibition$source == "posterior"], c(.75, 1))
  expect_equal(latency$value[latency$source == "data"], c(.35, .55))
  expect_equal(latency$median[latency$source == "posterior"], c(.37, .57))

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
