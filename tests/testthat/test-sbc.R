test_that("single SBC recovery keeps completed replicates in order", {
  dir <- withr::local_tempdir()
  pars <- c("m", "s")
  prior_alpha <- matrix(1:8, 4, dimnames = list(NULL, pars))
  saveRDS(prior_alpha, file.path(dir, "prior_samples.rds"))
  rep1 <- list(rank = c(.1, .8), med = c(0, 1), bias = c(.1, .2), coverage = c(TRUE, FALSE))
  rep4 <- list(rank = c(.6, .3), med = c(2, 1), bias = c(.2, .3), coverage = c(FALSE, TRUE))
  saveRDS(rep1, file.path(dir, "rep_1.rds"))
  saveRDS(rep4, file.path(dir, "rep_4.rds"))
  saveRDS(list(failed = TRUE), file.path(dir, "rep_2.rds"))
  saveRDS(structure("failed worker", class = "try-error"), file.path(dir, "rep_3.rds"))

  path <- file.path(dir, "out.RData")
  result <- recover_sbc(dir, pars, fileName = path, verbose = FALSE)
  expect_equal(attr(result, "recovered_reps"), c(1, 4))
  expect_equal(colnames(result$rank$alpha), pars)
  for (field in names(rep1))
    expect_equal(unname(result[[field]]$alpha), rbind(rep1[[field]], rep4[[field]]))

  saved <- new.env()
  load(path, envir = saved)
  expect_equal(saved$SBC, result)
  expect_equal(saved$prior_alpha, prior_alpha)
})

test_that("persistent SBC files can be recovered without prior draws", {
  dir <- withr::local_tempdir()
  for (i in 1:2)
    saveRDS(list(rank = c(i / 3, 1 - i / 3)), file.path(dir, paste0("study_rep_", i, ".rds")))
  result <- recover_sbc(dir, c("m", "s"), verbose = FALSE)
  expect_equal(unname(result$rank$alpha), rbind(c(1/3, 2/3), c(2/3, 1/3)))
})

test_that("hierarchical SBC preserves the ranks, effects and priors across recovery", {
  dir <- withr::local_tempdir()
  pars <- c("v", "a")
  prior <- list(prior_mu = matrix(1:6, 2, dimnames = list(pars, NULL)),
                prior_var = array(diag(2), c(2, 2, 3)))
  saveRDS(prior, file.path(dir, "prior_samples.rds"))
  save_rep <- function(i) {
    draw <- list(rank_mu_row = c(i, 4 - i) / 4, rank_var_row = c(i, 5 - i) / 5,
                 var_col_names = c("v.v", "a.a"), rand_effects = diag(2) * i)
    saveRDS(draw, file.path(dir, paste0("rep_", i, ".rds")))
  }
  save_rep(1)
  save_rep(3)
  partial <- recover_sbc(dir, pars, verbose = FALSE)
  expect_equal(attr(partial, "recovered_reps"), c(1, 3))
  expect_equal(unname(partial$rank$mu), rbind(c(.25, .75), c(.75, .25)))

  save_rep(2)
  path <- file.path(dir, "out.RData")
  recover_sbc(dir, pars, fileName = path, verbose = FALSE)
  saved <- new.env()
  load(path, envir = saved)
  result <- saved$SBC_temp
  expect_equal(colnames(result$rank$mu), pars)
  expect_equal(colnames(result$rank$var), c("v.v", "a.a"))
  expect_equal(unname(result$rank$var), cbind(1:3, 4:2) / 5)
  expect_equal(result$prior, list(mu = prior$prior_mu, var = prior$prior_var))
  expect_equal(unname(result$rand_effects), lapply(1:3, function(i) diag(2) * i))
})

test_that("SBC calibration distinguishes uniform from skewed ranks", {
  u <- (seq_len(500) - .5) / 500
  expect_gt(.sbc_ks_p(u), .5)
  expect_lt(.sbc_ks_p(u^3), .001)
  expect_equal(.sbc_chisq_p(c(40, 60)), pchisq(4, df = 1, lower.tail = FALSE))
})
