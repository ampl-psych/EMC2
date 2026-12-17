fit_small_model <- function() {
  dat <- data.frame(subjects = factor(rep(1:4, each = 2)), C = factor(1:2), R = factor(1),
                    rt = .2 + exp(c(-.7, -.2, .1, .4, .3, .8, -.4, .6)))
  des <- design(data = dat, model = LNR, formula = list(m ~ 0 + C),
                constants = c(s = 0, t0 = log(.2)), report_p_vector = FALSE)
  emc <- make_emc(dat, des, type = "standard", n_chains = 2)
  criteria <- list(preburn = list(iter = 10), burn = list(iter = 10),
                   adapt = list(min_unique = 5), sample = list(iter = 20))
  fit(emc, cores_for_chains = 1, stop_criteria = criteria, verbose = FALSE,
      particle_factor = 10, step_size = 50, max_tries = 25, trim = FALSE)
}

test_that("hierarchical fits enter sampling on convergence, stalled Rhat or the adapt limit", {
  withr::local_seed(123)
  withr::local_options(emc.adapt_converge = TRUE)
  # Control the diagnostic for one poorly mixing subject while fitting both chains.
  stop_at <- function(rhat) {
    checked <- 0L
    local_mocked_bindings(window_rhat = function(emc, n) {
      checked <<- unname(chain_n(emc)[1, "adapt"])
      c(1, 1, 1, rhat(checked))
    }, .package = "EMC2")
    fitted <- fit_small_model()
    expect_equal(chain_n(fitted)[, "sample"], c(20, 20))
    checked
  }
  expect_equal(stop_at(function(n) 1.15), 250)
  # A new best at 350 resets the stall count. Three further checks take 150 draws.
  expect_equal(stop_at(function(n) if (n < 350) 1.6 else 1.4), 500)
  expect_equal(stop_at(function(n) 2 - n / 2000), 1000)
})

test_that("move efficiency uses the slowest ESS and smallest scaled jump rate", {
  # The first parameter limits ESS, the second limits scaled movement.
  slow <- cbind(seq(-2, 0, length.out = 50), seq(2, 0, length.out = 50))
  fast <- cbind(sin(1:50), cos(1:50))
  chains <- lapply(1:2, function(i) {
    draws <- rbind(c(0, slow[, i]), c(10, fast[, i]), 0)
    list(samples = list(idx = 51L, alpha = array(draws, c(1, 3, 51))))
  })
  # Only jumps include the starting state. The third parameter is fixed.
  expected <- c(ess = posterior::ess_basic(slow),
                esjd = mean(colSums(diff(rbind(10, fast))^2)) / 100) / 2
  expect_equal(move_efficiency(chains, 50, variance = c(1, 100, 0), elapsed = 2), expected)
})

test_that("fit keeps only candidate windows as warmup and resumes with the selected moves", {
  withr::local_seed(123)
  withr::local_options(emc.adapt_converge = TRUE)
  # Trigger selection and give the native runs deterministic rates. Each move
  # alone improves just one rate, while the combination improves both.
  starts <- candidates <- list()
  scales <- numeric()
  score <- function(emc, n, variance, elapsed) {
    s <- emc[[1]]$samples
    counts <- attr(s, "extra_moves")$counts
    scales <<- c(scales, variance[1])
    starts[[length(starts) + 1L]] <<- s$alpha[, , 1]
    if (any(counts != emc[[1]]$move_tuning$current))
      candidates[[length(candidates) + 1L]] <<- s$alpha[1, 1, -1]
    if (all(counts > 0)) return(c(ess = 2, esjd = 2))
    if (counts[1] > 0) return(c(ess = 8, esjd = 1))
    if (counts[2] > 0) return(c(ess = 1, esjd = 8))
    c(ess = 1, esjd = 1)
  }
  local_mocked_bindings(move_ess = function(X) 0, move_efficiency = score, .package = "EMC2")
  emc <- fit_small_model()
  expect_length(candidates, 6) # Two comparisons for each of three schedules.
  expect_equal(starts[c(TRUE, FALSE)], starts[c(FALSE, TRUE)])
  warmup <- emc[[1]]$samples
  adapt <- which(warmup$stage == "adapt")
  expected <- unlist(candidates, use.names = FALSE)
  expect_equal(warmup$alpha[1, 1, tail(adapt, length(expected))], expected)
  # Both schedules use the same pooled variance from before calibration.
  history <- tail(head(adapt, -length(expected) - 50), 250)
  pooled <- unlist(lapply(emc, function(chain) chain$samples$alpha[1, 1, history]))
  expect_equal(scales, rep(var(pooled), 2 * length(candidates)))

  path <- withr::local_tempfile()
  saveRDS(emc, path)
  set.seed(124)
  continued <- fit(readRDS(path), cores_for_chains = 1, verbose = FALSE, particle_factor = 10,
                   step_size = 20, stop_criteria = list(sample = list(iter = 20)), trim = FALSE)
  expect_false(is.null(emc[[1]]$sample_kernel))
  expect_identical(continued[[1]]$sample_kernel, emc[[1]]$sample_kernel)
  proposals <- function(samples) lapply(attr(samples, "pm_settings"), function(subject)
    lapply(subject, function(block) block[c("epsilon", "mix", "n_particles")]))
  for (ch in seq_along(emc)) {
    before <- emc[[ch]]$samples
    after <- continued[[ch]]$samples
    moves <- attr(before, "extra_moves")
    expect_equal(moves$counts > 0, c(TRUE, TRUE))
    expect_identical(attr(after, "extra_moves"), moves)
    expect_equal(c(sum(before$stage == "sample"), sum(after$stage == "sample")), c(20, 40))
    for (field in c("alpha", "subj_ll", "theta_mu", "theta_var", "a_half")) {
      expect_equal(filter_obj(after[[field]], seq_along(before$stage)), before[[field]])
      expect_true(all(is.finite(after[[field]])))
    }
    expect_identical(proposals(after), proposals(before))
  }
})
