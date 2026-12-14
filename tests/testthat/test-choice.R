# Each column of the reference matrix is a response, each row a stimulus.
# Summing the balanced grid alone would hide a permutation of the responses.
check_choices <- function(des, parameters, probabilities) {
  levels <- des$Rlevels
  dat <- expand.grid(S = factor(levels, levels = levels),
                     R = factor(levels, levels = levels))
  dat$subjects <- factor(1)
  emc <- make_emc(dat, des, type = "single", compress = FALSE, n_chains = 1)
  expected <- apply(parameters, 1, function(p) c(log(probabilities(p))))
  actual <- calc_ll_manager(parameters, emc[[1]]$data[[1]], des$model, return_trialwise = TRUE)
  expect_equal(unname(actual), unname(expected), tolerance = 1e-8)
  expect_equal(c(model_likelihood(emc, parameters)), unname(colSums(expected)), tolerance = 1e-8)
}

choice_design <- function(model, levels, formula, constants = NULL) {
  design(model = model, Rlevels = levels, factors = list(subjects = 1, S = levels),
         matchfun = function(d) d$S == d$lR, formula = formula,
         constants = constants, report_p_vector = FALSE)
}

ordered_formula <- list(location ~ 0 + S, scale ~ 1, cut ~ 1)
test_that("ordered probit uses cumulative thresholds", {
  des <- choice_design(ordered_probit, c("low", "mid", "high"), ordered_formula, c(scale = 0))
  parameters <- likelihood_parameters(c(location_Slow = -1, location_Smid = 0, location_Shigh = 1,
                                       cut_lRlow = -.5, cut_lRmid = log(1.5)))
  check_choices(des, parameters, function(p) {
    cuts <- c(-Inf, p[["cut_lRlow"]], p[["cut_lRlow"]] + exp(p[["cut_lRmid"]]), Inf)
    t(vapply(p[1:3], function(location) diff(pnorm(cuts - location)), numeric(3)))
  })
})

test_that("ordered logit assigns the correct tails to binary responses", {
  des <- choice_design(ordered_logit, c("left", "right"), ordered_formula, c(scale = 0))
  parameters <- likelihood_parameters(c(location_Sleft = -1, location_Sright = 1, cut = 0))
  check_choices(des, parameters, function(p) {
    z <- p[["cut"]] - p[1:2]
    cbind(plogis(z), plogis(-z))
  })
})

utilities <- likelihood_parameters(c(utility_lRleft = .5, utility_lRright = 0,
                                      utility_lRup = -.5, utility_lMTRUE = 1))
choices <- c("left", "right", "up")
test_that("multinomial logit remains stable under a common utility shift", {
  des <- choice_design(multinomial_logit, choices, list(utility ~ 0 + lR + lM))
  shifted <- utilities
  shifted[, 1:3] <- shifted[, 1:3] + 1000
  check_choices(des, rbind(utilities, shifted), function(p) {
    u <- matrix(p[1:3], 3, 3, byrow = TRUE) + diag(3) * p[["utility_lMTRUE"]]
    weights <- exp(u - apply(u, 1, max))
    weights / rowSums(weights)
  })
})

test_that("multinomial probit matches Gaussian utility differences", {
  des <- choice_design(multinomial_probit, choices, list(utility ~ 0 + lR + lM))
  check_choices(des, utilities, function(p) {
    # Both differences include the winner's error, giving covariance 1 and variances 2.
    vapply(1:3, function(winner) vapply(1:3, function(stimulus) {
      u <- p[1:3] + (1:3 == stimulus) * p[["utility_lMTRUE"]]
      as.numeric(mvtnorm::pmvnorm(upper = u[winner] - u[-winner], sigma = diag(2) + 1))
    }, numeric(1)), numeric(3))
  })
})
