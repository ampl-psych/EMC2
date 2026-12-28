test_that("HMM scores and smoothed probabilities agree with all LNR paths", {
  d <- data.frame(subjects = factor(1), R = factor(c("A","B","A","B")),
                  rt = c(.47,.67,.45,.53), x = c(.2,.3,.5,-.4), block = c(1,1,1,2))
  h <- hmm(c("low","high"), initial = c(.35,.65), sequence = ~ block)
  spec <- design(list(m ~ state, s ~ 1, transition(low, high) ~ x),
                 data = d, model = LNR, hmm = h, report_p_vector = FALSE)
  p <- c(m = -.7, m_statehigh = .25, s = log(.34), transition.low.high = -1,
         transition.low.high_x = .8, transition.high.low = -.5)
  plain <- design(list(m ~ 1, s ~ 1), data = d, model = LNR, report_p_vector = FALSE)
  pars <- cbind(m = c(-.7,-.45), s = log(.34))
  emission <- exp(model_likelihood(make_emc(d, plain, rt_resolution = NULL), pars, TRUE))
  paths <- as.matrix(expand.grid(rep(list(1:2), nrow(d))))
  for (use in list(rep(TRUE,4), c(TRUE,FALSE,TRUE,TRUE))) {
    model <- make_emc(d, spec, likelihood_trials = use, rt_resolution = NULL)
    mass <- apply(paths, 1, function(s) {
      transitions <- vapply(2:3, function(t) {
        switch_prob <- plogis(if (s[t-1] == 1) -1 + .8*d$x[t] else -.5)
        if (s[t-1] == s[t]) 1-switch_prob else switch_prob
      }, 0)
      prod(h$initial[s[c(1,4)]], transitions, emission[cbind(which(use),s[use])])
    })
    expect_equal(c(model_likelihood(model,p)), log(sum(mass)), tolerance = 1e-10)
    expect_equal(sum(model_likelihood(model,p,TRUE)), log(sum(mass)), tolerance = 1e-10)
    x <- sample_prior(model, 1)
    x$draws$fixed[] <- p
    x$likelihoods <- model$likelihoods
    class(x) <- "byom_fit"
    expected <- colSums((paths == 1) * mass) / sum(mass)
    expect_equal(unname(state_probabilities(x)[[1]][,"low"]), unname(expected), tolerance = 1e-10)
  }
})

test_that("a state advances once per trial and resets at a block boundary", {
  d <- data.frame(subjects = factor(1), R = factor(c("A","B","A","B")), rt = .5, block = c(1,1,1,2))
  h <- hmm(c("slow","fast"), sequence = ~ block, initial = c(1,0),
           transition = rbind(c(0,1),c(1,0)))
  spec <- design(m ~ state, data = d, model = LNR, hmm = h, report_p_vector = FALSE)
  p <- c(m = -.4, m_statefast = -.3)
  sim <- make_data(p, spec, data = d, return_trialwise_parameters = TRUE)
  pars <- attr(sim, "trialwise_parameters")
  expect_equal(pars[,"state"], rep(c(1,2,1,1), each = 2))
  expect_equal(pars[,"m"], rep(c(-.4,-.7,-.4,-.4), each = 2))
  model <- make_emc(d, spec)
  expect_true(is.finite(model_likelihood(model, p)))
  x <- sample_prior(model, 1)
  x$draws$fixed[] <- p
  x$likelihoods <- model$likelihoods
  class(x) <- "byom_fit"
  expect_identical(unname(state_probabilities(x)[[1]][,"slow"]), c(1,0,1,1))
})

test_that("three-state switching supports shared slopes", {
  d <- data.frame(subjects = factor(1), R = factor(c("A","B")), rt = c(.47,.56), x = c(0,1))
  h <- hmm(c("a","b","c"))
  spec <- design(list(v ~ state, cbind(transition(a,b),transition(a,c)) ~ contrast(to) + x),
                 model = DDM, data = d, hmm = h, report_p_vector = FALSE)
  p <- sampled_pars(spec)
  expect_length(p, 10)
  p[] <- 0
  expect_true(is.finite(model_likelihood(make_emc(d,spec),p)))
  expect_error(design(list(m ~ state, transition(a,b) ~ lR), data = d, model = LNR,
                      hmm = h, report_p_vector = FALSE), "same for all responses")
})
