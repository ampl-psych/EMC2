# Fixed trials cover go responses, failed stops, stop nonresponses and go failure.
ss_test_data <- function() {
  data.frame(
    subjects = factor(rep(1, 8)), trials = 1:8,
    S = factor(rep(c("left", "right"), 4)),
    R = factor(c("left", "left", "left", "left", NA, NA, NA, "right"),
               levels = c("left", "right")),
    rt = c(.65, .8, .65, .8, NA, NA, NA, .9),
    SSD = c(Inf, Inf, .3, .3, .2, .4, Inf, Inf)
  )
}

ss_test_design <- function(go = "exgaussian", stop = "exgaussian",
                           model = if (go == "racing_diffusion") ss_model(go, stop) else
                             stop_signal(go, stop), subjects = 1, ...) {
  go_formula <- switch(go,
    exgaussian = list(mu ~ lM, sigma ~ 1, tau ~ 1),
    racing_diffusion = list(v ~ lM, B ~ 1, A ~ 1, t0 ~ 1, s ~ 1))
  stop_formula <- switch(stop,
    exgaussian = list(muS ~ 1, sigmaS ~ 1, tauS ~ 1),
    lognormal = list(meanlogS ~ 1, sdlogS ~ 1),
    weibull = list(shapeS ~ 1, scaleS ~ 1),
    normal = list(muS ~ 1, sigmaS ~ 1))
  design(model = model, factors = list(subjects = subjects, S = c("left", "right")),
         Rlevels = c("left", "right"), matchfun = function(d) d$S == d$lR,
         formula = c(go_formula, stop_formula, list(gf ~ 1, tf ~ 1)),
         report_p_vector = FALSE, ...)
}

ss_test_pars <- function(des, ...) {
  values <- c(mu = log(.5), mu_lMTRUE = .2, sigma = log(.05), tau = log(.1),
              v = log(2), v_lMTRUE = .5, B = 0, A = log(.3), t0 = log(.15), s = 0,
              muS = log(.2), sigmaS = log(.03), tauS = log(.05),
              meanlogS = log(.22), sdlogS = log(.25), shapeS = log(2.5), scaleS = log(.22),
              gf = qnorm(.05), tf = qnorm(.1))
  overrides <- c(...)
  values[names(overrides)] <- overrides
  p <- sampled_pars(des, doMap = FALSE)
  p[] <- values[names(p)]
  p
}
