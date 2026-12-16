make_ss_forstmann_data <- function(seed = 123, slope = 8, slowdown_factor = 0.50) {
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)

  dat <- forstmann
  dat$SSD <- Inf

  # SSD grid in seconds, starting at 0.25
  ssd_grid <- seq(0.25, 0.60, by = 0.05)
  ssd_min <- min(ssd_grid)
  ssd_mid <- mean(range(ssd_grid))

  subject_ids <- unique(dat$subjects)

  for (s in subject_ids) {
    idx_s <- which(dat$subjects == s)
    n_s <- length(idx_s)
    if (n_s == 0) next

    # 25% stop trials (at least 1)
    n_stop_s <- max(1, floor(0.25 * n_s))
    stop_idx_s <- sort(sample(idx_s, n_stop_s, replace = FALSE))

    # Assign SSDs cycling so each subject includes 0.25 first
    ssd_assign <- rep(ssd_grid, length.out = n_stop_s)
    dat$SSD[stop_idx_s] <- ssd_assign

    # Response probability increases with SSD (around 50% overall)
    a <- -slope * ssd_mid
    p_resp <- plogis(a + slope * dat$SSD[stop_idx_s])
    responded <- as.logical(rbinom(n_stop_s, 1, p_resp))

    # Successful stops: set R and rt to NA
    succ_s_idx <- stop_idx_s[!responded]
    if (length(succ_s_idx) > 0) {
      dat$R[succ_s_idx]  <- NA
      dat$rt[succ_s_idx] <- NA
    }

    # Failed stops: RT slower for longer SSDs
    fail_s_idx <- stop_idx_s[responded]
    if (length(fail_s_idx) > 0) {
      ssd_vals <- dat$SSD[fail_s_idx]
      slowdown <- slowdown_factor * (ssd_vals - ssd_min)
      dat$rt[fail_s_idx] <- dat$rt[fail_s_idx] + slowdown
    }
  }

  dat
}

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
                           model = stop_signal(go, stop), subjects = 1, ...) {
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
