simulation_case <- function(model, formula, centre, levels = c("left", "right"), functions = NULL) {
  des <- design(model = model, factors = list(subjects = 1),
    Rlevels = levels, formula = formula, functions = functions, report_p_vector = FALSE)
  list(design = des, centre = centre, levels = levels)
}
cases <- list(
  LNR = simulation_case(LNR, list(m ~ 0 + lR, s ~ 1, t0 ~ 1),
    c(m_lRleft = -1, m_lRright = -.5, s = log(.4), t0 = log(.2))),
  LBA = simulation_case(LBA, list(v ~ 0 + lR, sv ~ 1, B ~ 1, A ~ 1, t0 ~ 1),
    c(v_lRleft = 3, v_lRright = 2, sv = 0, B = log(.5), A = log(.2), t0 = log(.2))),
  RDM = simulation_case(RDM, list(v ~ 0 + lR, s ~ 1, B ~ 1, A ~ 1, t0 ~ 1),
    c(v_lRleft = log(3), v_lRright = log(2), s = 0, B = log(.5), A = log(.2), t0 = log(.2))),
  WDM = simulation_case(DDM, list(v ~ 1, a ~ 1, Z ~ 1, t0 ~ 1),
    c(v = 1, a = log(1.5), Z = qnorm(.4), t0 = log(.2))),
  DDM = simulation_case(DDM, list(v ~ 1, a ~ 1, Z ~ 1, t0 ~ 1, sv ~ 1, SZ ~ 1, st0 ~ 1),
    c(v = 1, a = log(1.5), Z = qnorm(.4), t0 = log(.2), sv = log(.5), SZ = qnorm(.2), st0 = log(.05))),
  SSEXG = simulation_case(SSEXG,
    list(mu ~ 0 + lR, sigma ~ 1, tau ~ 1, muS ~ 1, sigmaS ~ 1, tauS ~ 1, gf ~ 1, tf ~ 1),
    c(mu_lRleft = log(.5), mu_lRright = log(.65), sigma = log(.05), tau = log(.15),
      muS = log(.2), sigmaS = log(.03), tauS = log(.05), gf = qnorm(.1), tf = qnorm(.1)),
    functions = list(SSD = function(d) rep(.25, nrow(d)))),
  SSRDEX = simulation_case(SSRDEX,
    list(v ~ 0 + lR, s ~ 1, B ~ 1, A ~ 1, t0 ~ 1, muS ~ 1, sigmaS ~ 1, tauS ~ 1, gf ~ 1, tf ~ 1),
    c(v_lRleft = log(3), v_lRright = log(2), s = 0, B = log(.5), A = log(.2), t0 = log(.2),
      muS = log(.2), sigmaS = log(.03), tauS = log(.05), gf = qnorm(.1), tf = qnorm(.1)),
    functions = list(SSD = function(d) rep(.25, nrow(d)))),
  ordered_probit = simulation_case(ordered_probit, list(location ~ 1, scale ~ 1, cut ~ 1),
    c(location = .3, scale = 0, cut_lRleft = -.5, cut_lRmiddle = log(1.5)),
    levels = c("left", "middle", "right")),
  ordered_logit = simulation_case(ordered_logit, list(location ~ 1, scale ~ 1, cut ~ 1),
    c(location = .3, scale = 0, cut_lRleft = -.5, cut_lRmiddle = log(1.5)),
    levels = c("left", "middle", "right")),
  multinomial_logit = simulation_case(multinomial_logit, list(utility ~ 0 + lR),
    c(utility_lRleft = .5, utility_lRmiddle = 0, utility_lRright = -.5),
    levels = c("left", "middle", "right")),
  multinomial_probit = simulation_case(multinomial_probit, list(utility ~ 0 + lR),
    c(utility_lRleft = .5, utility_lRmiddle = 0, utility_lRright = -.5),
    levels = c("left", "middle", "right"))
)

# Integrated probabilities for the parameters above, in response order at
# each successive RT cutoff. Stop-signal cases end with P(no response).
probabilities <- list(
  LNR = c(0.06373516, 0.00266499, 0.55466421, 0.09036929, 0.80758887, 0.18604143,
          0.81162037, 0.18837951, 0.81162044, 0.18837956),
  LBA = c(0.46838711, 0.11837830, 0.73692709, 0.24318775, 0.74837324, 0.25068047,
          0.74886763, 0.25106811, 0.74890153, 0.25109847),
  RDM = c(0.49317755, 0.31134333, 0.60143426, 0.37760400, 0.61442410, 0.38514879,
          0.61470037, 0.38529953, 0.61470043, 0.38529957),
  WDM = c(0.09270468, 0.10082057, 0.17005827, 0.33322625, 0.23314592, 0.59506589,
          0.26245689, 0.72590601, 0.26457980, 0.73542020),
  DDM = c(0.08719810, 0.07949601, 0.17577763, 0.31592018, 0.24860168, 0.57830186,
          0.28506293, 0.70237595, 0.28844423, 0.71167646),
  SSEXG = c(0.00227842, 0.00000002, 0.15155135, 0.00269306, 0.18745583, 0.02157215,
            0.18762981, 0.02174612, 0.18762981, 0.02174612, 0.79062406),
  SSRDEX = c(0.44371682, 0.28011969, 0.51415009, 0.32344469, 0.51553730, 0.32425181,
             0.51556216, 0.32426538, 0.51556217, 0.32426538, 0.16017245),
  ordered_probit = c(0.21185540, 0.54618095, 0.24196365),
  ordered_logit = c(0.31002552, 0.35816225, 0.33181223),
  multinomial_logit = c(0.50648039, 0.30719589, 0.18632372),
  multinomial_probit = c(0.54874372, 0.30092570, 0.15033058)
)

# Six worst-case binomial standard errors; no dependence on exact RNG draws.
n <- if (nzchar(Sys.getenv("CI")) || !identical(Sys.getenv("NOT_CRAN"), "true")) 10000L else 25000L
for (name in names(cases)) {
  test_that(paste(name, "simulator agrees with response and RT probabilities"), {
    withr::local_seed(123, .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion")
    case <- cases[[name]]
    cuts <- if (EMC2:::is_choice_only_model_type(case$design$model)) Inf else c(.4, .6, 1, 2, Inf)
    grid <- expand.grid(response = case$levels, cutoff = cuts, stringsAsFactors = FALSE)
    if (name %in% c("SSEXG", "SSRDEX")) {
      grid <- rbind(grid, data.frame(response = "none", cutoff = Inf))
    }
    dat <- make_data(case$centre, case$design, n_trials = n, functions = case$design$Ffunctions)
    observed <- mapply(function(r, t) {
      if (r == "none") return(mean(is.na(dat$rt)))
      if (!"rt" %in% names(dat)) return(mean(dat$R == r))
      mean(!is.na(dat$rt) & dat$R == r & dat$rt <= t)
    }, grid$response, grid$cutoff)
    expect_lt(max(abs(observed - probabilities[[name]])), 3 / sqrt(n))
  })
}

# Cartesian coordinates of a direction given its successive spherical angles.
spherical_coordinates <- function(angles) {
  out <- matrix(0, nrow(angles), ncol(angles) + 1)
  radius <- rep(1, nrow(angles))
  for (j in seq_len(ncol(angles))) {
    out[, j] <- radius * cos(angles[, j])
    radius <- radius * sin(angles[, j])
  }
  out[, ncol(out)] <- radius
  out
}

# Integrated first-passage probabilities and mean resultant lengths for
# dimensions 2, 3 and 4, with v = 2, a = .4, s = 1 and sv = .4.
rt_probabilities <- rbind(
  c(0.01479193, 0.27293223, 0.66543905, 0.93326630, 1),
  c(0.03708180, 0.45650007, 0.85137338, 0.98940124, 1),
  c(0.07519169, 0.63030420, 0.94517183, 0.99883368, 1)
)
mean_length <- c(0.36735791, 0.25403745, 0.19373070)

for (name in names(circular_parameters)) {
  test_that(paste(name, "simulator agrees with direction and RT probabilities"), {
    withr::local_seed(123, .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion")
    centre <- circular_parameters[[name]]
    # Shorter diffusion times and a doubled time step keep these checks inexpensive.
    centre[c("v", "a", "sv")] <- log(c(2, .4, .4))
    des <- circular_design(name)
    model <- des$model()
    simulate <- get(paste0("r", name), asNamespace("EMC2"))
    model$rfun <- function(data = NULL, pars) simulate(pars, attr(pars, "ok"), dt = 2e-5)
    des$model <- function() model
    dat <- make_data(centre, des, n_trials = n)
    dimension <- c(CDM = 2, SDM = 3, HSDM = 4, PSDM = 3, PHSDM = 4)[[name]]
    projected <- name %in% c("PSDM", "PHSDM")
    angle_names <- grep("^theta", names(centre), value = TRUE)
    angles <- pi * pnorm(centre[angle_names])
    if (!projected) angles[length(angles)] <- 2 * angles[length(angles)] - pi
    direction <- spherical_coordinates(matrix(angles, nrow = 1))
    coords <- spherical_coordinates(as.matrix(dat[, grep("^R[23]?$", names(dat)), drop = FALSE]))
    if (projected) {
      coords <- coords[, -ncol(coords), drop = FALSE]
      direction <- direction[, -ncol(direction), drop = FALSE]
    }

    time_scale <- exp(2 * (centre[["a"]] - centre[["s"]]))
    cuts <- c(.1, .25, .5, 1, Inf)
    expected <- rt_probabilities[dimension - 1L, ]
    observed <- vapply(cuts, function(t) mean(dat$rt <= exp(centre[["t0"]]) + t * time_scale), numeric(1))
    expect_lt(max(abs(observed - expected)), 3 / sqrt(n))
    strength <- mean_length[dimension - 1L]
    # Direction coordinates lie in [-1, 1], twice the probability range.
    expect_lt(max(abs(colMeans(coords) - strength * direction)), 6 / sqrt(n))
  })
}
