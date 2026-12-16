for (name in names(circular_parameters)) {
  test_that(paste(name, "fixed-input likelihood agrees with the R density"), {
    dat <- data.frame(subjects = factor(1), rt = c(.25, .4, .8, 1.6),
                      R = c(.2, .8, 1.6, 2.8))
    if (name == "CDM") dat$R <- dat$R - pi
    if (name %in% c("SDM", "HSDM", "PHSDM")) dat$R2 <- c(.3, .9, 1.7, 2.8)
    if (name == "SDM") dat$R2 <- dat$R2 - pi
    if (name == "HSDM") dat$R3 <- c(-2, -.3, .6, 2.4)

    emc <- make_emc(dat, circular_design(name), type = "single",
                    compress = FALSE, n_chains = 1, verbose = FALSE)
    parameters <- likelihood_parameters(circular_parameters[[name]])
    parameters[1:8, "sv"] <- -Inf
    parameters <- rbind(parameters, invalid = circular_parameters[[name]])
    parameters[nrow(parameters), "t0"] <- log(10)

    dadm <- emc[[1]]$data[[1]]
    model <- emc[[1]]$model()
    observations <- dadm[intersect(c("rt", "R", "R2", "R3"), names(dadm))]
    expected <- apply(parameters, 1, function(p) {
      pars <- get_pars_matrix_oo(p, dadm, model)
      density <- do.call(model$dfun, c(observations, list(pars = pars)))
      density[!attr(pars, "ok") | dadm$rt <= pars[, "t0"]] <- 0
      sum(log(pmax(density, 1e-10)))
    })
    actual <- model_likelihood(emc, parameters)
    expect_lt(max(abs(as.numeric(actual) - expected)), 1e-7)
  })
}
