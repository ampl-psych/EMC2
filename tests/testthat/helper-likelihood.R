# Fixed coefficient draws on the sampled (unmapped) scale.
likelihood_parameters <- function(centre, n = 16, sd = .25) {
  withr::local_seed(123, .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion")
  draws <- matrix(rnorm(n * length(centre), sd = sd), ncol = length(centre))
  colnames(draws) <- names(centre)
  rbind(unname(centre), sweep(draws, 2, centre, "+"))
}

# Use the same factor inputs and compressed columns as BYOM assessment.
model_likelihood <- function(emc, parameters, trialwise = FALSE) {
  if (is.null(dim(parameters))) parameters <- rbind(parameters)
  p <- as.matrix(parameters[, emc$graph$response_names, drop = FALSE])
  x <- sample_prior(emc, 2)
  x$likelihoods <- emc$likelihoods
  obs <- BYOM:::.assessment_observations(x)
  groups <- if (trialwise) as.list(seq_len(nrow(obs))) else split(seq_len(nrow(obs)), obs$.factor)
  plans <- lapply(groups, function(rows) BYOM:::.assessment_plan(x, obs, rows, integrate = FALSE))
  width <- ncol(BYOM:::.assessment_draws(x))
  packed <- cbind(p, matrix(0, nrow(p), width - ncol(p)))
  ll <- BYOM:::.assessment_call(x, packed, plans, packed[rep(1L, 2), , drop = FALSE], 2L, 1L, 1L)$log_likelihood
  if (trialwise) return(t(ll))
  colnames(ll) <- levels(get_data(emc)$subjects)
  ll
}

circular_parameters <- list(
  CDM = c(v = log(1.1), theta = qnorm(.55), a = 0, t0 = log(.2), s = 0, sv = log(.1)),
  SDM = c(v = log(1.1), theta1 = qnorm(.35), theta2 = qnorm(.6), a = 0, t0 = log(.2), s = 0, sv = log(.1)),
  HSDM = c(v = 0, theta1 = qnorm(.32), theta2 = qnorm(.57), theta3 = qnorm(.66), a = 0, t0 = log(.2), s = 0, sv = log(.1)),
  PSDM = c(v = 0, theta = qnorm(.38), a = 0, t0 = log(.2), s = 0, sv = log(.1)),
  PHSDM = c(v = 0, theta1 = qnorm(.33), theta2 = qnorm(.58), a = 0, t0 = log(.2), s = 0, sv = log(.1))
)

circular_design <- function(name) {
  design(model = get(name, asNamespace("EMC2")), factors = list(subjects = 1),
    Rlevels = "resp", report_p_vector = FALSE,
    formula = lapply(names(circular_parameters[[name]]), function(p) reformulate("1", p)))
}

# For X = N + E, P(X > x) = P(N > x) + tau * f_X(x).
exg_reference <- function(x, mu, sigma, tau, lower = -Inf, density = FALSE) {
  z <- (c(lower, pmax(lower, x)) - mu) / sigma
  ratio <- sigma / tau
  mass <- exp(ratio * (ratio / 2 - z) + pnorm(z - ratio, log.p = TRUE))
  mass[z == -Inf] <- 0
  survival <- pnorm(-z) + mass
  if (density) return((x > lower) * mass[-1] / (tau * survival[1]))
  survival[-1] / survival[1]
}
