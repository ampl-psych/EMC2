.multinomial_softmax_probs <- function(trials, utility) {
  max_u <- ave(utility, trials, FUN = max)
  exp_u <- exp(utility - max_u)
  denom <- ave(exp_u, trials, FUN = sum)
  exp_u / denom
}

pMULTINOMIAL_LOGIT <- function(trials, pars) {
  .multinomial_softmax_probs(trials, pars[, "utility"])
}

rMULTINOMIAL_LOGIT <- function(lR, pars, p_types = "utility") {
  if (!all(p_types %in% colnames(pars))) {
    stop("pars must have columns ", paste(p_types, collapse = " "))
  }

  nr <- length(levels(lR))
  n <- nrow(pars) / nr
  trial_id <- rep(seq_len(n), each = nr)
  p <- pMULTINOMIAL_LOGIT(trial_id, pars)

  p_mat <- matrix(p, nrow = nr, ncol = n)
  u <- runif(n)
  cp_mat <- apply(p_mat, 2, cumsum)
  chosen <- colSums(cp_mat < rep(u, each = nr)) + 1L
  chosen <- pmin(chosen, nr)

  data.frame(R = factor(levels(lR)[chosen], levels = levels(lR)))
}

.multinomial_model <- function() {
  list(
    type = "MULTINOMIAL",
    c_name = "MULTINOMIAL_LOGIT",
    geometry = "multinomial",
    link = "logit",
    p_types = c("utility" = 0),
    transform = list(func = c(utility = "identity")),
    bound = list(minmax = cbind(utility = c(-Inf, Inf))),
    Ttransform = function(pars, dadm) {
      pars
    },
    rfun = function(data = NULL, pars) {
      rMULTINOMIAL_LOGIT(data$lR, pars)
    },
    pfun = function(trials, pars) {
      pMULTINOMIAL_LOGIT(trials, pars)
    }
  )
}

#' Multinomial Logit Response Model
#'
#' Unordered choice among response alternatives using a softmax over latent
#' utilities.
#'
#' Model parameters are:
#'    utility (unbounded).
#'
#' @return A model list with all the necessary functions to sample
#' @examples
#' dmnl <- design(
#'   Rlevels = c("left", "right"),
#'   factors = list(subjects = 1, S = c("left", "right")),
#'   formula = list(utility ~ 0 + S),
#'   matchfun = function(d) d$S == d$lR,
#'   model = multinomial_logit
#' )
#' @export
multinomial_logit <- function() {
  .multinomial_model()
}
