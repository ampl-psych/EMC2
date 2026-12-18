.multinomial_model <- function(link = c("logit", "probit")) {
  link <- match.arg(link)

  list(
    type = "MULTINOMIAL",
    c_name = switch(link, logit = "MULTINOMIAL_LOGIT", probit = "MULTINOMIAL_PROBIT"),
    p_types = c("utility" = 0),
    transform = list(func = c(utility = "identity")),
    bound = list(minmax = cbind(utility = c(-Inf, Inf)))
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
  .multinomial_model("logit")
}

#' Multinomial Probit Response Model
#'
#' Unordered choice among response alternatives using latent Gaussian utility
#' noise. Assumes independent Gaussian shocks across alternatives,
#' which implies correlated pairwise differences in the implied comparison
#' space.
#'
#' Model parameters are:
#'    utility (unbounded).
#'
#' @return A model list with all the necessary functions to sample
#' @examples
#' dmnp <- design(
#'   Rlevels = c("left", "right"),
#'   factors = list(subjects = 1, S = c("left", "right")),
#'   formula = list(utility ~ 0 + S),
#'   matchfun = function(d) d$S == d$lR,
#'   model = multinomial_probit
#' )
#' @export
multinomial_probit <- function() {
  .multinomial_model("probit")
}
