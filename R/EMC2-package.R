#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom RcppParallel RcppParallelLibs
#' @importFrom graphics abline
#' @importFrom graphics arrows
#' @importFrom graphics axis
#' @importFrom graphics text
#' @importFrom graphics legend
#' @importFrom graphics lines
#' @importFrom graphics matplot
#' @importFrom graphics mtext
#' @importFrom graphics par
#' @importFrom graphics plot.default
#' @importFrom graphics points
#' @importFrom graphics polygon
#' @importFrom graphics segments
#' @importFrom graphics title
#' @importFrom grDevices adjustcolor
#' @importFrom methods is
#' @importFrom Rcpp evalCpp
#' @importFrom stats aggregate
#' @importFrom stats approxfun
#' @importFrom stats as.formula
#' @importFrom stats ave
#' @importFrom stats cor
#' @importFrom stats cov
#' @importFrom stats density
#' @importFrom stats density.default
#' @importFrom stats lm
#' @importFrom stats median
#' @importFrom stats pnorm
#' @importFrom stats predict
#' @importFrom AccumulatR simulate
#' @importFrom stats qnorm
#' @importFrom stats quantile
#' @importFrom stats reshape
#' @importFrom stats residuals
#' @importFrom stats rnorm
#' @importFrom stats runif
#' @importFrom stats sd
#' @importFrom stats setNames
#' @importFrom stats terms
#' @importFrom BYOM GaussianNoise hmm state_probabilities
#' @importFrom BYOM prior prior_template derive mixed coefficient huang_wand lkj
#' @importFrom BYOM covariance_model covariance_parameters half_t half_normal normal
#' @importFrom BYOM sample_prior draws coefficient_draws diagnostics hypothesis
#' @importFrom BYOM plot_chains plot_posterior assess compare bridge_sampling
#' @importFrom BYOM model_average recovery sbc
#' @useDynLib EMC2, .registration = TRUE
## usethis namespace: end
NULL

#' @export
BYOM::prior
#' @export
BYOM::prior_template
#' @export
BYOM::derive
#' @export
BYOM::mixed
#' @export
BYOM::coefficient
#' @export
BYOM::huang_wand
#' @export
BYOM::lkj
#' @export
BYOM::covariance_model
#' @export
BYOM::covariance_parameters
#' @export
BYOM::half_t
#' @export
BYOM::half_normal
#' @export
BYOM::normal
#' @export
BYOM::sample_prior
#' @export
BYOM::draws
#' @export
BYOM::coefficient_draws
#' @export
BYOM::diagnostics
#' @export
BYOM::hypothesis
#' @export
BYOM::plot_chains
#' @export
BYOM::plot_posterior
#' @export
BYOM::assess
#' @export
BYOM::compare
#' @export
BYOM::bridge_sampling
#' @export
BYOM::model_average
#' @export
BYOM::recovery
#' @export
BYOM::sbc

#' @export
BYOM::GaussianNoise
#' @export
BYOM::hmm
#' @export
BYOM::state_probabilities
