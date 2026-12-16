#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom abind abind
#' @importFrom Brobdingnag as.brob
#' @importFrom coda acfplot
#' @importFrom coda cumuplot
#' @importFrom coda effectiveSize
#' @importFrom coda gelman.diag
#' @importFrom coda gelman.plot
#' @importFrom coda traceplot
#' @importFrom colorspace diverging_hcl
#' @importFrom corrplot colorlegend
#' @importFrom corrplot corrplot
#' @importFrom graphics abline
#' @importFrom graphics arrows
#' @importFrom graphics axis
#' @importFrom graphics hist pairs rect text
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
#' @importFrom magic adiag
#' @importFrom MASS ginv
#' @importFrom Matrix nearPD
#' @importFrom methods is
#' @importFrom mvtnorm dmvnorm
#' @importFrom parallel mclapply
#' @importFrom psych fa.diagram
#' @importFrom Rcpp sourceCpp
#' @importFrom stats acf
#' @importFrom stats aggregate
#' @importFrom stats approxfun
#' @importFrom stats as.formula
#' @importFrom stats ave
#' @importFrom stats cor
#' @importFrom stats cov
#' @importFrom stats cov2cor
#' @importFrom stats dbinom
#' @importFrom stats density
#' @importFrom stats density.default
#' @importFrom stats dgamma
#' @importFrom stats dnorm
#' @importFrom stats ecdf
#' @importFrom stats lm
#' @importFrom stats median
#' @importFrom stats model.frame
#' @importFrom stats model.matrix
#' @importFrom stats na.pass
#' @importFrom stats pnorm
#' @importFrom stats predict
#' @importFrom stats qbinom
#' @importFrom stats qnorm
#' @importFrom stats quantile
#' @importFrom stats rbinom
#' @importFrom stats rchisq
#' @importFrom stats reformulate
#' @importFrom stats reshape
#' @importFrom stats residuals
#' @importFrom stats rexp
#' @importFrom stats rgamma
#' @importFrom stats rnorm
#' @importFrom stats runif
#' @importFrom stats sd
#' @importFrom stats setNames
#' @importFrom stats smooth.spline
#' @importFrom stats terms
#' @importFrom stats uniroot
#' @importFrom stats var
#' @importFrom stats varimax
#' @importFrom utils combn
#' @importFrom utils head
#' @importFrom utils tail
#' @importFrom WienR rWDM
#' @useDynLib EMC2, .registration = TRUE
## usethis namespace: end
NULL

# Rcpp::depends(EMC2) looks in include/, but load_all() uses the source tree.
inlineCxxPlugin <- function() {
  include <- file.path(find.package("EMC2"), "inst", "include")
  if (dir.exists(include))
    list(env = list(PKG_CPPFLAGS = paste0("-I", shQuote(include))))
}
