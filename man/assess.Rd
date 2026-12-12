\name{assess.emc}
\alias{assess.emc}
\alias{assess}
\alias{compare}
\alias{model_average}
\alias{bridge_sampling}
\alias{bridge_sampling.emc}
\title{Assess and compare cognitive models}
\description{Thin methods for BYOM predictive assessment, comparison, averaging and evidence.}
\usage{
\method{assess}{emc}(x, holdout = NULL, method = "loo", ...)
\method{bridge_sampling}{emc}(x, ...)
}
\arguments{
\item{x}{A fitted EMC2 model.}
\item{holdout}{Prediction units, or \code{"all"} for evidence. NULL selects the default.}
\item{method}{Assessment criterion, including \code{"evidence"}.}
\item{...}{Arguments to the corresponding BYOM method.}
}
\details{Use \code{holdout = "observation"} for additional trials or \code{holdout = ~ subjects} for new participants. Observation scoring retains original trial identities and compression multiplicities. Ordered response-dependent trends require complete-sequence holdouts or leave-future-out evaluation. See \code{BYOM::assess} for scoring and integration options. Model averages use the existing predictive simulation methods. Pass \code{regenerate = "subjects"} to \code{predict(average, ...)} to regenerate participants.

\code{method = "evidence"} reports minus twice the log model evidence from
the bridge sampler. BMA reuses these estimates from the comparison result.
Evidence evaluates the full prior specification and can favor different models
from LOO even when both calculations are correct. See the
\href{https://mc-stan.org/loo/articles/online-only/faq.html}{loo cross-validation FAQ}.}
\value{A BYOM assessment or bridge estimate.}
\seealso{\code{\link[BYOM]{assess}}, \code{\link[BYOM]{bridge_sampling}}}
