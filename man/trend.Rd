\name{make_trend}
\alias{make_trend}
\alias{make_kernel}
\alias{make_base}
\alias{get_trend_pnames}
\alias{trend_help}
\title{Define trends in cognitive-model parameters}
\description{EMC2 defines trend kernels and how they modify parameters. BYOM
constructs the designs and executes the compiled mapping for likelihoods and
individual prior or posterior draws.}
\usage{
make_kernel(cov_names, type, par_input = NULL, kernel_args = NULL,
  custom_kernel = NULL, at = "lR", at_mode = "filter")
make_base(target_parameter, type, kernel, kernel_output = 1L,
  coding = NULL, phase = "premap")
make_trend(..., shared = NULL)
get_trend_pnames(trend)
trend_help(kernel = NULL)
}
\arguments{
\item{cov_names}{Observation columns used by the kernel.}
\item{type}{Kernel name returned by \code{trend_help()}, or base type
\code{lin}, \code{centered}, \code{add}, or \code{identity}.}
\item{par_input}{Additional parameter inputs. Bare names refer to coefficients
at premap, linear parameters at pretransform, and natural parameters at
posttransform. Explicit \code{coefficient:} and \code{linear:} prefixes select
those channels.}
\item{kernel_args}{Kernel settings. \code{q_reset_column} resets delta rules;
\code{belief_reset_column} resets belief kernels. Columns contain integer or
logical flags. \code{grid_res} controls belief-model grid resolution.}
\item{custom_kernel}{Native definition from \code{register_kernel()}.}
\item{at}{Optional factor whose first level selects kernel input rows.
The default \code{lR} selects the first accumulator; it is ignored for
models without accumulator rows. \code{NULL} uses all rows.}
\item{at_mode}{\code{filter} computes on selected rows and expands back.
\code{push} processes all rows but commits pending delta updates at the next
first-level boundary.}
\item{target_parameter}{Coefficient or model parameter modified by the base.}
\item{kernel}{A kernel from \code{make_kernel()}, or its name for \code{trend_help}.}
\item{kernel_output}{Kernel output stream. Delta rules provide predicted values
and prediction errors. \code{trend_help(kernel)} lists the number of streams.}
\item{coding}{One named function returning a numeric matrix with one row per
observation and one column per kernel input, or a shared column. Evaluated once
before compression. Coding multiplies weighted bases.}
\item{phase}{\code{premap} modifies coefficients before design application;
\code{pretransform} modifies designed parameters before links;
\code{posttransform} modifies natural parameters.}
\item{...}{Bases from \code{make_base()}.}
\item{shared}{Named lists of parameter names to replace with a shared name.
Shared parameters must have the same transform.}
\item{trend}{A specification returned by \code{make_trend()}.}
}
\details{
For kernel output k, the bases apply parameter + w*k (lin), parameter +
w*(k - 0.5) (centered), parameter + k (add), or k (identity).
A reused kernel object is evaluated once per candidate. Bases retain their
order within each phase. Kernel parameters are designed and transformed before
the kernel consumes them, including kernels applied at premap.

Trend parameters accept ordinary formulas in \code{design()}; omitted formulas
are intercept-only. Ordered kernels preserve complete participant histories and
are not compressed across trials. Their state is private to each worker and
reset for each candidate. Pointwise mappings reuse identical input rows.

Individual linear/natural draws include the appropriate mapping operations on
the original observation rows. Population means and covariance summaries describe
baseline and trend parameters, without integrating over nonlinear trajectories.
Prediction uses generated responses and times when these are kernel inputs.
Use \code{register_feedback()} for derived feedback such as rewards.
Other covariate histories remain as supplied. Sequential race simulation uses
\code{at = "lR"} in filter or push mode to separate prediction from feedback.
Outputs requiring the current outcome, such as prediction error or surprise,
cannot determine that same outcome's parameters. Custom ordered kernels with
only a full-history callback are available for fitting and observed-history
mapping; they do not provide incremental simulation.
}
\value{Kernel, base or trend specifications; parameter names; or kernel metadata.}
\examples{
k <- make_kernel("trial_index", "exp_incr", at = NULL)
t <- make_trend(make_base("v", "lin", k, phase = "pretransform"))
get_trend_pnames(t)
# Supply trend = t to design(); v.d_ei may have its own condition formula.
}
