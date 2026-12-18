\name{make_trend}
\alias{make_trend}
\alias{make_kernel}
\alias{make_base}
\alias{get_trend_pnames}
\alias{trend_help}
\title{Define trends in cognitive-model parameters}
\description{EMC2 defines trend kernels and how they modify parameters. BYOM
constructs the designs and executes the compiled mapping for likelihoods and
combined prior or posterior draws.}
\usage{
make_kernel(cov_names, type, par_input = NULL, kernel_args = NULL,
  at = "trial", at_mode = "filter", reset = NULL)
make_base(target_parameter, type, kernel, kernel_output = 1L,
  coding = NULL, phase = "premap")
make_trend(..., shared = NULL)
get_trend_pnames(trend)
trend_help(kernel = NULL)
}
\arguments{
\item{cov_names}{Observation columns used by the kernel.}
\item{type}{For \code{make_kernel()}, a name from \code{trend_help()} or
a definition from \code{\link{register_kernel}}. For \code{make_base()},
choose \code{lin}, \code{centered}, \code{add}, or \code{identity}.}
\item{par_input}{Additional parameter inputs. Bare names refer to coefficients
at premap, linear parameters at pretransform, and natural parameters at
posttransform. Explicit \code{coefficient:} and \code{linear:} prefixes select
those channels.}
\item{kernel_args}{Set the grid resolution for \code{dbm} and \code{tpm}
with \code{list(grid_res = 100L)}.}
\item{at}{The default \code{"trial"} selects the first row of each trial.
Supply a factor column name to select each occurrence of its first level,
or \code{NULL} to select every row.}
\item{at_mode}{The default \code{"filter"} runs the kernel on selected rows
and repeats each result until the next selected row. For delta rules,
\code{"push"} processes all rows and applies pending updates at the next
boundary defined by \code{at}.}
\item{reset}{For a sequential kernel, the name of a fixed trial column
marking block starts with \code{TRUE} or 1 and other trials with
\code{FALSE} or 0. Each participant starts with a fresh state automatically.
By default, learning continues across all their trials.}
\item{target_parameter}{Coefficient or model parameter modified by the base.}
\item{kernel}{For \code{make_base()}, a kernel from \code{make_kernel()}.
For \code{trend_help()}, a built-in name or registered definition.}
\item{kernel_output}{Kernel output stream. \code{trend_help(kernel)$predictions}
lists the outputs available before the kernel receives the current input.
\code{trend_help(kernel)$update} lists the names of parameters used
only when updating the state.}
\item{coding}{One named function returning a numeric matrix with one row per
observation. Match the width of the selected output or supply one shared column.
Evaluated once before compression. Coding multiplies weighted bases.}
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

Use \code{get_trend_pnames(trend)} to see the parameter names available in
\code{\link{design}}. Omitted trend parameters receive an intercept.
A \code{delta2lr} kernel targeting \code{v} supplies \code{v.alphaPos} and
\code{v.alphaNeg}. The names come from the kernel and its target.

With \code{cbind(v.alphaPos, v.alphaNeg) ~ 1} the two rates are equal.
Adding \code{contrast(valence)} estimates their difference. With treatment
coding, the first rate is the reference and the difference is negative-feedback
minus positive-feedback on the linear scale. Add \code{+ condition} for
a common condition effect or use \code{* condition} for separate effects.
The kernels receive the transformed rates. See \code{\link[BYOM:design_matrices]{derive}}
for exact relationships between parameters.

Ordered kernels preserve complete participant histories and
are not compressed across trials. Their state is private to each worker and
reset for each candidate. Pointwise mappings reuse identical input rows.

For \code{beta_binomial_window}, the window length is the exponential of
the linear predictor rounded down to whole trials. By default it stays
constant within a participant. Use \code{v.window ~ condition} to let the
current condition set how far back the learner looks. A window of 10 uses
the previous 10 trials across conditions, regardless of accumulator count.
Missing feedback occupies a place in the window but adds no success or failure.

For example, if learning starts over in each block, mark the first trial
of each block in a column called \code{block_start} and use
\code{make_kernel("reward", "delta", reset = "block_start")}.
EMC2 resets the learner once before predicting the marked trial, using
that trial's parameter values. The learner then receives feedback as usual.
With a custom \code{at} in filter mode, each block must start on a selected row.

Combined linear and natural draws include the appropriate mapping operations on
the original observation rows. Population means and covariance summaries describe
baseline and trend parameters, without integrating over nonlinear trajectories.
Prediction uses generated responses and times when these are kernel inputs.
For circular diffusion models, each trial supplies one reaction time and
the simulated angles in \code{R}, \code{R2} and \code{R3} as applicable.
Use \code{register_feedback()} for custom C++ feedback.
Other covariate histories remain as supplied. By default, all accumulators
in a trial share one prediction and the learner receives feedback once.
For example, two GO accumulators and a STOP accumulator use the same
pre-response prediction. With response-dependent feedback, sequential
kernel boundaries must fall at the start of a trial.

With \code{functions = list(correct = ~ R == target)}, a \code{delta}
kernel can use \code{v.alpha ~ correct} to learn at different rates after
correct and incorrect responses. The predicted value (output 1) can affect
the current drift. The learning rate and prediction error (output 2)
update the prediction for the next trial. EMC2 treats ordinary data
columns as known before the response. See \code{\link{register_kernel}}
for examples of a custom learner and a row-wise trend.
}
\value{Kernel, base or trend specifications; parameter names; or kernel metadata.}
\seealso{\code{\link{trajectories}} for trial-by-trial states and prediction errors.}
\examples{
k <- make_kernel("trial_index", "exp_incr", at = NULL)
t <- make_trend(make_base("v", "lin", k, phase = "pretransform"))
get_trend_pnames(t)

learning <- make_trend(make_base("v", "lin", make_kernel("reward", "delta2lr"),
                                 phase = "pretransform"))
get_trend_pnames(learning)
trials <- data.frame(subjects = factor(1), condition = factor(rep(1:2, 4)),
                     R = factor(rep(c("left", "right"), 4)), rt = .6, reward = rep(0:1, 4))
des <- design(data = trials, model = DDM, trend = learning,
  formula = list(v ~ 1, a ~ 1, t0 ~ 1,
                 cbind(v.alphaPos, v.alphaNeg) ~ contrast(valence) * condition),
  report_p_vector = FALSE)
sampled_pars(des)
}
