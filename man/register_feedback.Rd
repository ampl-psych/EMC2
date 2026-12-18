\name{register_feedback}
\alias{register_feedback}
\title{Register native feedback for sequential simulation}
\usage{register_feedback(inputs, outputs, file)}
\arguments{
\item{inputs}{Numeric, logical or factor columns available to the callback.}
\item{outputs}{Numeric trend-input columns written after each trial.}
\item{file}{C++ source exporting \code{feedback_pointer()}.}
}
\description{Defines feedback for \code{make_data()} and \code{predict()}.
EMC2 generates a trial, computes feedback, and updates the same native trend
kernels used for fitting. BYOM applies designs and links incrementally.}
\details{
Include \code{<EMC2/trend.hpp>}. The callback receives
\code{const byom::Mat\& history}, zero-based \code{int first}, \code{int count},
\code{const std::vector<int>\& responses}, \code{const std::vector<double>\& times},
and \code{Eigen::Ref<byom::Mat> output}.
History columns follow \code{inputs}; factors use their one-based level codes.
\code{first} and \code{count} identify the current trial's expanded accumulator
rows. Responses use the model's one-based response codes, with zero for missing;
times and response vectors contain one entry per observed rank.
For circular diffusion models, \code{responses} is empty and \code{times}
contains the reaction time followed by the response angles in radians.
Fill every element of the \code{count} by \code{length(outputs)} output buffer.
The callback must use native C++; it runs on the calling R thread.

Mark the factory with the ordinary Rcpp export attribute. For a callback named
reward, use \code{SEXP feedback_pointer() \{ return emc_feedback_pointer(reward); \}}.
Source is retained and compiled once per R session, before simulation processes
start. Each participant and replicate has separate state.

Input columns must exist in the supplied data. Include output columns in
\code{inputs} if the callback needs their previous values. Generated responses,
times and feedback replace the original values; future entries are missing.
Observation designs, reset flags, accumulator grouping and simulation metadata
are fixed before simulation. R covariate functions and trend coding run at setup,
not after each response.
}
\value{A feedback specification for the \code{feedback} argument.}
