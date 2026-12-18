\name{register_kernel}
\alias{register_kernel}
\title{Write a trend kernel in C++}
\description{
Register a C++ class and pass the result to \code{\link{make_kernel}} in
place of a built-in kernel name. EMC2 handles the trial loop for fitting,
prediction, recovery and simulation-based calibration.
}
\usage{
register_kernel(file, parameters = character(), transforms = NULL,
  predictions = NULL, update = character(), joint = FALSE)
}
\arguments{
\item{file}{C++ source file exporting \code{kernel_pointer()} as shown below.}
\item{parameters}{Parameter names in the order used by the C++ code.
For a kernel applied to \code{v}, the name \code{alpha} becomes \code{v.alpha}.}
\item{transforms}{Named links for the parameters. Choose \code{"identity"}
(the default), \code{"exp"} or \code{"pnorm"}.}
\item{predictions}{Output numbers written by \code{predict()} before feedback.
The default is output 1 for a sequential kernel and none for a row-wise kernel.}
\item{update}{Names of parameters used only in \code{update()}. Their designs
can depend on feedback from the current trial.}
\item{joint}{By default, each input has its own kernel instance.
Use \code{TRUE} to pass all inputs to one instance, in the order given by
\code{cov_names} followed by \code{par_input}.}
}
\value{A kernel definition for \code{make_kernel()} or \code{trend_help()}.}
\details{
The C++ base class determines whether a kernel keeps state across trials.
In both classes, \code{p[0]} is the first parameter after its design and
link have been applied, and \code{x[0]} is the first input.
Write the result to \code{value()}. With several outputs, use
\code{value(1)}, \code{value(2)}, etc. These numbers match
\code{kernel_output} in \code{\link{make_base}}. Use \code{\link{trajectories}}
to inspect them. Write predictions in \code{predict()} and leave those
outputs unchanged in \code{update()}.

EMC2 compiles the source at registration and retains it in the model for use
in later sessions. Each worker has private kernel instances. Keep state in
the instance, use native C++ only and read the supplied rows only during
the call.
}
\section{Sequential example}{
Save the following as \file{learner.cpp}. The learner predicts a reward
before the response and updates its expectation after feedback.
EMC2 calls \code{reset()} before the first prediction for each participant
and set of parameters, and again at each marked block start.
Missing feedback leaves this learner's expectation unchanged.
\preformatted{
#include <EMC2/trend.hpp>

struct Learner : emc2::SequentialKernel {
  double q;
  Learner() : SequentialKernel(2) {}

  void reset(Row p) override { q = p[0]; }
  void predict(Row) override { value(1) = q; }

  void update(Row p, Row x) override {
    if (std::isnan(x[0])) return;
    value(2) = x[0] - q;
    q += p[1] * value(2);
  }
};

// [[Rcpp::export]]
SEXP kernel_pointer() { return emc2::kernel_pointer<Learner>(); }
}
Register the learner and use its first output to modify drift.
\preformatted{
learner <- register_kernel("learner.cpp", c("q0", "alpha"),
  transforms = c(alpha = "pnorm"), update = "alpha")
k <- make_kernel("correct", learner)
learning <- make_trend(make_base("v", "lin", k, phase = "pretransform"))
}
With \code{functions = list(correct = ~ R == target)} in \code{\link{design}},
\code{v.alpha ~ correct} gives separate learning rates after correct and
incorrect responses. Output 1 is the expectation used on this trial.
Output 2 is the prediction error. It depends on the response and can only
be used for the current response model when its input is known in advance.

By default, EMC2 calls \code{predict()} once per trial, shares the prediction
across accumulators and calls \code{update()} once with the recorded or
simulated feedback. Keep prediction outputs unchanged in \code{update()}.

To restart learning between blocks, use
\code{make_kernel("correct", learner, reset = "block_start")}.
Mark the first trial of each block with \code{TRUE} in \code{block_start}.
Initialise all state in \code{reset(Row p)} using the parameters of that
trial. The example sets the expectation to the current \code{v.q0}.
}
\section{Row-wise example}{
A row-wise kernel uses only the current parameters and inputs. Save this
example as \file{quadratic.cpp}.
\preformatted{
#include <EMC2/trend.hpp>

struct Quadratic : emc2::RowwiseKernel {
  void evaluate(Row p, Row x) override {
    value() = p[0] * x[0] + p[1] * (x[0] * x[0]);
  }
};

// [[Rcpp::export]]
SEXP kernel_pointer() { return emc2::kernel_pointer<Quadratic>(); }
}
\preformatted{
quadratic <- register_kernel("quadratic.cpp", c("d1", "d2"))
k <- make_kernel("time", quadratic)
}
}
\section{Multiple inputs}{
With \code{joint = TRUE}, access the second input as \code{x[1]}.
Each output has one column by default. For one column per input, override
\code{int width(int inputs) const} to return \code{inputs} and write
\code{value(stream, column)} with columns starting at zero.
Use \code{void setup(const emc2::KernelArgs& args, int rows, int inputs)}
to allocate scratch space once per instance. In a learner, \code{p.index}
is the zero-based row index, including accumulator rows. The default setup supports
\code{at_mode = "filter"}. A kernel offering \code{"push"} must handle
the boundary flags in \code{args.boundary} itself.
}
