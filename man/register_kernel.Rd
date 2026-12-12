\name{register_kernel}
\alias{register_kernel}
\title{Register a native trend kernel}
\usage{register_kernel(kernel_parameters, file, transforms = NULL, sequential = TRUE)}
\arguments{
\item{kernel_parameters}{Kernel parameter names before target prefixes.}
\item{file}{C++ source exporting \code{kernel_pointer()}.}
\item{transforms}{Named identity, exp or pnorm links. Defaults to identity.}
\item{sequential}{Whether rows depend on other rows. Use \code{FALSE} only for
row-wise kernels, whose outputs depend solely on their corresponding input rows.}
}
\description{Registers C++ code for the custom kernel type. Source is retained
with the model and compiled once per R session, before native evaluation.}
\details{
Include \code{<EMC2/trend.hpp>}. The kernel accepts two \code{const byom::Mat\&}
arguments (trial-wise parameters and inputs) and an \code{Eigen::Ref<byom::Mat>}
output with one column. Fill the supplied output buffer. It must use native C++
only and must not call R or use shared mutable state, since candidates may run
concurrently. Mark the pointer factory with the ordinary Rcpp export attribute.
For a kernel named quadratic, its factory is
\code{SEXP kernel_pointer() \{ return emc_kernel_pointer(quadratic); \}}.
The supplied parameters already have their declared designs and links applied.
}
\value{A definition for \code{make_kernel(type = "custom", custom_kernel = ...)}.}
