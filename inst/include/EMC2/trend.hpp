#pragma once
#include <Rcpp.h>
#include <byom/core.hpp>

// Fill one output column. Parameter and input matrices have one row per selected
// trial. The callback must use native C++ only; it may run on worker threads.
using emc_trend_kernel = void (*)(const byom::Mat&, const byom::Mat&, Eigen::Ref<byom::Mat>);
inline SEXP emc_kernel_pointer(emc_trend_kernel function) {
  return Rcpp::XPtr<emc_trend_kernel>(new emc_trend_kernel(function), true,
                                     Rf_install("emc_native_trend"));
}

// History has the declared numeric input columns; first/count identify this
// trial's rows. Fill count rows of feedback after seeing the simulated outcome.
using emc_feedback = void (*)(const byom::Mat&, int first, int count,
    const std::vector<int>& responses, const std::vector<double>& times, Eigen::Ref<byom::Mat>);
inline SEXP emc_feedback_pointer(emc_feedback function) {
  return Rcpp::XPtr<emc_feedback>(new emc_feedback(function), true, Rf_install("emc_native_feedback"));
}
