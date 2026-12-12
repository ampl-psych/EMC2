#pragma once
#include <Rcpp.h>
#include <functional>
#include "bounds.h"

struct AccumulatRBridgePlan {
  struct Binding { int destination, source, length; };
  std::vector<Binding> bindings;
  std::vector<BoundSpec> active_bounds;
};

AccumulatRBridgePlan prepare_accumulatr_bridge(
    const Rcpp::List& bridge, const ParamTable& parameter_table,
    const std::vector<BoundSpec>& bounds, bool bound_all_racers);
void fill_accumulatr_runtime_parameters(const ParamTable& parameter_table,
    const AccumulatRBridgePlan& plan, ParameterMatrix& runtime);
void prepare_accumulatr_trial_ok(const std::vector<int>& row_ok,
    int rows_per_trial, std::vector<int>& trial_ok);

using NativeEvaluator = std::function<double(ParamTable&, std::vector<int>&, bool)>;
NativeEvaluator prepare_native_likelihood(const std::string&, const Rcpp::DataFrame&,
    const ParamTable&, double);

using NativePointwise = std::function<std::vector<double>(ParamTable&, std::vector<int>&, bool)>;
NativePointwise prepare_native_pointwise(const std::string&, const Rcpp::DataFrame&,
    const ParamTable&, double);
