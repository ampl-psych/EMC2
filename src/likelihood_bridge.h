#pragma once
#include <Rcpp.h>
#include <functional>
#include "bounds.h"

struct AccumulatRBridgePlan {
  struct Binding { int destination, source, length; };
  std::vector<Binding> bindings;
  std::vector<BoundSpec> active_bounds;
  std::vector<int> shifted;
};

AccumulatRBridgePlan prepare_accumulatr_bridge(
    const Rcpp::List& bridge, const ParamTable& parameter_table,
    const std::vector<BoundSpec>& bounds, bool bound_all_racers);
void fill_accumulatr_runtime_parameters(const ParamTable& parameter_table,
    const AccumulatRBridgePlan& plan, ParameterMatrix& runtime);
void prepare_accumulatr_trial_ok(const std::vector<int>& row_ok,
    int rows_per_trial, std::vector<int>& trial_ok);

using NativeEvaluator = std::function<void(ParamTable&, std::vector<int>&, bool, std::vector<double>&)>;
using DDMEvaluator = std::function<void(const ParameterMatrix&, const std::vector<int>&,
                                        std::vector<double>&, double*)>;
DDMEvaluator prepare_ddm(const Rcpp::DataFrame&, const std::vector<BoundSpec>&);
NativeEvaluator prepare_native_likelihood(const std::string&, const Rcpp::DataFrame&,
                                          const ParamTable&);
