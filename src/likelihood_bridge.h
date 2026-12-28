#pragma once
#include <Rcpp.h>
#include <functional>
#include "bounds.h"
#include <byom/mapping.hpp>

struct AccumulatRBridgePlan {
  struct Binding { int destination, source, length; };
  std::vector<Binding> bindings;
  std::vector<int> shifted;
};

AccumulatRBridgePlan prepare_accumulatr_bridge(
    const Rcpp::List& bridge, const byom::MappingPlan& plan,
    std::vector<BoundSpec>& bounds, bool bound_all_racers);
void fill_accumulatr_runtime_parameters(const byom::Mat& parameters,
    const AccumulatRBridgePlan& plan, byom::Mat& runtime);

using NativeEvaluator = std::function<void(const byom::Mat&, std::vector<int>&, bool, std::vector<double>&)>;
NativeEvaluator prepare_ddm(const Rcpp::DataFrame&, const std::vector<BoundSpec>&);
NativeEvaluator prepare_native_likelihood(const std::string&, const Rcpp::DataFrame&,
                                          const std::vector<std::string>&, const std::vector<BoundSpec>&);
