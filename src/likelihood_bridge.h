#pragma once
#include <Rcpp.h>
#include <functional>
#include "bounds.h"
#include <byom/mapping.hpp>

struct AccumulatRBridgePlan {
  struct Binding { int destination, source, length; };
  struct Constant { int destination, length; double value; };
  int columns = 0;
  std::vector<Constant> constants;
  std::vector<Binding> bindings;
  std::vector<int> shifted;
};

AccumulatRBridgePlan prepare_accumulatr_bridge(
    const Rcpp::List& bridge, const byom::MappingPlan& plan,
    std::vector<BoundSpec>& bounds, bool bound_all_racers);
void fill_accumulatr_runtime_parameters(const byom::Mat& parameters,
    const AccumulatRBridgePlan& plan, byom::Mat& runtime);

using NativeEvaluator = std::function<void(const byom::Mat&, std::vector<int>&, bool, std::vector<double>&)>;
using DDMEvaluator = std::function<void(const byom::Mat&, const std::vector<int>&,
                                        std::vector<double>&, byom::Mat*)>;
DDMEvaluator prepare_ddm(const Rcpp::DataFrame&, const std::vector<BoundSpec>&);
NativeEvaluator prepare_native_likelihood(const std::string&, const Rcpp::DataFrame&,
                                          const std::vector<std::string>&);
