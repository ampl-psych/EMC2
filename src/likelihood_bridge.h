#pragma once
#include <Rcpp.h>
#include <functional>
#include "transform_utils.h"

struct AccumulatRBridgePlan {
  struct Binding { int destination, source, length; };
  SEXP parameter_names, defaults, sources, bounds;
  std::vector<Binding> bindings;
  std::vector<BoundSpec> active_bounds;

  bool matches(const Rcpp::List& bridge, const ParamTable& table,
               const Rcpp::List& bound_definition) const;
};

const AccumulatRBridgePlan& accumulatr_bridge_plan(
    const Rcpp::List& bridge, const ParamTable& parameter_table,
    const Rcpp::List& bound_definition, const std::vector<BoundSpec>& bounds);
void fill_accumulatr_runtime_parameters(const ParamTable& parameter_table,
    const AccumulatRBridgePlan& plan, Rcpp::NumericMatrix& runtime);
void prepare_accumulatr_trial_ok(const std::vector<int>& row_ok,
    int rows_per_trial, Rcpp::LogicalVector& trial_ok);

double c_log_likelihood_DDM(Rcpp::NumericMatrix pars, Rcpp::DataFrame data,
    int n_trials, Rcpp::IntegerVector expand, double min_ll,
    std::vector<int> is_ok);
double c_log_likelihood_CDM(Rcpp::NumericMatrix, Rcpp::DataFrame, int,
    Rcpp::IntegerVector, double, const std::vector<int>&);
double c_log_likelihood_PSDM(Rcpp::NumericMatrix, Rcpp::DataFrame, int,
    Rcpp::IntegerVector, double, const std::vector<int>&);
double c_log_likelihood_PHSDM(Rcpp::NumericMatrix, Rcpp::DataFrame, int,
    Rcpp::IntegerVector, double, const std::vector<int>&);
double c_log_likelihood_ordered(Rcpp::NumericMatrix, Rcpp::DataFrame, int,
    Rcpp::IntegerVector, double, std::vector<int>, bool);
double c_log_likelihood_multinomial_logit(Rcpp::NumericMatrix, Rcpp::DataFrame, int,
    Rcpp::IntegerVector, double, std::vector<int>);
double c_log_likelihood_MRI(Rcpp::NumericMatrix, Rcpp::NumericVector,
    std::vector<int>, int, int, double);
double c_log_likelihood_MRI_white(Rcpp::NumericMatrix, Rcpp::NumericVector,
    std::vector<int>, int, int, double);
Rcpp::NumericVector extract_y(Rcpp::DataFrame);
void lr_all(std::vector<int>&, int);
using NativeRaceEvaluator = std::function<double(ParamTable&, std::vector<int>&)>;
NativeRaceEvaluator prepare_native_race(const std::string&, const Rcpp::DataFrame&,
    const ParamTable&, double);
Rcpp::List map_parameters_byom(const Rcpp::NumericMatrix&, const Rcpp::List&,
    int rows, int responses, bool all_parameters);
