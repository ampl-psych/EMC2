#pragma once
#include <EMC2/trend.hpp>

namespace emc2 {

struct Table {
  const double* data;
  int rows, stride;
  double operator()(int i, int j) const { return data[i + j*stride]; }
  Row operator[](int i) const { return {data+i, stride, i}; }
};

struct Model {
  using Trial = double (*)(Row p, Row x, Row y);
  using Sequence = void (*)(Table p, Table x, Table y, double* logp);
  using Simulator = void (*)(Row p, Row x, double* y, byom::RNG& rng);
  using Conditional = void (*)(Row p, Row x, Table history, double* y, byom::RNG& rng);
  Trial trial = nullptr;
  Sequence sequence = nullptr;
  Simulator simulate = nullptr;
  Conditional conditional = nullptr;
};

inline SEXP model_pointer(Model::Trial likelihood, Model::Simulator simulate = nullptr) {
  Rcpp::XPtr<Model> p(new Model{likelihood, nullptr, simulate}, true, Rf_install("emc_model"));
  p.attr("ordered") = false;
  return p;
}

inline SEXP model_pointer(Model::Sequence likelihood, Model::Conditional simulate = nullptr) {
  Rcpp::XPtr<Model> p(new Model{nullptr, likelihood, nullptr, simulate}, true, Rf_install("emc_model"));
  p.attr("ordered") = true;
  return p;
}

} // namespace emc2
