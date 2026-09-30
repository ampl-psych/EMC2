#include "bounds.h"

std::vector<BoundSpec> prepare_bounds(const ParamTable& table, const Rcpp::List& definition) {
  Rcpp::NumericMatrix limits = definition["minmax"];
  Rcpp::CharacterVector names = Rcpp::colnames(limits);
  if (limits.nrow() != 2 || names.size() != limits.ncol())
    Rcpp::stop("Parameter bounds need two rows and named columns");
  std::unordered_map<std::string, double> exceptions;
  if (definition.containsElementNamed("exception") && !Rf_isNull(definition["exception"])) {
    Rcpp::NumericVector values = definition["exception"];
    Rcpp::CharacterVector labels = values.names();
    if (labels.size() != values.size()) Rcpp::stop("Bound exceptions must be named");
    for (int i = 0; i < values.size(); ++i)
      exceptions.emplace(Rcpp::as<std::string>(labels[i]), values[i]);
  }
  std::vector<BoundSpec> result;
  for (int column = 0; column < limits.ncol(); ++column) {
    std::string name = Rcpp::as<std::string>(names[column]);
    auto exception = exceptions.find(name);
    result.push_back({table.base_index_for(name), 0, table.base.nrow(),
      limits(0, column), limits(1, column), exception != exceptions.end(),
      exception == exceptions.end() ? NA_REAL : exception->second});
  }
  return result;
}

bool check_bounds(const ParamTable& table, const std::vector<BoundSpec>& bounds,
                  std::vector<int>& valid) {
  std::fill(valid.begin(), valid.end(), 1);
  int all_valid = 1;
  for (const auto& bound : bounds) {
    const double* column = table.base.begin() + table.base.nrow() * bound.col_idx;
#pragma omp simd reduction(&:all_valid)
    for (int row = bound.begin; row < bound.end; ++row) {
      const double value = column[row];
      valid[row] &= (value > bound.min_val && value < bound.max_val) ||
        (bound.has_exception && value == bound.exception_val);
      all_valid &= valid[row];
    }
  }
  return all_valid != 0;
}

void trial_bounds(std::vector<int>& valid, int responses) {
  for (int first = 0; first < static_cast<int>(valid.size()); first += responses) {
    int trial_valid = 1;
    for (int row = first; row < first + responses; ++row) trial_valid &= valid[row];
    std::fill(valid.begin() + first, valid.begin() + first + responses, trial_valid);
  }
}
