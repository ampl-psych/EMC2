#include "bounds.h"
#include <unordered_map>

int parameter_index(const std::vector<std::string>& names, const std::string& name) {
  auto it = std::find(names.begin(), names.end(), name);
  if (it == names.end()) Rcpp::stop("Unknown native parameter '%s'", name);
  return it - names.begin();
}

std::vector<BoundSpec> prepare_bounds(const std::vector<std::string>& parameters, const Rcpp::List& definition) {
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
    result.push_back({parameter_index(parameters, name),
      limits(0, column), limits(1, column), exception != exceptions.end(),
      exception == exceptions.end() ? NA_REAL : exception->second});
  }
  return result;
}

bool check_bounds(const byom::Mat& parameters, const std::vector<BoundSpec>& bounds,
                  std::vector<int>& valid) {
  std::fill(valid.begin(), valid.end(), 1);
  int all_valid = 1;
  for (const auto& bound : bounds) {
    const double* column = parameters.col(bound.col_idx).data();
    auto allowed = [&](double x) {
      return (x > bound.min_val && x < bound.max_val) ||
             (bound.has_exception && x == bound.exception_val);
    };
    if (bound.groups.size() == valid.size()) {
      for (int row = 0; row < int(valid.size()); ++row) {
        const int ok = allowed(column[row]);
        valid[row] &= ok;
        all_valid &= ok;
      }
    } else for (const auto& group : bound.groups) {
      if (!allowed(column[group.front()])) {
        for (int row : group) valid[row] = 0;
        all_valid = 0;
      }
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
