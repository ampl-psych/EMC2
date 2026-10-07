#pragma once
#include <Rcpp.h>
#include <unordered_map>
#include <vector>

// Column-major storage owned by C++; evaluating candidates never touches R objects.
class ParameterMatrix {
  int rows_ = 0, columns_ = 0;
  std::vector<double> values_;
public:
  ParameterMatrix() = default;
  ParameterMatrix(int rows, int columns)
    : rows_(rows), columns_(columns), values_(rows * columns) {}
  explicit ParameterMatrix(const Rcpp::NumericMatrix& values)
    : rows_(values.nrow()), columns_(values.ncol()), values_(values.begin(), values.end()) {}
  int nrow() const { return rows_; }
  int ncol() const { return columns_; }
  int size() const { return values_.size(); }
  double* begin() { return values_.data(); }
  const double* begin() const { return values_.data(); }
  double* end() { return values_.data() + values_.size(); }
  const double* end() const { return values_.data() + values_.size(); }
  double& operator()(int row, int column) { return values_[row + rows_ * column]; }
  const double& operator()(int row, int column) const { return values_[row + rows_ * column]; }
};

struct ParamTable {
  ParameterMatrix base;
  std::unordered_map<std::string, int> name_to_base_idx;

  ParamTable() = default;
  ParamTable(int rows, const Rcpp::CharacterVector& names)
    : base(rows, names.size()) {
    for (int column = 0; column < names.size(); ++column)
      name_to_base_idx.emplace(Rcpp::as<std::string>(names[column]), column);
  }

  int base_index_for(const std::string& name) const {
    auto found = name_to_base_idx.find(name);
    if (found == name_to_base_idx.end())
      Rcpp::stop("Unknown native parameter '%s'", name.c_str());
    return found->second;
  }
};
