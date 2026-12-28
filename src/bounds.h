#pragma once
#include <Rcpp.h>
#include <byom/core.hpp>

int parameter_index(const std::vector<std::string>& names, const std::string& name);

struct BoundSpec {
  int col_idx;
  double min_val, max_val;
  bool has_exception;
  double exception_val;
  std::vector<std::vector<int>> groups;

  bool allows(double x) const {
    return (x > min_val && x < max_val) || (has_exception && x == exception_val);
  }
};

std::vector<BoundSpec> prepare_bounds(const std::vector<std::string>&, const Rcpp::List&);
bool check_bounds(const byom::Mat&, const std::vector<BoundSpec>&, std::vector<int>&);
void trial_bounds(std::vector<int>&, int responses);
