#pragma once
#include "ParamTable.h"

struct BoundSpec {
  int col_idx, begin, end;
  double min_val, max_val;
  bool has_exception;
  double exception_val;
};

std::vector<BoundSpec> prepare_bounds(const ParamTable&, const Rcpp::List&);
bool check_bounds(const ParamTable&, const std::vector<BoundSpec>&, std::vector<int>&);
void trial_bounds(std::vector<int>&, int responses);
