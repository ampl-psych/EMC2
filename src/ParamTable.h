#pragma once
#include <Rcpp.h>
#include <unordered_map>

// Native likelihood kernels access BYOM-mapped parameter columns by name.
struct ParamTable {
  Rcpp::NumericMatrix base;
  std::unordered_map<std::string, int> name_to_base_idx;

  ParamTable() = default;
  ParamTable(Rcpp::NumericMatrix values, const Rcpp::CharacterVector& names)
    : base(values) {
    Rcpp::colnames(base) = names;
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
