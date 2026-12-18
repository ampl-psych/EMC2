#pragma once
#include <EMC2/trend.hpp>
#include <byom/mapping.hpp>

namespace emc2 {
KernelFactory builtin_kernel(const std::string& name);
}

using SharedKernels = std::map<std::string, byom::MappingPlan::SharedRows>;

struct TrendOutput {
    std::string kernel;
    int streams, width, stride;
};
void append_trends(byom::MappingPlan&, const Rcpp::List&, const Rcpp::DataFrame&,
                   std::vector<TrendOutput>*);
