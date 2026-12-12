#pragma once
#include <Rcpp.h>
#include <byom/mapping.hpp>

void append_trends(byom::MappingPlan&, const Rcpp::List&, const Rcpp::DataFrame&);
