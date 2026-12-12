#pragma once
#include <Rcpp.h>
#include <byom/core.hpp>
#include <functional>

struct TrialGenerator {
    std::vector<std::string> responses, components;
    int ranks = 1;
    std::function<int(const byom::Mat&, int, std::vector<int>&, std::vector<double>&)> draw;
};
TrialGenerator prepare_simulator(const Rcpp::List&, const Rcpp::DataFrame&,
                                 const std::vector<std::string>&, int);
