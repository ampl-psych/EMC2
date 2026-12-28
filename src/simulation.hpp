#pragma once
#include <Rcpp.h>
#include <byom/core.hpp>
#include <functional>

struct TrialGenerator {
    std::vector<std::string> responses, components;
    std::vector<std::string> continuous{"rt"};
    int ranks = 1;
    std::vector<int> delayed;
    std::shared_ptr<std::vector<double>> onsets;
    std::shared_ptr<byom::Mat> history;
    std::function<int(const byom::Mat&, int, std::vector<int>&, std::vector<double>&)> draw;
};
void prepare_ddm_simulator(TrialGenerator&);
TrialGenerator circular_simulator(const Rcpp::CharacterVector& angles, bool projected,
                                   const std::function<int(const std::string&)>& column);
TrialGenerator prepare_simulator(const Rcpp::List&, const Rcpp::DataFrame&,
                                 const std::vector<std::string>&, int);
