#pragma once
#include <Rcpp.h>
#include <byom/core.hpp>
#include <functional>

struct TrialGenerator {
    std::vector<std::string> responses, components;
    std::vector<std::string> continuous{"rt"};
    int ranks = 1;
    std::vector<int> delayed;
    std::vector<double> onsets;
    byom::Mat history;
    double residual = 0;
    std::function<std::shared_ptr<void>()> workspace;
    std::shared_ptr<void> scratch;
    std::function<void(TrialGenerator&, const byom::Mat&, double)> restore;
    std::function<int(TrialGenerator&, const byom::Mat&, int, std::vector<int>&,
                      std::vector<double>&, byom::RNG&)> draw;
};
void prepare_ddm_simulator(TrialGenerator&);
TrialGenerator circular_simulator(const Rcpp::CharacterVector& angles, bool projected,
                                   const std::function<int(const std::string&)>& column);
TrialGenerator prepare_simulator(const Rcpp::List&, const Rcpp::DataFrame&,
                                 const std::vector<std::string>&, int, std::shared_ptr<void>&);
