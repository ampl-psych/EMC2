#pragma once
#include <EMC2/model.hpp>
#include "likelihood_bridge.h"
#include "simulation.hpp"

namespace emc2 {

inline Model native_model(Rcpp::List spec) {
    SEXP p = spec["pointer"];
    if (TYPEOF(p) != EXTPTRSXP || R_ExternalPtrTag(p) != Rf_install("emc_model") || !R_ExternalPtrAddr(p))
        Rcpp::stop("Invalid custom model pointer");
    return *static_cast<Model*>(R_ExternalPtrAddr(p));
}

// Immutable columns are shared across likelihood workers.
inline auto columns(const Rcpp::DataFrame& data, Rcpp::CharacterVector names) {
    const int n = data.nrows();
    auto values = std::make_shared<std::vector<double>>(n * std::max<int>(1, names.size()));
    int j = 0;
    for (const auto& name : Rcpp::as<std::vector<std::string>>(names)) {
        if (!data.containsElementNamed(name.c_str())) Rcpp::stop("Missing model column '%s'", name);
        SEXP x = data[name];
        if (XLENGTH(x) != n || (TYPEOF(x) != REALSXP && TYPEOF(x) != INTSXP && TYPEOF(x) != LGLSXP))
            Rcpp::stop("Use numeric, logical or factor data for '%s'", name);
        auto v = Rcpp::as<Rcpp::NumericVector>(x);
        std::copy(v.begin(), v.end(), values->begin() + j++ * n);
    }
    return values;
}

inline NativeEvaluator custom_likelihood(Rcpp::List spec, const Rcpp::DataFrame& data) {
    auto model = native_model(spec);
    auto x = columns(data, spec["inputs"]), y = columns(data, spec["outcomes"]);
    const int n = data.nrows();
    if (model.sequence) {
        std::vector<int> scored;
        if (data.hasAttribute("scored")) scored = Rcpp::as<std::vector<int>>(data.attr("scored"));
        return [=](const byom::Mat& p, std::vector<int>& valid, bool all, std::vector<double>& result) {
            if (!scored.empty()) result.resize(n);
            int rows = n;
            if (!all) {
                rows = std::find(valid.begin(), valid.end(), 0) - valid.begin();
                std::fill(result.begin() + rows, result.end(), -INFINITY);
            }
            if (rows) model.sequence({p.data(),rows,n}, {x->data(),rows,n},
                                     {y->data(),rows,n}, result.data());
            // Selected trials are in order, so the scores compact in place.
            for (int i = 0; i < int(scored.size()); ++i) result[i] = result[scored[i]-1];
            if (!scored.empty()) result.resize(scored.size());
        };
    }
    return [=](const byom::Mat& p, std::vector<int>& valid, bool all, std::vector<double>& result) {
        for (int i = 0; i < n; ++i)
            result[i] = all || valid[i] ? model.trial({p.data()+i,n,i},
                {x->data()+i,n,i}, {y->data()+i,n,i}) : -INFINITY;
    };
}

inline TrialGenerator custom_simulator(Rcpp::List spec, const Rcpp::DataFrame& data) {
    auto model = native_model(spec);
    if (!model.simulate && !model.conditional) Rcpp::stop("Supply a simulator in custom_model() to generate responses.");
    auto x = columns(data, spec["inputs"]);
    const int n = data.nrows();
    TrialGenerator generator;
    generator.continuous = Rcpp::as<std::vector<std::string>>(spec["outcomes"]);
    generator.ranks = generator.continuous.front() == "R";
    if (generator.ranks) {
        generator.responses = Rcpp::as<std::vector<std::string>>(Rf_getAttrib(data["R"], R_LevelsSymbol));
        generator.continuous.erase(generator.continuous.begin());
    }
    int levels = generator.responses.size();
    std::vector<double> y(generator.ranks + generator.continuous.size());
    if (model.conditional) generator.history.resize(n, y.size());
    generator.draw = [=](TrialGenerator& g, const byom::Mat& p, int i, std::vector<int>& choice,
                         std::vector<double>& values, byom::RNG& rng) mutable {
        const Row parameters{p.data(),1,i}, inputs{x->data()+i,n,i};
        if (model.conditional) model.conditional(parameters, inputs, {g.history.data(), i, n}, y.data(), rng);
        else model.simulate(parameters, inputs, y.data(), rng);
        if (!choice.empty()) {
            if (!(y[0] >= 1 && y[0] <= levels && y[0] == std::floor(y[0])))
                throw std::domain_error("Custom simulator returned an invalid response at trial " + std::to_string(i+1));
            choice[0] = int(y[0]);
        }
        std::copy(y.begin()+choice.size(), y.end(), values.begin());
        return -1;
    };
    return generator;
}

} // namespace emc2
