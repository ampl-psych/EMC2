#pragma once
#include <byom/expression.hpp>

// One row per trial, regardless of how many accumulators model the response.
// State updates read the values used on this trial, including other states.
class TrialRules {
    struct Assignment {
        int slot;
        byom::Expression expr;
    };
    struct State {
        int slot;
        double initial;
        std::vector<int> group;
        std::vector<double> levels;
        byom::Expression update, when;
    };
    struct Lag { int slot, source, k; double initial; };
    std::vector<std::string> names;
    std::vector<State> states;
    std::vector<Lag> lags;
    std::vector<Assignment> before, after;
    double eval(const byom::Expression& expr, int i) const {
        return expr.evaluate([&](int j) { return values(i,j); }, expr.nodes.size()-1);
    }
public:
    byom::Mat values;
    std::vector<std::string> outputs;
    int first = 0, pre = 0;
    Rcpp::NumericMatrix results() const;
    int index(const std::string& name) const {
        auto pos = std::find(names.begin(), names.end(), name);
        return pos == names.end() ? -1 : int(pos - names.begin());
    }
    explicit TrialRules(const Rcpp::List& plan);
    void reset() {
        for (auto& s : states) std::fill(s.levels.begin(), s.levels.end(), s.initial);
    }
    void start(int i) {
        for (const auto& s : states) {
            int group = s.group[i];
            values(i,s.slot) = group < 0 ? R_PosInf : s.levels[group];
        }
        for (const auto& lag : lags)
            values(i,lag.slot) = i < lag.k ? lag.initial : values(i-lag.k,lag.source);
        for (const auto& x : before) values(i,x.slot) = eval(x.expr,i);
    }
    void finish(int i) {
        for (const auto& x : after) values(i,x.slot) = eval(x.expr,i);
        for (auto& s : states) {
            int group = s.group[i];
            if (group >= 0 && (s.when.nodes.empty() || eval(s.when,i) == 1))
                s.levels[group] = eval(s.update,i);
        }
    }
};
