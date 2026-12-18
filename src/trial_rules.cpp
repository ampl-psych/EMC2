#include "trial_rules.hpp"
using namespace Rcpp;

TrialRules::TrialRules(const List& plan) {
    if (!plan.size()) return;
    NumericMatrix data = plan["data"];
    names = as<std::vector<std::string>>(plan["inputs"]);
    List delayed = plan["lags"];
    auto append = [&](const List& items) {
        if (!items.size()) return;
        auto labels = as<std::vector<std::string>>(items.names());
        names.insert(names.end(), labels.begin(), labels.end());
    };
    append(delayed);
    first = names.size();
    for (const char* key : {"states", "static", "before", "after"}) append(plan[key]);
    outputs.assign(names.begin()+first,names.end());
    pre = outputs.size() - as<List>(plan["after"]).size();
    values.resize(data.nrow(), names.size());
    std::copy(data.begin(), data.end(), values.data());
    auto slot = [&](const std::string& name) {
        int j = index(name);
        if (j < 0) stop("Unknown trial variable: " + name);
        return j;
    };
    for (int j = 0; j < delayed.size(); ++j) {
        List lag = delayed[j];
        lags.push_back({data.ncol()+j, slot(as<std::string>(lag["source"])),
                        as<int>(lag["k"]), as<double>(lag["initial"])});
    }
    int output = first;
    for (SEXP item : as<List>(plan["states"])) {
        List rule(item);
        auto group = as<std::vector<int>>(rule["group"]);
        int count = *std::max_element(group.begin(),group.end());
        for (int& j : group) --j;
        State s{output++,as<double>(rule["initial"]),std::move(group),std::vector<double>(count),
                byom::read_expression(rule["update"],slot), {}};
        if (!Rf_isNull(rule["when"])) s.when = byom::read_expression(rule["when"],slot);
        states.push_back(std::move(s));
    }
    for (const char* key : {"static", "before", "after"}) {
        auto& target = std::string(key) == "after" ? after : before;
        for (SEXP expr : as<List>(plan[key]))
            target.push_back({output++,byom::read_expression(expr,slot)});
    }
}

// [[Rcpp::export]]
NumericMatrix replay_trials(List plan) {
    TrialRules rules(plan);
    rules.reset();
    int n = rules.values.rows();
    for (int i = 0; i < n; ++i) {
        rules.start(i);
        rules.finish(i);
    }
    return rules.results();
}

NumericMatrix TrialRules::results() const {
    NumericMatrix result(values.rows(),outputs.size());
    std::copy_n(values.col(first).data(), result.size(), result.begin());
    colnames(result) = wrap(outputs);
    return result;
}
