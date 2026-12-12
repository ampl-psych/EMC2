#include <Rcpp.h>
#include <algorithm>
#include <unordered_map>
#include <memory>
#include <limits>

#include "ParamTable.h"
#include "likelihood_bridge.h"

#include "model_DDM.h"
#include "model_CDM.h"
#include "model_MRI.h"

using namespace Rcpp;

// [[Rcpp::export]]
bool accumulatr_context_valid(SEXP context) {
  return TYPEOF(context) == EXTPTRSXP && R_ExternalPtrAddr(context) != nullptr;
}

AccumulatRBridgePlan prepare_accumulatr_bridge(
    const Rcpp::List& bridge, const ParamTable& parameter_table,
    const std::vector<BoundSpec>& bounds, bool bound_all_racers) {
  Rcpp::NumericMatrix runtime = bridge["defaults"];
  Rcpp::CharacterMatrix sources = bridge["source_names"];
  if (sources.nrow() != runtime.nrow() ||
      sources.ncol() != runtime.ncol() ||
      runtime.nrow() != parameter_table.base.nrow()) {
    Rcpp::stop("AccumulatR bridge dimensions do not match the parameter table");
  }

  std::vector<AccumulatRBridgePlan::Binding> bindings;
  std::vector<unsigned char> used(parameter_table.base.size(), 0);
  bindings.reserve(runtime.length());
  for (int col = 0; col < runtime.ncol(); ++col) {
    for (int row = 0; row < runtime.nrow(); ++row) {
      Rcpp::String source = sources(row, col);
      if (source == NA_STRING) continue;
      auto found = parameter_table.name_to_base_idx.find(
        std::string(source.get_cstring()));
      if (found == parameter_table.name_to_base_idx.end()) {
        Rcpp::stop("Unknown AccumulatR bridge parameter: " +
                   std::string(source.get_cstring()));
      }

      const int destination = row + runtime.nrow() * col;
      const int source_index = row + runtime.nrow() * found->second;
      used[source_index] = 1;
      if (!bindings.empty() &&
          bindings.back().destination + bindings.back().length == destination &&
          bindings.back().source + bindings.back().length == source_index) {
        ++bindings.back().length;
      } else {
        bindings.push_back({destination, source_index, 1});
      }
    }
  }
  // EMC2's named races bound every option, including inactive ones.
  if (bound_all_racers) return {std::move(bindings), bounds};
  std::vector<BoundSpec> active_bounds;
  for (const auto& bound : bounds) {
    const int offset = runtime.nrow() * bound.col_idx;
    BoundSpec active = bound;
    for (auto& group : active.groups)
      group.erase(std::remove_if(group.begin(), group.end(), [&](int row) {
        return !used[offset + row];
      }), group.end());
    active.groups.erase(std::remove_if(active.groups.begin(), active.groups.end(),
      [](const auto& group) { return group.empty(); }), active.groups.end());
    if (!active.groups.empty())
      active_bounds.push_back(std::move(active));
  }
  return {std::move(bindings), std::move(active_bounds)};
}

void fill_accumulatr_runtime_parameters(
    const ParamTable& parameter_table,
    const AccumulatRBridgePlan& plan,
    ParameterMatrix& runtime) {
  for (const auto& binding : plan.bindings) {
    std::copy_n(
      parameter_table.base.begin() + binding.source,
      binding.length,
      runtime.begin() + binding.destination);
  }
}

void prepare_accumulatr_trial_ok(
    const std::vector<int>& row_ok,
    const int rows_per_trial,
    std::vector<int>& trial_ok) {
  std::fill(trial_ok.begin(), trial_ok.end(), true);
  for (int trial = 0; trial < trial_ok.size(); ++trial) {
    const int begin = trial * rows_per_trial;
    const int end = begin + rows_per_trial;
    for (int row = begin; row < end; ++row) {
      if (!row_ok[row]) {
        trial_ok[trial] = false;
        break;
      }
    }
  }
}


static double sum_trials(const std::vector<double>& values, const std::vector<int>& counts,
                         double min_ll) {
  double result = 0;
  for (int trial = 0; trial < values.size(); ++trial) {
    const double value = values[trial];
    result += counts[trial] * (std::isfinite(value) && value >= min_ll ? value : min_ll);
  }
  return result;
}

template<bool Pointwise>
using NativeResult = std::conditional_t<Pointwise, std::vector<double>, double>;
template<bool Pointwise>
using NativeFunction = std::function<NativeResult<Pointwise>(ParamTable&, std::vector<int>&, bool)>;
template<bool Pointwise>
static NativeResult<Pointwise> finish_trials(std::vector<double>& values, const std::vector<int>& counts, double floor) {
  if constexpr (Pointwise) {
    for (double& value : values) if (!std::isfinite(value) || value < floor) value = floor;
    return values;
  } else return sum_trials(values, counts, floor);
}

static double ordered_cdf(double x, double location, double scale, bool probit) {
  if (x == (-std::numeric_limits<double>::infinity())) return 0.0;
  if (x == std::numeric_limits<double>::infinity()) return 1.0;
  const double z = (x - location) / scale;
  return probit ? 0.5 * std::erfc(-z / std::sqrt(2.0)) : 1.0 / (1.0 + std::exp(-z));
}

template<bool Pointwise>
static NativeFunction<Pointwise> prepare_native(const std::string& type, const DataFrame& data,
                                         const ParamTable& parameters, double min_ll) {
  const int rows = data.nrows(), columns = parameters.base.ncol();
  if (type == "MRI" || type == "MRI_AR1") {
    std::vector<double> y = as<std::vector<double>>(extract_y(data)), y_hat(rows), ll(rows);
    const bool ar1 = type == "MRI_AR1";
    return [y, y_hat, ll, rows, columns, min_ll, ar1]
      (ParamTable& table, std::vector<int>& valid, bool) mutable {
      const double total = ar1 ? c_log_likelihood_MRI_white(table.base, y, valid, rows, columns, min_ll, y_hat, ll)
                 : c_log_likelihood_MRI(table.base, y, valid, rows, columns, min_ll, y_hat, ll);
      if constexpr (Pointwise) return ll;
      else return total;
    };
  }

  IntegerVector expand = data.attr("expand");
  if (!expand.size()) stop("Native likelihood data need trial expansion indices");
  const bool ordered = type == "ORDERED_PROBIT" || type == "ORDERED_LOGIT";
  const bool multinomial = type == "MULTINOMIAL_LOGIT";
  int responses = 1;
  if (ordered || multinomial) {
    IntegerVector levels = data["lR"];
    responses = unique(levels).size();
    if (responses < 1 || rows % responses)
      stop("Response rows must form complete trial blocks");
  }
  const int trials = rows / responses;
  std::vector<int> counts(trials, 0);
  for (int index : expand) {
    if (index < 1 || index > trials) stop("Trial expansion index is out of range");
    ++counts[index - 1];
  }

  std::vector<double> ll(trials);
  if (type == "DDM") {
    std::vector<double> rt = as<std::vector<double>>(data["rt"]);
    std::vector<int> response = as<std::vector<int>>(data["R"]);
    return [rt, response, ll, counts = std::move(counts), min_ll](ParamTable& table, std::vector<int>& valid, bool) mutable {
      d_DDM_Wien(rt, response, table.base, valid, ll);
      return finish_trials<Pointwise>(ll, counts, min_ll);
    };
  }

  if (type == "CDM" || type == "PSDM" || type == "PHSDM") {
    std::vector<double> rt = as<std::vector<double>>(data["rt"]), response = as<std::vector<double>>(data["R"]);
    using Density = std::function<void(const ParameterMatrix&, const std::vector<int>&, std::vector<double>&)>;
    Density density;
    if (type == "PHSDM") {
      std::vector<double> response2 = as<std::vector<double>>(data["R2"]);
      density = [rt, response, response2](const ParameterMatrix& pars, const std::vector<int>& valid, std::vector<double>& out) {
        c_dPHSDM(rt, response, response2, pars, valid, out);
      };
    } else if (type == "PSDM") {
      density = [rt, response](const ParameterMatrix& pars, const std::vector<int>& valid, std::vector<double>& out) {
        c_dPSDM(rt, response, pars, valid, out);
      };
    } else if (data.containsElementNamed("R2") && data.containsElementNamed("R3") && columns >= 8) {
      std::vector<double> response2 = as<std::vector<double>>(data["R2"]), response3 = as<std::vector<double>>(data["R3"]);
      density = [rt, response, response2, response3](const ParameterMatrix& pars, const std::vector<int>& valid, std::vector<double>& out) {
        c_dHSDM(rt, response, response2, response3, pars, valid, out);
      };
    } else if (data.containsElementNamed("R2") && columns >= 7) {
      std::vector<double> response2 = as<std::vector<double>>(data["R2"]);
      density = [rt, response, response2](const ParameterMatrix& pars, const std::vector<int>& valid, std::vector<double>& out) {
        c_dSDM(rt, response, response2, pars, valid, out);
      };
    } else {
      density = [rt, response](const ParameterMatrix& pars, const std::vector<int>& valid, std::vector<double>& out) {
        c_dCDM(rt, response, pars, valid, out);
      };
    }
    return [density, ll, counts = std::move(counts), min_ll](ParamTable& table, std::vector<int>& valid, bool) mutable {
      density(table.base, valid, ll);
      return finish_trials<Pointwise>(ll, counts, min_ll);
    };
  }

  if (ordered) {
    const int location_column = parameters.base_index_for("location");
    const int scale_column = parameters.base_index_for("scale");
    const int cut_column = parameters.base_index_for("cut");
    const bool probit = type == "ORDERED_PROBIT";
    LogicalVector winner = data["winner"];
    std::vector<int> levels = as<std::vector<int>>(data["lR"]);
    std::vector<int> selected;
    for (int row = 0; row < rows; ++row) if (winner[row]) selected.push_back(row);
    std::vector<double> cut(rows);
    return [location_column, scale_column, cut_column, probit, levels, selected,
            rows, responses, trials, cut, ll, counts = std::move(counts), min_ll]
      (ParamTable& table, std::vector<int>& valid, bool all_valid) mutable {
      if (!all_valid) trial_bounds(valid, responses);
      ParameterMatrix& pars = table.base;
      std::copy_n(pars.begin() + rows * cut_column, rows, cut.begin());
      for (int trial = 0; trial < trials; ++trial) {
        const int base = trial * responses;
        if (responses == 2) { cut[base + 1] = cut[base]; continue; }
        double current = cut[base];
        for (int r = 1; r < responses - 1; ++r) {
          current += std::exp(cut[base + r]);
          cut[base + r] = current;
        }
        cut[base + responses - 1] = cut[base + responses - 2];
      }
      for (int trial = 0; trial < static_cast<int>(selected.size()); ++trial) {
        const int row = selected[trial];
        if (!valid[row]) { ll[trial] = min_ll; continue; }
        const int level = levels[row];
        const double location = pars(row, location_column), scale = pars(row, scale_column);
        const double upper = level == responses ? std::numeric_limits<double>::infinity() : cut[row];
        const double lower = level == 1 ? (-std::numeric_limits<double>::infinity()) : cut[row - 1];
        const double probability = ordered_cdf(upper, location, scale, probit) -
          ordered_cdf(lower, location, scale, probit);
        double value = min_ll;
        if (std::isfinite(probability) && probability > 0) {
          value = std::log(probability);
          if (!std::isfinite(value) || value < min_ll) value = min_ll;
        }
        ll[trial] = value;
      }
      return finish_trials<Pointwise>(ll, counts, min_ll);
    };
  }

  if (multinomial) {
    const int utility_column = parameters.base_index_for("utility");
    LogicalVector winner = data["winner"];
    std::vector<int> selected(trials, -1);
    for (int trial = 0; trial < trials; ++trial)
      for (int r = 0; r < responses; ++r)
        if (winner[trial * responses + r]) selected[trial] = r;
    return [utility_column, selected, responses, trials, ll, counts = std::move(counts), min_ll]
      (ParamTable& table, std::vector<int>& valid, bool all_valid) mutable {
      if (!all_valid) trial_bounds(valid, responses);
      ParameterMatrix& pars = table.base;
      for (int trial = 0; trial < trials; ++trial) {
        const int base = trial * responses;
        if (!valid[base]) { ll[trial] = min_ll; continue; }
        double max_utility = pars(base, utility_column);
        for (int r = 1; r < responses; ++r) {
          const double value = pars(base + r, utility_column);
          if (value > max_utility) max_utility = value;
        }
        double denom = 0.0, chosen = std::numeric_limits<double>::quiet_NaN();
        for (int r = 0; r < responses; ++r) {
          const double value = std::exp(pars(base + r, utility_column) - max_utility);
          denom += value;
          if (r == selected[trial]) chosen = value;
        }
        double value = min_ll;
        if (std::isfinite(denom) && denom > 0 && std::isfinite(chosen) && chosen > 0) {
          value = std::log(chosen / denom);
          if (!std::isfinite(value) || value < min_ll) value = min_ll;
        }
        ll[trial] = value;
      }
      return finish_trials<Pointwise>(ll, counts, min_ll);
    };
  }
  stop("Unsupported native BYOM likelihood '%s'", type.c_str());
}

NativeEvaluator prepare_native_likelihood(const std::string& type, const DataFrame& data,
    const ParamTable& parameters, double min_ll) {
  return prepare_native<false>(type, data, parameters, min_ll);
}
NativePointwise prepare_native_pointwise(const std::string& type, const DataFrame& data,
    const ParamTable& parameters, double min_ll) {
  return prepare_native<true>(type, data, parameters, min_ll);
}
