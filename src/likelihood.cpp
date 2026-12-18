#include <Rcpp.h>
#include <algorithm>
#include <unordered_map>
#include <memory>

#include "ParamTable.h"
#include "likelihood_bridge.h"

#include "model_CDM.h"
#include "gauss.h"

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
  return {std::move(bindings), std::move(active_bounds), as<std::vector<int>>(bridge["shifted"])};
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
  // X | X > b equals b + (X - b | X - b > 0) for a location family.
  for (int row : plan.shifted) runtime(row, 2) -= runtime(row, 1);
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


namespace {

struct ProbitChoice {
  const double* utility;
  int n, winner;
};

int probit_integrand(unsigned, const double* x, void* data, unsigned, double* out) {
  const auto& choice = *static_cast<const ProbitChoice*>(data);
  double p = std::exp(-0.5 * x[0] * x[0]) * M_1_SQRT_2PI;
  for (int j = 0; j < choice.n; ++j) {
    if (j == choice.winner) continue;
    const double z = x[0] + (choice.utility[choice.winner] - choice.utility[j]);
    p *= 0.5 * std::erfc(-z * M_SQRT1_2);
  }
  out[0] = p;
  return 0;
}

}

static double multinomial_probit_probability(const double* utility, int n, int winner) {
  if (n == 1) return 1.0;
  if (n == 2)
    return 0.5 * std::erfc(-(utility[winner] - utility[1 - winner]) / 2.0);

  // P(winner) = integral phi(x) product_{j != winner} Phi(x + u_winner - u_j) dx.
  // The omitted standard-normal tails have total mass below 4e-33.
  ProbitChoice choice{utility, n, winner};
  const double lower = -12.0, upper = 12.0;
  double p, error;
  hcubature(probit_integrand, &choice, 1, &lower, &upper, 4095,
            1e-24, 1e-10, &p, &error);
  return p;
}

static double ordered_cdf(double x, double location, double scale, bool probit) {
  const double z = (x - location) / scale;
  return probit ? 0.5 * std::erfc(-z / std::sqrt(2.0)) : 1.0 / (1.0 + std::exp(-z));
}

NativeEvaluator prepare_native_likelihood(const std::string& type, const DataFrame& data,
                                         const ParamTable& parameters, const std::vector<BoundSpec>& bounds) {
  if (type == "DDM") return prepare_ddm(data, bounds);
  const int rows = data.nrows(), columns = parameters.base.ncol();
  if (type == "MRI" || type == "MRI_AR1") {
    const bool ar1 = type == "MRI_AR1";
    const int betas = columns - 1 - ar1;
    std::vector<double> y;
    for (const auto& name : as<std::vector<std::string>>(data.names()))
      if (name != "subjects" && name != "run" && name != "time" && name != "trials")
        y = as<std::vector<double>>(data[name]);
    std::vector<int> continuation(rows, ar1);
    continuation[0] = false;
    if (ar1 && data.containsElementNamed("run")) {
      auto ids = as<std::vector<std::string>>(as<CharacterVector>(data["run"]));
      for (int i = 1; i < rows; ++i) continuation[i] = ids[i] == ids[i - 1];
    }
    std::vector<int> scored;
    if (data.hasAttribute("scored")) scored = as<std::vector<int>>(data.attr("scored"));
    const int end = scored.empty() ? rows : scored.back();
    return [y, continuation, scored, betas, end, columns]
      (ParamTable& table, std::vector<int>& valid, bool, std::vector<double>& ll) {
      const auto& p = table.base;
      double previous = 0;
      int output = 0;
      for (int i = 0; i < end; ++i) {
        double residual = y[i];
        for (int j = 0; j < betas; ++j) residual -= p(i, j);
        const double lag = previous;
        previous = residual;
        if (!scored.empty() && i + 1 != scored[output]) continue;
        const double rho = continuation[i] ? p(i, betas) : 0;
        const double sd = p(i, columns - 1) * std::sqrt(1 - rho * rho);
        const double z = (residual - rho * lag) / sd;
        ll[output++] = valid[i] ? -0.9189385332046727 - std::log(sd) - 0.5 * z * z : -INFINITY;
      }
    };
  }

  const bool ordered = type == "ORDERED_PROBIT" || type == "ORDERED_LOGIT";
  const bool multinomial = type == "MULTINOMIAL_LOGIT" || type == "MULTINOMIAL_PROBIT";
  int responses = 1;
  if (multinomial) {
    IntegerVector levels = data["lR"];
    responses = unique(levels).size();
    if (responses < 1 || rows % responses)
      stop("Response rows must form complete trial blocks");
  }
  const int trials = rows / responses;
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
    return [density](ParamTable& table, std::vector<int>& valid, bool, std::vector<double>& ll) {
      density(table.base, valid, ll);
    };
  }

  if (ordered) {
    const int location_column = parameters.base_index_for("location");
    const int scale_column = parameters.base_index_for("scale");
    const bool probit = type == "ORDERED_PROBIT";
    IntegerVector response = data["R"];
    const int categories = Rf_length(response.attr("levels"));
    const int first = parameters.base_index_for(categories == 2 ? "cut" : "cut1");
    std::vector<int> levels(response.begin(), response.end());
    for (int level : levels)
      if (level < 1 || level > categories) stop("Each choice trial needs a response");
    return [=](ParamTable& table, std::vector<int>& valid, bool, std::vector<double>& ll) {
      const auto& pars = table.base;
      for (int row = 0; row < rows; ++row) {
        if (!valid[row]) { ll[row] = -INFINITY; continue; }
        const int level = levels[row];
        const double location = pars(row, location_column), scale = pars(row, scale_column);
        const double upper = level == categories ? 1.0 :
          ordered_cdf(pars(row, first + level - 1), location, scale, probit);
        const double lower = level == 1 ? 0.0 :
          ordered_cdf(pars(row, first + level - 2), location, scale, probit);
        ll[row] = std::log(upper - lower);
      }
    };
  }

  if (multinomial) {
    const int utility_column = parameters.base_index_for("utility");
    LogicalVector winner = data["winner"];
    std::vector<int> selected(trials, -1);
    for (int trial = 0; trial < trials; ++trial)
      for (int r = 0; r < responses; ++r)
        if (winner[trial * responses + r]) selected[trial] = r;
    if (std::find(selected.begin(), selected.end(), -1) != selected.end())
      stop("Each choice trial needs a response");
    return [probit = type == "MULTINOMIAL_PROBIT", utility_column, selected, responses, trials]
      (ParamTable& table, std::vector<int>& valid, bool all_valid, std::vector<double>& ll) mutable {
      if (!all_valid) trial_bounds(valid, responses);
      ParameterMatrix& pars = table.base;
      for (int trial = 0; trial < trials; ++trial) {
        const int base = trial * responses;
        if (!valid[base]) { ll[trial] = -INFINITY; continue; }
        const double* u = &pars(base, utility_column);
        const int choice = selected[trial];
        if (probit) {
          ll[trial] = std::log(multinomial_probit_probability(u, responses, choice));
        } else {
          const double max = *std::max_element(u, u + responses);
          double sum = 0;
          for (int r = 0; r < responses; ++r) sum += std::exp(u[r] - max);
          ll[trial] = u[choice] - max - std::log(sum);
        }
      }
    };
  }
  stop("Unsupported native BYOM likelihood '%s'", type.c_str());
}
