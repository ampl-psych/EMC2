#include <Rcpp.h>
#include <algorithm>
#include <unordered_map>

#include "ParamTable.h"
#include "math_utils.h"
#include "likelihood_bridge.h"

#include "model_LBA.h"
#include "model_lnr.h"
#include "model_RDM.h"
#include "model_DDM.h"
#include "model_CDM.h"
#include "model_MRI.h"

#include "RaceSetup.h"
using namespace Rcpp;

// [[Rcpp::export]]
bool accumulatr_context_valid(SEXP context) {
  return TYPEOF(context) == EXTPTRSXP && R_ExternalPtrAddr(context) != nullptr;
}

AccumulatRBridgePlan prepare_accumulatr_bridge(
    const Rcpp::List& bridge, const ParamTable& parameter_table,
    const std::vector<BoundSpec>& bounds) {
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
  // Only parameter cells consumed by this model contribute to bounds.
  std::vector<BoundSpec> active_bounds;
  for (const auto& bound : bounds) {
    const int offset = runtime.nrow() * bound.col_idx;
    int row = 0;
    while (row < runtime.nrow()) {
      if (!used[offset + row]) { ++row; continue; }
      BoundSpec active = bound;
      active.begin = row;
      while (row < runtime.nrow() && used[offset + row]) ++row;
      active.end = row;
      active_bounds.push_back(active);
    }
  }
  return {std::move(bindings), std::move(active_bounds)};
}

void fill_accumulatr_runtime_parameters(
    const ParamTable& parameter_table,
    const AccumulatRBridgePlan& plan,
    Rcpp::NumericMatrix& runtime) {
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
    Rcpp::LogicalVector& trial_ok) {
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


static double sum_expanded(const NumericVector& values, const IntegerVector& expand,
                           double min_ll) {
  double result = 0;
  for (int index : expand) {
    const double value = values[index - 1];
    result += std::isfinite(value) && value >= min_ll ? value : min_ll;
  }
  return result;
}

double c_log_likelihood_race(ParamTable& pt,
                             const RaceModelSetup& setup,
                             const NumericVector& rts,
                             const std::vector<int>& is_ok,
                             const std::vector<int>& idx_win,
                             const std::vector<int>& idx_los,
                             const IntegerVector& expand,
                             double min_ll,
                             int n_acc,
                             NumericVector& ll_row,
                             NumericVector& ll_trial,
                             RaceScratch& scratch)
{
  const int n_winners = (int)idx_win.size();

  double* ll_row_ptr = ll_row.begin();
  double* ll_ptr  = ll_trial.begin();
  const int* ok_ptr = is_ok.data();

  // 1) Fill log(pdf) for winners and log(1-cdf) for losers into ll_row.
  //    fill_both stores pdf / (1-cdf); vec_log transforms the whole array
  //    in one vectorised pass (vvlog on Apple, libmvec on Linux/x86).
  //    Invalid inputs (<=0, nan) produce -inf or nan, which the clamp below
  //    catches — no per-element branching needed.

  setup.fill_both(rts, pt, setup.spec, idx_win, idx_los, ll_row_ptr, scratch);
  vec_log(ll_row_ptr, ll_row.size());  // bulk log over entire ll_row buffer

  // 2) Per-trial log-likelihood into ll_trial.
  //    ll_row now contains log(pdf) at winner indices, log(1-cdf) at loser indices.
  //    Clamp to min_ll using !(v > min_ll) which catches -inf and nan.
  auto clamp = [min_ll](double v) {
    return (v > min_ll) ? v : min_ll;
  };

  if (n_acc == 1) {
    for (int t = 0; t < n_winners; ++t) {
      const int i_win = idx_win[t];
      ll_ptr[t] = ok_ptr[i_win] ? clamp(ll_row_ptr[i_win]) : min_ll;
    }
  } else {
    for (int t = 0; t < n_winners; ++t) {
      const int base = t * n_acc;

      if (!ok_ptr[idx_win[t]]) {
        // trial_bounds guarantees that ok_ptr are the same value for all accumulators in a trial
        // so only check here, no need to check for the other accumulators
        ll_ptr[t] = min_ll;
        continue;
      }

      // The current data format guarantees n_acc per trial, so we can just sum now
      // ll_row_ptr contains either the log-PDF (winners) or log(1-CDF) (losers)
      // Clamp here. There's a second clamp later on but not really needed probably
      double ll = 0.0;
      for (int k = 0; k < n_acc; ++k) {
        ll += clamp(ll_row_ptr[base + k]);
      }
      ll_ptr[t] = ll;
    }
  }

  // 3) Expand and sum
  const int  m       = expand.size();
  const int* exp_ptr = expand.begin();
  double sum_ll = 0.0;

#pragma omp simd reduction(+:sum_ll)
  for (int i = 0; i < m; ++i) {
    sum_ll += clamp(ll_ptr[exp_ptr[i] - 1]);
  }
  return sum_ll;
}

static NativeEvaluator prepare_native_race(const std::string& type, const DataFrame& data,
                                        const ParamTable& parameters, double min_ll) {
  NumericVector lR = data["lR"], rts = data["rt"];
  IntegerVector expand = data.attr("expand");
  LogicalVector winner = data["winner"];
  const int n_acc = unique(lR).length();
  std::vector<int> idx_win, idx_los;
  idx_win.reserve(data.nrows());
  idx_los.reserve(data.nrows());
  const bool has_race = data.containsElementNamed("RACE");
  NumericVector nacc;
  CharacterVector levels;
  if (has_race) { nacc = data["RACE"]; levels = nacc.attr("levels"); }
  for (int row = 0; row < data.nrows(); ++row) {
    if (winner[row]) idx_win.push_back(row);
    else if (!has_race || lR[row] <= std::atoi(levels[nacc[row] - 1]))
      idx_los.push_back(row);
  }
  NumericVector ll_row(data.nrows()), ll_trial(idx_win.size());
  RaceScratch scratch;
  scratch.reserve(std::max(idx_win.size(), idx_los.size()));
  RaceModelSetup setup = make_race_setup(type, parameters);
  return [rts, expand, n_acc, min_ll, setup, idx_win = std::move(idx_win),
          idx_los = std::move(idx_los), ll_row, ll_trial,
          scratch = std::move(scratch)](ParamTable& table, std::vector<int>& ok) mutable {
    trial_bounds(ok, n_acc);
    std::fill(ll_row.begin(), ll_row.end(), 1.0);
    return c_log_likelihood_race(table, setup, rts, ok, idx_win, idx_los,
                                 expand, min_ll, n_acc, ll_row, ll_trial, scratch);
  };
}


static double ordered_cdf(double x, double location, double scale, bool probit) {
  if (x == R_NegInf) return 0.0;
  if (x == R_PosInf) return 1.0;
  return probit ? R::pnorm(x, location, scale, true, false)
                : R::plogis(x, location, scale, true, false);
}

NativeEvaluator prepare_native_likelihood(const std::string& type, const DataFrame& data,
                                         const ParamTable& parameters, double min_ll) {
  const int rows = data.nrows(), columns = parameters.base.ncol();
  if (type == "MRI" || type == "MRI_AR1") {
    NumericVector y = extract_y(data), y_hat(rows), ll(rows);
    auto likelihood = type == "MRI_AR1" ? c_log_likelihood_MRI_white : c_log_likelihood_MRI;
    return [y, y_hat, ll, rows, columns, min_ll, likelihood]
      (ParamTable& table, std::vector<int>& valid) mutable {
      return likelihood(table.base, y, valid, rows, columns, min_ll, y_hat, ll);
    };
  }

  IntegerVector expand = data.attr("expand");
  if (!expand.size()) stop("Native likelihood data need trial expansion indices");
  const bool race = type == "LNR" || type == "LBA" || type == "RDM" || type == "RDM-A0";
  const bool ordered = type == "ORDERED_PROBIT" || type == "ORDERED_LOGIT";
  const bool multinomial = type == "MULTINOMIAL_LOGIT";
  int responses = 1;
  if (race || ordered || multinomial) {
    IntegerVector levels = data["lR"];
    responses = unique(levels).size();
    if (responses < 1 || rows % responses)
      stop("Response rows must form complete trial blocks");
  }
  const int trials = rows / responses;
  for (int index : expand) if (index < 1 || index > trials)
    stop("Trial expansion index is out of range");
  if (race) return prepare_native_race(type, data, parameters, min_ll);

  NumericVector ll(trials);
  if (type == "DDM") {
    NumericVector rt = data["rt"];
    IntegerVector response = data["R"];
    return [rt, response, ll, expand, min_ll](ParamTable& table, std::vector<int>& valid) mutable {
      d_DDM_Wien(rt, response, table.base, valid, ll);
      return sum_expanded(ll, expand, min_ll);
    };
  }

  if (type == "CDM" || type == "PSDM" || type == "PHSDM") {
    NumericVector rt = data["rt"], response = data["R"];
    using Density = std::function<void(const NumericMatrix&, const std::vector<int>&, NumericVector&)>;
    Density density;
    if (type == "PHSDM") {
      NumericVector response2 = data["R2"];
      density = [rt, response, response2](const NumericMatrix& pars, const std::vector<int>& valid, NumericVector& out) {
        c_dPHSDM(rt, response, response2, pars, valid, out);
      };
    } else if (type == "PSDM") {
      density = [rt, response](const NumericMatrix& pars, const std::vector<int>& valid, NumericVector& out) {
        c_dPSDM(rt, response, pars, valid, out);
      };
    } else if (data.containsElementNamed("R2") && data.containsElementNamed("R3") && columns >= 8) {
      NumericVector response2 = data["R2"], response3 = data["R3"];
      density = [rt, response, response2, response3](const NumericMatrix& pars, const std::vector<int>& valid, NumericVector& out) {
        c_dHSDM(rt, response, response2, response3, pars, valid, out);
      };
    } else if (data.containsElementNamed("R2") && columns >= 7) {
      NumericVector response2 = data["R2"];
      density = [rt, response, response2](const NumericMatrix& pars, const std::vector<int>& valid, NumericVector& out) {
        c_dSDM(rt, response, response2, pars, valid, out);
      };
    } else {
      density = [rt, response](const NumericMatrix& pars, const std::vector<int>& valid, NumericVector& out) {
        c_dCDM(rt, response, pars, valid, out);
      };
    }
    return [density, ll, expand, min_ll](ParamTable& table, std::vector<int>& valid) mutable {
      density(table.base, valid, ll);
      return sum_expanded(ll, expand, min_ll);
    };
  }

  if (ordered) {
    const int location_column = parameters.base_index_for("location");
    const int scale_column = parameters.base_index_for("scale");
    const int cut_column = parameters.base_index_for("cut");
    const bool probit = type == "ORDERED_PROBIT";
    LogicalVector winner = data["winner"];
    IntegerVector levels = data["lR"];
    std::vector<int> selected;
    for (int row = 0; row < rows; ++row) if (winner[row]) selected.push_back(row);
    NumericVector cut(rows);
    return [location_column, scale_column, cut_column, probit, levels, selected,
            rows, responses, trials, cut, ll, expand, min_ll]
      (ParamTable& table, std::vector<int>& valid) mutable {
      trial_bounds(valid, responses);
      NumericMatrix& pars = table.base;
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
        const double upper = level == responses ? R_PosInf : cut[row];
        const double lower = level == 1 ? R_NegInf : cut[row - 1];
        const double probability = ordered_cdf(upper, location, scale, probit) -
          ordered_cdf(lower, location, scale, probit);
        double value = min_ll;
        if (R_FINITE(probability) && probability > 0) {
          value = std::log(probability);
          if (!R_FINITE(value) || value < min_ll) value = min_ll;
        }
        ll[trial] = value;
      }
      return sum_expanded(ll, expand, min_ll);
    };
  }

  if (multinomial) {
    const int utility_column = parameters.base_index_for("utility");
    LogicalVector winner = data["winner"];
    std::vector<int> selected(trials, -1);
    for (int trial = 0; trial < trials; ++trial)
      for (int r = 0; r < responses; ++r)
        if (winner[trial * responses + r]) selected[trial] = r;
    return [utility_column, selected, responses, trials, ll, expand, min_ll]
      (ParamTable& table, std::vector<int>& valid) mutable {
      trial_bounds(valid, responses);
      NumericMatrix& pars = table.base;
      for (int trial = 0; trial < trials; ++trial) {
        const int base = trial * responses;
        if (!valid[base]) { ll[trial] = min_ll; continue; }
        double max_utility = pars(base, utility_column);
        for (int r = 1; r < responses; ++r) {
          const double value = pars(base + r, utility_column);
          if (value > max_utility) max_utility = value;
        }
        double denom = 0.0, chosen = NA_REAL;
        for (int r = 0; r < responses; ++r) {
          const double value = std::exp(pars(base + r, utility_column) - max_utility);
          denom += value;
          if (r == selected[trial]) chosen = value;
        }
        double value = min_ll;
        if (R_FINITE(denom) && denom > 0 && R_FINITE(chosen) && chosen > 0) {
          value = std::log(chosen / denom);
          if (!R_FINITE(value) || value < min_ll) value = min_ll;
        }
        ll[trial] = value;
      }
      return sum_expanded(ll, expand, min_ll);
    };
  }
  stop("Unsupported native BYOM likelihood '%s'", type.c_str());
}
