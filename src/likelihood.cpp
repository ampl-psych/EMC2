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


static NumericVector expand_trials(const NumericVector& values, const IntegerVector& expand) {
  NumericVector result(expand.size());
  for (int row = 0; row < expand.size(); ++row) result[row] = values[expand[row] - 1];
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

NativeRaceEvaluator prepare_native_race(const std::string& type, const DataFrame& data,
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


// Mirror of c_log_likelihood_DDM but for CDM (R is numeric angle)
double c_log_likelihood_CDM(NumericMatrix pars, DataFrame data,
                                   const int n_trials, IntegerVector expand,
                                   double min_ll, const std::vector<int>& is_ok){
  NumericVector rts = data["rt"]; // numeric
  NumericVector Rs  = data["R"];  // numeric angles
  const bool has_R2 = data.containsElementNamed("R2");
  const bool has_R3 = data.containsElementNamed("R3");
  LogicalVector is_ok_r(is_ok.size());
  std::copy(is_ok.begin(), is_ok.end(), is_ok_r.begin());
  NumericVector lls(n_trials);
  NumericVector lls_exp(expand.length());
  if (has_R2 && has_R3 && pars.ncol() >= 8) {
    NumericVector R2s = data["R2"];
    NumericVector R3s = data["R3"];
    lls = c_dHSDM(rts, Rs, R2s, R3s, pars, is_ok_r);
  } else if (has_R2 && pars.ncol() >= 7) {
    NumericVector R2s = data["R2"];
    lls = c_dSDM(rts, Rs, R2s, pars, is_ok_r);
  } else {
    lls = c_dCDM(rts, Rs, pars, is_ok_r);
  }
  lls_exp = expand_trials(lls, expand); // decompress
  lls_exp[is_na(lls_exp)] = min_ll;
  lls_exp[is_infinite(lls_exp)] = min_ll;
  lls_exp[lls_exp < min_ll] = min_ll;
  return sum(lls_exp);
}

double c_log_likelihood_PSDM(NumericMatrix pars, DataFrame data,
                             const int n_trials, IntegerVector expand,
                             double min_ll, const std::vector<int>& is_ok){
  NumericVector rts = data["rt"];
  NumericVector Rs = data["R"];
  LogicalVector is_ok_r(is_ok.size());
  std::copy(is_ok.begin(), is_ok.end(), is_ok_r.begin());
  NumericVector lls(n_trials);
  NumericVector lls_exp(expand.length());
  lls = c_dPSDM(rts, Rs, pars, is_ok_r);
  lls_exp = expand_trials(lls, expand);
  lls_exp[is_na(lls_exp)] = min_ll;
  lls_exp[is_infinite(lls_exp)] = min_ll;
  lls_exp[lls_exp < min_ll] = min_ll;
  return sum(lls_exp);
}

double c_log_likelihood_PHSDM(NumericMatrix pars, DataFrame data,
                              const int n_trials, IntegerVector expand,
                              double min_ll, const std::vector<int>& is_ok){
  NumericVector rts = data["rt"];
  NumericVector Rs = data["R"];
  NumericVector R2s = data["R2"];
  LogicalVector is_ok_r(is_ok.size());
  std::copy(is_ok.begin(), is_ok.end(), is_ok_r.begin());
  NumericVector lls(n_trials);
  NumericVector lls_exp(expand.length());
  lls = c_dPHSDM(rts, Rs, R2s, pars, is_ok_r);
  lls_exp = expand_trials(lls, expand);
  lls_exp[is_na(lls_exp)] = min_ll;
  lls_exp[is_infinite(lls_exp)] = min_ll;
  lls_exp[lls_exp < min_ll] = min_ll;
  return sum(lls_exp);
}

double c_log_likelihood_DDM(NumericMatrix pars, DataFrame data,
                            const int n_trials, IntegerVector expand,
                            double min_ll, std::vector<int> is_ok){
  const int n_out = expand.length();
  NumericVector rts = data["rt"];
  IntegerVector R = data["R"];
  NumericVector lls(n_trials);
  lls = d_DDM_Wien(rts, R, pars, is_ok);

  const double* lls_ptr    = lls.begin();
  const int*    expand_ptr = expand.begin();

  double sum_ll = 0.0;

  // expand is 1-based, so subtract 1
#pragma omp simd reduction(+:sum_ll)
  for (int i = 0; i < n_out; ++i) {
    int idx = expand_ptr[i] - 1;
    double v = lls_ptr[idx];

    if (!std::isfinite(v) || v < min_ll) {
      v = min_ll;
    }
    sum_ll += v;
  }

  return sum_ll;
}


int c_col_index(const CharacterVector& names, const std::string& target) {
  for (int i = 0; i < names.size(); ++i) {
    if (Rcpp::as<std::string>(names[i]) == target) return i;
  }
  stop("Column not found: " + target);
}

NumericVector c_expand_ordered_cut(NumericVector raw_cut, int n_lR) {
  if (raw_cut.size() % n_lR != 0) {
    stop("cut vector length must be divisible by the number of response levels");
  }

  NumericVector cut = clone(raw_cut);
  const int n_trials = cut.size() / n_lR;

  for (int trial = 0; trial < n_trials; ++trial) {
    const int base = trial * n_lR;
    if (n_lR == 2) {
      cut[base + 1] = cut[base];
      continue;
    }

    double current = cut[base];
    for (int r = 1; r < n_lR - 1; ++r) {
      current += std::exp(raw_cut[base + r]);
      cut[base + r] = current;
    }
    cut[base + n_lR - 1] = cut[base + n_lR - 2];
  }

  return cut;
}

double c_ordered_cdf(double x, double location, double scale, bool probit) {
  if (x == R_NegInf) return 0.0;
  if (x == R_PosInf) return 1.0;
  if (probit) return R::pnorm(x, location, scale, true, false);
  return R::plogis(x, location, scale, true, false);
}

double c_log_likelihood_ordered(NumericMatrix pars, DataFrame data,
                                const int n_lR, IntegerVector expand,
                                double min_ll, std::vector<int> is_ok, bool probit) {
  const int loc_idx = c_col_index(colnames(pars), "location");
  const int scale_idx = c_col_index(colnames(pars), "scale");
  const int cut_idx = c_col_index(colnames(pars), "cut");
  const LogicalVector winner = data["winner"];
  const IntegerVector lR = data["lR"];
  const NumericVector cut = c_expand_ordered_cut(pars(_, cut_idx), n_lR);

  NumericVector ll_trial(sum(winner));
  int out_idx = 0;

  for (int i = 0; i < pars.nrow(); ++i) {
    if (!winner[i]) continue;

    if (is_ok[i] != 1) {
      ll_trial[out_idx++] = min_ll;
      continue;
    }

    const int level = lR[i];
    const double location = pars(i, loc_idx);
    const double scale = pars(i, scale_idx);
    const double upper = (level == n_lR) ? R_PosInf : cut[i];
    const double lower = (level == 1) ? R_NegInf : cut[i - 1];
    const double prob = c_ordered_cdf(upper, location, scale, probit) -
      c_ordered_cdf(lower, location, scale, probit);

    double ll = min_ll;
    if (R_FINITE(prob) && prob > 0) {
      ll = std::log(prob);
      if (!R_FINITE(ll) || ll < min_ll) ll = min_ll;
    }
    ll_trial[out_idx++] = ll;
  }

  NumericVector ll_exp = expand_trials(ll_trial, expand);
  ll_exp[is_na(ll_exp)] = min_ll;
  ll_exp[is_infinite(ll_exp)] = min_ll;
  ll_exp[ll_exp < min_ll] = min_ll;
  return sum(ll_exp);
}

double c_log_likelihood_multinomial_logit(NumericMatrix pars, DataFrame data,
                                          const int n_lR, IntegerVector expand,
                                          double min_ll, std::vector<int> is_ok) {
  const int utility_idx = c_col_index(colnames(pars), "utility");
  const LogicalVector winner = data["winner"];
  const int n_trials = pars.nrow() / n_lR;
  NumericVector ll_trial(n_trials);

  for (int trial = 0; trial < n_trials; ++trial) {
    const int base = trial * n_lR;
    if (is_ok[base] != 1) {
      ll_trial[trial] = min_ll;
      continue;
    }

    double max_utility = pars(base, utility_idx);
    for (int r = 1; r < n_lR; ++r) {
      const double value = pars(base + r, utility_idx);
      if (value > max_utility) max_utility = value;
    }

    double denom = 0.0;
    double chosen = NA_REAL;
    for (int r = 0; r < n_lR; ++r) {
      const double value = std::exp(pars(base + r, utility_idx) - max_utility);
      denom += value;
      if (winner[base + r]) chosen = value;
    }

    double ll = min_ll;
    if (R_FINITE(denom) && denom > 0 && R_FINITE(chosen) && chosen > 0) {
      ll = std::log(chosen / denom);
      if (!R_FINITE(ll) || ll < min_ll) ll = min_ll;
    }
    ll_trial[trial] = ll;
  }

  NumericVector ll_exp = expand_trials(ll_trial, expand);
  ll_exp[is_na(ll_exp)] = min_ll;
  ll_exp[is_infinite(ll_exp)] = min_ll;
  ll_exp[ll_exp < min_ll] = min_ll;
  return sum(ll_exp);
}
