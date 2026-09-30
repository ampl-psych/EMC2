#include <Rcpp.h>
#include <algorithm>
#include <unordered_map>
#include <AccumulatR/api.hpp>

// Utilities first — no dependencies on model types
#include "utility_functions.h"
#include "transform_utils.h"
#include "ParamTable.h"
#include "TrendEngine.h"
#include "math_utils.h"
#include "likelihood_bridge.h"

// Model headers — each includes RaceSpec.h themselves
#include "model_LBA.h"
#include "model_lnr.h"
#include "model_RDM.h"
#include "model_DDM.h"
#include "model_CDM.h"
#include "model_MRI.h"

// RaceSetup last — references functions defined in model headers above
#include "RaceSetup.h"
using namespace Rcpp;

// [[Rcpp::export]]
bool accumulatr_context_valid(SEXP context) {
  return TYPEOF(context) == EXTPTRSXP && R_ExternalPtrAddr(context) != nullptr;
}

bool AccumulatRBridgePlan::matches(const Rcpp::List& bridge, const ParamTable& table,
               const Rcpp::List& bound_definition) const {
    if (defaults != static_cast<SEXP>(bridge["defaults"]) ||
        sources != static_cast<SEXP>(bridge["source_names"]) ||
        bounds != static_cast<SEXP>(bound_definition) ||
        Rf_nrows(defaults) != table.base.nrow() ||
        XLENGTH(parameter_names) != table.base_names.size()) return false;
    for (R_xlen_t i = 0; i < XLENGTH(parameter_names); ++i) {
      if (STRING_ELT(parameter_names, i) != STRING_ELT(table.base_names, i)) return false;
    }
    return true;
}

const AccumulatRBridgePlan& accumulatr_bridge_plan(
    const Rcpp::List& bridge,
    const ParamTable& parameter_table,
    const Rcpp::List& bound_definition,
    const std::vector<BoundSpec>& bounds) {
  static SEXP cache_tag = Rf_install("AccumulatR_bridge_plan");
  SEXP pointer = Rf_getAttrib(bridge, cache_tag);
  if (pointer != R_NilValue && R_ExternalPtrAddr(pointer) != nullptr) {
    const auto& plan = *Rcpp::XPtr<AccumulatRBridgePlan>(pointer);
    if (plan.matches(bridge, parameter_table, bound_definition)) return plan;
  }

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
  Rcpp::List owners = Rcpp::List::create(parameter_table.base_names, runtime, sources, bound_definition);
  Rcpp::XPtr<AccumulatRBridgePlan> plan(new AccumulatRBridgePlan{
    parameter_table.base_names, runtime, sources, bound_definition,
    std::move(bindings), std::move(active_bounds)}, true, R_NilValue, owners);
  // Private derived metadata; serialization clears the pointer, not the recipe.
  Rf_setAttrib(bridge, cache_tag, plan);
  return *plan;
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


// =============================================================================
// PipelineCache — pre-computed specs and masks for the parameter pipeline
// =============================================================================

struct PipelineCache {
  std::unordered_set<std::string> postmap_param_set;
  std::vector<TransformSpec>      postmap_specs;
  std::vector<TransformSpec>      premap_specs;       // empty if no premap trend
  std::vector<TransformSpec>      pretransform_specs; // empty if no pretransform trend

  Rcpp::LogicalVector mask_premap;          // regular premap designs
  Rcpp::LogicalVector mask_premap_reparam;  // reparam targets that are premap
  Rcpp::LogicalVector mask_map;             // regular main designs
  Rcpp::LogicalVector mask_reparam;         // reparam in main step
};

PipelineCache make_pipeline_cache(
    const ParamTable& param_table,
    const Rcpp::List& designs,
    const std::vector<TransformSpec>& transform_specs,
    TrendRuntime* trend_runtime_ptr)
{
  static const std::unordered_set<std::string> empty_set;

  PipelineCache cache;

  const auto& premap_set       = trend_runtime_ptr ? trend_runtime_ptr->premap_trend_params()       : empty_set;
  const auto& pretransform_set = trend_runtime_ptr ? trend_runtime_ptr->pretransform_trend_params() : empty_set;

  cache.postmap_param_set = param_names_excluding(param_table, { &premap_set, &pretransform_set });
  cache.postmap_specs     = filter_specs_by_param_set(param_table, transform_specs, cache.postmap_param_set);

  if (trend_runtime_ptr && trend_runtime_ptr->has_premap()) {
    cache.premap_specs = filter_specs_by_param_set(param_table, transform_specs, premap_set);
  }
  if (trend_runtime_ptr && trend_runtime_ptr->has_pretransform()) {
    cache.pretransform_specs = filter_specs_by_param_set(param_table, transform_specs, pretransform_set);
  }

  Rcpp::CharacterVector dnames = designs.names();
  const int n_designs = dnames.size();

  // Figure out which parameters are *targets* for reparameterisations
  std::unordered_set<std::string> reparam_set;
  for (int i = 0; i < n_designs; ++i) {
    Rcpp::RObject dm = designs[i];
    Rcpp::RObject pd_attr = dm.attr("parameter_design");
    if (!Rf_isNull(pd_attr) && Rcpp::as<bool>(pd_attr)) {
      reparam_set.insert(Rcpp::as<std::string>(dnames[i]));
    }
  }

  cache.mask_premap         = Rcpp::LogicalVector(n_designs, false);
  cache.mask_premap_reparam = Rcpp::LogicalVector(n_designs, false);
  cache.mask_map            = Rcpp::LogicalVector(n_designs, false);
  cache.mask_reparam        = Rcpp::LogicalVector(n_designs, false);

  if (trend_runtime_ptr && trend_runtime_ptr->has_premap()) {
    Rcpp::LogicalVector base_premap = trend_runtime_ptr->premap_design_mask(designs);
    const auto& premap_pars = trend_runtime_ptr->premap_trend_params();

    for (int i = 0; i < n_designs; ++i) {
      std::string nm = Rcpp::as<std::string>(dnames[i]);
      bool is_rep = (reparam_set.count(nm) > 0);
      bool is_pre = base_premap[i] || (is_rep && premap_pars.count(nm) > 0);

      if      ( is_rep &&  is_pre) cache.mask_premap_reparam[i] = true;
      else if (!is_rep &&  is_pre) cache.mask_premap[i]         = true;
      else if ( is_rep && !is_pre) cache.mask_reparam[i]        = true;
      else                         cache.mask_map[i]            = true;
    }
  } else {
    for (int i = 0; i < n_designs; ++i) {
      std::string nm = Rcpp::as<std::string>(dnames[i]);
      bool is_rep = (reparam_set.count(nm) > 0);
      if (is_rep) cache.mask_reparam[i] = true;
      else        cache.mask_map[i]     = true;
    }
  }

  return cache;
}


// =============================================================================
// PipelineContext — live runtime state, owns objects for the particle loop lifetime
// =============================================================================

struct PipelineContext {
  Rcpp::NumericMatrix            particle_matrix;   // after pretransform + constants
  ParamTable                     param_table;
  std::vector<TransformSpec>     transform_specs;
  std::unique_ptr<TrendPlan>     trend_plan;
  std::unique_ptr<TrendRuntime>  trend_runtime;
  Rcpp::CharacterVector          keep_names;
  std::vector<int>               pm_col_to_base_idx;
};

PipelineContext make_pipeline_context(
    Rcpp::NumericMatrix particle_matrix,
    const Rcpp::DataFrame& data,
    const Rcpp::NumericVector& constants,
    const Rcpp::List& designs,
    const Rcpp::List& transforms,
    const Rcpp::List& pretransforms,
    const Rcpp::Nullable<Rcpp::List>& trend)
{
  PipelineContext ctx;

  // 1. Pre-transform
  std::vector<TransformSpec> t_specs = make_transform_specs_matrix(particle_matrix, pretransforms);
  ctx.particle_matrix = c_do_transform_matrix(particle_matrix, t_specs);

  // 2. Append constants
  bool has_constants = !(constants.size() == 1 && Rcpp::NumericVector::is_na(constants[0]));
  if (has_constants) {
    ctx.particle_matrix = add_constants_columns(ctx.particle_matrix, constants);
  }

  // 3. Build ParamTable from first particle
  Rcpp::NumericVector p_vector = ctx.particle_matrix(0, Rcpp::_);
  p_vector.attr("names") = colnames(ctx.particle_matrix);
  ctx.param_table = ParamTable::from_p_vector_and_designs(p_vector, designs, data.nrow());

  // 4. Transform specs
  ctx.transform_specs = make_transform_specs_pt(ctx.param_table, transforms);

  // 5. Trend objects and keep_names
  if (!trend.isNull()) {
    ctx.trend_plan.reset(new TrendPlan(Rcpp::List(trend.get()), data));
    ctx.trend_runtime.reset(new TrendRuntime(*ctx.trend_plan));
    ctx.trend_runtime->bind_all_to_paramtable(ctx.param_table);

    Rcpp::CharacterVector dnames = designs.names();
    const auto& trend_params = ctx.trend_runtime->all_trend_params();
    ctx.keep_names = names_excluding(dnames, { &trend_params });
  } else {
    ctx.keep_names = designs.names();
  }

  // 6. Column-index lookup: particle matrix column -> ParamTable base index
  Rcpp::CharacterVector pm_names = colnames(ctx.particle_matrix);
  ctx.pm_col_to_base_idx.assign(pm_names.size(), -1);
  for (int j = 0; j < pm_names.size(); ++j) {
    std::string nm = Rcpp::as<std::string>(pm_names[j]);
    auto it = ctx.param_table.name_to_base_idx.find(nm);
    if (it != ctx.param_table.name_to_base_idx.end()) {
      ctx.pm_col_to_base_idx[j] = it->second;
    }
  }

  return ctx;
}

// [[Rcpp::export]]
Rcpp::NumericMatrix do_transform(Rcpp::NumericMatrix pars, Rcpp::List transform) {
  // Build the specs for these parameters
  std::vector<TransformSpec> specs = make_transform_specs_matrix(pars, transform);
  // Apply transformation in place and return
  return c_do_transform_matrix(pars, specs);
}


// =============================================================================
// run_pars_pipeline — runs steps 3-7 in place on param_table
// =============================================================================

void run_pars_pipeline(ParamTable& param_table,
                       const Rcpp::List& designs,
                       TrendRuntime* trend_runtime,
                       const PipelineCache& cache)
{
  if (trend_runtime) {
    // 0) Ensure kernels are reset
    trend_runtime->reset_all_kernels();
  }

  // 1) Premap trends: MAP premap trend parameters, TRANSFORM them, RUN kernels+bases
  if (trend_runtime && trend_runtime->has_premap()) {
    param_table.map_from_designs(designs, cache.mask_premap);
    param_table.map_from_designs(designs, cache.mask_premap_reparam);
    if (!cache.premap_specs.empty()) {
      c_do_transform_pt(param_table, cache.premap_specs);
    }
    for (BaseRuntime& base : trend_runtime->premap_bases) {
      trend_runtime->apply_base(base, param_table);
    }
  }

  // 2) Map designs for remaining parameters
  param_table.map_from_designs(designs, cache.mask_map);
  param_table.map_from_designs(designs, cache.mask_reparam);

  // 3) Pretransform trends: TRANSFORM pretransform trend parameters, RUN kernels+bases
  if (trend_runtime && trend_runtime->has_pretransform()) {
    if (!cache.pretransform_specs.empty()) {
      c_do_transform_pt(param_table, cache.pretransform_specs);
    }
    for (BaseRuntime& base : trend_runtime->pretransform_bases) {
      trend_runtime->apply_base(base, param_table);
    }
  }

  // 4) Transforms for all parameters excluding trend pars used so far
  c_do_transform_pt(param_table, cache.postmap_specs);

  // 5) Posttransform trends
  if (trend_runtime && trend_runtime->has_posttransform()) {
    for (BaseRuntime& base : trend_runtime->posttransform_bases) {
      trend_runtime->apply_base(base, param_table);
    }
  }
}

// =============================================================================
// Extractors — call after run_pars_pipeline
// =============================================================================

NumericMatrix get_pars_matrix(ParamTable& param_table,
                              const Rcpp::CharacterVector& keep_names)
{
  return param_table.materialize_by_param_names(keep_names);
}

NumericMatrix get_all_pars(ParamTable& param_table)
{
  return param_table.materialize();
}

NumericMatrix get_covariate_matrix(ParamTable& param_table,
                                   TrendRuntime* trend_runtime,
                                   const std::vector<int>& kernel_output_codes)
{
  if (!trend_runtime) {
    Rcpp::stop("return_kernel_matrix/return_covariate_matrix requested but no trend was provided");
  }
  std::vector<int> codes = kernel_output_codes;
  if (codes.empty()) codes.push_back(1);  // default: main trajectory
  return trend_runtime->all_kernel_outputs(param_table, codes);
}


// =============================================================================
// Likelihood functions — Call within calc_ll branches
// =============================================================================

double c_log_likelihood_race(ParamTable& pt,
                             const RaceModelSetup& setup,
                             const NumericVector& rts,
                             const LogicalVector& winner,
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
  //
  //   // setup.fill_both() refers to gather-scatter implementations.
  //   // on linux/x86, this is significantly faster. macOS/arm64 doesn't care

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
        // lr_all guarantees that ok_ptr are the same value for all accumulators in a trial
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
  return [rts, winner, expand, n_acc, min_ll, setup, idx_win = std::move(idx_win),
          idx_los = std::move(idx_los), ll_row, ll_trial,
          scratch = std::move(scratch)](ParamTable& table, std::vector<int>& ok) mutable {
    lr_all(ok, n_acc);
    std::fill(ll_row.begin(), ll_row.end(), 1.0);
    return c_log_likelihood_race(table, setup, rts, winner, ok, idx_win, idx_los,
                                 expand, min_ll, n_acc, ll_row, ll_trial, scratch);
  };
}


// Mirror of c_log_likelihood_DDM but for CDM (R is numeric angle)
double c_log_likelihood_CDM(NumericMatrix pars, DataFrame data,
                                   const int n_trials, IntegerVector expand,
                                   double min_ll, const std::vector<int>& is_ok){
  NumericVector rts = data["rt"]; // numeric
  NumericVector Rs  = data["R"];  // numeric angles
  CharacterVector dnames = data.names();
  const bool has_R2 = sum(contains(dnames, "R2")) == 1;
  const bool has_R3 = sum(contains(dnames, "R3")) == 1;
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
  lls_exp = c_expand(lls, expand); // decompress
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
  lls_exp = c_expand(lls, expand);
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
  lls_exp = c_expand(lls, expand);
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

  // lls_exp = c_expand(lls, expand); // decompress
  // // lls_exp = lls;
  // lls_exp[is_na(lls_exp)] = min_ll;
  // lls_exp[is_infinite(lls_exp)] = min_ll;
  // lls_exp[lls_exp < min_ll] = min_ll;
  // return(sum(lls_exp));
  // More SIMD-friendly == faster
  // decompress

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

  NumericVector ll_exp = c_expand(ll_trial, expand);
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

  NumericVector ll_exp = c_expand(ll_trial, expand);
  ll_exp[is_na(ll_exp)] = min_ll;
  ll_exp[is_infinite(ll_exp)] = min_ll;
  ll_exp[ll_exp < min_ll] = min_ll;
  return sum(ll_exp);
}



// [[Rcpp::export]]
NumericVector calc_ll(NumericMatrix particle_matrix, DataFrame data, NumericVector constants,
                      List designs, String type, List bounds, List transforms, List pretransforms,
                      CharacterVector p_types, double min_ll,
                      Rcpp::Nullable<Rcpp::List> trend = R_NilValue,
                      Rcpp::Nullable<Rcpp::List> accumulatr_context = R_NilValue) {
  const int n_particles = particle_matrix.nrow();
  const int n_trials    = data.nrow();

  NumericVector  lls(n_particles);
  std::vector<int> is_ok(n_trials, 1);

  // Shared setup -- context holds the param_table as well as designs, constants, trend etc
  PipelineContext ctx = make_pipeline_context(particle_matrix, data, constants,
                                              designs, transforms, pretransforms, trend);
  TrendRuntime* trend_runtime_ptr = ctx.trend_runtime ? ctx.trend_runtime.get() : nullptr;

  // Bounds — built once from structure, not values
  NumericMatrix   minmax   = bounds["minmax"];
  CharacterVector mm_names = colnames(minmax);
  std::vector<BoundSpec> bound_specs = make_bound_specs_pt(minmax, mm_names, ctx.param_table, bounds);

  PipelineCache cache = make_pipeline_cache(ctx.param_table, designs,
                                            ctx.transform_specs, trend_runtime_ptr);


  // -----------------------------------------------------------------------
  // AccumulatR
  // -----------------------------------------------------------------------
  if (type == "AccumulatR") {
    if (accumulatr_context.isNull()) {
      Rcpp::stop("AccumulatR likelihood context is missing");
    }
    Rcpp::List likelihood_context(accumulatr_context);
    SEXP native_context = likelihood_context["native"];
    Rcpp::List bridge = likelihood_context["bridge"];
    const auto& bridge_plan = accumulatr_bridge_plan(bridge, ctx.param_table, bounds, bound_specs);
    Rcpp::NumericMatrix runtime = Rcpp::clone(Rcpp::NumericMatrix(bridge["defaults"]));
    Rcpp::IntegerVector trial_counts = likelihood_context["trial_counts"];
    const int accumulatr_trials = trial_counts.size();
    if (accumulatr_trials == 0 ||
        runtime.nrow() % accumulatr_trials != 0) {
      Rcpp::stop("AccumulatR parameter rows do not form complete trial blocks");
    }
    const int rows_per_trial = runtime.nrow() / accumulatr_trials;
    Rcpp::NumericVector trial_loglik(accumulatr_trials);
    Rcpp::LogicalVector trial_ok(accumulatr_trials);
    const auto evaluate_accumulatr = accumulatr::loglik_trials_ccallable();

    for (int i = 0; i < n_particles; ++i) {
      std::fill(is_ok.begin(), is_ok.end(), 1);
      if (i > 0) {
        ctx.param_table.fill_from_particle_row(
          ctx.particle_matrix, i, ctx.pm_col_to_base_idx);
      }
      run_pars_pipeline(ctx.param_table, designs, trend_runtime_ptr, cache);
      const bool all_valid =
        c_do_bound_pt(ctx.param_table, bridge_plan.active_bounds, is_ok);
      fill_accumulatr_runtime_parameters(ctx.param_table, bridge_plan, runtime);
      if (!all_valid) {
        prepare_accumulatr_trial_ok(is_ok, rows_per_trial, trial_ok);
      }
      evaluate_accumulatr(
        native_context,
        runtime,
        data,
        all_valid ? R_NilValue : static_cast<SEXP>(trial_ok),
        min_ll,
        trial_loglik.begin());

      double total = 0.0;
      for (int trial = 0; trial < accumulatr_trials; ++trial) {
        total += trial_loglik[trial] * trial_counts[trial];
      }
      lls[i] = total;
    }

  // -----------------------------------------------------------------------
  // DDM
  // -----------------------------------------------------------------------
  } else if (type == "DDM") {
    IntegerVector expand = data.attr("expand");
    for (int i = 0; i < n_particles; ++i) {
      std::fill(is_ok.begin(), is_ok.end(), 1);
      if (i > 0) ctx.param_table.fill_from_particle_row(ctx.particle_matrix, i, ctx.pm_col_to_base_idx);
      run_pars_pipeline(ctx.param_table, designs, trend_runtime_ptr, cache);
      c_do_bound_pt(ctx.param_table, bound_specs, is_ok);
      NumericMatrix pars = get_pars_matrix(ctx.param_table, ctx.keep_names);
      lls[i] = c_log_likelihood_DDM(pars, data, n_trials, expand, min_ll, is_ok);
    }
  } else if(type == "CDM"){
    IntegerVector expand = data.attr("expand");
    for (int i = 0; i < n_particles; ++i) {
      std::fill(is_ok.begin(), is_ok.end(), 1);
      if (i > 0) ctx.param_table.fill_from_particle_row(ctx.particle_matrix, i, ctx.pm_col_to_base_idx);
      run_pars_pipeline(ctx.param_table, designs, trend_runtime_ptr, cache);
      c_do_bound_pt(ctx.param_table, bound_specs, is_ok);
      NumericMatrix pars = get_pars_matrix(ctx.param_table, ctx.keep_names);
      lls[i] = c_log_likelihood_CDM(pars, data, n_trials, expand, min_ll, is_ok);
    }
  } else if(type == "PSDM"){
    IntegerVector expand = data.attr("expand");
    for (int i = 0; i < n_particles; ++i) {
      std::fill(is_ok.begin(), is_ok.end(), 1);
      if (i > 0) ctx.param_table.fill_from_particle_row(ctx.particle_matrix, i, ctx.pm_col_to_base_idx);
      run_pars_pipeline(ctx.param_table, designs, trend_runtime_ptr, cache);
      c_do_bound_pt(ctx.param_table, bound_specs, is_ok);
      NumericMatrix pars = get_pars_matrix(ctx.param_table, ctx.keep_names);
      lls[i] = c_log_likelihood_PSDM(pars, data, n_trials, expand, min_ll, is_ok);
    }
  } else if(type == "PHSDM"){
    IntegerVector expand = data.attr("expand");
    for (int i = 0; i < n_particles; ++i) {
      std::fill(is_ok.begin(), is_ok.end(), 1);
      if (i > 0) ctx.param_table.fill_from_particle_row(ctx.particle_matrix, i, ctx.pm_col_to_base_idx);
      run_pars_pipeline(ctx.param_table, designs, trend_runtime_ptr, cache);
      c_do_bound_pt(ctx.param_table, bound_specs, is_ok);
      NumericMatrix pars = get_pars_matrix(ctx.param_table, ctx.keep_names);
      lls[i] = c_log_likelihood_PHSDM(pars, data, n_trials, expand, min_ll, is_ok);
    }
  } else if(type == "ORDERED_PROBIT" || type == "ORDERED_LOGIT"){
    IntegerVector expand = data.attr("expand");
    IntegerVector lR = data["lR"];
    const int n_lR = unique(lR).length();
    const bool is_probit = (type == "ORDERED_PROBIT");
    for (int i = 0; i < n_particles; ++i) {
      std::fill(is_ok.begin(), is_ok.end(), 1);
      // Fill from particle row
      if (i > 0) ctx.param_table.fill_from_particle_row(ctx.particle_matrix, i, ctx.pm_col_to_base_idx);
      // Run parameter mapping pipeline
      run_pars_pipeline(ctx.param_table, designs, trend_runtime_ptr, cache);
      // This one still requires a Rcpp::NumericMatrix, can't operate on the param_table directly
      NumericMatrix pars = get_pars_matrix(ctx.param_table, ctx.keep_names);
      c_do_bound_pt(ctx.param_table, bound_specs, is_ok);  // Do bound in-place
      lr_all(is_ok, n_lR);   // also in-place
      lls[i] = c_log_likelihood_ordered(pars, data, n_lR, expand, min_ll, is_ok, is_probit);
    }
  } else if(type == "MULTINOMIAL_LOGIT"){
    IntegerVector expand = data.attr("expand");
    IntegerVector lR = data["lR"];
    const int n_lR = unique(lR).length();
    for (int i = 0; i < n_particles; ++i) {
      std::fill(is_ok.begin(), is_ok.end(), 1);
      // Fill from particle row
      if (i > 0) ctx.param_table.fill_from_particle_row(ctx.particle_matrix, i, ctx.pm_col_to_base_idx);
      // Run parameter mapping pipeline
      run_pars_pipeline(ctx.param_table, designs, trend_runtime_ptr, cache);
      // This one still requires a Rcpp::NumericMatrix, can't operate on the param_table directly
      NumericMatrix pars = get_pars_matrix(ctx.param_table, ctx.keep_names);
      c_do_bound_pt(ctx.param_table, bound_specs, is_ok);  // Do bound in-place
      lr_all(is_ok, n_lR);   // also in-place
      lls[i] = c_log_likelihood_multinomial_logit(pars, data, n_lR, expand, min_ll, is_ok);
    }
  // -----------------------------------------------------------------------
  // MRI / MRI_AR1
  // -----------------------------------------------------------------------
  } else if (type == "MRI" || type == "MRI_AR1") {
    int n_pars = p_types.length();
    NumericVector y = extract_y(data);
    const bool is_ar1 = (type == "MRI_AR1");
    for (int i = 0; i < n_particles; ++i) {
      std::fill(is_ok.begin(), is_ok.end(), 1);
      // Fill from particle row
      if (i > 0) ctx.param_table.fill_from_particle_row(ctx.particle_matrix, i, ctx.pm_col_to_base_idx);
      // Run parameter mapping pipeline
      run_pars_pipeline(ctx.param_table, designs, trend_runtime_ptr, cache);
      // This one still requires a Rcpp::NumericMatrix, can't operate on the param_table directly
      NumericMatrix pars = get_pars_matrix(ctx.param_table, ctx.keep_names);
      c_do_bound_pt(ctx.param_table, bound_specs, is_ok);  // Do bound in-place
      lls[i] = is_ar1 ? c_log_likelihood_MRI_white(pars, y, is_ok, n_trials, n_pars, min_ll)
        : c_log_likelihood_MRI(pars, y, is_ok, n_trials, n_pars, min_ll);
      }
  // -----------------------------------------------------------------------
  // Race models (RDM, LBA, LNR)
  // -----------------------------------------------------------------------
  } else {
    NativeRaceEvaluator evaluate = prepare_native_race(std::string(type.get_cstring()), data,
                                                       ctx.param_table, min_ll);
    for (int i = 0; i < n_particles; ++i) {
      if (i > 0) ctx.param_table.fill_from_particle_row(ctx.particle_matrix, i, ctx.pm_col_to_base_idx);
      run_pars_pipeline(ctx.param_table, designs, trend_runtime_ptr, cache);
      c_do_bound_pt(ctx.param_table, bound_specs, is_ok);
      lls[i] = evaluate(ctx.param_table, is_ok);
    }
  }

  return lls;
}


// [[Rcpp::export]]
List get_pars_c_wrapper(NumericMatrix particle_matrix,
                        DataFrame data,
                        NumericVector constants,
                        List designs,
                        List bounds,
                        List transforms,
                        List pretransforms,
                        Rcpp::Nullable<Rcpp::List> trend = R_NilValue,
                        bool return_kernel_matrix = false,
                        bool return_all_pars = false,
                        IntegerVector kernel_output_codes = 1)
{
  if (Rf_isNull(colnames(particle_matrix))) {
    stop("p_matrix must have column names for pretransforms/transform specs");
  }
  const int n_trials    = data.nrow();
  const int n_particles = particle_matrix.nrow();
  const bool has_lR     = (sum(contains(data.names(), "lR")) == 1);
  const int n_lR        = has_lR ? unique(IntegerVector(data["lR"])).length() : 1;

  if (trend.isNull()) {
    if (return_kernel_matrix)
      stop("return_kernel_matrix requested but no trend was provided");
    List specification = List::create(_["designs"] = designs, _["p_types"] = designs.names(),
      _["constants"] = constants, _["bound"] = bounds, _["transform"] = transforms,
      _["pre_transform"] = pretransforms);
    return map_parameters_byom(particle_matrix, specification, n_trials, n_lR, return_all_pars);
  }

  // Shared setup
  PipelineContext ctx = make_pipeline_context(particle_matrix, data, constants,
                                              designs, transforms, pretransforms, trend);
  TrendRuntime* trend_runtime_ptr = ctx.trend_runtime ? ctx.trend_runtime.get() : nullptr;

  // Pipeline cache (built once, reused across particles)
  PipelineCache cache = make_pipeline_cache(ctx.param_table, designs,
                                            ctx.transform_specs, trend_runtime_ptr);

  // kernel_output_codes: IntegerVector -> std::vector<int>
  std::vector<int> kernel_codes(kernel_output_codes.begin(), kernel_output_codes.end());

  NumericMatrix   minmax   = bounds["minmax"];
  CharacterVector mm_names = colnames(minmax);
  std::vector<BoundSpec> bound_specs = make_bound_specs_pt(minmax, mm_names, ctx.param_table, bounds);
  std::vector<int> is_ok(n_trials, 1);

  List result(n_particles);

  for (int i = 0; i < n_particles; ++i) {
    // Update param_table for this particle (skip refill on first particle)
    if (i > 0) ctx.param_table.fill_from_particle_row(ctx.particle_matrix, i, ctx.pm_col_to_base_idx);
    run_pars_pipeline(ctx.param_table, designs, trend_runtime_ptr, cache);

    std::fill(is_ok.begin(), is_ok.end(), 1);
    c_do_bound_pt(ctx.param_table, bound_specs, is_ok);
    if(n_lR > 1) lr_all(is_ok, n_lR);

    // Convert is_ok to LogicalVector for the attribute
    LogicalVector ok_attr(is_ok.begin(), is_ok.end());
    // Extract and store
    NumericMatrix mat;
    if (return_kernel_matrix) {
      mat = get_covariate_matrix(ctx.param_table, trend_runtime_ptr, kernel_codes);
    } else if (return_all_pars) {
      mat = get_all_pars(ctx.param_table);
    } else {
      mat = get_pars_matrix(ctx.param_table, ctx.keep_names);
    }

    mat.attr("ok") = ok_attr;
    result[i] = mat;
  }

  return result;
}
