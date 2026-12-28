#include <Rcpp.h>
#include <map>
#include <memory>
#include <AccumulatR/api.hpp>
#include <byom/api.hpp>
#include <byom/mapping_api.hpp>
#include <byom/latent.hpp>
#include "likelihood_bridge.h"
#include "trend_mapping.hpp"
#include "simulation.hpp"
#include "custom.hpp"
#include "trial_rules.hpp"
#include <EMC2/trend.hpp>

using namespace Rcpp;

namespace {

std::vector<byom::LinkTransform> mapping_links(const CharacterVector& names,
                                              const List& definition) {
  std::vector<byom::LinkTransform> result(names.size());
  if (!definition.containsElementNamed("func")) return result;
  CharacterVector functions = definition["func"];
  CharacterVector function_names = functions.names();
  if (function_names.size() != functions.size()) stop("Parameter transforms must be named");
  NumericVector lower = definition["lower"], upper = definition["upper"];
  for (int i = 0; i < functions.size(); ++i) {
    std::string name = as<std::string>(function_names[i]);
    std::string function = as<std::string>(functions[i]);
    if (function != "identity" && function != "exp" && function != "pnorm")
      stop("Unsupported EMC2 parameter transform '%s'", function.c_str());
    for (int j = 0; j < names.size(); ++j) {
      if (as<std::string>(names[j]) != name) continue;
      if (function == "identity") continue;
      auto& link = result[j];
      link.link = function == "exp" ? byom::Link::Exp : byom::Link::Probit;
      link.offset = lower.containsElementNamed(name.c_str()) ? as<double>(lower[name]) : 0.0;
      if (function == "pnorm")
        link.scale = (upper.containsElementNamed(name.c_str()) ? as<double>(upper[name]) : 1.0) - link.offset;
    }
  }
  return result;
}

// The same plan feeds fitting, reporting and sequential simulation.
struct PreparedMapping {
  byom::MappingPlan plan;
  byom::Marginal latent;
  byom::Vec coefficients;
  std::vector<BoundSpec> bounds;
  byom::MappingScratch scratch;
  byom::Mat parameters;

  PreparedMapping(const DataFrame& data, const List& specification,
                  const CharacterVector& coefficient_names, std::vector<TrendOutput>* record = nullptr) {
    const auto& api = byom::mapping_api();
    const int rows = data.nrows();
    List designs = specification["designs"];
    CharacterVector parameter_names = specification["p_types"];
    if (parameter_names.size() != designs.size())
      stop("Every native parameter must have an observation design");
    std::vector<std::string> input_names = as<std::vector<std::string>>(coefficient_names);
    std::vector<byom::LinkTransform> coefficient_links = mapping_links(
      coefficient_names, List(specification["pre_transform"]));

    NumericVector constants;
    SEXP constant_definition = specification["constants"];
    if (!Rf_isNull(constant_definition)) constants = as<NumericVector>(constant_definition);
    CharacterVector constant_names;
    if (constants.size()) {
      if (Rf_isNull(constants.attr("names"))) stop("Native likelihood constants must be named");
      constant_names = constants.names();
    }
    coefficients = byom::Vec::Zero(coefficient_names.size() + constants.size());
    for (int j = 0; j < constants.size(); ++j) {
      input_names.push_back(as<std::string>(constant_names[j]));
      coefficients[coefficient_names.size() + j] = constants[j];
      coefficient_links.push_back({}); // Constants bypass coefficient pretransforms.
    }

    std::vector<byom::ParameterDesign> observation_designs;
    for (const auto& name : as<std::vector<std::string>>(parameter_names)) {
      if (!designs.containsElementNamed(name.c_str()))
        stop("Missing observation design for parameter '%s'", name.c_str());
      NumericMatrix matrix = designs[name];
      if (matrix.nrow() != rows)
        stop("Observation design rows do not match the likelihood data");
      std::vector<std::string> columns;
      if (matrix.ncol()) columns = as<std::vector<std::string>>(colnames(matrix));
      byom::Mat values = Eigen::Map<const byom::Mat>(matrix.begin(), rows, matrix.ncol());
      observation_designs.push_back({name, std::move(columns), std::move(values)});
    }
    List transforms = specification["transform"];
    plan = api.create(input_names, observation_designs, mapping_links(parameter_names, transforms),
                      coefficient_links);
    if (transforms.containsElementNamed("derived")) api.derive(&plan, transforms["derived"]);
    if (specification.containsElementNamed("trend") && !Rf_isNull(specification["trend"]))
      append_trends(plan, as<List>(specification["trend"]), data, record);
    if (transforms.containsElementNamed("post_transform")) {
      NumericMatrix weights = transforms["post_transform"];
      plan.operations.push_back(byom::post_transform_operation(
        as<std::vector<std::string>>(colnames(weights)),
        Eigen::Map<const byom::Mat>(weights.begin(), weights.nrow(), weights.ncol())));
    }
    if (specification.containsElementNamed("output_rows") && !Rf_isNull(specification["output_rows"]))
      plan.output_rows = as<std::vector<int>>(specification["output_rows"]);
    latent.attach(plan, specification, data);
    api.compile(&plan);
    latent.bind(plan);
    if (!record) {
      bounds = prepare_bounds(plan.output_names, List(specification["bound"]));
      for (auto& bound : bounds) bound.groups = api.output_groups(&plan, bound.col_idx);
    }
  }

  // Standalone mapping only. During fitting BYOM owns the worker buffers.
  void prepare() {
    byom::mapping_api().prepare(&plan, scratch);
    parameters.resize(plan.output_count(), plan.output_names.size());
  }

  template<class Derived>
  void evaluate(const Eigen::MatrixBase<Derived>& candidate) {
    coefficients.head(candidate.size()) = candidate;
    byom::mapping_api().evaluate_into(&plan, coefficients, scratch, parameters.data());
  }
};

// Each worker reuses its AccumulatR workspace across participants with the same race.
struct RaceScratch {
  std::unique_ptr<accumulatr::LikelihoodWorkspace, void (*)(accumulatr::LikelihoodWorkspace*)> workspace;
  byom::Mat runtime_gradient;

  RaceScratch(const accumulatr::LikelihoodAPI& api, const accumulatr::PreparedLikelihood* plan)
    : workspace(api.workspace(plan), api.destroy_workspace) {}
};
using RaceWorkers = std::vector<RaceScratch>;
using RacePools = std::map<SEXP, std::shared_ptr<RaceWorkers>>;

class ConditionalLikelihood {
  struct Worker {
    std::vector<int> row_ok, trial_ok;
    NativeEvaluator native;
    byom::Mat runtime;
  };
  std::vector<Worker> workers_{1};
  std::vector<BoundSpec> bounds_;
  std::vector<int> weight_columns_;
  AccumulatRBridgePlan bridge_;
  const accumulatr::LikelihoodAPI* accumulatr_ = nullptr;
  std::unique_ptr<accumulatr::PreparedLikelihood,
    void (*)(accumulatr::PreparedLikelihood*)> race_{nullptr, nullptr};
  std::shared_ptr<RaceWorkers> race_workers_;
  int block_;

public:
  ConditionalLikelihood(const DataFrame& data, const List& specification, PreparedMapping& mapping,
                        int trials, double floor, RacePools& pools)
    : block_(as<int>(specification["block"])) {
    auto& worker = workers_.front();
    worker.row_ok.resize(data.nrows());
    bounds_ = std::move(mapping.bounds);
    const std::string type = as<std::string>(specification["c_name"]);
    if (type != "AccumulatR") {
      worker.native = type == "CUSTOM" ? emc2::custom_likelihood(specification["custom"], data)
        : prepare_native_likelihood(type, data, mapping.plan.output_names, bounds_);
      return;
    }
    List context = specification["accumulatr_context"];
    SEXP native_context = context["native"];
    if (TYPEOF(native_context) != EXTPTRSXP || !R_ExternalPtrAddr(native_context))
      stop("AccumulatR likelihood context is missing");
    List recipe = context["bridge"];
    const bool independent = as<bool>(context["independent_race"]);
    bridge_ = prepare_accumulatr_bridge(recipe, mapping.plan, bounds_, independent);
    NumericMatrix defaults = recipe["defaults"];
    if (defaults.nrow() != trials * block_) stop("Incomplete AccumulatR trial blocks");
    worker.runtime = Eigen::Map<const byom::Mat>(defaults.begin(), defaults.nrow(), defaults.ncol());
    worker.trial_ok.resize(trials);
    CharacterVector columns = colnames(defaults);
    for (int j = 2; j < defaults.ncol(); ++j) {
      std::string name = as<std::string>(columns[j]);
      bool slot = name.size() > 1 && name[0] == 'p' &&
        name.find_first_not_of("0123456789", 1) == std::string::npos;
      if (!slot) weight_columns_.push_back(j);
    }
    accumulatr_ = &accumulatr::likelihood_api();
    auto prepare = independent ? accumulatr::prepare_independent_race : accumulatr_->prepare;
    race_ = decltype(race_)(prepare(native_context, data, defaults.nrow(), defaults.ncol(), floor),
                            accumulatr_->destroy);
    auto& pool = pools[native_context];
    if (!pool) pool = std::make_shared<RaceWorkers>();
    race_workers_ = pool;
  }

  bool differentiable() const { return accumulatr_ != nullptr; }

  void prepare(int slots) {
    workers_.resize(slots, workers_.front());
    if (accumulatr_) while (int(race_workers_->size()) < slots)
      race_workers_->emplace_back(*accumulatr_, race_.get());
  }

  void evaluate(const byom::ObservationBatch& batch, const byom::Mat& parameters,
                std::vector<double>& ll, byom::Mat* derivative) {
    auto& w = workers_[batch.worker];
    bool valid = check_bounds(parameters, bounds_, w.row_ok);
    if (!accumulatr_) {
      if (batch.finished) {
        for (int i = 0; i < int(ll.size()); ++i)
          if (batch.finished[i]) std::fill_n(w.row_ok.data() + batch.offsets[i], block_, 0);
        valid = false;
      }
      w.native(parameters, w.row_ok, valid, ll);
      return;
    }
    fill_accumulatr_runtime_parameters(parameters, bridge_, w.runtime);
    if (!weight_columns_.empty()) for (int row = 0; row < w.runtime.rows(); row += block_) {
      double sum = 0;
      bool ok = true;
      for (int column : weight_columns_) {
        double value = w.runtime(row, column);
        ok = ok && std::isfinite(value) && value >= 0;
        sum += value;
      }
      if (!ok || sum > 1) { w.row_ok[row] = 0; valid = false; }
    }
    if (!valid || batch.finished) {
      for (int i = 0; i < int(ll.size()); ++i) {
        int ok = !batch.finished || !batch.finished[i];
        if (!valid) for (int r = batch.offsets[i]; r < batch.offsets[i+1]; ++r) ok &= w.row_ok[r];
        w.trial_ok[i] = ok;
      }
      valid = false;
    }
    auto& scratch = (*race_workers_)[batch.worker];
    const int* ok = valid ? nullptr : w.trial_ok.data();
    if (!derivative) {
      accumulatr_->evaluate(race_.get(), scratch.workspace.get(), w.runtime.data(), ok, ll.data());
      return;
    }
    auto& g = scratch.runtime_gradient;
    g.resize(w.runtime.rows(), w.runtime.cols());
    accumulatr_->evaluate_gradient(race_.get(), scratch.workspace.get(), w.runtime.data(),
                                  ok, ll.data(), g.data());
    for (int row : bridge_.shifted) g(row, 1) -= g(row, 2);
    derivative->setZero();
    for (const auto& b : bridge_.bindings)
      for (int j = 0; j < b.length; ++j)
        derivative->data()[b.source + j] += g.data()[b.destination + j];
  }
};

} // namespace

// [[Rcpp::export]]
List map_parameters(NumericMatrix candidates, List designs, SEXP constants,
                    List bounds, List transforms, List pretransforms, DataFrame data,
                    Nullable<List> trend = R_NilValue, int responses = 1) {
  if (!designs.size()) stop("At least one parameter design is required");
  const int rows = NumericMatrix(designs[0]).nrow();
  if (rows < 1 || responses < 1 || rows % responses)
    stop("Parameter rows must form complete response blocks");
  CharacterVector coefficient_names;
  if (candidates.ncol()) coefficient_names = colnames(candidates);
  if (coefficient_names.size() != candidates.ncol()) stop("Coefficient columns must be named");
  List specification = List::create(_["designs"] = designs, _["p_types"] = designs.names(),
    _["constants"] = constants, _["bound"] = bounds, _["transform"] = transforms,
    _["pre_transform"] = pretransforms, _["trend"] = trend);
  PreparedMapping mapping(data, specification, coefficient_names);
  mapping.prepare();
  List result(candidates.nrow());
  std::vector<int> valid(rows);
  byom::Vec candidate(candidates.ncol());
  for (int row = 0; row < candidates.nrow(); ++row) {
    for (int column = 0; column < candidates.ncol(); ++column)
      candidate[column] = candidates(row, column);
    mapping.evaluate(candidate);
    check_bounds(mapping.parameters, mapping.bounds, valid);
    trial_bounds(valid, responses);
    NumericMatrix parameters(rows, mapping.parameters.cols());
    std::copy_n(mapping.parameters.data(), mapping.parameters.size(), parameters.begin());
    colnames(parameters) = CharacterVector(designs.names());
    parameters.attr("ok") = LogicalVector(valid.begin(), valid.end());
    result[row] = parameters;
  }
  return result;
}

static List trajectory_summary(NumericMatrix draws, double level) {
  const int n = draws.nrow(), cells = draws.ncol();
  if (level == 0) return List::create(_["draws"] = draws);
  NumericVector mean(cells), lower(cells), upper(cells);
  for (int j = 0; j < cells; ++j) {
    double* x = draws.begin() + R_xlen_t(j)*n;
    const double m = std::accumulate(x, x+n, 0.) / n;
    if (!std::isfinite(m)) {
      mean[j] = lower[j] = upper[j] = NA_REAL;
      continue;
    }
    auto quantile = [&](double p) {
      const double index = (n-1)*p;
      const int i = int(index);
      std::nth_element(x, x+i, x+n);
      if (index == i) return x[i];
      return x[i] + (index-i)*(*std::min_element(x+i+1, x+n)-x[i]);
    };
    mean[j] = m;
    lower[j] = quantile((1-level)/2);
    upper[j] = quantile((1+level)/2);
  }
  return List::create(_["mean"] = mean, _["lower"] = lower, _["upper"] = upper);
}

// Replay all requested kernel outputs in a single pass over each draw.
// [[Rcpp::export]]
List kernel_trajectories(NumericMatrix candidates, DataFrame data, List specification, double level) {
  std::vector<TrendOutput> outputs;
  PreparedMapping mapping(data, specification, colnames(candidates), &outputs);
  mapping.prepare();
  std::vector<NumericMatrix> draws;
  for (const auto& out : outputs)
    draws.emplace_back(candidates.nrow(), out.streams * out.width * (data.nrows() / out.stride));
  Eigen::Map<const byom::Mat> theta(candidates.begin(), candidates.nrow(), candidates.ncol());
  for (int d = 0; d < candidates.nrow(); ++d) {
    if (d % 256 == 0) checkUserInterrupt();
    mapping.evaluate(theta.row(d).transpose());
    const auto* src = mapping.parameters.data();
    for (size_t k = 0; k < outputs.size(); ++k) {
      auto& block = draws[k];
      for (int j = 0; j < block.ncol(); ++j, src += outputs[k].stride) block(d,j) = *src;
    }
  }
  List result;
  for (size_t k = 0; k < outputs.size(); ++k) {
    List values = trajectory_summary(draws[k], level);
    values.attr("width") = outputs[k].width;
    values.attr("stride") = outputs[k].stride;
    result[outputs[k].kernel] = values;
  }
  return result;
}

// R's RNG and the cognitive generators run on the calling thread.
// [[Rcpp::export]]
SEXP emc_simulator(Function generate, CharacterVector outcomes, IntegerVector observations,
                   IntegerVector sequence, List order) {
  SEXP callback = generate;
  auto simulator = std::make_unique<byom::Simulator>();
  simulator->outcomes = as<std::vector<std::string>>(outcomes);
  simulator->observations = as<std::vector<int>>(observations);
  simulator->sequence = as<std::vector<int>>(sequence);
  simulator->simulate = [callback, order](int f, const byom::Mat& candidates, byom::RNG&,
                                    const byom::Simulation& out) {
    NumericMatrix rows(candidates.rows(), candidates.cols(), candidates.data());
    List batch = Function(callback)(f + 1, rows);
    // Return chronological responses to their original likelihood factors.
    IntegerVector index;
    if (order.size()) index = order[f];
    for (int i = 0; i < batch.size(); ++i) {
      List trial = batch[i];
      for (int k = 0; k < out.columns.size(); ++k) {
        NumericVector values = as<NumericVector>(trial[k]);
        if (values.size() != out.observations) stop("Simulator returned an incomplete trial block");
        double* target = &out(i, 0, k);
        if (index.size()) for (int j = 0; j < out.observations; ++j) target[j] = values[index[j] - 1];
        else std::copy(values.begin(), values.end(), target);
      }
    }
  };
  XPtr<byom::Simulator> ptr(simulator.release(), true, Rf_install(byom::simulator_pointer_tag), callback);
  ptr.attr("class") = "byom_main_thread";
  return ptr;
}

// Compile each learner on the complete participant sequence before splitting
// its outputs across the observed combinations of grouping levels.
// [[Rcpp::export]]
SEXP emc_shared_kernels(DataFrame data, List specification, CharacterVector coefficients,
                        std::vector<int> varying) {
  PreparedMapping full(data, specification, coefficients);
  List trend = specification["trend"], kernels = trend["kernels"];
  CharacterVector ids = kernels.names();
  auto shared = std::make_unique<SharedKernels>();
  for (int k = 0; k < kernels.size(); ++k) {
    List kernel = kernels[k];
    if (!as<bool>(kernel["sequential"])) continue;
    auto id = as<std::string>(ids[k]);
    shared->emplace(id, byom::mapping_api().share(&full.plan, "kernel:" + id, varying));
  }
  return XPtr<SharedKernels>(shared.release(), true);
}

// [[Rcpp::export]]
SEXP emc_likelihood(List dadm_list, List specifications,
                    CharacterVector coefficient_names, double min_ll) {
  if (dadm_list.size() != specifications.size() || !dadm_list.size() ||
      !coefficient_names.size() || !std::isfinite(min_ll))
    stop("Invalid native likelihood preparation dimensions or likelihood floor");
  RacePools pools;
  byom::ObservationModel model;
  model.obs.floor = min_ll;
  model.obs.differentiable = true;
  model.factors.resize(dadm_list.size());
  using Kernels = std::vector<std::unique_ptr<ConditionalLikelihood>>;
  auto kernels = std::make_shared<Kernels>(dadm_list.size());
  for (int i = 0; i < dadm_list.size(); ++i) {
    if (Rf_isNull(specifications[i])) continue;
    List spec = specifications[i];
    DataFrame data(dadm_list[i]);
    PreparedMapping mapping(Rf_isNull(spec["history"]) ? data : as<DataFrame>(spec["history"]),
                            spec, coefficient_names);
    const auto counts = as<std::vector<int>>(data.attr("trial_counts"));
    auto& f = model.factors[i];
    if (!model.coefficients.size()) {
      model.coefficients = std::move(mapping.coefficients);
      model.obs.parameters = mapping.plan.output_names;
      if (mapping.latent.measurement) model.grid = std::make_unique<byom::Quadrature>(spec["measurement"]);
    }
    auto& kernel = (*kernels)[i];
    kernel = std::make_unique<ConditionalLikelihood>(data, spec, mapping, counts.size(), min_ll, pools);
    model.obs.differentiable &= kernel->differentiable();
    f.plan = std::move(mapping.plan);
    f.latent = std::move(mapping.latent);
    f.observations(byom::observation_offsets(spec, counts.size() * as<int>(spec["block"])), counts);
  }
  model.obs.prepare = [kernels](int slots) {
    for (auto& kernel : *kernels) if (kernel) kernel->prepare(slots);
  };
  model.obs.evaluate = [kernels](const byom::ObservationBatch& batch, const byom::Mat& parameters,
                                  std::vector<double>& ll, byom::Mat* derivative) {
    (*kernels)[batch.factor]->evaluate(batch, parameters, ll, derivative);
  };
  return byom::mapping_api().likelihood(std::move(model));
}

// [[Rcpp::export]]
bool emc_likelihood_valid(SEXP pointer) {
  return TYPEOF(pointer) == EXTPTRSXP && R_ExternalPtrAddr(pointer) &&
    R_ExternalPtrTag(pointer) == Rf_install(byom::likelihood_pointer_tag);
}

// [[Rcpp::export]]
SEXP emc_mapping(List data, List specifications, CharacterVector coefficients, List rows) {
  auto result = std::make_unique<byom::ObservationMapping>();
  IntegerVector groups;
  if (rows.hasAttribute("groups")) groups = rows.attr("groups");
  for (int g = 0; g < data.size(); ++g) {
    PreparedMapping mapping(as<DataFrame>(data[g]), as<List>(specifications[g]), coefficients);
    auto& plan = mapping.plan;
    auto natural = plan.output_names;
    for (auto& name : plan.output_names) name = "linear:" + name;
    plan.output_names.insert(plan.output_names.end(), natural.begin(), natural.end());
    byom::mapping_api().compile(&plan);
    result->plans.push_back(std::move(plan));
    result->rows.push_back(as<std::vector<int>>(rows[g]));
    for (int& row : result->rows.back()) --row;
    result->groups.push_back(groups.size() ? groups[g]-1 : g);
    result->coefficients = std::move(mapping.coefficients);
  }
  return XPtr<byom::ObservationMapping>(result.release(), true, Rf_install("byom_observation_mapping"));
}

// [[Rcpp::export]]
List simulate_parameters(NumericMatrix candidates, DataFrame data, List specification,
                         List model, Nullable<List> feedback, int rows_per_trial,
                         bool keep_parameters) {
  if (rows_per_trial < 1 || data.nrows() % rows_per_trial) stop("Incomplete simulation trial blocks");
  CharacterVector names = colnames(candidates);
  PreparedMapping mapping(data,specification,names);
  const auto& plan = mapping.plan;
  const auto& api = byom::mapping_api();
  byom::MappingCursor cursor;
  const bool batch = as<bool>(specification["batch"]);
  const bool dynamic = as<bool>(specification["dynamic"]);
  IntegerVector unit;
  if (!Rf_isNull(specification["trial_unit"])) unit = specification["trial_unit"];
  if (batch) mapping.prepare();
  else api.prepare_cursor(&plan,cursor);
  auto* signal = mapping.latent.signal(cursor);
  auto* chain = mapping.latent.states(cursor);
  TrialRules rules(as<List>(specification["rules"]));
  const int N = data.nrows(), T = N/rows_per_trial, P = plan.output_names.size();
  auto generator = model.containsElementNamed("custom") ? emc2::custom_simulator(model["custom"], data)
    : prepare_simulator(model,data,plan.output_names,rows_per_trial);
  if (generator.history && as<bool>(specification["observed"])) {
    List custom = model["custom"];
    const auto observed = emc2::columns(data, custom["outcomes"]);
    std::copy(observed->begin(), observed->end(), generator.history->data());
    generator.history.reset(); // The callback retains the recorded sequence.
  }
  auto index = [](const std::vector<std::string>& names, const std::string& name) {
    auto i = std::find(names.begin(),names.end(),name);
    return i == names.end() ? -1 : int(i-names.begin());
  };
  std::vector<std::string> input_names, output_names;
  byom::Mat initial_history(N,0), history, updated(rows_per_trial,0);
  emc_feedback update = nullptr;
  if (feedback.isNotNull()) {
    List f(feedback);
    input_names = as<std::vector<std::string>>(f["inputs"]);
    output_names = as<std::vector<std::string>>(f["outputs"]);
    NumericMatrix values = f["data"];
    initial_history = Eigen::Map<const byom::Mat>(values.begin(),values.nrow(),values.ncol());
    if (initial_history.rows() != N || initial_history.cols() != int(input_names.size()))
      stop("Feedback inputs must match observation rows");
    SEXP pointer = f["pointer"];
    if (TYPEOF(pointer) != EXTPTRSXP || !R_ExternalPtrAddr(pointer) ||
        R_ExternalPtrTag(pointer) != Rf_install("emc_native_feedback")) stop("Invalid native feedback callback");
    update = *static_cast<emc_feedback*>(R_ExternalPtrAddr(pointer));
    updated.resize(rows_per_trial,output_names.size());
  }
  struct Binding { int mapping, history, rule; };
  auto bind = [&](const std::string& name) {
    return Binding{index(plan.data_names,"data:"+name),index(input_names,name),rules.index(name)};
  };
  std::vector<Binding> responses, continuous, outputs;
  LogicalVector use;
  if (!Rf_isNull(specification["likelihood_trials"])) use = as<LogicalVector>(specification["likelihood_trials"]);
  std::vector<IntegerVector> recorded_choices;
  std::vector<NumericVector> recorded_values;
  for (int rank = 0; rank < generator.ranks; ++rank) {
    const std::string suffix = rank ? std::to_string(rank+1) : "";
    responses.push_back(bind("R"+suffix));
    if (use.size()) recorded_choices.emplace_back(data["R"+suffix]);
  }
  for (const auto& name : generator.continuous) {
    continuous.push_back(bind(name));
    if (use.size()) recorded_values.push_back(data.containsElementNamed(name.c_str()) ?
      as<NumericVector>(data[name]) : NumericVector());
  }
  for (const auto& name : output_names) outputs.push_back(bind(name));
  const int ssd = generator.onsets ? index(rules.outputs,"SSD") : -1;
  std::vector<Binding> variables;
  for (const auto& name : rules.outputs)
    variables.push_back({index(plan.data_names,"data:"+name),index(input_names,name),-1});
  const bool sequential = !batch && std::any_of(plan.operations.begin(),plan.operations.end(),
    [](const auto& op) {return bool(op.advance);});
  auto write = [&](const Binding& b, int row, double value) {
    if (b.mapping >= 0) cursor.data(row,b.mapping) = value;
    if (b.history >= 0) history(row,b.history) = value;
    if (b.rule >= 0) rules.values(row/rows_per_trial,b.rule) = value;
  };
  byom::Vec coefficients = mapping.coefficients;
  byom::Mat parameters(rows_per_trial,P);
  std::vector<int> response(generator.ranks);
  std::vector<double> values(continuous.size());
  const int units = unit.size() ? 1 + max(unit) : 1;
  const int draws = candidates.nrow() / units;
  const Eigen::Map<const byom::Mat> theta(candidates.begin(), candidates.nrow(), candidates.ncol());
  List result(draws);
  for (int draw = 0; draw < draws; ++draw) {
    Rcpp::checkUserInterrupt();
    if (!unit.size()) coefficients.head(theta.cols()) = theta.row(draw).transpose();
    if (batch) mapping.evaluate(coefficients.head(candidates.ncol()));
    else {
      api.reset_cursor(&plan,cursor);
      cursor.data = plan.data;
    }
    rules.reset();
    history = initial_history;
    if (dynamic) for (const auto& bindings : {responses,continuous,outputs}) for (const auto& b : bindings) {
      if (b.mapping >= 0) cursor.data.col(b.mapping).setConstant(NA_REAL);
      if (b.history >= 0) history.col(b.history).setConstant(NA_REAL);
    }
    NumericVector recording(signal ? T : 0);
    IntegerMatrix choices(T,generator.ranks);
    NumericMatrix numeric(T,continuous.size()), feedback_values(N,outputs.size());
    NumericMatrix trajectory(keep_parameters ? N : 0,P + (signal != nullptr) + (chain != nullptr));
    IntegerVector components(T);
    for (int trial = 0; trial < T; ++trial) {
      const int first = trial*rows_per_trial;
      if (unit.size()) coefficients.head(theta.cols()) = theta.row(draw + unit[trial]*draws).transpose();
      if (!variables.empty()) {
        rules.start(trial);
        for (int j = 0; j < rules.pre; ++j)
          for (int r = 0; r < rows_per_trial; ++r)
            write(variables[j], first+r, rules.values(trial,rules.first+j));
        if (ssd >= 0) {
          const double delay = rules.values(trial,rules.first+ssd);
          if (delay != R_PosInf) {
            if (!(delay >= 0)) stop("Invalid SSD at trial %d",trial+1);
            for (int r : generator.delayed) (*generator.onsets)[first+r] = delay;
          }
        }
      }
      if (batch)
        parameters = mapping.parameters.middleRows(first,rows_per_trial);
      else for (int r = 0; r < rows_per_trial; ++r) {
        api.evaluate_row(&plan,coefficients,cursor,first+r,parameters.middleRows(r,1));
        if (sequential && !dynamic) api.advance_row(&plan,coefficients,cursor,first+r);
      }
      if (signal) recording[trial] = use.size() && !use[trial] ? mapping.latent.measurement->observed[trial] : signal->y;
      if (!use.size() || use[trial]) {
        for (const auto& b : mapping.bounds) for (int r = 0; r < rows_per_trial; ++r) {
          const double value = parameters(r,b.col_idx);
          if (!((value > b.min_val && value < b.max_val) || (b.has_exception && value == b.exception_val)))
            stop("Simulation parameter '%s' is outside its bounds at trial %d",plan.output_names[b.col_idx],trial+1);
        }
        components[trial] = generator.draw(parameters,trial,response,values)+1;
      } else {
        for (int rank = 0; rank < generator.ranks; ++rank) {
          const int choice = recorded_choices[rank][first];
          response[rank] = choice == NA_INTEGER ? 0 : choice;
        }
        for (int j = 0; j < int(values.size()); ++j)
          values[j] = recorded_values[j].size() ? recorded_values[j][first] : NA_REAL;
      }
      for (int rank = 0; rank < generator.ranks; ++rank) {
        choices(trial,rank) = response[rank] ? response[rank] : NA_INTEGER;
        if (dynamic) for (int r = 0; r < rows_per_trial; ++r)
          write(responses[rank],first+r,response[rank] ? double(response[rank]) : NA_REAL);
      }
      for (int j = 0; j < int(values.size()); ++j) {
        numeric(trial,j) = values[j];
        if (dynamic) for (int r = 0; r < rows_per_trial; ++r) write(continuous[j],first+r,values[j]);
      }
      if (generator.history) {
        if (generator.ranks) (*generator.history)(trial,0) = response[0] ? response[0] : NA_REAL;
        for (int j = 0; j < int(values.size()); ++j)
          (*generator.history)(trial,generator.ranks+j) = values[j];
      }
      if (update) {
        update(history,first,rows_per_trial,response,values,updated);
        for (int j = 0; j < int(outputs.size()); ++j) for (int r = 0; r < rows_per_trial; ++r) {
          write(outputs[j],first+r,updated(r,j)); feedback_values(first+r,j) = updated(r,j);
        }
      }
      if (!variables.empty()) {
        rules.finish(trial);
        for (int j = rules.pre; j < int(variables.size()); ++j)
          for (int r = 0; r < rows_per_trial; ++r)
            write(variables[j], first+r, rules.values(trial,rules.first+j));
      }
      if (sequential && dynamic) for (int r = 0; r < rows_per_trial; ++r)
        api.advance_row(&plan,coefficients,cursor,first+r);
      if (keep_parameters) {
        if (chain) std::fill_n(trajectory.begin() + (P+(signal!=nullptr))*N + first, rows_per_trial, chain->state+1);
        if (signal) std::fill_n(trajectory.begin() + P*N + first, rows_per_trial, signal->z);
        Eigen::Map<byom::Mat> values(trajectory.begin(),N,P);
        if (sequential) for (int r = 0; r < rows_per_trial; ++r)
          plan.read_row(coefficients,cursor,first+r,values.middleRows(first+r,1));
        else values.middleRows(first,rows_per_trial) = parameters;
      }
    }
    CharacterVector channels = wrap(plan.output_names);
    if (signal) channels.push_back(as<std::string>(as<List>(specification["measurement"])["name"]));
    if (chain) channels.push_back("state");
    colnames(trajectory) = channels;
    colnames(feedback_values) = wrap(output_names);
    colnames(numeric) = wrap(generator.continuous);
    List sample = List::create(_["response"] = choices, _["continuous"] = numeric, _["component"] = components,
      _["feedback"] = feedback_values, _["parameters"] = trajectory);
    if (signal) sample["measurement"] = recording;
    if (!variables.empty()) sample["variables"] = rules.results();
    result[draw] = sample;
  }
  result.attr("responses") = wrap(generator.responses);
  result.attr("components") = wrap(generator.components);
  return result;
}
