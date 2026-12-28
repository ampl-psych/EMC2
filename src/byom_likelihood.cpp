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
  }

  void group_bounds(const List& specification) {
    bounds = prepare_bounds(plan.output_names, List(specification["bound"]));
    for (auto& b : bounds) b.groups = byom::mapping_api().output_groups(&plan, b.col_idx);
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

struct LikelihoodScratch {
  int factor = -1;
  std::vector<int> row_ok, trial_ok;
  byom::Mat runtime;
};

class ConditionalLikelihood {
  NativeEvaluator native_;
  DDMEvaluator ddm_;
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
    mapping.group_bounds(specification);
    bounds_ = std::move(mapping.bounds);
    const std::string type = as<std::string>(specification["c_name"]);
    if (type == "DDM") {
      ddm_ = prepare_ddm(data, bounds_);
      return;
    }
    if (type != "AccumulatR") {
      native_ = type == "CUSTOM" ? emc2::custom_likelihood(specification["custom"], data)
        : prepare_native_likelihood(type, data, mapping.plan.output_names);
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

  bool differentiable() const { return accumulatr_ || ddm_; }

  void prepare(int slots) {
    if (accumulatr_) while (int(race_workers_->size()) < slots)
      race_workers_->emplace_back(*accumulatr_, race_.get());
  }

  void evaluate(const byom::ObservationBatch& batch, const byom::Mat& parameters,
                std::vector<double>& ll, byom::Mat* derivative, LikelihoodScratch& w) const {
    if (w.factor != batch.factor) {
      w.row_ok.resize(parameters.rows());
      if (accumulatr_) {
        w.runtime.resize(parameters.rows(), bridge_.columns);
        for (const auto& c : bridge_.constants)
          std::fill_n(w.runtime.data() + c.destination, c.length, c.value);
        w.trial_ok.resize(ll.size());
      }
      w.factor = batch.factor;
    }
    bool valid = check_bounds(parameters, bounds_, w.row_ok);
    if (!accumulatr_) {
      if (batch.finished) {
        for (int i = 0; i < int(ll.size()); ++i)
          if (batch.finished[i]) std::fill_n(w.row_ok.data() + batch.offsets[i], block_, 0);
        valid = false;
      }
      if (ddm_) ddm_(parameters, w.row_ok, ll, derivative);
      else native_(parameters, w.row_ok, valid, ll);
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
  mapping.group_bounds(specification);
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
  auto workers = std::make_shared<std::vector<LikelihoodScratch>>();
  model.obs.prepare = [kernels, workers](int slots) {
    workers->resize(slots);
    for (auto& kernel : *kernels) if (kernel) kernel->prepare(slots);
  };
  model.obs.evaluate = [kernels, workers](const byom::ObservationBatch& batch, const byom::Mat& parameters,
                                          std::vector<double>& ll, byom::Mat* derivative) {
    (*kernels)[batch.factor]->evaluate(batch, parameters, ll, derivative, (*workers)[batch.worker]);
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

namespace {
using byom::ObservationStep;
using Names = std::vector<std::string>;

int find_column(const Names& names, const std::string& name) {
  auto i = std::find(names.begin(), names.end(), name);
  return i == names.end() ? -1 : int(i-names.begin());
}

struct TrialTrace {
  byom::Mat parameters, feedback;
  Names channels, outputs;
};

struct TrialSequence : byom::ObservationSequence {
  struct Binding { int mapping, history, rule, output; };
  TrialGenerator generator;
  TrialRules rules;
  std::vector<Binding> outcomes, outputs, variables;
  std::vector<BoundSpec> bounds;
  Names parameters;
  std::vector<int> response, use;
  std::vector<double> values;
  byom::Mat history, updated, recorded;
  emc_feedback feedback = nullptr;
  TrialTrace* trace;
  bool dynamic, observed;
  int ssd, component, measurement;

  TrialSequence(const DataFrame& data, const List& spec, const List& model,
                PreparedMapping& mapping, Names& columns, TrialTrace* keep,
                std::shared_ptr<void>& race, bool direct)
    : rules(as<List>(spec["rules"])), bounds(prepare_bounds(mapping.plan.output_names, spec["bound"])),
      parameters(mapping.plan.output_names), trace(keep),
      dynamic(as<bool>(spec["dynamic"])), observed(as<bool>(spec["observed"])) {
    const int block = as<int>(spec["block"]), trials = data.nrows()/block;
    generator = model.containsElementNamed("custom") ? emc2::custom_simulator(model["custom"], data)
      : prepare_simulator(model,data,parameters,block,race);
    response.resize(generator.ranks);
    values.resize(generator.continuous.size());
    if (generator.history.size() && observed) {
      const auto y = emc2::columns(data, as<List>(model["custom"])["outcomes"]);
      std::copy(y->begin(), y->end(), generator.history.data());
    }

    Names inputs, derived;
    if (spec.containsElementNamed("feedback")) {
      List f = spec["feedback"];
      inputs = as<Names>(f["inputs"]);
      derived = as<Names>(f["outputs"]);
      NumericMatrix x = f["data"];
      history = Eigen::Map<const byom::Mat>(x.begin(),x.nrow(),x.ncol());
      updated.resize(block, derived.size());
      SEXP pointer = f["pointer"];
      if (TYPEOF(pointer) != EXTPTRSXP || !R_ExternalPtrAddr(pointer) ||
          R_ExternalPtrTag(pointer) != Rf_install("emc_native_feedback")) stop("Invalid native feedback callback");
      feedback = *static_cast<emc_feedback*>(R_ExternalPtrAddr(pointer));
    }
    Names names;
    for (int k = 0; k < generator.ranks; ++k) names.push_back(k ? "R"+std::to_string(k+1) : "R");
    names.insert(names.end(), generator.continuous.begin(), generator.continuous.end());
    if (columns.empty()) {
      columns = names;
      if (direct && generator.components.size() > 1 && generator.delayed.empty()) columns.push_back("component");
      columns.insert(columns.end(),derived.begin(),derived.end());
      columns.insert(columns.end(),rules.outputs.begin(),rules.outputs.end());
    }
    auto bind = [&](const std::string& name) {
      return Binding{find_column(mapping.plan.data_names,"data:"+name), find_column(inputs,name),
                     rules.index(name), find_column(columns,name)};
    };
    for (const auto& name : names) outcomes.push_back(bind(name));
    for (const auto& name : derived) outputs.push_back(bind(name));
    for (const auto& name : rules.outputs) variables.push_back(bind(name));
    ssd = generator.delayed.empty() ? -1 : find_column(rules.outputs,"SSD");
    component = generator.components.empty() ? -1 : find_column(columns,"component");
    measurement = mapping.latent.measurement ? int(columns.size()) : -1;
    if (!Rf_isNull(spec["likelihood_trials"])) {
      use = as<std::vector<int>>(spec["likelihood_trials"]);
      recorded.resize(trials,names.size() + (measurement >= 0));
      for (int j = 0; j < int(names.size()); ++j) {
        if (!data.containsElementNamed(names[j].c_str())) recorded.col(j).setConstant(NA_REAL);
        else {
          auto y = as<NumericVector>(data[names[j]]);
          for (int i = 0; i < trials; ++i) recorded(i,j) = y[i*block];
        }
      }
      if (measurement >= 0)
        for (int i = 0; i < trials; ++i) recorded(i,names.size()) = mapping.latent.measurement->observed[i];
    }
    if (trace) {
      trace->channels = parameters;
      if (measurement >= 0) trace->channels.push_back(as<std::string>(List(spec["measurement"])["name"]));
      if (mapping.latent.hmm) trace->channels.push_back("state");
      trace->parameters.resize(data.nrows(),trace->channels.size());
      trajectory = &trace->parameters;
      trace->outputs = derived;
      trace->feedback.resize(data.nrows(),derived.size());
    }
  }

  void reset(byom::Mat& data) override {
    rules.reset();
    if (!dynamic) return;
    auto clear = [&](const Binding& b) {
      if (b.mapping >= 0) data.col(b.mapping).setConstant(NA_REAL);
      if (b.history >= 0) history.col(b.history).setConstant(NA_REAL);
    };
    for (const auto& b : outcomes) clear(b);
    for (const auto& b : outputs) clear(b);
  }

  void write(const ObservationStep& s, const Binding& b, double value) {
    if (b.output >= 0) s[b.output] = value;
    if (!dynamic) return;
    if (b.mapping >= 0) s.data.col(b.mapping).segment(s.first,s.count).setConstant(value);
    if (b.history >= 0) history.col(b.history).segment(s.first,s.count).setConstant(value);
    if (b.rule >= 0) rules.values(s.t,b.rule) = value;
  }

  void start(const ObservationStep& s) override {
    if (variables.empty()) return;
    rules.start(s.t);
    for (int j = 0; j < rules.pre; ++j) write(s,variables[j],rules.values(s.t,rules.first+j));
    if (ssd >= 0) {
      const double delay = rules.values(s.t,rules.first+ssd);
      if (!(delay >= 0)) throw std::domain_error("Invalid SSD at trial " + std::to_string(s.t+1));
      if (delay != R_PosInf) for (int r : generator.delayed) generator.onsets[s.first+r] = delay;
    }
  }

  void simulate(const ObservationStep& s, const byom::Mat& p) override {
    if (use.empty() || use[s.t]) {
      for (const auto& b : bounds) for (int r = 0; r < s.count; ++r) {
        if (!b.allows(p(r,b.col_idx)))
          throw std::domain_error("Simulation parameter '" + parameters[b.col_idx] +
                                  "' is outside its bounds at trial " + std::to_string(s.t+1));
      }
      int k = generator.draw(generator,p,s.t,response,values,s.rng);
      if (component >= 0) s[component] = k+1;
    } else {
      for (int j = 0; j < generator.ranks; ++j) {
        const double y = recorded(s.t,j);
        response[j] = std::isnan(y) ? 0 : int(y);
      }
      for (int j = 0; j < int(values.size()); ++j) values[j] = recorded(s.t,generator.ranks+j);
      if (generator.restore) generator.restore(generator,p,values[0]);
      if (measurement >= 0) s[measurement] = recorded(s.t,outcomes.size());
    }
    for (int j = 0; j < int(outcomes.size()); ++j) {
      const double y = j < generator.ranks ? (response[j] ? double(response[j]) : NA_REAL) :
        values[j-generator.ranks];
      write(s,outcomes[j],y);
      if (generator.history.size() && !observed) generator.history(s.t,j) = y;
    }
    if (feedback) {
      feedback(history,s.first,s.count,response,values,updated);
      for (int j = 0; j < int(outputs.size()); ++j) {
        const auto& b = outputs[j];
        s[b.output] = updated(0,j);
        if (b.mapping >= 0) s.data.col(b.mapping).segment(s.first,s.count) = updated.col(j);
        if (b.history >= 0) history.col(b.history).segment(s.first,s.count) = updated.col(j);
        if (b.rule >= 0) rules.values(s.t,b.rule) = updated(s.count-1,j);
      }
      if (trace) trace->feedback.middleRows(s.first,s.count) = updated;
    }
    if (!variables.empty()) {
      rules.finish(s.t);
      for (int j = rules.pre; j < int(variables.size()); ++j) write(s,variables[j],rules.values(s.t,rules.first+j));
    }
  }
};
}

// [[Rcpp::export]]
SEXP emc_simulator(List subjects, List specifications, List model, CharacterVector coefficients,
                   IntegerVector counts, IntegerVector sequence,
                   Nullable<List> inputs = R_NilValue, bool keep = false, int cores = 1, double seed = 0) {
  const auto& api = byom::mapping_api();
  byom::ObservationModel m;
  std::shared_ptr<void> race;
  const int n = subjects.size();
  m.factors.resize(n);
  std::vector<TrialTrace> traces(keep ? n : 0);
  auto generators = std::make_shared<std::vector<std::unique_ptr<TrialSequence>>>(n);
  for (int i = 0; i < n; ++i) {
    if (Rf_isNull(subjects[i])) continue;
    DataFrame rows(subjects[i]);
    List spec = specifications[i];
    PreparedMapping mapping(rows,spec,coefficients);
    if (!m.coefficients.size()) m.coefficients = std::move(mapping.coefficients);
    (*generators)[i] = std::make_unique<TrialSequence>(rows,spec,model,mapping,m.obs.outcomes,
                                                     keep ? &traces[i] : nullptr, race, inputs.isNotNull());
    auto& f = m.factors[i];
    f.plan = std::move(mapping.plan);
    f.latent = std::move(mapping.latent);
    f.dynamic = as<bool>(spec["dynamic"]);
    if (!Rf_isNull(spec["trial_unit"])) f.units = as<std::vector<int>>(spec["trial_unit"]);
    if (!Rf_isNull(spec["position"])) f.positions = as<std::vector<int>>(spec["position"]);
    auto offsets = byom::observation_offsets(spec, rows.nrows());
    std::vector<int> weights(offsets.size()-1,1);
    f.observations(std::move(offsets), weights);
  }
  m.obs.sequence = [generators](int f) {
    auto sequence = std::make_unique<TrialSequence>(*(*generators)[f]);
    auto& g = sequence->generator;
    if (g.workspace) g.scratch = g.workspace();
    return sequence;
  };
  XPtr<byom::Simulator> simulator(api.simulator(std::move(m)));
  if (inputs.isNull()) {
    simulator->observations = as<std::vector<int>>(counts);
    simulator->sequence = as<std::vector<int>>(sequence);
    return simulator;
  }

  List candidates(inputs);
  std::vector<byom::Mat> parameters(n);
  for (int i = 0; i < n; ++i) {
    NumericMatrix x = candidates[i];
    parameters[i] = Eigen::Map<const byom::Mat>(x.begin(),x.nrow(),x.ncol());
  }
  const auto output = api.simulate(*simulator,parameters,seed,cores);
  List result(n);
  auto table = [](const byom::Mat& x, const Names& labels) {
    NumericMatrix y(x.rows(),x.cols(),x.data());
    colnames(y) = wrap(labels);
    return y;
  };
  for (int i = 0; i < n; ++i) {
    NumericMatrix y = table(output[i], simulator->outcomes);
    const auto& g = (*generators)[i]->generator;
    if (g.ranks) y.attr("responses") = wrap(g.responses);
    if (!g.components.empty()) y.attr("components") = wrap(g.components);
    if (keep) {
      y.attr("parameters") = table(traces[i].parameters,traces[i].channels);
      if (traces[i].feedback.cols()) y.attr("feedback") = table(traces[i].feedback,traces[i].outputs);
    }
    result[i] = y;
  }
  return result;
}
