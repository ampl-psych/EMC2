#include <Rcpp.h>
#include <map>
#include <memory>
#include <AccumulatR/api.hpp>
#include <byom/api.hpp>
#include <byom/mapping_api.hpp>
#include <byom/parallel.hpp>
#include <tbb/global_control.h>
#include "likelihood_bridge.h"
#include "trend_mapping.hpp"
#include "simulation.hpp"
#include "custom.hpp"
#include "measurement.hpp"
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

// Shared by estimation and standalone simulation: BYOM owns all coefficient,
// design and link operations; EMC2 only supplies declarations and native bounds.
class PreparedMapping {
  int sampled_;
  const byom::MappingAPI& mapping_api_;
  std::shared_ptr<byom::MappingPlan> mapping_;
  byom::MappingScratch scratch_;
  byom::Vec coefficients_;
public:
  std::shared_ptr<const emc2::Measurement> measurement;
  int signal_index = -1;
  ParamTable parameters;
  std::shared_ptr<const std::vector<BoundSpec>> bounds;

  PreparedMapping(const DataFrame& data, const List& specification,
                  const CharacterVector& coefficient_names, std::vector<TrendOutput>* record = nullptr)
    : sampled_(coefficient_names.size()), mapping_api_(byom::mapping_api()),
      mapping_(nullptr, mapping_api_.destroy) {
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
    if (!Rf_isNull(constant_definition)) {
      constants = as<NumericVector>(constant_definition);
    }
    CharacterVector constant_names;
    if (constants.size()) {
      if (Rf_isNull(constants.attr("names"))) stop("Native likelihood constants must be named");
      constant_names = constants.names();
    }
    coefficients_ = byom::Vec::Zero(sampled_ + constants.size());
    for (int j = 0; j < constants.size(); ++j) {
      input_names.push_back(as<std::string>(constant_names[j]));
      coefficients_[sampled_ + j] = constants[j];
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
    mapping_.reset(mapping_api_.create(input_names, observation_designs,
      mapping_links(parameter_names, transforms), coefficient_links), mapping_api_.destroy);
    const bool trend = specification.containsElementNamed("trend") && !Rf_isNull(specification["trend"]);
    const bool post = transforms.containsElementNamed("post_transform");
    const bool derived = transforms.containsElementNamed("derived");
    if (derived) mapping_api_.derive(mapping_.get(), transforms["derived"]);
    if (trend)
      append_trends(*mapping_, as<List>(specification["trend"]), data, record);
    if (post) {
      NumericMatrix weights = transforms["post_transform"];
      mapping_->operations.push_back(byom::post_transform_operation(
        as<std::vector<std::string>>(colnames(weights)),
        Eigen::Map<const byom::Mat>(weights.begin(), weights.nrow(), weights.ncol())));
    }
    if (specification.containsElementNamed("output_rows") && !Rf_isNull(specification["output_rows"]))
      mapping_->output_rows = as<std::vector<int>>(specification["output_rows"]);
    std::string latent;
    if (specification.containsElementNamed("measurement") && !Rf_isNull(specification["measurement"])) {
      measurement = emc2::add_measurement(*mapping_, specification, data);
      latent = mapping_->operations.back().outputs[0];
    }
    if (specification.containsElementNamed("multipliers") && !Rf_isNull(specification["multipliers"])) {
      List terms = specification["multipliers"];
      if (terms.size()) for (const auto& name : as<std::vector<std::string>>(terms.names())) {
        auto predictors = as<std::vector<std::string>>(terms[name]);
        for (const auto& variable : predictors) {
          const std::string channel = "data:" + variable;
          if (channel == latent) continue;
          auto& labels = mapping_->data_names;
          if (std::find(labels.begin(), labels.end(), channel) == labels.end()) {
            labels.push_back(channel);
            mapping_->data.conservativeResize(rows, labels.size());
            mapping_->data.col(labels.size()-1).setZero();
          }
        }
        byom::multiply_design_column(*mapping_, name, predictors);
      }
    }
    mapping_api_.compile(mapping_.get());
    if (measurement) signal_index = mapping_->operation_index("measurement");
    mapping_api_.prepare(mapping_.get(), scratch_);
    if (record) {
      parameters.base = ParameterMatrix(rows, mapping_->output_names.size());
      return;
    }
    parameters = ParamTable(mapping_->output_count(), parameter_names);
    auto prepared_bounds = prepare_bounds(parameters, List(specification["bound"]));
    for (auto& bound : prepared_bounds)
      bound.groups = mapping_api_.output_groups(mapping_.get(), bound.col_idx);
    bounds = std::make_shared<const std::vector<BoundSpec>>(std::move(prepared_bounds));
  }

  PreparedMapping(const PreparedMapping& other)
    : sampled_(other.sampled_), mapping_api_(other.mapping_api_), mapping_(other.mapping_),
      coefficients_(other.coefficients_), measurement(other.measurement),
      signal_index(other.signal_index), parameters(other.parameters), bounds(other.bounds) {
    mapping_api_.prepare(mapping_.get(), scratch_);
  }
  emc2::SignalWorkspace& signal() {
    return *static_cast<emc2::SignalWorkspace*>(scratch_.workspace[signal_index].get());
  }
  void refresh(double node) {
    signal().node = node;
    mapping_api_.refresh(mapping_.get(), coefficients_, scratch_, parameters.base.begin());
  }
  byom::MappingPlan reporting() const {
    auto plan = *mapping_;
    auto natural = plan.output_names;
    plan.output_names.clear();
    for (const auto& name : natural) plan.output_names.push_back("linear:" + name);
    plan.output_names.insert(plan.output_names.end(), natural.begin(), natural.end());
    mapping_api_.compile(&plan);
    return plan;
  }
  bool differentiable() const { return mapping_api_.differentiable(mapping_.get()); }
  void pullback(const double* seed, byom::Vec& gradient) {
    mapping_api_.pullback(mapping_.get(), scratch_, seed, gradient);
  }
  const byom::Vec& coefficients() const { return coefficients_; }
  const byom::MappingPlan& plan() const { return *mapping_; }
  byom::ProposalBatch* proposal() const { return scratch_.proposal.get(); }

  template<class Derived>
  void evaluate(const Eigen::MatrixBase<Derived>& candidate) {
    coefficients_.head(sampled_) = candidate;
    mapping_api_.evaluate_into(mapping_.get(), coefficients_, scratch_, parameters.base.begin());
  }
};

// AccumulatR workspaces depend on the compiled race, not on the participant.
// Each worker processes one factor at a time.
struct RaceScratch {
  std::unique_ptr<accumulatr::LikelihoodWorkspace, void (*)(accumulatr::LikelihoodWorkspace*)> workspace;
  byom::Mat runtime_gradient, parameter_gradient;
  byom::Vec gradient, partial;

  RaceScratch(const accumulatr::LikelihoodAPI& api, const accumulatr::PreparedLikelihood* plan)
    : workspace(api.workspace(plan), api.destroy_workspace) {}
};
using RaceWorkers = std::vector<RaceScratch>;
using QuadratureWorkers = std::vector<emc2::QuadratureScratch>;
struct WorkerPools {
  std::map<SEXP, std::shared_ptr<RaceWorkers>> races;
  std::shared_ptr<QuadratureWorkers> quadrature;
};

class PreparedLikelihood {
  struct Worker {
    PreparedMapping mapping;
    std::vector<int> row_ok;
    NativeEvaluator native;
    ParameterMatrix runtime;
    std::vector<int> trial_ok;
    std::vector<double> trial_loglik;

    Worker(const DataFrame& data, const List& specification, const CharacterVector& names)
      : mapping(Rf_isNull(specification["history"]) ? data : as<DataFrame>(specification["history"]),
                specification, names), row_ok(data.nrows(), 1) {}
    Worker(const Worker& other)
      : mapping(other.mapping), row_ok(other.row_ok), native(other.native),
        runtime(other.runtime), trial_ok(other.trial_ok), trial_loglik(other.trial_loglik) {}
  };
  int rows_, rows_per_trial_ = 0, batch_threads_ = 1;
  double min_ll_;
  AccumulatRBridgePlan bridge_;
  std::vector<int> trial_counts_, weight_columns_;
  const accumulatr::LikelihoodAPI* accumulatr_ = nullptr;
  std::unique_ptr<accumulatr::PreparedLikelihood,
    void (*)(accumulatr::PreparedLikelihood*)> race_;
  std::shared_ptr<RaceWorkers> race_workers_;
  std::shared_ptr<QuadratureWorkers> quadrature_;
  std::vector<std::unique_ptr<Worker>> workers_;
  void prepare_race(int slots) {
    while (int(race_workers_->size()) < slots)
      race_workers_->emplace_back(*accumulatr_, race_.get());
  }

public:
  PreparedLikelihood(const DataFrame& data, const List& specification,
                     const CharacterVector& coefficient_names, double min_ll, WorkerPools& pools)
    : rows_(data.nrows()), min_ll_(min_ll), race_(nullptr, nullptr) {
    trial_counts_ = as<std::vector<int>>(data.attr("trial_counts"));
    workers_.emplace_back(new Worker(data, specification, coefficient_names));
    auto& worker = *workers_[0];
    if (worker.mapping.measurement) {
      if (!pools.quadrature) pools.quadrature = std::make_shared<QuadratureWorkers>(1);
      quadrature_ = pools.quadrature;
    }
    const std::string type = as<std::string>(specification["c_name"]);
    if (type == "AccumulatR") {
      List context = specification["accumulatr_context"];
      SEXP native_context = context["native"];
      if (TYPEOF(native_context) != EXTPTRSXP || !R_ExternalPtrAddr(native_context))
        stop("AccumulatR likelihood context is missing");
      List recipe = context["bridge"];
      const bool independent = as<bool>(context["independent_race"]);
      bridge_ = prepare_accumulatr_bridge(recipe, worker.mapping.parameters,
        *worker.mapping.bounds, independent);
      NumericMatrix defaults = recipe["defaults"];
      worker.runtime = ParameterMatrix(defaults);
      if (trial_counts_.empty() || worker.runtime.nrow() % trial_counts_.size())
        stop("AccumulatR parameter rows do not form complete trial blocks");
      rows_per_trial_ = worker.runtime.nrow() / trial_counts_.size();
      worker.trial_ok.resize(trial_counts_.size());
      CharacterVector columns = colnames(defaults);
      for (int j = 2; j < worker.runtime.ncol(); ++j) {
        std::string name = as<std::string>(columns[j]);
        bool slot = name.size() > 1 && name[0] == 'p' &&
          name.find_first_not_of("0123456789", 1) == std::string::npos;
        if (!slot) weight_columns_.push_back(j);
      }
      accumulatr_ = &accumulatr::likelihood_api();
      auto prepare = independent
        ? accumulatr::prepare_independent_race : accumulatr_->prepare;
      race_ = decltype(race_)(prepare(native_context, data,
        worker.runtime.nrow(), worker.runtime.ncol(), min_ll), accumulatr_->destroy);
      auto& pool = pools.races[native_context];
      if (!pool) pool = std::make_shared<RaceWorkers>();
      race_workers_ = pool;
      prepare_race(1);
    } else {
      worker.native = type == "CUSTOM" ? emc2::custom_likelihood(specification["custom"], data)
        : prepare_native_likelihood(type, data, worker.mapping.parameters, *worker.mapping.bounds);
    }
    worker.trial_loglik.resize(trial_counts_.size());
  }

  void prepare(int slots) {
    batch_threads_ = std::min<std::size_t>(slots, tbb::global_control::active_value(
      tbb::global_control::max_allowed_parallelism));
    if (accumulatr_) prepare_race(slots);
    if (quadrature_) quadrature_->resize(slots);
    workers_.resize(1);
    for (int worker = 1; worker < slots; ++worker)
      workers_.emplace_back(new Worker(*workers_[0]));
  }

  bool differentiable() const { return accumulatr_ && workers_[0]->mapping.differentiable(); }

  template<bool Gradient>
  void conditional(Worker& worker, int index, const int* finished = nullptr) {
    auto& mapping = worker.mapping;
    if (accumulatr_) {
      bool all_valid = check_bounds(mapping.parameters, bridge_.active_bounds, worker.row_ok);
      fill_accumulatr_runtime_parameters(mapping.parameters, bridge_, worker.runtime);
      for (int row = 0; row < rows_ && !weight_columns_.empty(); row += rows_per_trial_) {
        double sum = 0;
        bool valid = true;
        for (int column : weight_columns_) {
          double value = worker.runtime(row, column);
          valid = valid && std::isfinite(value) && value >= 0;
          sum += value;
        }
        if (!valid || sum > 1) { worker.row_ok[row] = 0; all_valid = false; }
      }
      if (!all_valid) prepare_accumulatr_trial_ok(worker.row_ok, rows_per_trial_, worker.trial_ok);
      if (finished) {
        for (int i = 0; i < int(worker.trial_ok.size()); ++i)
          worker.trial_ok[i] = !finished[i] && (all_valid || worker.trial_ok[i]);
        all_valid = false;
      }
      auto& scratch = (*race_workers_)[index];
      const int* ok = all_valid ? nullptr : worker.trial_ok.data();
      if constexpr (Gradient) {
        auto& g = scratch.runtime_gradient;
        g.resize(worker.runtime.nrow(), worker.runtime.ncol());
        accumulatr_->evaluate_gradient(race_.get(), scratch.workspace.get(), worker.runtime.begin(),
          ok, worker.trial_loglik.data(), g.data());
        // Undo the location shift and gather repeated racer bindings before
        // reversing the design. Apply the same trial floor as the value pass.
        for (int row : bridge_.shifted) g(row, 1) -= g(row, 2);
        for (int i = 0; i < int(trial_counts_.size()); ++i) {
          auto rows = g.middleRows(i * rows_per_trial_, rows_per_trial_);
          if (!(worker.trial_loglik[i] > min_ll_)) rows.setZero();
          else if (trial_counts_[i] != 1) rows *= trial_counts_[i];
        }
      } else {
        accumulatr_->evaluate(race_.get(), scratch.workspace.get(), worker.runtime.begin(),
          ok, worker.trial_loglik.data());
      }
    } else {
      bool valid = check_bounds(mapping.parameters, *mapping.bounds, worker.row_ok);
      if (finished) {
        const int block = mapping.measurement->block;
        for (int i = 0; i < int(trial_counts_.size()); ++i)
          if (finished[i]) std::fill_n(worker.row_ok.data() + i * block, block, 0);
        valid = false;
      }
      worker.native(mapping.parameters, worker.row_ok, valid, worker.trial_loglik);
    }
  }

  void gather(PreparedMapping& mapping, const double* g, RaceScratch& scratch, byom::Vec& output) {
    auto& seed = scratch.parameter_gradient;
    seed.setZero(mapping.parameters.base.nrow(), mapping.parameters.base.ncol());
    for (const auto& b : bridge_.bindings)
      for (int j = 0; j < b.length; ++j)
        seed.data()[b.source + j] += g[b.destination + j];
    mapping.pullback(seed.data(), output);
  }

  template<bool Gradient, class Derived>
  double integrate(const Eigen::MatrixBase<Derived>& candidate, Worker& worker, int index) {
    auto& mapping = worker.mapping;
    const auto& m = *mapping.measurement;
    auto& signal = mapping.signal();
    auto& quad = (*quadrature_)[index];
    auto& terms = quad.terms;
    const int n = trial_counts_.size();
    signal.condition = true;
    signal.node = m.nodes[0];
    mapping.evaluate(candidate);
    signal.condition = false;
    // Grids share their earlier nodes. Decide accuracy per trial so the
    // result is independent of compression and likelihood partitioning.
    quad.used.setZero(n);
    quad.previous.resize(n);
    int k = 0;
    for (int j = 0; j < int(m.ends.size()); ++j) {
      const int end = m.ends[j];
      quad.reserve(terms, n, end);
      if constexpr (Gradient) quad.reserve(quad.gradients, worker.runtime.nrow() * worker.runtime.ncol(), end);
      for (; k < end; ++k) {
        if (k) mapping.refresh(m.nodes[k]);
        conditional<Gradient>(worker, index, j >= 2 ? quad.used.data() : nullptr);
        for (int t = 0; t < n; ++t) {
          const double ll = worker.trial_loglik[t];
          terms(t,k) = m.log_weights[k] + (std::isfinite(ll) && ll > min_ll_ ? ll : min_ll_);
        }
        if constexpr (Gradient) {
          const auto& g = (*race_workers_)[index].runtime_gradient;
          quad.gradients.col(k).head(g.size()) = Eigen::Map<const byom::Vec>(g.data(), g.size());
        }
      }
      bool done = true;
      for (int t = 0; t < n; ++t) {
        if (quad.used[t]) continue;
        auto row = terms.row(t).head(end).array();
        const double peak = row.maxCoeff();
        const double total = peak + std::log((row - peak).exp().sum());
        const double integral = total - m.normalizer[j];
        // Two coarse grids can both miss a narrow peak between nodes.
        const bool resolved = j > 0 && std::abs(integral - quad.previous[t]) < 1e-5 &&
                              (j > 1 || integral > min_ll_ + 1e-5);
        if (resolved || j + 1 == int(m.ends.size())) {
          quad.used[t] = end;
          if constexpr (Gradient) row = (row - total).exp();
        } else done = false;
        quad.previous[t] = integral;
      }
      if (done) break;
    }
    double result = 0;
    for (int t = 0; t < n; ++t) {
      worker.trial_loglik[t] = signal.trials[m.trial(t)].log_density + quad.previous[t];
      result += trial_counts_[t] * worker.trial_loglik[t];
    }
    if constexpr (Gradient) {
      // Reverse the recording density once. Each response score is weighted
      // by its trial's normalized node mass, including the observation count.
      auto& scratch = (*race_workers_)[index];
      scratch.gradient.setZero(mapping.coefficients().size());
      for (int i = k - 1; i >= 0; --i) {
        if (i != k - 1) mapping.refresh(m.nodes[i]);
        signal.counts = i == 0 ? trial_counts_.data() : nullptr;
        Eigen::Map<byom::Mat> g(quad.gradients.col(i).data(), worker.runtime.nrow(), worker.runtime.ncol());
        for (int t = 0; t < n; ++t) {
          auto rows = g.middleRows(t * rows_per_trial_, rows_per_trial_);
          if (i < quad.used[t]) rows *= terms(t,i);
          else rows.setZero();
        }
        gather(mapping, g.data(), scratch, scratch.partial);
        scratch.gradient += scratch.partial;
      }
    }
    return result;
  }

  template<bool Gradient = false, class Derived>
  double evaluate(const Eigen::MatrixBase<Derived>& candidate, int index) {
    auto& worker = *workers_[index];
    auto& mapping = worker.mapping;
    if (mapping.measurement) return integrate<Gradient>(candidate, worker, index);
    mapping.evaluate(candidate);
    conditional<Gradient>(worker, index);
    if constexpr (Gradient) {
      auto& scratch = (*race_workers_)[index];
      gather(mapping, scratch.runtime_gradient.data(), scratch, scratch.gradient);
    }
    double result = 0;
    for (int i = 0; i < static_cast<int>(trial_counts_.size()); ++i) {
      double& value = worker.trial_loglik[i];
      if (!std::isfinite(value) || value < min_ll_) value = min_ll_;
      result += trial_counts_[i] * value;
    }
    return result;
  }

  byom::Vec gradient(const byom::Mat& candidates, int index, byom::Mat& gradient) {
    byom::Vec values(candidates.rows());
    for (int i = 0; i < candidates.rows(); ++i) {
      values[i] = evaluate<true>(candidates.row(i).transpose(), index);
      gradient.row(i) = (*race_workers_)[index].gradient.head(candidates.cols()).transpose();
    }
    return values;
  }

  byom::Mat pointwise(const byom::Mat& candidates, int index) {
    const auto& ll = workers_[index]->trial_loglik;
    byom::Mat result(candidates.rows(), ll.size());
    for (int row = 0; row < candidates.rows(); ++row) {
      evaluate(candidates.row(row).transpose(), index);
      result.row(row) = Eigen::Map<const byom::Vec>(ll.data(), ll.size()).transpose();
    }
    return result;
  }

  bool shared() const { return workers_[0]->mapping.proposal() != nullptr; }

  byom::Vec score(const byom::Mat& candidates, int slot = -1, byom::ProposalBatch batch = {}) {
    byom::Vec result(candidates.rows());
    const int count = slot < 0 ? std::min<int>(batch_threads_, candidates.rows()) : 1;
    auto run = [&](int worker) {
      const int begin = candidates.rows() * worker / count;
      const int end = candidates.rows() * (worker + 1) / count;
      const int index = slot < 0 ? worker : slot;
      auto* proposal = workers_[index]->mapping.proposal();
      if (proposal) {
        // Batch views belong to the scorer, including when a provider throws.
        struct Clear { byom::ProposalBatch& view; ~Clear() { view = {}; } } clear{*proposal};
        *proposal = batch;
        for (int row = begin; row < end; ++row) {
          proposal->row = batch.row + row;
          result[row] = evaluate(candidates.row(row).transpose(), index);
        }
      } else {
        for (int row = begin; row < end; ++row)
          result[row] = evaluate(candidates.row(row).transpose(), index);
      }
    };
    if (count == 1) run(0);
    else byom::parallel_for(count, count, run);
    return result;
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
  List result(candidates.nrow());
  std::vector<int> valid(rows);
  byom::Vec candidate(candidates.ncol());
  for (int row = 0; row < candidates.nrow(); ++row) {
    for (int column = 0; column < candidates.ncol(); ++column)
      candidate[column] = candidates(row, column);
    mapping.evaluate(candidate);
    check_bounds(mapping.parameters, *mapping.bounds, valid);
    trial_bounds(valid, responses);
    NumericMatrix parameters(rows, mapping.parameters.base.ncol());
    std::copy(mapping.parameters.base.begin(), mapping.parameters.base.end(), parameters.begin());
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
  std::vector<NumericMatrix> draws;
  for (const auto& out : outputs)
    draws.emplace_back(candidates.nrow(), out.streams * out.width * (data.nrows() / out.stride));
  Eigen::Map<const byom::Mat> theta(candidates.begin(), candidates.nrow(), candidates.ncol());
  for (int d = 0; d < candidates.nrow(); ++d) {
    if (d % 256 == 0) checkUserInterrupt();
    mapping.evaluate(theta.row(d).transpose());
    const auto* src = mapping.parameters.base.begin();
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
    shared->emplace(id, byom::mapping_api().share(&full.plan(), "kernel:" + id, varying));
  }
  return XPtr<SharedKernels>(shared.release(), true);
}

// Each factor has its own rows and native parameter order.
// [[Rcpp::export]]
SEXP emc_likelihood(List dadm_list, List specifications,
                    CharacterVector coefficient_names, double min_ll) {
  if (dadm_list.size() != specifications.size() || !dadm_list.size() ||
      !coefficient_names.size() || !std::isfinite(min_ll))
    stop("Invalid native likelihood preparation dimensions or likelihood floor");
  WorkerPools pools;
  auto factors = std::make_shared<std::vector<std::unique_ptr<PreparedLikelihood>>>();
  for (int factor = 0; factor < dadm_list.size(); ++factor)
    factors->emplace_back(Rf_isNull(specifications[factor]) ? nullptr :
      new PreparedLikelihood(DataFrame(dadm_list[factor]), List(specifications[factor]), coefficient_names, min_ll, pools));
  auto callback = new byom::Likelihood{
    [factors](int factor, const byom::Mat& candidates) {
      const auto& plan = (*factors)[factor];
      return plan ? plan->score(candidates) : byom::Vec::Zero(candidates.rows());
    },
    [factors](int slots) {
      for (auto& factor : *factors) if (factor) factor->prepare(slots);
    },
    [factors](int factor, const byom::Mat& candidates, int worker) {
      const auto& plan = (*factors)[factor];
      return plan ? plan->score(candidates, worker) : byom::Vec::Zero(candidates.rows());
    }
  };
  if (std::any_of(factors->begin(), factors->end(), [](const auto& p) { return p && p->shared(); }))
    callback->propose = [factors](int factor, const byom::Mat& rows, int worker, const byom::ProposalBatch& batch) {
      const auto& plan = (*factors)[factor];
      return plan ? plan->score(rows, worker, batch) : byom::Vec::Zero(rows.rows());
    };
  if (std::all_of(factors->begin(), factors->end(), [](const auto& p) { return !p || p->differentiable(); }))
    callback->gradient = [factors](int factor, const byom::Mat& rows, int worker, byom::Mat& g) -> byom::Vec {
      if (const auto& plan = (*factors)[factor]) return plan->gradient(rows, worker, g);
      g.setZero();
      return byom::Vec::Zero(rows.rows());
    };
  callback->pointwise = [factors](int factor, const byom::Mat& rows, int worker) {
    const auto& plan = (*factors)[factor];
    return plan ? plan->pointwise(rows, worker) : byom::Mat(rows.rows(), 0);
  };
  return XPtr<byom::Likelihood>(callback, true, Rf_install(byom::likelihood_pointer_tag));
}

// [[Rcpp::export]]
bool emc_likelihood_valid(SEXP pointer) {
  return TYPEOF(pointer) == EXTPTRSXP && R_ExternalPtrAddr(pointer) &&
    R_ExternalPtrTag(pointer) == Rf_install(byom::likelihood_pointer_tag);
}

// [[Rcpp::export]]
SEXP emc_mapping(List data, List specifications, CharacterVector coefficients, List rows) {
  auto result = std::make_unique<byom::ObservationMapping>();
  for (int g = 0; g < data.size(); ++g) {
    PreparedMapping mapping(as<DataFrame>(data[g]), as<List>(specifications[g]), coefficients);
    result->plans.push_back(mapping.reporting());
    result->rows.push_back(as<std::vector<int>>(rows[g]));
    for (int& row : result->rows.back()) --row;
    result->groups.push_back(g);
    result->coefficients = mapping.coefficients();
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
  const auto& plan = mapping.plan();
  const auto& api = byom::mapping_api();
  byom::MappingCursor cursor;
  const bool batch = as<bool>(specification["batch"]);
  const bool dynamic = as<bool>(specification["dynamic"]);
  IntegerVector unit;
  if (!Rf_isNull(specification["trial_unit"])) unit = specification["trial_unit"];
  if (!batch) api.prepare_cursor(&plan,cursor);
  auto* signal = mapping.measurement ?
    static_cast<emc2::SignalWorkspace*>(cursor.workspace[mapping.signal_index].get()) : nullptr;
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
  byom::Vec coefficients = mapping.coefficients();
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
    NumericMatrix trajectory(keep_parameters ? N : 0,P + (signal != nullptr));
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
        parameters = Eigen::Map<const byom::Mat>(mapping.parameters.base.begin(),N,P).middleRows(first,rows_per_trial);
      else for (int r = 0; r < rows_per_trial; ++r) {
        api.evaluate_row(&plan,coefficients,cursor,first+r,parameters.middleRows(r,1));
        if (sequential && !dynamic) api.advance_row(&plan,coefficients,cursor,first+r);
      }
      if (signal) recording[trial] = use.size() && !use[trial] ? mapping.measurement->observed[trial] : signal->y;
      if (!use.size() || use[trial]) {
        for (const auto& b : *mapping.bounds) for (int r = 0; r < rows_per_trial; ++r) {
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
        if (signal) std::fill_n(trajectory.begin() + P*N + first, rows_per_trial, signal->z);
        Eigen::Map<byom::Mat> values(trajectory.begin(),N,P);
        if (sequential) for (int r = 0; r < rows_per_trial; ++r)
          plan.read_row(coefficients,cursor,first+r,values.middleRows(first+r,1));
        else values.middleRows(first,rows_per_trial) = parameters;
      }
    }
    CharacterVector channels = wrap(plan.output_names);
    if (signal) channels.push_back(as<std::string>(as<List>(specification["measurement"])["name"]));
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
