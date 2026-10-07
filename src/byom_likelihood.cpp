#include <Rcpp.h>
#include <memory>
#include <AccumulatR/api.hpp>
#include <byom/api.hpp>
#include <byom/mapping_api.hpp>
#include <byom/parallel.hpp>
#include <tbb/task_arena.h>
#include "likelihood_bridge.h"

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
  ParamTable parameters;
  std::shared_ptr<const std::vector<BoundSpec>> bounds;

  PreparedMapping(int rows, const List& specification,
                  const CharacterVector& coefficient_names)
    : sampled_(coefficient_names.size()), mapping_api_(byom::mapping_api()),
      mapping_(nullptr, mapping_api_.destroy) {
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
    coefficients_.resize(sampled_ + constants.size());
    for (int j = 0; j < constants.size(); ++j) {
      input_names.push_back(as<std::string>(constant_names[j]));
      coefficients_[sampled_ + j] = constants[j];
      coefficient_links.push_back({}); // Constants bypass coefficient pretransforms.
    }

    parameters = ParamTable(rows, parameter_names);
    std::vector<byom::ParameterDesign> observation_designs;
    for (const auto& name : as<std::vector<std::string>>(parameter_names)) {
      if (!designs.containsElementNamed(name.c_str()))
        stop("Missing observation design for parameter '%s'", name.c_str());
      NumericMatrix matrix = designs[name];
      if (matrix.nrow() != rows)
        stop("Observation design rows do not match the likelihood data");
      SEXP reparameterization = matrix.attr("parameter_design");
      CharacterVector columns = colnames(matrix);
      if (columns.size() != matrix.ncol())
        stop("Observation designs need named coefficient columns");
      byom::Mat values = Eigen::Map<const byom::Mat>(matrix.begin(), rows, matrix.ncol());
      observation_designs.push_back({name, as<std::vector<std::string>>(columns), std::move(values),
        !Rf_isNull(reparameterization) && as<bool>(reparameterization)});
    }
    mapping_.reset(mapping_api_.create(input_names, observation_designs,
      mapping_links(parameter_names, List(specification["transform"])), coefficient_links), mapping_api_.destroy);
    mapping_api_.prepare(mapping_.get(), scratch_);
    auto prepared_bounds = prepare_bounds(parameters, List(specification["bound"]));
    for (auto& bound : prepared_bounds)
      bound.groups = mapping_api_.output_groups(mapping_.get(), bound.col_idx);
    bounds = std::make_shared<const std::vector<BoundSpec>>(std::move(prepared_bounds));
  }

  template<class Derived>
  void evaluate(const Eigen::MatrixBase<Derived>& candidate) {
    coefficients_.head(sampled_) = candidate;
    mapping_api_.evaluate_into(mapping_.get(), coefficients_, scratch_, parameters.base.begin());
  }
};

// Immutable plans are shared; each concurrent candidate has private C++ buffers.
class PreparedLikelihood {
  struct Worker {
    PreparedMapping mapping;
    std::vector<int> row_ok;
    NativeEvaluator native;
    ParameterMatrix runtime;
    std::vector<int> trial_ok;
    std::vector<double> trial_loglik;
    std::unique_ptr<accumulatr::LikelihoodWorkspace,
      void (*)(accumulatr::LikelihoodWorkspace*)> race;

    Worker(int rows, const List& specification, const CharacterVector& names)
      : mapping(rows, specification, names), row_ok(rows, 1), race(nullptr, nullptr) {}
    Worker(const Worker& other, const accumulatr::LikelihoodAPI* api,
           const accumulatr::PreparedLikelihood* plan)
      : mapping(other.mapping), row_ok(other.row_ok), native(other.native),
        runtime(other.runtime), trial_ok(other.trial_ok), trial_loglik(other.trial_loglik),
        race(api ? api->workspace(plan) : nullptr, api ? api->destroy_workspace : nullptr) {}
  };
  int rows_, rows_per_trial_ = 0;
  AccumulatRBridgePlan bridge_;
  std::vector<int> trial_counts_, weight_columns_;
  const accumulatr::LikelihoodAPI* accumulatr_ = nullptr;
  std::unique_ptr<accumulatr::PreparedLikelihood,
    void (*)(accumulatr::PreparedLikelihood*)> race_;
  std::vector<std::unique_ptr<Worker>> workers_;

public:
  PreparedLikelihood(const DataFrame& data, const List& specification,
                     const CharacterVector& coefficient_names, double min_ll)
    : rows_(data.nrows()), race_(nullptr, nullptr) {
    if (rows_ < 1) stop("A likelihood component must contain observation rows");
    workers_.emplace_back(new Worker(rows_, specification, coefficient_names));
    auto& worker = *workers_[0];
    const std::string type = as<std::string>(specification["c_name"]);
    if (type == "AccumulatR") {
      List context = specification["accumulatr_context"];
      SEXP native_context = context["native"];
      if (TYPEOF(native_context) != EXTPTRSXP || !R_ExternalPtrAddr(native_context))
        stop("AccumulatR likelihood context is missing");
      List recipe = context["bridge"];
      bridge_ = prepare_accumulatr_bridge(recipe, worker.mapping.parameters, *worker.mapping.bounds);
      NumericMatrix defaults = recipe["defaults"];
      worker.runtime = ParameterMatrix(defaults);
      trial_counts_ = as<std::vector<int>>(context["trial_counts"]);
      if (trial_counts_.empty() || worker.runtime.nrow() % trial_counts_.size())
        stop("AccumulatR parameter rows do not form complete trial blocks");
      for (int count : trial_counts_) if (count < 1)
        stop("AccumulatR trial multiplicities must be positive");
      rows_per_trial_ = worker.runtime.nrow() / trial_counts_.size();
      worker.trial_ok.resize(trial_counts_.size());
      worker.trial_loglik.resize(trial_counts_.size());
      CharacterVector columns = colnames(defaults);
      for (int j = 2; j < worker.runtime.ncol(); ++j) {
        std::string name = as<std::string>(columns[j]);
        bool slot = name.size() > 1 && name[0] == 'p' &&
          name.find_first_not_of("0123456789", 1) == std::string::npos;
        if (!slot) weight_columns_.push_back(j);
      }
      accumulatr_ = &accumulatr::likelihood_api();
      race_ = decltype(race_)(accumulatr_->prepare(native_context, data,
        worker.runtime.nrow(), worker.runtime.ncol(), min_ll), accumulatr_->destroy);
      worker.race = decltype(worker.race)(accumulatr_->workspace(race_.get()),
        accumulatr_->destroy_workspace);
    } else {
      worker.native = prepare_native_likelihood(type, data, worker.mapping.parameters, min_ll);
    }
  }

  void prepare(int cores) {
    workers_.resize(1);
    for (int worker = 1; worker < cores; ++worker)
      workers_.emplace_back(new Worker(*workers_[0], accumulatr_, race_.get()));
  }

  template<class Derived>
  double evaluate(const Eigen::MatrixBase<Derived>& candidate, int index) {
    auto& worker = *workers_[index];
    auto& mapping = worker.mapping;
    mapping.evaluate(candidate);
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
      accumulatr_->evaluate(race_.get(), worker.race.get(), worker.runtime.begin(),
        all_valid ? nullptr : worker.trial_ok.data(), worker.trial_loglik.data());
      double result = 0;
      for (int trial = 0; trial < static_cast<int>(trial_counts_.size()); ++trial)
        result += trial_counts_[trial] * worker.trial_loglik[trial];
      return result;
    }
    const bool all_valid = check_bounds(mapping.parameters, *mapping.bounds, worker.row_ok);
    return worker.native(mapping.parameters, worker.row_ok, all_valid);
  }

  byom::Vec evaluate_batch(const byom::Mat& candidates) {
    byom::Vec result(candidates.rows());
    const int count = std::min<int>(workers_.size(), candidates.rows());
    byom::parallel_for(workers_.size(), count, [&](int worker) {
      const int begin = candidates.rows() * worker / count;
      const int end = candidates.rows() * (worker + 1) / count;
      for (int row = begin; row < end; ++row)
        result[row] = evaluate(candidates.row(row).transpose(), worker);
    });
    return result;
  }
  byom::Vec evaluate_worker(const byom::Mat& candidates, int worker) {
    byom::Vec result(candidates.rows());
    for (int row = 0; row < candidates.rows(); ++row)
      result[row] = evaluate(candidates.row(row).transpose(), worker);
    return result;
  }
};

} // namespace

// [[Rcpp::export]]
List map_parameters(NumericMatrix candidates, List designs, SEXP constants,
                    List bounds, List transforms, List pretransforms, int responses = 1) {
  if (!designs.size()) stop("At least one parameter design is required");
  const int rows = NumericMatrix(designs[0]).nrow();
  if (rows < 1 || responses < 1 || rows % responses)
    stop("Parameter rows must form complete response blocks");
  CharacterVector coefficient_names;
  if (candidates.ncol()) coefficient_names = colnames(candidates);
  if (coefficient_names.size() != candidates.ncol()) stop("Coefficient columns must be named");
  List specification = List::create(_["designs"] = designs, _["p_types"] = designs.names(),
    _["constants"] = constants, _["bound"] = bounds, _["transform"] = transforms,
    _["pre_transform"] = pretransforms);
  PreparedMapping mapping(rows, specification, coefficient_names);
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

// Each factor is one participant; p_types gives its native parameter order.
// [[Rcpp::export]]
SEXP emc_likelihood(List dadm_list, List specifications,
                    CharacterVector coefficient_names, double min_ll) {
  if (dadm_list.size() != specifications.size() || !dadm_list.size() ||
      !coefficient_names.size() || !std::isfinite(min_ll))
    stop("Invalid native likelihood preparation dimensions or likelihood floor");
  auto factors = std::make_shared<std::vector<std::unique_ptr<PreparedLikelihood>>>();
  for (int factor = 0; factor < dadm_list.size(); ++factor)
    factors->emplace_back(new PreparedLikelihood(DataFrame(dadm_list[factor]),
      List(specifications[factor]), coefficient_names, min_ll));
  auto arenas = std::make_shared<std::vector<std::unique_ptr<tbb::task_arena>>>();
  auto callback = new byom::Likelihood{
    [factors, arenas](int factor, const byom::Mat& candidates) {
      const int workers = std::min<int>(arenas->size(), candidates.rows());
      if (workers < 2) return (*factors)[factor]->evaluate_batch(candidates);
      return (*arenas)[workers - 1]->execute([&] {
        return (*factors)[factor]->evaluate_batch(candidates);
      });
    },
    [factors, arenas](int cores) {
      for (auto& factor : *factors) factor->prepare(cores);
      arenas->clear();
      for (int workers = 1; workers <= cores; ++workers)
        arenas->emplace_back(new tbb::task_arena(workers));
    },
    [factors](int factor, const byom::Mat& candidates, int worker) {
      return (*factors)[factor]->evaluate_worker(candidates, worker);
    }
  };
  return XPtr<byom::Likelihood>(callback, true, Rf_install(byom::likelihood_pointer_tag));
}

// [[Rcpp::export]]
bool emc_likelihood_valid(SEXP pointer) {
  return TYPEOF(pointer) == EXTPTRSXP && R_ExternalPtrAddr(pointer) &&
    R_ExternalPtrTag(pointer) == Rf_install(byom::likelihood_pointer_tag);
}
