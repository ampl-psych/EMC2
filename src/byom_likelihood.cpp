#include <Rcpp.h>
#include <memory>
#include <AccumulatR/api.hpp>
#include <byom/api.hpp>
#include <byom/mapping_api.hpp>
#include "likelihood_bridge.h"

using namespace Rcpp;

namespace {

std::vector<byom::LinkTransform> mapping_links(const CharacterVector& names,
                                              const List& definition) {
  if (!definition.containsElementNamed("func"))
    return std::vector<byom::LinkTransform>(names.size());
  CharacterVector functions = definition["func"];
  for (const auto& function : as<std::vector<std::string>>(functions))
    if (function != "identity" && function != "exp" && function != "pnorm")
      stop("Unsupported EMC2 parameter transform '%s'", function.c_str());
  NumericMatrix named(1, names.size());
  colnames(named) = names;
  std::vector<byom::LinkTransform> result;
  for (const auto& spec : make_transform_specs_matrix(named, definition)) {
    byom::LinkTransform link;
    if (spec.code == EXP) {
      link.link = byom::Link::Exp;
      link.offset = spec.lower;
    } else if (spec.code == PNORM) {
      link.link = byom::Link::Probit;
      link.offset = spec.lower;
      link.scale = spec.upper - spec.lower;
    }
    result.push_back(link);
  }
  return result;
}

// Shared by estimation and standalone simulation: BYOM owns all coefficient,
// design and link operations; EMC2 only supplies declarations and native bounds.
class PreparedMapping {
  int sampled_, rows_;
  const byom::MappingAPI& mapping_api_;
  std::unique_ptr<byom::MappingPlan, void (*)(byom::MappingPlan*)> mapping_;
  byom::MappingScratch scratch_;
  byom::Vec coefficients_;
public:
  ParamTable parameters;
  std::vector<BoundSpec> bounds;

  PreparedMapping(int rows, const List& specification,
                  const CharacterVector& coefficient_names, bool all_parameters = false)
    : sampled_(coefficient_names.size()), rows_(rows), mapping_api_(byom::mapping_api()),
      mapping_(nullptr, mapping_api_.destroy) {
    List designs = clone(List(specification["designs"]));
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
      if (constants.size() == 1 && NumericVector::is_na(constants[0]))
        constants = NumericVector();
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

    if (all_parameters) {
      std::vector<std::string> all_names = input_names;
      auto add = [&](const std::string& name) {
        if (std::find(all_names.begin(), all_names.end(), name) == all_names.end())
          all_names.push_back(name);
      };
      for (const auto& name : as<std::vector<std::string>>(parameter_names)) add(name);
      for (SEXP value : designs) {
        NumericMatrix matrix(value);
        for (const auto& name : as<std::vector<std::string>>(colnames(matrix))) add(name);
      }
      for (const auto& name : all_names) {
        if (designs.containsElementNamed(name.c_str())) continue;
        NumericMatrix identity(rows_, 1);
        std::fill(identity.begin(), identity.end(), 1.0);
        colnames(identity) = CharacterVector::create(name);
        designs.push_back(identity, name);
      }
      parameter_names = wrap(all_names);
    }
    parameters = ParamTable(NumericMatrix(rows_, parameter_names.size()), parameter_names);
    std::vector<byom::ParameterDesign> observation_designs;
    for (const auto& name : as<std::vector<std::string>>(parameter_names)) {
      if (!designs.containsElementNamed(name.c_str()))
        stop("Missing observation design for parameter '%s'", name.c_str());
      NumericMatrix matrix = designs[name];
      if (matrix.nrow() != rows_)
        stop("Observation design rows do not match the likelihood data");
      SEXP reparameterization = matrix.attr("parameter_design");
      CharacterVector columns = colnames(matrix);
      if (columns.size() != matrix.ncol())
        stop("Observation designs need named coefficient columns");
      byom::Mat values = Eigen::Map<const byom::Mat>(matrix.begin(), rows_, matrix.ncol());
      observation_designs.push_back({name, as<std::vector<std::string>>(columns), std::move(values),
        !Rf_isNull(reparameterization) && as<bool>(reparameterization)});
    }
    mapping_.reset(mapping_api_.create(input_names, observation_designs,
      mapping_links(parameter_names, List(specification["transform"])), coefficient_links));
    List bound = specification["bound"];
    NumericMatrix minmax = bound["minmax"];
    bounds = make_bound_specs_pt(minmax, colnames(minmax), parameters, bound);
  }

  void evaluate(const Eigen::Ref<const byom::Vec>& candidate) {
    coefficients_.head(sampled_) = candidate;
    byom::Mat mapped = mapping_api_.evaluate(mapping_.get(), coefficients_, scratch_);
    std::copy(mapped.data(), mapped.data() + mapped.size(), parameters.base.begin());
  }
};

// One prepared observation component. Data, designs, bounds and native context
// survive every proposal batch; only candidate values and work buffers change.
class PreparedLikelihood {
  DataFrame data_;
  std::string type_;
  double min_ll_;
  int rows_, responses_ = 1;
  PreparedMapping mapping_;
  std::vector<int> row_ok_;
  IntegerVector expand_;
  NumericVector outcomes_;
  NativeRaceEvaluator native_race_;

  List context_;
  std::unique_ptr<AccumulatRBridgePlan> bridge_;
  NumericMatrix runtime_;
  IntegerVector trial_counts_;
  LogicalVector trial_ok_;
  NumericVector trial_loglik_;
  int rows_per_trial_ = 0;
  std::vector<int> weight_columns_;
  accumulatr::loglik_trials_ccallable_t accumulatr_ = nullptr;

public:
  PreparedLikelihood(const DataFrame& data, const List& specification,
                     const CharacterVector& coefficient_names, double min_ll)
    : data_(clone(data)), type_(as<std::string>(specification["c_name"])),
      min_ll_(min_ll), rows_(data_.nrows()), mapping_(rows_, specification, coefficient_names),
      row_ok_(rows_, 1) {
    if (rows_ < 1) stop("A likelihood component must contain observation rows");
    if (specification.containsElementNamed("trend") &&
        !Rf_isNull(specification["trend"]))
      stop("BYOM estimation does not yet support EMC2 trends");
    if (type_ == "AccumulatR") {
      context_ = specification["accumulatr_context"];
      SEXP native = context_["native"];
      if (TYPEOF(native) != EXTPTRSXP || !R_ExternalPtrAddr(native))
        stop("AccumulatR likelihood context is missing");
      List recipe = context_["bridge"], bound = specification["bound"];
      bridge_.reset(new AccumulatRBridgePlan(
        accumulatr_bridge_plan(recipe, mapping_.parameters, bound, mapping_.bounds)));
      runtime_ = clone(NumericMatrix(recipe["defaults"]));
      trial_counts_ = clone(IntegerVector(context_["trial_counts"]));
      if (!trial_counts_.size() || runtime_.nrow() % trial_counts_.size())
        stop("AccumulatR parameter rows do not form complete trial blocks");
      for (int count : trial_counts_) if (count < 1)
        stop("AccumulatR trial multiplicities must be positive");
      rows_per_trial_ = runtime_.nrow() / trial_counts_.size();
      trial_ok_ = LogicalVector(trial_counts_.size());
      trial_loglik_ = NumericVector(trial_counts_.size());
      CharacterVector columns = colnames(runtime_);
      // The AccumulatR layout is q, t0, distribution slots p1...pK,
      // followed by the sampled non-reference mixture weights.
      for (int j = 2; j < runtime_.ncol(); ++j) {
        std::string name = as<std::string>(columns[j]);
        bool slot = name.size() > 1 && name[0] == 'p' &&
          name.find_first_not_of("0123456789", 1) == std::string::npos;
        if (!slot) weight_columns_.push_back(j);
      }
      accumulatr_ = accumulatr::loglik_trials_ccallable();
    } else if (type_ == "MRI" || type_ == "MRI_AR1") {
      outcomes_ = extract_y(data_);
    } else {
      const std::vector<std::string> supported = {"DDM", "CDM", "PSDM", "PHSDM",
        "ORDERED_PROBIT", "ORDERED_LOGIT", "MULTINOMIAL_LOGIT", "LNR", "LBA", "RDM", "RDM-A0"};
      if (std::find(supported.begin(), supported.end(), type_) == supported.end())
        stop("Unsupported native BYOM likelihood '%s'", type_.c_str());
      if (type_ == "LNR" || type_ == "LBA" || type_ == "RDM" || type_ == "RDM-A0")
        native_race_ = prepare_native_race(type_, data_, mapping_.parameters, min_ll_);
      expand_ = data_.attr("expand");
      if (!expand_.size()) stop("Native likelihood data need trial expansion indices");
      if (type_ == "ORDERED_PROBIT" || type_ == "ORDERED_LOGIT" ||
          type_ == "MULTINOMIAL_LOGIT" || native_race_) {
        IntegerVector levels = data_["lR"];
        responses_ = unique(levels).size();
        if (responses_ < 1 || rows_ % responses_)
          stop("Response rows must form complete trial blocks");
      }
      int trials = rows_ / responses_;
      for (int index : expand_) if (index < 1 || index > trials)
        stop("Trial expansion index is out of range");
    }
  }

  double evaluate(const Eigen::Ref<const byom::Vec>& candidate) {
    mapping_.evaluate(candidate);
    if (accumulatr_) {
      bool all_valid = c_do_bound_pt(mapping_.parameters, bridge_->active_bounds, row_ok_);
      fill_accumulatr_runtime_parameters(mapping_.parameters, *bridge_, runtime_);
      for (int row = 0; row < rows_ && !weight_columns_.empty(); row += rows_per_trial_) {
        double sum = 0;
        bool valid = true;
        for (int column : weight_columns_) {
          double value = runtime_(row, column);
          valid = valid && std::isfinite(value) && value >= 0;
          sum += value;
        }
        if (!valid || sum > 1) { row_ok_[row] = 0; all_valid = false; }
      }
      if (!all_valid) prepare_accumulatr_trial_ok(row_ok_, rows_per_trial_, trial_ok_);
      accumulatr_(context_["native"], runtime_, data_,
        all_valid ? R_NilValue : static_cast<SEXP>(trial_ok_), min_ll_, trial_loglik_.begin());
      double result = 0;
      for (int trial = 0; trial < trial_counts_.size(); ++trial)
        result += trial_counts_[trial] * trial_loglik_[trial];
      return result;
    }

    c_do_bound_pt(mapping_.parameters, mapping_.bounds, row_ok_);
    if (native_race_) return native_race_(mapping_.parameters, row_ok_);
    NumericMatrix& pars = mapping_.parameters.base;
    if (type_ == "DDM")
      return c_log_likelihood_DDM(pars, data_, rows_, expand_, min_ll_, row_ok_);
    if (type_ == "CDM")
      return c_log_likelihood_CDM(pars, data_, rows_, expand_, min_ll_, row_ok_);
    if (type_ == "PSDM")
      return c_log_likelihood_PSDM(pars, data_, rows_, expand_, min_ll_, row_ok_);
    if (type_ == "PHSDM")
      return c_log_likelihood_PHSDM(pars, data_, rows_, expand_, min_ll_, row_ok_);
    if (type_ == "MRI" || type_ == "MRI_AR1")
      return type_ == "MRI_AR1"
        ? c_log_likelihood_MRI_white(pars, outcomes_, row_ok_, rows_, pars.ncol(), min_ll_)
        : c_log_likelihood_MRI(pars, outcomes_, row_ok_, rows_, pars.ncol(), min_ll_);
    lr_all(row_ok_, responses_);
    if (type_ == "MULTINOMIAL_LOGIT")
      return c_log_likelihood_multinomial_logit(pars, data_, responses_, expand_, min_ll_, row_ok_);
    return c_log_likelihood_ordered(pars, data_, responses_, expand_, min_ll_, row_ok_,
                                    type_ == "ORDERED_PROBIT");
  }
};

using PreparedFactor = std::vector<std::unique_ptr<PreparedLikelihood>>;
} // namespace

List map_parameters_byom(const NumericMatrix& candidates, const List& specification,
                         int rows, int responses, bool all_parameters) {
  PreparedMapping mapping(rows, specification, colnames(candidates), all_parameters);
  List result(candidates.nrow());
  std::vector<int> valid(rows);
  for (int row = 0; row < candidates.nrow(); ++row) {
    byom::Vec candidate(candidates.ncol());
    for (int column = 0; column < candidates.ncol(); ++column)
      candidate[column] = candidates(row, column);
    mapping.evaluate(candidate);
    c_do_bound_pt(mapping.parameters, mapping.bounds, valid);
    if (responses > 1) lr_all(valid, responses);
    NumericMatrix parameters = clone(mapping.parameters.base);
    parameters.attr("ok") = LogicalVector(valid.begin(), valid.end());
    result[row] = parameters;
  }
  return result;
}

// Each factor is one participant. An entry may be a data frame, or a list of
// data frames for jointly fitted observation components sharing that participant.
// Specifications have the same nesting; p_types gives the native parameter order.
// [[Rcpp::export]]
SEXP emc_likelihood(List dadm_list, List specifications,
                    CharacterVector coefficient_names, double min_ll) {
  if (dadm_list.size() != specifications.size() || !dadm_list.size() ||
      !coefficient_names.size() || !std::isfinite(min_ll))
    stop("Invalid native likelihood preparation dimensions or likelihood floor");
  auto factors = std::make_shared<std::vector<PreparedFactor>>(dadm_list.size());
  for (int factor = 0; factor < dadm_list.size(); ++factor) {
    SEXP observations = dadm_list[factor];
    if (Rf_inherits(observations, "data.frame")) {
      (*factors)[factor].emplace_back(new PreparedLikelihood(
        DataFrame(observations), List(specifications[factor]), coefficient_names, min_ll));
    } else {
      List components(observations), specs = specifications[factor];
      if (!components.size() || components.size() != specs.size())
        stop("Joint likelihood components and specifications must align");
      for (int component = 0; component < components.size(); ++component)
        (*factors)[factor].emplace_back(new PreparedLikelihood(
          DataFrame(components[component]), List(specs[component]), coefficient_names, min_ll));
    }
  }
  const int columns = coefficient_names.size();
  auto callback = new byom::Likelihood([factors, columns](int factor, const byom::Mat& candidates) {
    if (factor < 0 || factor >= static_cast<int>(factors->size()) || candidates.cols() != columns)
      throw std::invalid_argument("Native likelihood factor or coefficient dimensions are invalid");
    byom::Vec result = byom::Vec::Zero(candidates.rows());
    for (int row = 0; row < candidates.rows(); ++row) {
      byom::Vec candidate = candidates.row(row).transpose();
      for (const auto& component : (*factors)[factor]) result[row] += component->evaluate(candidate);
    }
    return result;
  });
  return XPtr<byom::Likelihood>(callback, true, Rf_install(byom::likelihood_pointer_tag));
}
