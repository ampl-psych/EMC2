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
  int sampled_, rows_;
  const byom::MappingAPI& mapping_api_;
  std::unique_ptr<byom::MappingPlan, void (*)(byom::MappingPlan*)> mapping_;
  byom::MappingScratch scratch_;
  byom::Vec coefficients_;
public:
  ParamTable parameters;
  std::vector<BoundSpec> bounds;

  PreparedMapping(int rows, const List& specification,
                  const CharacterVector& coefficient_names)
    : sampled_(coefficient_names.size()), rows_(rows), mapping_api_(byom::mapping_api()),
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
    bounds = prepare_bounds(parameters, List(specification["bound"]));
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
  AccumulatRBridgePlan bridge_;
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
    if (type_ == "AccumulatR") {
      context_ = specification["accumulatr_context"];
      SEXP native = context_["native"];
      if (TYPEOF(native) != EXTPTRSXP || !R_ExternalPtrAddr(native))
        stop("AccumulatR likelihood context is missing");
      List recipe = context_["bridge"];
      bridge_ = prepare_accumulatr_bridge(recipe, mapping_.parameters, mapping_.bounds);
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
      bool all_valid = check_bounds(mapping_.parameters, bridge_.active_bounds, row_ok_);
      fill_accumulatr_runtime_parameters(mapping_.parameters, bridge_, runtime_);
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

    check_bounds(mapping_.parameters, mapping_.bounds, row_ok_);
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
    trial_bounds(row_ok_, responses_);
    if (type_ == "MULTINOMIAL_LOGIT")
      return c_log_likelihood_multinomial_logit(pars, data_, responses_, expand_, min_ll_, row_ok_);
    return c_log_likelihood_ordered(pars, data_, responses_, expand_, min_ll_, row_ok_,
                                    type_ == "ORDERED_PROBIT");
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
    check_bounds(mapping.parameters, mapping.bounds, valid);
    trial_bounds(valid, responses);
    NumericMatrix parameters = clone(mapping.parameters.base);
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
  const int columns = coefficient_names.size();
  auto callback = new byom::Likelihood([factors, columns](int factor, const byom::Mat& candidates) {
    if (factor < 0 || factor >= static_cast<int>(factors->size()) || candidates.cols() != columns)
      throw std::invalid_argument("Native likelihood factor or coefficient dimensions are invalid");
    byom::Vec result(candidates.rows());
    for (int row = 0; row < candidates.rows(); ++row) {
      byom::Vec candidate = candidates.row(row).transpose();
      result[row] = (*factors)[factor]->evaluate(candidate);
    }
    return result;
  });
  return XPtr<byom::Likelihood>(callback, true, Rf_install(byom::likelihood_pointer_tag));
}
