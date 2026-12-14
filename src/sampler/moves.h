#ifndef EMC2_SAMPLER_MOVES_H
#define EMC2_SAMPLER_MOVES_H

#include "group.h"
#include "likelihood.h"
#include "particle.h"

namespace emc2 {

// These optional kernels share the sampler's RNG and parallel likelihood pool.
// Construct only the moves selected for the current adaptation window or sample.
class CoupledMove {
  std::vector<arma::uvec> anchors_;
  std::vector<arma::mat> precision_, proposals_;
  std::vector<arma::vec> linear_, values_;
  std::vector<std::vector<GaussianMixture>> history_;
  arma::vec correction_;
 public:
  CoupledMove(const Rcpp::List& sampler, const Rcpp::List& settings);
  void draw(Random& rng, const GroupState& group, arma::mat& alpha,
            arma::vec& ll, Likelihoods& likelihood);
};

class CovarianceMove {
  std::vector<std::pair<arma::uword, arma::uword>> pairs_;
  std::vector<arma::mat> proposals_;
  std::vector<arma::vec> values_;
 public:
  CovarianceMove(const GroupSampler& group, int subjects);
  double draw(Random& rng, GroupState& group, arma::mat& alpha,
              arma::vec& ll, Likelihoods& likelihood, double scale);
};

} // namespace emc2
#endif
