#include "moves.h"

namespace emc2 {

CoupledMove::CoupledMove(const Rcpp::List& sampler, const Rcpp::List& settings) {
  const int n = Rcpp::as<int>(sampler["n_subjects"]);
  precision_.resize(n); linear_.resize(n); history_.resize(n);
  proposals_.resize(n); values_.resize(n); correction_.set_size(n);
  const Rcpp::List anchors = settings["anchors"];
  const Rcpp::List geometry = settings.containsElementNamed("geometry") ?
    Rcpp::as<Rcpp::List>(settings["geometry"]) : Rcpp::as<Rcpp::List>(sampler["lik_prec"]);
  for (SEXP anchor : anchors) anchors_.push_back(Rcpp::as<arma::uvec>(anchor) - 1);
  const Rcpp::List chains_var = sampler["chains_var"], chains_mu = sampler["chains_mu"];
  const bool has_history = sampler.containsElementNamed("history") && !Rf_isNull(sampler["history"]);
  const Rcpp::List histories = has_history ? Rcpp::as<Rcpp::List>(sampler["history"]) : Rcpp::List();
  for (int s = 0; s < n; ++s) if (!Rf_isNull(geometry[s])) {
    Rcpp::List q = geometry[s];
    if (q.containsElementNamed("post")) q = Rcpp::as<Rcpp::List>(q["post"]);
    precision_[s] = Rcpp::as<arma::mat>(q["prec"]);
    linear_[s] = Rcpp::as<arma::vec>(q["lin"]);
    const Rcpp::List h = has_history ? Rcpp::as<Rcpp::List>(histories[s]) :
      Rcpp::List::create(Rcpp::_["mu"] = Rcpp::as<arma::vec>(chains_mu[s]),
                         Rcpp::_["var"] = Rcpp::List::create(chains_var[s]));
    const Rcpp::List vars = h["var"];
    const arma::mat means = has_history ? Rcpp::as<arma::mat>(h["mu"]) :
      arma::mat(Rcpp::as<arma::vec>(chains_mu[s]));
    for (const auto& idx : anchors_) {
      std::vector<arma::mat> covariances;
      for (SEXP v : vars) {
        const arma::mat covariance = Rcpp::as<arma::mat>(Rf_isNull(v) ? static_cast<SEXP>(chains_var[s]) : v);
        covariances.push_back(covariance.submat(idx, idx));
      }
      history_[s].emplace_back(means.rows(idx), covariances);
    }
  }
}

void CoupledMove::draw(Random& rng, const GroupState& group, arma::mat& alpha,
                       arma::vec& ll, Likelihoods& likelihood) {
  const int b = static_cast<int>(rng.runif(0, anchors_.size()));
  const arma::uvec& idx = anchors_[b];
  for (arma::uword s = 0; s < alpha.n_cols; ++s) {
    const arma::vec current = alpha.col(s);
    arma::vec next = current;
    correction_[s] = 0;
    if (!precision_[s].is_empty()) {
      arma::mat root;
      if (!arma::chol(root, precision_[s] + group.tvinv)) {
        proposals_[s] = current.t(); correction_[s] = arma::datum::inf;
        continue;
      }
      // Solve only for the mean and anchor covariance columns. No full inverse.
      arma::mat rhs(alpha.n_rows, idx.n_elem + 1, arma::fill::zeros);
      rhs.col(0) = linear_[s] + group.tvinv * group.subj_mu.col(s);
      for (arma::uword j = 0; j < idx.n_elem; ++j) rhs(idx[j], j + 1) = 1;
      const arma::mat solved = arma::solve(arma::trimatu(root),
        arma::solve(arma::trimatl(root.t()), rhs));
      const arma::vec mean = solved.col(0);
      const arma::mat columns = solved.tail_cols(idx.n_elem);
      const arma::mat marginal = arma::symmatu(columns.rows(idx));
      const arma::vec anchor = history_[s][b].draw(rng, 1, 1).row(0).t();
      arma::vec z(alpha.n_rows);
      for (double& value : z) value = rng.rnorm(0, 1);
      next = mean + arma::solve(arma::trimatu(root), z);
      next += columns * arma::solve(marginal, anchor - next.elem(idx), arma::solve_opts::likely_sympd);
      next.elem(idx) = anchor;
      arma::mat pair(2, idx.n_elem);
      pair.row(0) = current.elem(idx).t(); pair.row(1) = anchor.t();
      const arma::vec ratio = Gaussian(marginal).log_density(pair, mean.elem(idx)) -
        history_[s][b].log_density(pair, 1);
      // q = history(anchor) * Gaussian(rest | anchor). The Gaussian prior
      // cancels exactly, leaving the true likelihood and this proposal ratio.
      correction_[s] = arma::dot(next - current,
        linear_[s] - .5 * precision_[s] * (next + current)) - (ratio[1] - ratio[0]);
    }
    proposals_[s] = next.t();
  }
  likelihood.evaluate([&](int s) -> const arma::mat& { return proposals_[s]; }, values_);
  for (arma::uword s = 0; s < alpha.n_cols; ++s) if (!precision_[s].is_empty()) {
    const double lr = values_[s][0] - ll[s] - correction_[s];
    if (std::isfinite(lr) && std::log(rng.runif(0, 1)) < lr) {
      alpha.col(s) = proposals_[s].row(0).t(); ll[s] = values_[s][0];
    }
  }
}

CovarianceMove::CovarianceMove(const GroupSampler& group, int subjects)
  : proposals_(subjects), values_(subjects) {
  for (const auto& block : group.covariance_blocks())
    for (arma::uword i = 0; i < block.n_elem; ++i)
      for (arma::uword j = i + 1; j < block.n_elem; ++j)
        pairs_.emplace_back(block[i], block[j]);
}

double CovarianceMove::draw(Random& rng, GroupState& group, arma::mat& alpha,
                            arma::vec& ll, Likelihoods& likelihood, double scale) {
  const auto pair = pairs_[static_cast<size_t>(rng.runif(0, pairs_.size()))];
  const arma::uvec j = {pair.first, pair.second};
  const double angle = rng.rnorm(0, scale), c = std::cos(angle), s = std::sin(angle);
  const double ratio = std::sqrt(group.a_half[j[1]] / group.a_half[j[0]]);
  const arma::mat A = {{c, -s * ratio}, {s / ratio, c}};
  const arma::mat moved = A * (alpha.rows(j) - group.subj_mu.rows(j)) + group.subj_mu.rows(j);
  for (arma::uword k = 0; k < alpha.n_cols; ++k) {
    proposals_[k] = alpha.col(k).t();
    proposals_[k](0, j[0]) = moved(0, k); proposals_[k](0, j[1]) = moved(1, k);
  }
  likelihood.evaluate([&](int k) -> const arma::mat& { return proposals_[k]; }, values_);
  double lr = 0;
  for (arma::uword k = 0; k < alpha.n_cols; ++k) lr += values_[k][0] - ll[k];
  if (!std::isfinite(lr) || std::log(rng.runif(0, 1)) >= lr) return 0;
  // A preserves the conditional inverse-Wishart scale and has determinant one.
  // The Gaussian and covariance-prior densities and Jacobians cancel.
  alpha.rows(j) = moved;
  group.tvar.rows(j) = A * group.tvar.rows(j);
  group.tvar.cols(j) = group.tvar.cols(j) * A.t();
  const arma::mat inverse = {{c, s * ratio}, {-s / ratio, c}};
  group.tvinv.rows(j) = inverse.t() * group.tvinv.rows(j);
  group.tvinv.cols(j) = group.tvinv.cols(j) * inverse;
  for (arma::uword k = 0; k < alpha.n_cols; ++k) ll[k] = values_[k][0];
  return 1;
}

} // namespace emc2
