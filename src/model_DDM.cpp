#include "likelihood_bridge.h"
#include "simulation.hpp"
#include <rogR/interval.h>
#include <rogR/simulate.h>
#include <array>
#include <map>
#include <tuple>

namespace {

// EMC2 uses a free diffusion scale and expresses SZ as a fraction of
// the largest possible starting range. rogR uses unit diffusion.
struct Diffusion {
  double s, v, a, sv, t0, st, z, width, range, sz;

  Diffusion(const byom::Mat& p, int i)
    : s(p(i,5)), v(p(i,0)/s), a(p(i,1)/s), sv(p(i,2)/s), t0(p(i,3)), st(p(i,4)),
      z(p(i,6)), width(2 * std::min(z, 1-z)), range(p(i,7)), sz(width * range) {}

  // From rogR's (a, v, t0, z, sv, sz, st0) to the columns of DDM()$p_types.
  std::array<double, 8> pullback(const double* g) const {
    const double scale = -(a*g[0] + v*g[1] + sv*g[4])/s;
    const double bias = g[3] + 2 * range * ((z < .5) - (z > .5)) * g[5];
    return {g[1]/s, g[0]/s, g[4]/s, g[2], g[6], scale, bias, width*g[5]};
  }
};

struct Exact {
  int row, side;
  double rt;
};

struct Window {
  int side;
  double lt, lc, uc, ut;
  std::vector<int> rows;
};

struct Trials {
  std::vector<Exact> exact;
  std::vector<Window> censored, truncated;

  template<bool Gradient>
  void evaluate(const byom::Mat& p, const std::vector<int>& valid,
                std::vector<double>& ll, double* seed) const {
    double g[7];
    double* score = Gradient ? g : nullptr;
    const int n = p.rows();
    for (const auto& trial : exact) {
      const int i = trial.row;
      if (!valid[i]) { ll[i] = -INFINITY; continue; }
      const Diffusion d(p, i);
      ll[i] = rogr::log_density(trial.rt, trial.side, d.a, d.v, d.t0, d.z, d.sv, d.sz, d.st, score);
      if constexpr (Gradient) {
        const auto grad = d.pullback(g);
        for (int j = 0; j < 8; ++j) seed[i + n*j] = grad[j];
      }
    }
    auto windows = [&](const std::vector<Window>& grouped, bool normalize) {
      for (const auto& w : grouped) {
        auto first = std::find_if(w.rows.begin(), w.rows.end(), [&](int i) { return valid[i]; });
        if (first == w.rows.end()) {
          for (int i : w.rows) ll[i] = -INFINITY;
          continue;
        }
        const Diffusion d(p, *first);
        const double mass = normalize
          ? rogr::log_interval(w.lt, w.ut, 0, d.a, d.v, d.t0, d.z, d.sv, d.sz, d.st, score)
          : rogr::log_tails(w.lt, w.lc, w.uc, w.ut, w.side, d.a, d.v, d.t0, d.z, d.sv, d.sz, d.st, score);
        for (int i : w.rows)
          ll[i] = valid[i] && std::isfinite(mass) ? (normalize ? ll[i] - mass : mass) : -INFINITY;
        if constexpr (Gradient) {
          const auto grad = d.pullback(g);
          for (int j = 0; j < 8; ++j)
            for (int i : w.rows) seed[i + n*j] += normalize ? -grad[j] : grad[j];
        }
      }
    };
    windows(censored, false);
    windows(truncated, true);
  }
};

} // namespace

void prepare_ddm_simulator(TrialGenerator& generator) {
  generator.draw = [sim = rogr::Simulator{}](TrialGenerator&, const byom::Mat& p, int,
      std::vector<int>& response, std::vector<double>& time, byom::RNG& rng) mutable {
    auto uniform = [&rng] { return byom::uniform(rng); };
    const Diffusion d(p, 0);
    sim.prepare(uniform, d.a, d.v, d.z, d.sv, d.sz);
    time[0] = sim.draw(uniform, response[0], d.t0, d.st);
    return -1;
  };
}

DDMEvaluator prepare_ddm(const Rcpp::DataFrame& data, const std::vector<BoundSpec>& bounds) {
  const int n = data.nrows();
  const Rcpp::IntegerVector response = data["R"];
  const auto column = [&](const char* name) {
    return data.containsElementNamed(name) ? Rcpp::as<Rcpp::NumericVector>(data[name])
                                          : Rcpp::NumericVector();
  };
  const auto rt = Rcpp::as<Rcpp::NumericVector>(data["rt"]);
  const auto code = column("missingness");
  const auto LT = column("LT"), UT = column("UT"), LC = column("LC"), UC = column("UC");
  auto value = [](const Rcpp::NumericVector& x, int i, double fallback) {
    return x.size() && !R_IsNA(x[i]) ? x[i] : fallback;
  };

  auto trials = std::make_shared<Trials>();
  trials->exact.reserve(n);
  // BYOM groups rows with identical mapped values, including any trend inputs.
  // Evaluate repeated censoring and truncation probabilities once per design.
  using Design = std::array<int, 8>;
  std::vector<Design> design;
  using Index = std::map<std::tuple<Design, int, double, double, double, double>, int>;
  Index censoring, truncation;
  auto add = [&](Index& index, std::vector<Window>& windows, int i, int side,
                 double lt, double lc, double uc, double ut) {
    if (design.empty()) {
      design.resize(n);
      for (const auto& par : bounds) {
        if (par.col_idx >= int(Design{}.size())) continue;
        for (const auto& group : par.groups)
          for (int row : group) design[row][par.col_idx] = group.front();
      }
    }
    auto entry = index.emplace(std::make_tuple(design[i], side, lt, lc, uc, ut), windows.size());
    if (entry.second) windows.push_back({side, lt, lc, uc, ut, {}});
    windows[entry.first->second].rows.push_back(i);
  };
  for (int i = 0; i < n; ++i) {
    const int side = response[i] == NA_INTEGER ? 0 : response[i];
    const double lt = value(LT, i, 0), ut = value(UT, i, INFINITY);
    const double lc = value(LC, i, 0), uc = value(UC, i, INFINITY);
    const double missing = code.size() ? code[i] : NA_REAL;
    if (!(0 <= lt && lt < ut && 0 <= lc && lc <= uc))
      Rcpp::stop("DDM requires 0 <= LT < UT and 0 <= LC <= UC.");
    if (R_IsNA(missing)) {
      if (!std::isfinite(rt[i]))
        Rcpp::stop("For a censored DDM trial, supply missingness and the corresponding LC or UC.");
      trials->exact.push_back({i, side, rt[i]});
    } else {
      const bool left = missing == 1 || missing == 3;
      const bool right = missing == 2 || missing == 3;
      if (!R_IsNA(rt[i]) || !(left || right))
        Rcpp::stop("Censored DDM trials require rt = NA and missingness 1, 2 or 3.");
      if ((left && !(lt < lc && lc <= ut)) || (right && !(lt <= uc && uc < ut)))
        Rcpp::stop("Censored DDM trials require LT < LC <= UT or LT <= UC < UT.");
      add(censoring, trials->censored, i, side, lt, left ? lc : lt, right ? uc : ut, ut);
    }
    if (lt > 0 || std::isfinite(ut))
      add(truncation, trials->truncated, i, 0, lt, lt, ut, ut);
  }
  return [trials](const byom::Mat& p, const std::vector<int>& valid,
                  std::vector<double>& ll, byom::Mat* derivative) {
    if (derivative) {
      derivative->setZero();
      trials->evaluate<true>(p, valid, ll, derivative->data());
    } else trials->evaluate<false>(p, valid, ll, nullptr);
  };
}
