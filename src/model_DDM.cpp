// Wiener first-passage series adapted from WienR (GPL-2).
// Christoph Klauer and Raphael Hartmann, University of Freiburg.
#include "likelihood_bridge.h"
#include "gauss.h"
#include "tools.h"
#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <memory>
#include <tuple>

namespace {

constexpr double DDM_LOG_EPS = -5.298317366548036;       // log(0.005)
constexpr double DDM_LOG_INNER_EPS = -7.600902459542082; // log(0.0005)
constexpr double DDM_CDF_LOG_EPS = -27.631021115928548;  // log(1e-12)

double ks(double t, double w, double eps) {
  const double K1    = (std::sqrt(2.0 * t) + w) / 2.0;
  const double u_eps = std::fmin(-1.0, M_LN2 + M_LNPI + 2.0 * std::log(t) + 2.0 * eps);
  const double arg   = -t * (u_eps - std::sqrt(-2.0 * u_eps - 2.0));
  const double K2    = (arg > 0.0) ? 0.5 * (std::sqrt(arg) - w) : K1;
  return std::ceil(std::fmax(K1, K2));
}

double kl(double q, double err) {
  const double K1   = 1.0 / (M_PI * std::sqrt(q));
  const double temp = -2.0 * (std::log(M_PI * q) + err);
  const double K2   = (temp >= 0.0) ? std::sqrt(temp / (M_PI * M_PI * q)) : 0.0;
  return std::ceil(std::fmax(K1, K2));
}

// Short-time and long-time series, scaled by the leading exponential.
double logfs_linear(double t, double w, int K) {
  if (w == 0.0) return -INFINITY;
  if (K < 0)    K = 0;

  const double inv_twot = 1.0 / (2.0 * t);
  double sum_plus  = w;
  double sum_minus = 0.0;

#pragma omp simd reduction(+:sum_plus,sum_minus)
  for (int k = 1; k <= K; ++k) {
    const double t1 = w + 2.0 * k;
    const double t2 = w - 2.0 * k;
    sum_plus  += t1    * std::exp(-(t1*t1-w*w)*inv_twot);
    sum_minus += (-t2) * std::exp(-(t2*t2-w*w)*inv_twot);
  }

  const double S = sum_plus - sum_minus;
  if (!(S > 0.0)) return -INFINITY;
  return -0.5 * M_LN2 - M_LN_SQRT_PI - 1.5 * std::log(t) + std::log(S) - w*w*inv_twot;
}

double logfl_linear(double q, double w, int K) {
  if (w == 0.0 || K <= 0) return -INFINITY;

  const double halfq = q / 2.0;
  double sum_plus = 0.0, sum_minus = 0.0;

#pragma omp simd reduction(+:sum_plus,sum_minus)
  for (int k = 1; k <= K; ++k) {
    const double kpi  = k * M_PI;
    const double base = k * std::sin(kpi * w) * std::exp(-(kpi*kpi-M_PI*M_PI)*halfq);
    sum_plus  += (base > 0.0) ?  base : 0.0;
    sum_minus += (base < 0.0) ? -base : 0.0;
  }

  const double S = sum_plus - sum_minus;
  if (!(S > 0.0)) return -INFINITY;
  return std::log(S) + M_LNPI - M_PI*M_PI*halfq;
}

// Log density of the Wiener first-passage time.
double dwiener(double q, double a, double vn, double wn, double sv,
               double log_eps = DDM_LOG_EPS) {
  if (q == 0.0) return -INFINITY;

  double v, w;
  if (q >= 0.0) { w = 1.0 - wn; v = -vn; }
  else          { q = std::fabs(q); w = wn; v = vn; }

  const double q_asq   = q / (a * a);
  const double eta_sqr = sv * sv;
  const double denom   = 1.0 + eta_sqr * q;
  const double lg1     = (eta_sqr * (a * w) * (a * w) - 2.0 * a * v * w - v * v * q)
    / (2.0 * denom)
    - 2.0 * std::log(a) - 0.5 * std::log(denom);

  const double es = log_eps - lg1;
  const double kss = ks(q_asq, w, es);
  const double kll = kl(q_asq, es);
  return lg1 + (2 * kss <= kll ? logfs_linear(q_asq, w, static_cast<int>(kss))
                              : logfl_linear(q_asq, w, static_cast<int>(kll)));
}

// Log probability of eventually hitting the lower boundary.
double logP(double a, double v, double w) {
  const double z = 2 * v * a;
  if (z == 0) return std::log1p(-w);
  return std::log(-std::expm1(-std::abs(z) * (1-w))) - std::log(-std::expm1(-std::abs(z)))
         - std::max(z, 0.0) * w;
}

double Ks(double t, double v, double a, double w, double eps) {
  const double K1  = 0.5 * (std::fabs(v) / a * t - w);
  const double arg = std::exp(v * a * w + v * v * t / 2.0 + eps) / 2.0;
  if (arg >= 0.5) return std::ceil(K1);
  const double K2 = -std::sqrt(t) / (2.0 * a) * gsl_cdf_ugaussian_Pinv(arg);
  return std::ceil(std::fmax(K1, K1 + K2));
}

double Kl(double t, double v, double a, double w, double err) {
  const double api   = a / M_PI;
  const double vsq   = v * v;
  const double L1    = std::sqrt(1.0 / t) * api;
  const double inner = err + std::log(M_PI * t / 2.0 * (vsq + (M_PI / a) * (M_PI / a)))
    + v * a * w + vsq * t / 2.0;
  const double L2    = std::sqrt(std::fmax(1.0, -2.0 / t * api * api * inner));
  return std::ceil(std::fmax(L1, L2));
}

// Log CDF from the short-time series.
double logFs(double t, double v, double a, double w, int K) {
  // Cancel the Gaussian exponents analytically before evaluating normal tails.
  double fplus = -INFINITY, fminus = -INFINITY;
  const double sqt  = std::sqrt(t);
  const double vt   = v * t;
  const double c    = 0.5 * v * v * t;
  const double temp = -v * a * w - c;

  for (int k = K; k >= 0; k--) {
    // Positive terms: r = a*(2k + w)
    const double rp   = a * (2.0 * k + w);
    const double pos1 = (-rp * v + c) + lnnorm(-(rp - vt) / sqt);
    const double pos2 = (+rp * v + c) + lnnorm(-(rp + vt) / sqt);
    fplus = logsum(logsum(pos1, pos2), fplus);

    // Negative terms: r = a*(2k + 2 - w)
    const double rm   = a * (2.0 * k + 2.0 - w);
    const double neg1 = (-rm * v + c) + lnnorm(-(rm - vt) / sqt);
    const double neg2 = (+rm * v + c) + lnnorm(-(rm + vt) / sqt);
    fminus = logsum(logsum(neg1, neg2), fminus);
  }

  return logdiff(fplus, fminus)+temp;
}

// Log remaining boundary mass from the large-time series.
double logFl(double q, double v, double a, double w, int K) {
  double fplus = -INFINITY, fminus = -INFINITY;
  const double la = std::log(a), lv = std::log(std::abs(v));
  const double half_pia_sq_q = 0.5 * (M_PI / a) * (M_PI / a) * q;

  for (int k = K; k >= 1; k--) {
    const double temp0  = std::log(k);
    const double kpi    = k * M_PI;
    const double check  = std::sin(kpi * w);
    if (check == 0.0) continue;

    const double temp = temp0 - logsum(2.0 * lv, 2.0 * (temp0 + M_LNPI - la))
                              - k * half_pia_sq_q * k
                              + std::log(std::fabs(check));
    if (check > 0.0) fplus  = logsum(temp, fplus);
    else             fminus = logsum(temp, fminus);
  }
  return logdiff(fplus, fminus) - v * a * w - 0.5 * v * v * q;
}

// Sum the smaller tail directly to retain accuracy for rare choices.
double wiener_tail(double q, double a, double v, double w, bool remaining) {
  if (std::isinf(q)) return remaining ? -INFINITY : logP(a, v, w);
  const double scaled = q / (a * a);
  const double factor = M_LN2 + M_LNPI - 2 * std::log(a);
  auto upper = [&]() {
    const int k = std::ceil(std::sqrt(1 + 80 / (M_PI*M_PI * scaled)));
    return factor + logFl(q, v, a, w, k);
  };
  if (remaining && scaled >= 0.1) return upper();
  const double mass = logP(a, v, w);
  const double eps = DDM_CDF_LOG_EPS + mass;
  const double short_terms = Ks(q, v, a, w, eps);
  const double long_terms = Kl(q, v, a, w, eps);
  if (3 * short_terms < long_terms) {
    const double cdf = logFs(q, v, a, w, static_cast<int>(short_terms));
    if (!remaining) return cdf;
    return cdf < mass - M_LN2 ? logdiff(mass, cdf) : upper();
  }
  if (remaining) return upper();
  return logdiff(mass, factor + logFl(q, v, a, w, static_cast<int>(long_terms)));
}

template<class F>
double integrate(F f, int dimensions, const double* upper, double absolute,
                 double relative, int limit = 6000) {
  auto evaluate = [](unsigned, const double* x, void* context, unsigned, double* result) {
    *result = (*static_cast<F*>(context))(x);
    return 0;
  };
  const double lower[] = {0, 0};
  double value, error;
  hcubature(evaluate, &f, dimensions, lower, upper, limit, absolute, relative, &value, &error);
  return value;
}

// Scale once per observation. The parameter columns follow DDM()$p_types.
struct Diffusion {
  double v, a, sv, t0, st, z, sz;

  Diffusion(const byom::Mat& p, int i)
    : v(p(i,0) / p(i,5)), a(p(i,1) / p(i,5)), sv(p(i,2) / p(i,5)),
      t0(p(i,3)), st(p(i,4)), z(p(i,6)), sz(2 * p(i,7) * std::min(z, 1-z)) {}

  double density(double time, int side) const {
    if (time <= 0) return -INFINITY;
    if (sz == 0 && st == 0) return dwiener(side * time, a, v, z, sv);
    const int dim = (sz > 0) + (st > 0);
    double upper[] = {1, 1};
    if (st > 0) upper[dim - 1] = std::min(1.0, time / st);
    return std::log(integrate([&](const double* x) {
      const double start = z + sz * (x[0] - 0.5);
      const double q = time - st * x[dim - 1];
      return std::exp(dwiener(side * q, a, v, start, sv, DDM_LOG_INNER_EPS));
    }, dim, upper, 0.0045, 0));
  }

  // The density integrates normal drift analytically. The overlap of the
  // nondecision interval with the observation window gives its exact weight.
  double integrated_interval(double lo, double hi, int side) const {
    const double first = std::max(0.0, lo - st);
    double cuts[] = {first, hi, 0, 0};
    int n = 2;
    if (st > 0) {
      if (lo > first) cuts[n++] = lo;
      if (hi - st > first && hi - st < hi) cuts[n++] = hi - st;
      std::sort(cuts, cuts + n);
    }
    constexpr double tolerance = 1e-7;
    const double unit = 1;
    double total = -INFINITY;
    for (int k = 1; k < n; ++k) {
      const double left = cuts[k-1], length = cuts[k] - left;
      if (length == 0) continue;
      // Transform long intervals on the a^2 time scale, including infinite tails.
      const bool tail = length > a*a;
      const double width = tail ? a*a : length;
      const double end = tail && std::isfinite(length) ? length / (width + length) : 1;
      double scale = 0, largest = -INFINITY;
      auto probability = [&](const double* x) {
        const double den = tail ? 1 - end*x[0] : 1;
        const double time = left + width*end*x[0]/den;
        const double overlap = st > 0
          ? (std::min(st, hi-time) - std::max(0.0, lo-time)) / st : 1;
        if (overlap <= 0) return 0.0;
        const double weight = std::log(overlap * width * end) - 2 * std::log(den);
        auto at_start = [&](const double* u) {
          const double start = z + sz * (u[0] - 0.5);
          double lp = -INFINITY;
          if (side <= 0) lp = dwiener(-time, a, v, start, sv, DDM_CDF_LOG_EPS);
          if (side >= 0) lp = logsum(lp, dwiener(time, a, v, start, sv, DDM_CDF_LOG_EPS));
          lp += weight;
          largest = std::max(largest, lp);
          return std::exp(lp - scale);
        };
        return sz == 0 ? at_start(x) : integrate(at_start, 1, &unit, 0, tolerance / 10);
      };
      double mass = integrate(probability, 1, &unit, 0, tolerance, 100000);
      if (mass < 1e-280 && std::isfinite(largest)) {
        scale = largest;
        mass = integrate(probability, 1, &unit, 0, tolerance, 100000);
      }
      total = logsum(total, scale + std::log(mass));
    }
    return total;
  }

  // Use CDF differences at early times and remaining mass in the tail.
  double boundary(double lo, double hi, int side) const {
    const double drift = side < 0 ? v : -v, start = side < 0 ? z : 1-z;
    if (lo == 0) return wiener_tail(hi, a, drift, start, false);
    if (std::isinf(hi)) return wiener_tail(lo, a, drift, start, true);
    const bool tail = lo >= 0.1 * a*a;
    const double high = wiener_tail(tail ? lo : hi, a, drift, start, tail);
    const double low = wiener_tail(tail ? hi : lo, a, drift, start, tail);
    // Fall back to direct integration when subtraction loses relative precision.
    if (high - low > 32 * std::numeric_limits<double>::epsilon() / 1e-10)
      return logdiff(high, low);
    return integrated_interval(lo, hi, side);
  }

  double interval(double lower, double upper, int side) const {
    const double lo = std::max(0.0, lower - t0), hi = upper - t0;
    if (hi <= lo) return -INFINITY;
    if (lo == 0 && std::isinf(hi) && side == 0) return 0;
    if (sv != 0 || sz != 0 || st != 0) return integrated_interval(lo, hi, side);
    if (side) return boundary(lo, hi, side);
    return logsum(boundary(lo, hi, -1), boundary(lo, hi, 1));
  }
};

struct Exact {
  int row, side;
  double rt;
};

struct Censored {
  int row, side;
  double lt, lc, uc, ut;
};

struct Truncation {
  double lower, upper;
  std::vector<int> rows;
};

struct Trials {
  std::vector<Exact> exact;
  std::vector<Censored> censored;
  std::vector<Truncation> truncated;

  void evaluate(const byom::Mat& p, const std::vector<int>& valid, std::vector<double>& ll) const {
    for (const auto& trial : exact) {
      const int i = trial.row;
      if (!valid[i]) { ll[i] = -INFINITY; continue; }
      const Diffusion d(p, i);
      const double time = trial.rt - d.t0;
      ll[i] = trial.side ? d.density(time, trial.side)
                         : logsum(d.density(time, -1), d.density(time, 1));
    }
    for (const auto& trial : censored) {
      const int i = trial.row;
      if (!valid[i]) { ll[i] = -INFINITY; continue; }
      const Diffusion d(p, i);
      double mass = -INFINITY;
      if (trial.lc > trial.lt) mass = d.interval(trial.lt, trial.lc, trial.side);
      if (trial.uc < trial.ut) mass = logsum(mass, d.interval(trial.uc, trial.ut, trial.side));
      ll[i] = mass;
    }
    for (const auto& window : truncated) {
      // Integration may have finished for only part of this group.
      auto first = std::find_if(window.rows.begin(), window.rows.end(), [&](int i) { return valid[i]; });
      if (first == window.rows.end()) continue;
      const double mass = Diffusion(p, *first).interval(window.lower, window.upper, 0);
      for (int row : window.rows) ll[row] -= mass;
    }
  }
};

} // namespace

NativeEvaluator prepare_ddm(const Rcpp::DataFrame& data, const std::vector<BoundSpec>& bounds) {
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
  // The same truncation normalizer applies to both choices and every RT.
  using Design = std::array<int, 8>;
  std::vector<Design> design;
  std::map<std::tuple<Design, double, double>, int> windows;
  for (int i = 0; i < n; ++i) {
    const int side = response[i] == NA_INTEGER ? 0 : (response[i] == 1 ? -1 : 1);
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
      trials->censored.push_back({i, side, lt, left ? lc : lt, right ? uc : ut, ut});
    }
    if (lt == 0 && std::isinf(ut)) continue;
    if (design.empty()) {
      design.resize(n);
      for (const auto& par : bounds) {
        if (par.col_idx >= int(Design{}.size())) continue;
        for (const auto& group : par.groups)
          for (int row : group) design[row][par.col_idx] = group.front();
      }
    }
    const auto entry = windows.emplace(std::make_tuple(design[i], lt, ut), windows.size());
    if (entry.second) trials->truncated.push_back({lt, ut, {}});
    trials->truncated[entry.first->second].rows.push_back(i);
  }
  return [trials](const byom::Mat& parameters, std::vector<int>& valid, bool, std::vector<double>& ll) {
    trials->evaluate(parameters, valid, ll);
  };
}
