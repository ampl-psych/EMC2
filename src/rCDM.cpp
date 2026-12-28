#include "simulation.hpp"
#include <vector>
#include <cmath>

using namespace Rcpp;

namespace {

inline std::pair<double, std::vector<double>> interpolate_sphere_hit_cpp(const std::vector<double>& p,
                                                                          const std::vector<double>& q,
                                                                          double a) {
  const int d = p.size();
  std::vector<double> delta(d), x(d);
  double A = 0.0, B = 0.0, p2 = 0.0, q2 = 0.0;
  for (int k = 0; k < d; ++k) {
    delta[k] = q[k] - p[k];
    A += delta[k] * delta[k];
    B += p[k] * delta[k];
    p2 += p[k] * p[k];
    q2 += q[k] * q[k];
  }
  B *= 2.0;
  const double C = p2 - a * a;
  const double disc = B * B - 4.0 * A * C;

  bool ok = (A > 0.0) && std::isfinite(disc) && (disc >= 0.0);
  double s = NA_REAL;
  if (ok) {
    s = (-B + std::sqrt(std::max(disc, 0.0))) / (2.0 * A);
  }

  const double r0 = std::sqrt(p2);
  const double r1 = std::sqrt(q2);
  const double denom = (r1 - r0);
  const double s_rad = (denom != 0.0) ? (a - r0) / denom : 1.0;
  const bool bad = (!ok) || !std::isfinite(s) || (s < 0.0) || (s > 1.0);
  if (bad) s = s_rad;
  if (s < 0.0) s = 0.0;
  if (s > 1.0) s = 1.0;

  for (int k = 0; k < d; ++k) {
    x[k] = p[k] + s * delta[k];
  }
  return std::make_pair(s, x);
}

}

// Feedback requires completing one trajectory before the next drift is known.
TrialGenerator circular_simulator(const CharacterVector& angles, bool projected,
                                   const std::function<int(const std::string&)>& column) {
  const int v = column("v"), a = column("a"), t0 = column("t0"), s = column("s"), sv = column("sv");
  TrialGenerator result;
  result.ranks = 0;
  std::vector<int> theta;
  for (const auto& name : as<std::vector<std::string>>(angles)) theta.push_back(column(name));
  for (const auto& name : as<std::vector<std::string>>(angles.names())) result.continuous.push_back(name);
  const int d = theta.size() + 1 + projected;
  std::vector<double> drift(d), x(d), y(d);
  result.draw = [=](TrialGenerator&, const byom::Mat& p, int, std::vector<int>&, std::vector<double>& out, byom::RNG& rng) mutable {
    std::normal_distribution<double> normal;
    constexpr double dt = 1e-5;
    const double radius = p(0,a), noise = std::sqrt(dt) * p(0,s);
    double length = p(0,v);
    for (int j = 0; j < d-2; ++j) {
      const double angle = M_PI * p(0,theta[j]);
      drift[j] = length * std::cos(angle);
      length *= std::sin(angle);
    }
    const double azimuth = projected ? M_PI/4 : 2*M_PI*(p(0,theta.back())-.5);
    drift[d-2] = length * std::cos(azimuth);
    drift[d-1] = length * std::sin(azimuth);
    for (double& mu : drift) mu = (mu + normal(rng) * p(0,sv)) * dt;
    std::fill(x.begin(), x.end(), 0.);
    double time = 0;
    for (int step = 1; step < 100000000; ++step) {
      double r2 = 0;
      for (int j = 0; j < d; ++j) {
        y[j] = x[j] + drift[j] + normal(rng) * noise;
        r2 += y[j]*y[j];
      }
      time += dt;
      if (r2 >= radius*radius) {
        const auto hit = interpolate_sphere_hit_cpp(x, y, radius);
        const auto& h = hit.second;
        out[0] = p(0,t0) + (time - (1-hit.first)*dt);
        for (int j = 0; j < d-2; ++j) {
          double tail = 0;
          for (int k = j+1; k < d; ++k) tail += h[k]*h[k];
          out[j+1] = std::atan2(std::sqrt(tail), h[j]);
        }
        if (!projected) out.back() = std::atan2(h[d-1], h[d-2]);
        return -1;
      }
      x.swap(y);
    }
    throw std::runtime_error("Maximum number of diffusion steps reached");
  };
  return result;
}
