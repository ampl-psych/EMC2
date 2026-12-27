#pragma once
#include <byom/mapping_api.hpp>
#include <Rcpp.h>

namespace emc2 {

// y = intercept + loading * z + error, z ~ N(mu, sd^2).
// Integrate under z | y, so a precise recording concentrates the nodes
// around the trial's signal without requiring a finer integration grid.
struct ConditionalSignal {
  double inv_sd, residual, p, q, mean, sd, log_density;

  void condition(double y, double mu, double tau, double a, double b, double error) {
    const double h = std::hypot(b * tau, error);
    inv_sd = 1 / h;
    residual = (y - a - b * mu) * inv_sd;
    p = b * tau * inv_sd;
    q = error * inv_sd;
    mean = mu + tau * p * residual;
    sd = tau * q;
    log_density = -0.9189385332046727 - std::log(h) - 0.5 * residual * residual;
    if (!(tau > 0 && error > 0 && std::isfinite(log_density)))
      log_density = -INFINITY;
  }

  // Reverse both z = mean + sd * u and the marginal log density of y.
  void reverse(const byom::Mat& in, Eigen::Ref<byom::Mat> out, int row,
               double u, double dz, double weight) const {
    const double mu = in(row, 0), tau = in(row, 1), b = in(row, 3);
    const double dr = dz * tau * p - weight * residual;
    const double dp = dz * tau * residual, dq = dz * tau * u;
    const double dh = -(weight + dr * residual + dp * p + dq * q) * inv_sd;
    const double dt = dp * inv_sd + p * dh, dy = dr * inv_sd;
    out(row, 0) = dz - b * dy;
    out(row, 1) = dz * (p * residual + q * u) + b * dt;
    out(row, 2) = -dy;
    out(row, 3) = tau * dt - mu * dy;
    if (in.cols() == 5) out(row, 4) = dq * inv_sd + q * dh;
  }
};

// Storage is shared by all participants assigned to the same worker.
struct QuadratureScratch {
  byom::Mat terms, gradients;
  byom::IVec used;
  byom::Vec previous;

  static void reserve(byom::Mat& buffer, Eigen::Index rows, Eigen::Index cols) {
    if (buffer.rows() < rows || buffer.cols() < cols)
      buffer.conservativeResize(std::max(rows, buffer.rows()), std::max(cols, buffer.cols()));
  }
};

struct SignalWorkspace {
  std::vector<ConditionalSignal> trials;
  double node = 0;
  bool condition = true;
  const int* counts = nullptr;
  int last = -1;
  double z, y;
  explicit SignalWorkspace(int n) : trials(n) {}
};

struct Measurement {
  int block;
  std::vector<double> observed, errors, nodes, log_weights, normalizer;
  std::vector<int> ends;
  std::vector<int> selected;
  bool conditional;
  double error(const byom::Mat& in, int row, int trial) const {
    return errors.empty() ? in(row, 4) : errors[trial];
  }
  int trial(int i) const { return selected.empty() ? i : selected[i * block] / block; }
};

inline std::shared_ptr<Measurement> add_measurement(byom::MappingPlan& plan,
    const Rcpp::List& spec, const Rcpp::DataFrame& data) {
  using namespace Rcpp;
  List m = spec["measurement"];
  auto model = std::make_shared<Measurement>();
  const int block = model->block = as<int>(spec["block"]);
  const int trials = data.nrows() / block;
  model->nodes = as<std::vector<double>>(m["nodes"]);
  model->ends = as<std::vector<int>>(m["ends"]);
  model->normalizer = as<std::vector<double>>(m["normalizer"]);
  model->log_weights = as<std::vector<double>>(m["log_weights"]);
  model->conditional = spec.containsElementNamed("condition_measurement") && as<bool>(spec["condition_measurement"]);
  auto column = [&](SEXP name) {
    NumericVector values = as<NumericVector>(data[as<std::string>(name)]);
    std::vector<double> out(trials);
    for (int t = 0; t < trials; ++t) out[t] = values[t * block];
    return out;
  };
  if (data.containsElementNamed(as<std::string>(m["column"]).c_str())) model->observed = column(m["column"]);
  SEXP error = m["error"];
  if (TYPEOF(error) == STRSXP) model->errors = column(error);
  else if (!Rf_isNull(error)) model->errors.assign(trials, as<double>(error));
  model->selected = plan.output_rows;

  byom::MappingOperation op;
  op.name = "measurement";
  op.inputs = as<std::vector<std::string>>(m["parameters"]);
  op.outputs = {"data:" + as<std::string>(m["name"])};
  op.phase = byom::MappingPhase::Transform;
  op.rowwise = op.varying = true;
  op.prepare = [trials]() { return std::make_shared<SignalWorkspace>(trials); };
  op.apply = [model, block](const byom::Mat& in, Eigen::Ref<byom::Mat> out, void* state) {
    auto& w = *static_cast<SignalWorkspace*>(state);
    if (w.condition)
      for (int t = 0, r = 0; r < in.rows(); ++t, r += block)
        w.trials[t].condition(model->observed[t], in(r,0), in(r,1), in(r,2), in(r,3), model->error(in, r, t));
    for (int t = 0, r = 0; r < in.rows(); ++t, r += block) {
      const auto& x = w.trials[t];
      out.col(0).segment(r, block).setConstant(x.mean + x.sd * w.node);
    }
  };
  op.reverse = [block](const byom::Mat& in, const byom::Mat& adj,
                       Eigen::Ref<byom::Mat> out, void* state) {
    const auto& w = *static_cast<SignalWorkspace*>(state);
    for (int t = 0, r = 0; r < in.rows(); ++t, r += block) {
      double weight = w.counts ? w.counts[t] : 0;
      w.trials[t].reverse(in, out, r, w.node, adj.col(0).segment(r, block).sum(), weight);
      if (block > 1) out.middleRows(r + 1, block - 1).setZero();
    }
  };
  op.reset = [](void* state) { static_cast<SignalWorkspace*>(state)->last = -1; };
  op.step = [model, block](const byom::Mat& in, Eigen::Ref<byom::Mat> out, void* state, int row) {
    auto& w = *static_cast<SignalWorkspace*>(state);
    const int t = row / block;
    if (w.last != t) {
      w.last = t;
      const double mu = in(0,0), tau = in(0,1), a = in(0,2), b = in(0,3), e = model->error(in, 0, t);
      if (!(e > 0 && tau > 0)) stop("Signal and measurement SDs must be positive at trial %d.", t+1);
      if (model->conditional) {
        w.y = model->observed[t];
        auto& x = w.trials[t];
        x.condition(w.y, mu, tau, a, b, e);
        w.z = R::rnorm(x.mean, x.sd);
      } else {
        w.z = R::rnorm(mu, tau);
        w.y = R::rnorm(a + b * w.z, e);
      }
    }
    out(0,0) = w.z;
  };
  plan.operations.push_back(std::move(op));
  return model;
}

} // namespace emc2
