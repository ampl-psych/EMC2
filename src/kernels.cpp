#include "trend_mapping.hpp"
#include "kernels_math.h"

namespace emc2 {
namespace {
template<int Sign>
struct Linear : RowwiseKernel {
  void evaluate(Row, Row x) override { value() = Sign * x[0]; }
};

template<int Sign>
struct Saturating : RowwiseKernel {
  void evaluate(Row p, Row x) override {
    if (!is_finite(x[0])) { value() = 0; return; }
    const double v = p[0] * x[0];
    value() = Sign * (v < 1 ? v : 1);
  }
};

template<bool Increasing>
struct Exponential : RowwiseKernel {
  void evaluate(Row p, Row x) override {
    const double y = std::exp(-p[0] * x[0]);
    value() = Increasing ? 1 - y : y;
  }
};

template<bool Increasing>
struct Power : RowwiseKernel {
  void evaluate(Row p, Row x) override {
    const double y = std::pow(1 + x[0], -p[0]);
    value() = Increasing ? 1 - y : y;
  }
};

template<int Degree>
struct Polynomial : RowwiseKernel {
  void evaluate(Row p, Row x) override {
    double power = x[0], y = p[0] * power;
    for (int j = 1; j < Degree; ++j) {
      power *= x[0];
      y += p[j] * power;
    }
    value() = y;
  }
};

// In push mode all rows up to the next boundary use the same prediction.
struct DeltaKernel : SequentialKernel {
  DeltaKernel() : SequentialKernel(2) {}
  const uint8_t* boundary_ = nullptr;
  double q_ = 0, pending_ = 0;
  void setup(const KernelArgs& args, int, int) override { boundary_ = args.boundary; }
  void reset(Row p) override { q_ = pending_ = p[0]; }
  void predict(Row pars) override {
    if (!boundary_ || boundary_[pars.index]) q_ = pending_;
    value(1) = q_;
  }
  virtual void apply_delta(Row, double, double) = 0;
  void update(Row pars, Row input) override {
    double x = input[0];
    if (!is_nan(x)) {
      value(2) = x - q_;
      apply_delta(pars, x, value(2));
    }
  }
};
struct SimpleDelta : DeltaKernel {
  void apply_delta(Row p, double, double pe) override {
    pending_ = q_ + p[1] * pe;
  }
};
struct Delta2LR : DeltaKernel {
  void apply_delta(Row p, double, double pe) override {
    pending_ = q_ + p[pe > 0 ? 1 : 2] * pe;
  }
};
struct DeltaDecoupled : DeltaKernel {
  void apply_delta(Row p, double x, double) override {
    pending_ += p[1]*x - p[2]*q_;
  }
};
struct Delta2Kernel : SequentialKernel {
  Delta2Kernel() : SequentialKernel(5) {}
  const uint8_t* boundary_ = nullptr;
  double fast_ = 0, slow_ = 0, q_ = 0, pending_fast_ = 0, pending_slow_ = 0, pending_ = 0;
  void setup(const KernelArgs& args, int, int) override { boundary_ = args.boundary; }
  void reset(Row p) override {
    fast_ = slow_ = q_ = pending_fast_ = pending_slow_ = pending_ = p[0];
  }
  void predict(Row p) override {
    if (!boundary_ || boundary_[p.index]) {
      fast_ = pending_fast_; slow_ = pending_slow_; q_ = pending_;
    }
    value(1) = q_; value(2) = fast_; value(3) = slow_;
  }
  void update(Row p, Row input) override {
    double x = input[0];
    if (!is_nan(x)) {
      value(4) = x - fast_; value(5) = x - slow_;
      pending_fast_ = fast_ + p[1]*value(4);
      pending_slow_ = slow_ + p[2]*p[1]*value(5);
      pending_ = std::abs(pending_fast_-pending_slow_) > p[3] ? pending_fast_ : pending_slow_;
    }
  }
};

struct RescorlaWagnerKernel : SequentialKernel {
  RescorlaWagnerKernel() : SequentialKernel(2) {}
  std::vector<double> q_;
  int width(int inputs) const override { return inputs; }
  void setup(const KernelArgs& args, int rows, int inputs) override {
    Kernel::setup(args, rows, inputs);
    q_.resize(inputs);
  }
  void reset(Row p) override { std::fill(q_.begin(), q_.end(), p[0]); }
  void predict(Row) override {
    for (int c = 0; c < width_; ++c) value(1,c) = q_[c];
  }
  void update(Row p, Row input) override {
    double reward = std::numeric_limits<double>::quiet_NaN(), active = 0;
    for (int c = 0; c < width_; ++c) if (!is_nan(input[c])) { reward = input[c]; active += q_[c]; }
    if (!is_nan(reward)) for (int c = 0; c < width_; ++c) if (!is_nan(input[c])) {
      value(2,c) = reward - active;
      q_[c] += p[1]*value(2,c);
    }
  }
};

struct BeliefKernel : SequentialKernel {
  BeliefKernel() : SequentialKernel(4) {}
  void moments(double a, double b) {
    value(1) = beta_mean(a,b); value(2) = beta_mode(a,b); value(4) = beta_log_precision(a,b);
  }
  void moments(const std::vector<double>& grid, const std::vector<double>& probabilities) {
    value(1) = mean_discrete(grid, probabilities);
    value(2) = mode_discrete(grid, probabilities);
    value(4) = log_precision_discrete(grid, probabilities);
  }
  void surprise(double x) { if (!is_nan(x)) value(3) = shannon_surprise(value(1),x); }
};
struct BetaBinomialKernel : BeliefKernel {
  double hits_ = 0, trials_ = 0;
  void reset(Row) override { hits_ = trials_ = 0; }
  void predict(Row p) override {
    moments(p[0]+hits_, p[1]+trials_-hits_);
  }
  void update(Row, Row input) override {
    double x = input[0]; surprise(x);
    if (!is_nan(x)) { hits_ += x; trials_ += 1; }
  }
};
struct BetaBinomialDecayKernel : BetaBinomialKernel {
  void update(Row p, Row input) override {
    BetaBinomialKernel::update(p,input);
    double decay = std::exp(-1.0/p[2]);
    hits_ *= decay; trials_ *= decay;
  }
};
struct BetaBinomialWindowKernel : BetaBinomialKernel {
  struct Counts { double hits, trials; };
  std::vector<Counts> before_;
  int rows_per_trial_, start_;
  void setup(const KernelArgs& args, int rows, int inputs) override {
    BeliefKernel::setup(args, rows, inputs);
    rows_per_trial_ = args.rows_per_trial;
    before_.reserve(rows / rows_per_trial_);
  }
  void reset(Row p) override {
    BetaBinomialKernel::reset(p);
    start_ = p.index;
    before_.clear();
  }
  void predict(Row p) override {
    // Prefix counts let the window shrink or grow, including across skipped trials.
    const int trial = (p.index - start_) / rows_per_trial_;
    if (trial >= int(before_.size())) before_.resize(trial + 1, {hits_, trials_});
    const int first = std::max(0., trial - std::floor(p[2]));
    const double hits = hits_ - before_[first].hits;
    moments(p[0] + hits, p[1] + trials_ - before_[first].trials - hits);
  }
};

struct DBMKernel : BeliefKernel {
  std::vector<double> grid_, prior_, predicted_, posterior_;
  void setup(const KernelArgs& args, int rows, int inputs) override {
    BeliefKernel::setup(args, rows, inputs);
    const int n = args.grid_res+1;
    grid_.resize(n); prior_.resize(n); predicted_.resize(n); posterior_.reserve(n);
    for (int j = 0; j < n; ++j) grid_[j] = double(j)/args.grid_res;
  }
  void reset(Row) override { posterior_.clear(); }
  void predict(Row p) override {
    const double cp = p[0], a = p[1]*p[2], b = (1-p[1])*p[2];
    for (int j = 0; j < int(grid_.size()); ++j) prior_[j] = dbeta_val(grid_[j],a,b);
    normalise_inplace(prior_);
    if (posterior_.empty()) {
      predicted_ = prior_;
      posterior_.resize(grid_.size());
    } else {
      for (int j = 0; j < int(grid_.size()); ++j) predicted_[j] = (1-cp)*posterior_[j]+cp*prior_[j];
      normalise_inplace(predicted_);
    }
    moments(grid_,predicted_);
  }
  void update(Row, Row input) override {
    const double x = input[0]; surprise(x);
    if (is_nan(x)) posterior_ = predicted_;
    else {
      for (int j = 0; j < int(grid_.size()); ++j)
        posterior_[j] = predicted_[j]*(x == 1 ? grid_[j] : 1-grid_[j]);
      normalise_inplace(posterior_);
    }
  }
};

struct TPMKernel : BeliefKernel {
  std::vector<double> xx_, xy_, mean_, posterior_, predicted_;
  double previous_ = std::numeric_limits<double>::quiet_NaN(), sum_ = 0;
  void setup(const KernelArgs& args, int rows, int inputs) override {
    BeliefKernel::setup(args, rows, inputs);
    const int n = args.grid_res+1, count = n*n;
    xx_.resize(count); xy_.resize(count); mean_.resize(count); posterior_.reserve(count); predicted_.resize(count);
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
      int k = i*n+j; xx_[k] = double(j)/args.grid_res; xy_[k] = double(i)/args.grid_res;
      mean_[k] = .5*(xx_[k]+xy_[k]);
    }
  }
  void reset(Row) override {
    posterior_.clear();
    previous_ = std::numeric_limits<double>::quiet_NaN();
  }
  void predict(Row p) override {
    if (posterior_.empty()) {
      for (int k = 0; k < int(xx_.size()); ++k)
        predicted_[k] = dbeta_val(xx_[k],p[1],p[2])*dbeta_val(xy_[k],p[1],p[2]);
    } else {
      const double cp = p[0], inv = 1.0/(xx_.size()-1.0);
      sum_ = std::accumulate(posterior_.begin(),posterior_.end(),0.0);
      for (int k = 0; k < int(xx_.size()); ++k)
        predicted_[k] = (1-cp)*posterior_[k]+cp*(sum_-posterior_[k])*inv;
    }
    normalise_inplace(predicted_);
    moments(is_nan(previous_) ? mean_ : previous_ == 1 ? xx_ : xy_,predicted_);
  }
  void update(Row p, Row input) override {
    const double x = input[0]; surprise(x);
    if (is_nan(x) || is_nan(previous_)) posterior_ = predicted_;
    else {
      const double cp = p[0], inv = 1.0/(xx_.size()-1.0);
      const auto& probability = previous_ == 1 ? xx_ : xy_;
      for (int k = 0; k < int(xx_.size()); ++k) {
        const double likelihood = x == 1 ? probability[k] : 1-probability[k];
        posterior_[k] = (1-cp)*likelihood*posterior_[k]+cp*likelihood*(sum_-posterior_[k])*inv;
      }
      normalise_inplace(posterior_);
    }
    previous_ = x;
  }
};
} // namespace

KernelFactory builtin_kernel(const std::string& name) {
  if (name == "lin_incr") return create_kernel<Linear<1>>;
  if (name == "lin_decr") return create_kernel<Linear<-1>>;
  if (name == "slin_incr") return create_kernel<Saturating<1>>;
  if (name == "slin_decr") return create_kernel<Saturating<-1>>;
  if (name == "exp_incr") return create_kernel<Exponential<true>>;
  if (name == "exp_decr") return create_kernel<Exponential<false>>;
  if (name == "pow_incr") return create_kernel<Power<true>>;
  if (name == "pow_decr") return create_kernel<Power<false>>;
  if (name == "poly2") return create_kernel<Polynomial<2>>;
  if (name == "poly3") return create_kernel<Polynomial<3>>;
  if (name == "poly4") return create_kernel<Polynomial<4>>;
  if (name == "delta") return create_kernel<SimpleDelta>;
  if (name == "delta2lr") return create_kernel<Delta2LR>;
  if (name == "delta_decoupled") return create_kernel<DeltaDecoupled>;
  if (name == "delta2kernel") return create_kernel<Delta2Kernel>;
  if (name == "rescorlawagner") return create_kernel<RescorlaWagnerKernel>;
  if (name == "beta_binomial") return create_kernel<BetaBinomialKernel>;
  if (name == "beta_binomial_decay") return create_kernel<BetaBinomialDecayKernel>;
  if (name == "beta_binomial_window") return create_kernel<BetaBinomialWindowKernel>;
  if (name == "dbm") return create_kernel<DBMKernel>;
  if (name == "tpm") return create_kernel<TPMKernel>;
  throw std::invalid_argument("Unknown kernel: " + name);
}
} // namespace emc2
