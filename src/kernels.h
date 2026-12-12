#ifndef KERNELS_H
#define KERNELS_H

#include <memory>
#include <numeric>
#include <vector>
#include <stdexcept>
#include <limits>
#include "nan_check.h"

#include "trend_kernel.hpp"
#include "kernels_math.h"

struct KernelParsView {
  int n_rows;
  std::vector<const double*> cols;
};

struct KernelArgs {
  const int* q_reset = nullptr;
  int grid_res = 100;
  const uint8_t* is_first_level_comp = nullptr;
  const int* belief_reset = nullptr;

};

struct KernelOutput {
  const double* data = nullptr;
  int n_rows = 0;
  int n_cols = 1;

  double operator()(int r, int col) const {
    return data[col * n_rows + r];
  }
};

enum class KernelType {
  SimpleDelta,
  Delta2Kernel,
  DeltaDecoupled,

  Delta2LR,
  LinIncr,
  LinDecr,
  ExpIncr,
  ExpDecr,
  SLinIncr,
  SLinDecr,
  PowIncr,
  PowDecr,
  Poly2,
  Poly3,
  Poly4,
  Custom,
  RescorlaWagner,
  BetaBinomial,
  BetaBinomialDecay,
  BetaBinomialWindow,
  DBM,
  TPM
};

struct BaseKernel {
protected:
  std::vector<double> out_;

public:
  virtual ~BaseKernel() {}

  virtual void set_kernel_args(const KernelArgs& /*args*/) {}

  virtual void run(const KernelParsView& kernel_pars,
                   const Mat& covariate,
                   const std::vector<int>& comp_idx) = 0;

  virtual void prepare(int rows, int) { out_.reserve(rows); }
  virtual void reset() {}

  virtual bool has_output_stream(int code) const {
    return (code == 1);
  }

  virtual KernelOutput get_output_stream(int) const {
    return {out_.data(), static_cast<int>(out_.size()), 1};
  }

};

// Batch fitting and incremental simulation share these prediction/update methods.
struct SequentialKernel : BaseKernel {
protected:
  bool first_ = true;
  int width_ = 1, streams_;
  bool terminal_feedback_;
  std::vector<double> current_;
  std::vector<double> prediction_;
  std::vector<std::vector<double>> history_;
  virtual void predict(const KernelParsView&, int) = 0;
  double& value(int stream, int column = 0) { return current_[(stream-1)*width_ + column]; }
public:
  explicit SequentialKernel(int streams, bool terminal = false)
    : streams_(streams), terminal_feedback_(terminal), history_(streams) {}
  void prepare(int rows, int inputs) override {
    current_.resize(streams_ * inputs);
    prediction_.resize(rows * streams_ * inputs);
    for (auto& x : history_) x.reserve(rows * inputs);
  }
  void reset() override { first_ = true; }
  virtual void observe(const KernelParsView&, const Mat&, int) = 0;
  virtual int width(int) const { return 1; }
  void predict_row(const KernelParsView& pars, int row, int inputs) {
    width_ = width(inputs);
    std::fill_n(current_.begin(), streams_*width_, std::numeric_limits<double>::quiet_NaN());
    predict(pars, row);
    first_ = false;
  }
  double current(int stream, int column) const { return current_[(stream-1)*width_ + column]; }
  void save_prediction(int row) {
    std::copy_n(current_.data(),streams_*width_,prediction_.data()+row*streams_*width_);
  }
  void restore_prediction(int row) {
    std::copy_n(prediction_.data()+row*streams_*width_,streams_*width_,current_.data());
  }
  void run(const KernelParsView& pars, const Mat& input, const std::vector<int>& indices) override {
    reset();
    const int n = indices.size();
    width_ = width(input.ncol);
    for (auto& x : history_) x.resize(n * width_);
    for (int j = 0; j < n; ++j) {
      const int row = indices[j];
      predict_row(pars, row, input.ncol);
      if (terminal_feedback_ || j+1 < n) observe(pars, input, row);
      for (int stream = 0; stream < streams_; ++stream)
        for (int c = 0; c < width_; ++c) history_[stream][c*n+j] = current_[stream*width_+c];
    }
  }
  bool has_output_stream(int stream) const override { return stream >= 1 && stream <= streams_; }
  KernelOutput get_output_stream(int stream) const override {
    const auto& x = history_[stream-1];
    return {x.data(), int(x.size()) / width_, width_};
  }
};

struct LinIncrKernel : BaseKernel {
  void run(const KernelParsView& kernel_pars,
           const Mat& covariate,
           const std::vector<int>& comp_idx) override {

             int n_comp = comp_idx.size();
             out_.assign(n_comp, 0);

             for (int j = 0; j < n_comp; ++j) {
               int r = comp_idx[j];
               double x = covariate(r,0);
               out_[j] = x;

             }

           }
};

struct LinDecrKernel : BaseKernel {
  void run(const KernelParsView& kernel_pars,
           const Mat& covariate,
           const std::vector<int>& comp_idx) override {

             int n_comp = comp_idx.size();
             out_.assign(n_comp, 0);

             for (int j = 0; j < n_comp; ++j) {
               int r = comp_idx[j];
               double x = covariate(r,0);
               out_[j] = -x;

             }

           }
};

struct ExpDecrKernel : BaseKernel {
  void run(const KernelParsView& kernel_pars,
           const Mat& covariate,
           const std::vector<int>& comp_idx) override {

             int n_comp = comp_idx.size();
             out_.assign(n_comp, 0);

             const double* lambda_col = kernel_pars.cols[0];

             for (int j = 0; j < n_comp; ++j) {
               int r = comp_idx[j];
               double x = covariate(r,0);

                 double lambda = lambda_col[r];
                 out_[j] = std::exp(-lambda * x);

             }

           }
};

struct ExpIncrKernel : BaseKernel {
  void run(const KernelParsView& kernel_pars,
           const Mat& covariate,
           const std::vector<int>& comp_idx) override {

             int n_comp = comp_idx.size();
             out_.assign(n_comp, 0);

             const double* lambda_col = kernel_pars.cols[0];

             for (int j = 0; j < n_comp; ++j) {
               int r = comp_idx[j];
               double x = covariate(r,0);

                 double lambda = lambda_col[r];
                 out_[j] = 1.0 - std::exp(-lambda * x);

             }

           }
};

template <int SIGN>
struct SLinKernel : BaseKernel {
  void run(const KernelParsView& kernel_pars,
           const Mat& covariate,
           const std::vector<int>& comp_idx) override {

             int n_comp = comp_idx.size();
             out_.assign(n_comp, 0);

             const double* k_col = kernel_pars.cols[0];
             for (int j = 0; j < n_comp; ++j) {
               int r = comp_idx[j];
               double x = covariate(r,0);
               if (is_finite(x)) {
                 double v = k_col[r] * x;
                 out_[j] = SIGN * ((v < 1.0) ? v : 1.0);
               } else {
                 out_[j] = 0.0;
               }
             }

           }
};
using SLinIncrKernel = SLinKernel<1>;
using SLinDecrKernel = SLinKernel<-1>;

struct PowDecrKernel : BaseKernel {
  void run(const KernelParsView& kernel_pars,
           const Mat& covariate,
           const std::vector<int>& comp_idx) override {

             int n_comp = comp_idx.size();
             out_.assign(n_comp, 0);

             const double* alpha_col = kernel_pars.cols[0];

             for (int j = 0; j < n_comp; ++j) {
               int r = comp_idx[j];
               double x = covariate(r,0);

                 double alpha = alpha_col[r];
                 out_[j] = std::pow(1.0 + x, -alpha);

             }

           }
};

struct PowIncrKernel : BaseKernel {
  void run(const KernelParsView& kernel_pars,
           const Mat& covariate,
           const std::vector<int>& comp_idx) override {

             int n_comp = comp_idx.size();
             out_.assign(n_comp, 0);

             const double* alpha_col = kernel_pars.cols[0];

             for (int j = 0; j < n_comp; ++j) {
               int r = comp_idx[j];
               double x = covariate(r,0);

                 double alpha = alpha_col[r];
                 out_[j] = 1.0 - std::pow(1.0 + x, -alpha);

             }

           }
};

struct Poly2Kernel : BaseKernel {
  void run(const KernelParsView& kernel_pars,
           const Mat& covariate,
           const std::vector<int>& comp_idx) override {

             int n_comp = comp_idx.size();
             out_.assign(n_comp, 0);

             const double* a1_col = kernel_pars.cols[0];
             const double* a2_col = kernel_pars.cols[1];

             for (int j = 0; j < n_comp; ++j) {
               int r = comp_idx[j];
               double x = covariate(r,0);

                 double a1 = a1_col[r];
                 double a2 = a2_col[r];
                 double x2 = x * x;
                 out_[j] = a1 * x + a2 * x2;

             }

           }
};

struct Poly3Kernel : BaseKernel {
  void run(const KernelParsView& kernel_pars,
           const Mat& covariate,
           const std::vector<int>& comp_idx) override {

             int n_comp = comp_idx.size();
             out_.assign(n_comp, 0);

             const double* a1_col = kernel_pars.cols[0];
             const double* a2_col = kernel_pars.cols[1];
             const double* a3_col = kernel_pars.cols[2];

             for (int j = 0; j < n_comp; ++j) {
               int r = comp_idx[j];
               double x = covariate(r,0);

                 double a1 = a1_col[r];
                 double a2 = a2_col[r];
                 double a3 = a3_col[r];
                 double x2 = x * x;
                 double x3 = x2 * x;
                 out_[j] = a1 * x + a2 * x2 + a3 * x3;

             }

           }
};

struct Poly4Kernel : BaseKernel {
  void run(const KernelParsView& kernel_pars,
           const Mat& covariate,
           const std::vector<int>& comp_idx) override {

             int n_comp = comp_idx.size();
             out_.assign(n_comp, 0);

             const double* a1_col = kernel_pars.cols[0];
             const double* a2_col = kernel_pars.cols[1];
             const double* a3_col = kernel_pars.cols[2];
             const double* a4_col = kernel_pars.cols[3];

             for (int j = 0; j < n_comp; ++j) {
               int r = comp_idx[j];
               double x = covariate(r,0);

                 double a1 = a1_col[r];
                 double a2 = a2_col[r];
                 double a3 = a3_col[r];
                 double a4 = a4_col[r];

                 double x2 = x * x;
                 double x3 = x2 * x;
                 double x4 = x2 * x2;
                 out_[j] = a1 * x + a2 * x2 + a3 * x3 + a4 * x4;

             }

           }
};

// Push mode collects updates within an accumulator block and commits them at
// its next first-level boundary. Filter mode commits after each selected row.
struct DeltaKernel : SequentialKernel {
  const int* reset_ = nullptr;
  const uint8_t* boundary_ = nullptr;
  double q_ = 0, pending_ = 0;
  DeltaKernel() : SequentialKernel(2) {}
  void set_kernel_args(const KernelArgs& args) override {
    reset_ = args.q_reset; boundary_ = args.is_first_level_comp;
  }
  void predict(const KernelParsView& pars, int r) override {
    if (first_ || (reset_ && reset_[r])) q_ = pending_ = pars.cols[0][r];
    else if (boundary_ && boundary_[r]) q_ = pending_;
    value(1) = q_;
  }
  virtual void update(const KernelParsView&, int, double, double) = 0;
  void observe(const KernelParsView& pars, const Mat& input, int r) override {
    q_ = value(1);
    if (reset_ && reset_[r]) pending_ = q_;
    double x = input(r,0);
    if (!is_nan(x)) {
      value(2) = x - q_;
      update(pars, r, x, value(2));
    }
    if (!boundary_) q_ = pending_;
  }
};
struct SimpleDelta : DeltaKernel {
  void update(const KernelParsView& p, int r, double, double pe) override {
    pending_ = q_ + p.cols[1][r] * pe;
  }
};
struct Delta2LR : DeltaKernel {
  void update(const KernelParsView& p, int r, double, double pe) override {
    pending_ = q_ + p.cols[pe > 0 ? 1 : 2][r] * pe;
  }
};
struct DeltaDecoupled : DeltaKernel {
  void update(const KernelParsView& p, int r, double x, double) override {
    pending_ += p.cols[1][r]*x - p.cols[2][r]*q_;
  }
};
struct Delta2Kernel : SequentialKernel {
  const int* reset_ = nullptr;
  const uint8_t* boundary_ = nullptr;
  double fast_ = 0, slow_ = 0, q_ = 0, pending_fast_ = 0, pending_slow_ = 0, pending_ = 0;
  Delta2Kernel() : SequentialKernel(5) {}
  void set_kernel_args(const KernelArgs& args) override {
    reset_ = args.q_reset; boundary_ = args.is_first_level_comp;
  }
  void predict(const KernelParsView& p, int r) override {
    if (first_ || (reset_ && reset_[r])) {
      fast_ = slow_ = q_ = pending_fast_ = pending_slow_ = pending_ = p.cols[0][r];
    } else if (boundary_ && boundary_[r]) {
      fast_ = pending_fast_; slow_ = pending_slow_; q_ = pending_;
    }
    value(1) = q_; value(2) = fast_; value(3) = slow_;
  }
  void observe(const KernelParsView& p, const Mat& input, int r) override {
    q_ = value(1); fast_ = value(2); slow_ = value(3);
    if (reset_ && reset_[r]) { pending_ = q_; pending_fast_ = fast_; pending_slow_ = slow_; }
    double x = input(r,0);
    if (!is_nan(x)) {
      value(4) = x - fast_; value(5) = x - slow_;
      pending_fast_ = fast_ + p.cols[1][r]*value(4);
      pending_slow_ = slow_ + p.cols[2][r]*p.cols[1][r]*value(5);
      pending_ = std::abs(pending_fast_-pending_slow_) > p.cols[3][r] ? pending_fast_ : pending_slow_;
    }
    if (!boundary_) { fast_ = pending_fast_; slow_ = pending_slow_; q_ = pending_; }
  }
};

struct RescorlaWagnerKernel : SequentialKernel {
  const int* reset_ = nullptr;
  std::vector<double> q_;
  RescorlaWagnerKernel() : SequentialKernel(2) {}
  int width(int inputs) const override { return inputs; }
  void prepare(int rows, int inputs) override { SequentialKernel::prepare(rows, inputs); q_.resize(inputs); }
  void set_kernel_args(const KernelArgs& args) override {
    reset_ = args.q_reset;
    if (args.is_first_level_comp) throw std::invalid_argument("Rescorla-Wagner does not support push mode");
  }
  void predict(const KernelParsView& p, int r) override {
    if (first_ || (reset_ && reset_[r])) std::fill(q_.begin(), q_.end(), p.cols[0][r]);
    for (int c = 0; c < width_; ++c) value(1,c) = q_[c];
  }
  void observe(const KernelParsView& p, const Mat& input, int r) override {
    double reward = std::numeric_limits<double>::quiet_NaN(), active = 0;
    for (int c = 0; c < width_; ++c) if (!is_nan(input(r,c))) { reward = input(r,c); active += q_[c]; }
    if (!is_nan(reward)) for (int c = 0; c < width_; ++c) if (!is_nan(input(r,c))) {
      value(2,c) = reward - active;
      q_[c] += p.cols[1][r]*value(2,c);
    }
  }
};

struct BeliefKernel : SequentialKernel {
  const int* reset_ = nullptr;
  BeliefKernel() : SequentialKernel(4, true) {}
  void set_kernel_args(const KernelArgs& args) override {
    reset_ = args.belief_reset;
    if (args.is_first_level_comp) throw std::invalid_argument("Belief kernels do not support push mode");
  }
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
  void predict(const KernelParsView& p, int r) override {
    if (first_ || (reset_ && reset_[r])) hits_ = trials_ = 0;
    moments(p.cols[0][r]+hits_, p.cols[1][r]+trials_-hits_);
  }
  void observe(const KernelParsView&, const Mat& input, int r) override {
    double x = input(r,0); surprise(x);
    if (!is_nan(x)) { hits_ += x; trials_ += 1; }
  }
};
struct BetaBinomialDecayKernel : BetaBinomialKernel {
  void observe(const KernelParsView& p, const Mat& input, int r) override {
    BetaBinomialKernel::observe(p,input,r);
    double decay = std::exp(-1.0/p.cols[2][r]);
    hits_ *= decay; trials_ *= decay;
  }
};
struct BetaBinomialWindowKernel : BetaBinomialKernel {
  struct Event { double observation; int row; };
  std::vector<Event> events_;
  std::size_t begin_ = 0;
  void prepare(int rows, int inputs) override { SequentialKernel::prepare(rows,inputs); events_.reserve(rows); }
  void predict(const KernelParsView& p, int r) override {
    if (first_ || (reset_ && reset_[r])) { events_.clear(); begin_ = 0; hits_ = trials_ = 0; }
    const double window = std::floor(p.cols[2][r]);
    while (begin_ < events_.size() && r-events_[begin_].row > window) {
      hits_ -= events_[begin_++].observation; trials_ -= 1;
    }
    moments(p.cols[0][r]+hits_, p.cols[1][r]+trials_-hits_);
  }
  void observe(const KernelParsView& p, const Mat& input, int r) override {
    BetaBinomialKernel::observe(p,input,r);
    if (!is_nan(input(r,0))) events_.push_back({input(r,0),r});
  }
};

struct DBMKernel : BeliefKernel {
  std::vector<double> grid_, prior_, predicted_, posterior_;
  void set_kernel_args(const KernelArgs& args) override {
    BeliefKernel::set_kernel_args(args);
    const int n = args.grid_res+1;
    grid_.resize(n); prior_.resize(n); predicted_.resize(n); posterior_.resize(n);
    for (int j = 0; j < n; ++j) grid_[j] = double(j)/args.grid_res;
  }
  void predict(const KernelParsView& p, int r) override {
    const double cp = p.cols[0][r], a = p.cols[1][r]*p.cols[2][r], b = (1-p.cols[1][r])*p.cols[2][r];
    for (int j = 0; j < int(grid_.size()); ++j) prior_[j] = dbeta_val(grid_[j],a,b);
    normalise_inplace(prior_);
    if (first_ || (reset_ && reset_[r])) predicted_ = prior_;
    else {
      for (int j = 0; j < int(grid_.size()); ++j) predicted_[j] = (1-cp)*posterior_[j]+cp*prior_[j];
      normalise_inplace(predicted_);
    }
    moments(grid_,predicted_);
  }
  void observe(const KernelParsView&, const Mat& input, int r) override {
    const double x = input(r,0); surprise(x);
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
  bool restart_ = true;
  void set_kernel_args(const KernelArgs& args) override {
    BeliefKernel::set_kernel_args(args);
    const int n = args.grid_res+1, count = n*n;
    xx_.resize(count); xy_.resize(count); mean_.resize(count); posterior_.resize(count); predicted_.resize(count);
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
      int k = i*n+j; xx_[k] = double(j)/args.grid_res; xy_[k] = double(i)/args.grid_res;
      mean_[k] = .5*(xx_[k]+xy_[k]);
    }
  }
  void predict(const KernelParsView& p, int r) override {
    restart_ = first_ || (reset_ && reset_[r]);
    if (first_) previous_ = std::numeric_limits<double>::quiet_NaN();
    const double cp = p.cols[0][r], inv = 1.0/(xx_.size()-1.0);
    sum_ = std::accumulate(posterior_.begin(),posterior_.end(),0.0);
    for (int k = 0; k < int(xx_.size()); ++k)
      predicted_[k] = restart_ ? dbeta_val(xx_[k],p.cols[1][r],p.cols[2][r])*dbeta_val(xy_[k],p.cols[1][r],p.cols[2][r]) :
        (1-cp)*posterior_[k]+cp*(sum_-posterior_[k])*inv;
    normalise_inplace(predicted_);
    moments(restart_ || is_nan(previous_) ? mean_ : previous_ == 1 ? xx_ : xy_,predicted_);
  }
  void observe(const KernelParsView& p, const Mat& input, int r) override {
    const double x = input(r,0); surprise(x);
    if (restart_ || is_nan(x) || is_nan(previous_)) posterior_ = predicted_;
    else {
      const double cp = p.cols[0][r], inv = 1.0/(xx_.size()-1.0);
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
KernelType to_kernel_type(const std::string&);
std::unique_ptr<BaseKernel> make_kernel(KernelType);
#endif
