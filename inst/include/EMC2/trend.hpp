#pragma once
#include <Rcpp.h>
#include <byom/core.hpp>
#include <memory>
#include <type_traits>

namespace emc2 {

// A row of BYOM's column-major mapping buffer. Valid for one call.
struct Row {
  const double* data;
  int stride, index;
  double operator[](int column) const { return data[column * stride]; }
};

struct KernelArgs {
  const uint8_t* boundary = nullptr;
  int grid_res = 100;
  int rows_per_trial = 1;
};

class SequentialKernel;

class Kernel {
protected:
  using Row = emc2::Row;
  std::vector<double> current_;
  const int streams_;
  int width_ = 1;

  // Stream numbers match make_base(kernel_output = ...).
  double& value(int stream = 1, int column = 0) {
    return current_[(stream - 1) * width_ + column];
  }

public:
  explicit Kernel(int streams = 1) : streams_(streams) {}
  virtual ~Kernel() = default;
  int streams() const { return streams_; }
  virtual void setup(const KernelArgs& args, int, int) {
    if (args.boundary) throw std::invalid_argument("This kernel does not support push mode");
  }
  virtual int width(int) const { return 1; }
  virtual SequentialKernel* sequential() = 0;
  virtual void evaluate(Row parameters, Row inputs) = 0;

  // Dispatch once per column for pointwise trends.
  using Column = void (*)(Kernel&, const double*, const double*, double*, int, int);
  Column column = nullptr;

  void prepare(const KernelArgs& args, int rows, int inputs) {
    width_ = width(inputs);
    current_.resize(width_ * streams_);
    setup(args, rows, inputs);
  }
  const double* output(int stream) const { return current_.data() + (stream - 1) * width_; }
};

class RowwiseKernel : public Kernel {
public:
  using Kernel::Kernel;
  SequentialKernel* sequential() final { return nullptr; }
};

class SequentialKernel : public Kernel {
public:
  using Kernel::Kernel;
  SequentialKernel* sequential() final { return this; }
  virtual void reset(Row parameters) = 0;
  virtual void predict(Row parameters) = 0;
  virtual void update(Row parameters, Row inputs) = 0;

  void predict_row(Row parameters) {
    std::fill(current_.begin(), current_.end(), std::numeric_limits<double>::quiet_NaN());
    predict(parameters);
  }
  void evaluate(Row parameters, Row inputs) final {
    predict_row(parameters);
    update(parameters, inputs);
  }
  void save(double* dst) const { std::copy(current_.begin(), current_.end(), dst); }
  void restore(const double* src) { std::copy_n(src, current_.size(), current_.begin()); }
};

// The factory is shared. Each workspace owns its kernel instances.
using KernelFactory = std::unique_ptr<Kernel> (*)();

template<class T>
std::unique_ptr<Kernel> create_kernel() {
  auto kernel = std::make_unique<T>();
  if constexpr (std::is_base_of_v<RowwiseKernel, T>) {
    kernel->column = [](Kernel& base, const double* p, const double* x, double* out, int rows, int stream) {
      auto& k = static_cast<T&>(base);
      const double* y = k.output(stream);
      for (int r = 0; r < rows; ++r) {
        k.T::evaluate({p + r, rows, r}, {x + r, rows, r});
        out[r] = *y;
      }
    };
  }
  return kernel;
}

template<class T>
SEXP kernel_pointer() {
  T kernel;
  Rcpp::XPtr<KernelFactory> pointer(new KernelFactory(&create_kernel<T>), true,
                                    Rf_install("emc_kernel_factory"));
  pointer.attr("sequential") = kernel.sequential() != nullptr;
  pointer.attr("outputs") = kernel.streams();
  return pointer;
}

} // namespace emc2

// History has the declared numeric input columns; first/count identify this
// trial's rows. Fill count rows of feedback after seeing the simulated outcome.
using emc_feedback = void (*)(const byom::Mat&, int first, int count,
    const std::vector<int>& responses, const std::vector<double>& times, Eigen::Ref<byom::Mat>);
inline SEXP emc_feedback_pointer(emc_feedback function) {
  return Rcpp::XPtr<emc_feedback>(new emc_feedback(function), true, Rf_install("emc_native_feedback"));
}
