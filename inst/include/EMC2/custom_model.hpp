#ifndef EMC2_CUSTOM_MODEL_HPP
#define EMC2_CUSTOM_MODEL_HPP

#include <cstddef>

namespace emc2 {

// Sampled parameters in the order declared to custom_model(). The sampler
// supplies a strided view, so evaluating a particle requires no parameter copy.
struct Parameters {
  const double* values;
  std::size_t size;
  std::ptrdiff_t stride;
  double operator[](std::size_t i) const { return values[i * stride]; }
};

// Participant data, excluding subjects, in the supplied column and row order.
struct Data {
  const double* values;
  std::size_t nrow, ncol;
  double operator()(std::size_t row, std::size_t col) const {
    return values[col * nrow + row];
  }
  const double* column(std::size_t col) const { return values + col * nrow; }
};

// Return the total log likelihood. When pointwise is non-null, also fill its
// nrow entries. Evaluation must be deterministic, reentrant and use no R API.
using CustomLikelihood = double (*)(Parameters, Data, double* pointwise);

} // namespace emc2
#endif
