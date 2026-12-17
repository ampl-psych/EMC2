#include <EMC2/custom_model.hpp>
#include <cmath>
#include <limits>

// parameters: mu, log_sd; data: y in the first column.
double log_likelihood(emc2::Parameters pars, emc2::Data data, double* pointwise) {
  const double sd = std::exp(pars[1]);
  if (!(sd > 0) || !std::isfinite(sd)) {
    if (pointwise)
      for (std::size_t i = 0; i < data.nrow; ++i)
        pointwise[i] = -std::numeric_limits<double>::infinity();
    return -std::numeric_limits<double>::infinity();
  }
  const double constant = -0.91893853320467274178 - pars[1];
  double total = 0;
  for (std::size_t i = 0; i < data.nrow; ++i) {
    const double z = (data(i, 0) - pars[0]) / sd;
    const double ll = constant - 0.5 * z * z;
    total += ll;
    if (pointwise) pointwise[i] = ll;
  }
  return total;
}
