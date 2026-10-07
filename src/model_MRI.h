#ifndef mri_H
#define mri_H

#include <Rcpp.h>
#include <cmath>
#include <limits>
#include <numeric>
using namespace Rcpp;

namespace mri_internal {
inline double normal_log_density(double y, double mean, double sigma) {
  const double z = (y - mean) / sigma;
  return -(0.918938533204672741780329736406 + 0.5 * z * z + std::log(sigma));
}
} // namespace mri_internal

template <class Matrix, class Vector>
double c_log_likelihood_MRI(const Matrix& pars, const Vector& y, const std::vector<int>& is_ok,
                            int n, int m,
                            double min_ll, Vector& y_hat, Vector& ll) {


  // Compute row sums of betas and accumulate for overall mean
  for (int i = 0; i < n; i++) {
    double s = 0.0;
    for (int j = 0; j < m - 1; j++) {
      s += pars(i, j);
    }
    y_hat[i] = s;

  }


  // LL calculation
  for (int i = 0; i < n; i++) {
    if(is_ok[i] == 0){
      ll[i] = -std::numeric_limits<double>::infinity();
    } else{
      // sigma is in the last column of pars for row i
      double sigma = pars(i, m - 1);
      ll[i] = mri_internal::normal_log_density(y[i], y_hat[i], sigma);
    }
  }
  for (int i = 0; i < n; ++i)
    if (!std::isfinite(ll[i]) || ll[i] < min_ll) ll[i] = min_ll;
  return std::accumulate(ll.begin(), ll.end(), 0.0);
}
template <class Matrix, class Vector>
double c_log_likelihood_MRI_white(const Matrix& pars, const Vector& y, const std::vector<int>& is_ok,
                                        int n, int m,
                                        double min_ll, Vector& y_hat, Vector& ll) {

  // Compute row sums of the betas (assumed to be in the first m-2 columns)
  for (int i = 0; i < n; i++) {
    double s = 0.0;
    for (int j = 0; j < m - 2; j++) {
      s += pars(i, j);
    }
    y_hat[i] = s;

  }


  // For the first observation: use the stationary variance directly.
  // sigma is assumed to be the stationary standard deviation (last column of pars).
  if (is_ok[0] == 0) {
    ll[0] = -std::numeric_limits<double>::infinity();
  } else {
    double sigma0 = pars(0, m - 1);
    ll[0] = mri_internal::normal_log_density(y[0], y_hat[0], sigma0);
  }

  // For t >= 2, use the AR(1) conditional likelihood.
  // The conditional variance is sigma^2 * (1 - rho^2) and
  // the conditional mean is y_hat[t] + rho*(y[t-1] - y_hat[t-1]).
  for (int i = 1; i < n; i++) {
    if (is_ok[i] == 0) {
      ll[i] = -std::numeric_limits<double>::infinity();
    } else {
      double sigma_i = pars(i, m - 1);
      double rho_i = pars(i, m-2);
      double cond_sd = sigma_i * std::sqrt(1 - rho_i * rho_i);
      double cond_mean = y_hat[i] + rho_i * (y[i - 1] - y_hat[i - 1]);
      ll[i] = mri_internal::normal_log_density(y[i], cond_mean, cond_sd);
    }
  }

  // Replace NA, -Inf, or very low likelihoods with min_ll.
  for (int i = 0; i < n; i++) {
    if (!std::isfinite(ll[i]) || ll[i] < min_ll){
      ll[i] = min_ll;
    }
  }
  // Sum the log likelihoods over all observations.;
  return std::accumulate(ll.begin(), ll.end(), 0.0);
}
NumericVector extract_y(DataFrame data) {
  CharacterVector names = data.names();
  // Loop through the column names and return the first column that is not excluded
  for (int j = 0; j < names.size(); j++) {
    std::string nm = Rcpp::as<std::string>(names[j]);
    if (nm != "subjects" && nm != "run" && nm != "time" && nm != "trials") {
      return as<NumericVector>(data[nm]);
    }
  }

  // If no column is found, return an empty vector.
  return NumericVector(0);
}

#endif // mri_H
