#ifndef EMC2_WALD_HPP
#define EMC2_WALD_HPP

#include <R_ext/Rdynload.h>

namespace emc2 {

// Construct at file scope, on the R thread when the likelihood DLL is loaded.
// Evaluation uses cached native function pointers and is safe on worker threads.
// Arguments are decision time, boundary distance and drift, with unit diffusion
// and a fixed starting point. Both functions return log probabilities.
struct Wald {
  using Function = double (*)(double, double, double);
  const Function log_density;
  const Function log_survival;
  Wald()
    : log_density(reinterpret_cast<Function>(R_GetCCallable("EMC2", "wald_log_density_v1"))),
      log_survival(reinterpret_cast<Function>(R_GetCCallable("EMC2", "wald_log_survival_v1"))) {}
};

} // namespace emc2
#endif
