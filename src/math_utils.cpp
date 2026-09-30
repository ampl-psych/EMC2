#include "math_utils.h"
#ifdef __APPLE__
#include <Accelerate/Accelerate.h>
#undef COMPLEX
#else
#include <cmath>
#endif

void vec_log(double* x, int n) {
#ifdef __APPLE__
  vvlog(x, x, &n);
#else
  for (int i = 0; i < n; ++i) x[i] = std::log(x[i]);
#endif
}
