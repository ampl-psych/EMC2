#ifndef RACE_SPEC_H
#define RACE_SPEC_H

#include <vector>

struct RaceSpec {
  int col_v  = -1;
  int col_B  = -1;
  int col_A  = -1;
  int col_t0 = -1;
  int col_s  = -1;
  int col_sv = -1;
  int col_m  = -1;
};

struct RaceScratch {
  // Gather buffers for the combined race density and survival kernels.
  std::vector<double> t_eff, v, B, A, s, sv, out;
  // Additional buffers for nonzero starting-point variability.
  std::vector<double> t_eff_c, v_c, B_c, A_c, s_c, out_c;

  std::vector<int> idx_win0, idx_los0;
  std::vector<int> idx_win_c, idx_los_c;  // core compacted indices

  void reserve(int n) {
    t_eff.resize(n); v.resize(n); B.resize(n);
    A.resize(n);     s.resize(n); out.resize(n);
    sv.resize(n);
    t_eff_c.resize(n); v_c.resize(n); B_c.resize(n);
    A_c.resize(n);     s_c.resize(n); out_c.resize(n);
    idx_win0.resize(n); idx_los0.resize(n);
    idx_win_c.resize(n); idx_los_c.resize(n);
  }
};

#endif // RACE_SPEC_H
