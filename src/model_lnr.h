#ifndef lnr_h
#define lnr_h

#include <Rcpp.h>
#include "RaceSpec.h"
#include "pnorm_utils.h"
#include "ParamTable.h"

using namespace Rcpp;

// Hot path: gather → compute → scatter
// Uses scratch.v for m, scratch.s for s — B, A, sv left unused.
void dlnr_plnr_fast(const std::vector<double>& rts,
                    const ParamTable& pt,
                    const RaceSpec& spec,
                    const std::vector<int>& idx_win,
                    const std::vector<int>& idx_los,
                    double* __restrict__ ll_row,
                    RaceScratch& scratch)
{
  const double* __restrict__ rt = rts.data();
  const double* __restrict__ m  = &pt.base(0, spec.col_m);
  const double* __restrict__ s  = &pt.base(0, spec.col_s);
  const double* __restrict__ t0 = &pt.base(0, spec.col_t0);

  const int n_win = (int)idx_win.size();
  const int n_los = (int)idx_los.size();

  // --- Winners: gather (m → scratch.v, s → scratch.s) ---
  for (int j = 0; j < n_win; ++j) {
    const int i      = idx_win[j];
    scratch.t_eff[j] = rt[i] - t0[i];
    scratch.v[j]     = m[i];
    scratch.s[j]     = s[i];
  }

  // --- Winners: compute (contiguous — vectorisable) ---
  for (int j = 0; j < n_win; ++j) {
    if (std::isnan(scratch.v[j]) || scratch.t_eff[j] <= 0.0) {
      scratch.out[j] = 0.0;
      continue;
    }
    double val = DLNORM(scratch.t_eff[j], scratch.v[j], scratch.s[j]);
    scratch.out[j] = (std::isfinite(val) && val >= 0.0) ? val : 0.0;
  }

  // --- Winners: scatter ---
  for (int j = 0; j < n_win; ++j) ll_row[idx_win[j]] = scratch.out[j];

  // --- Losers: gather ---
  for (int j = 0; j < n_los; ++j) {
    const int i      = idx_los[j];
    scratch.t_eff[j] = rt[i] - t0[i];
    scratch.v[j]     = m[i];
    scratch.s[j]     = s[i];
  }

  // --- Losers: compute (contiguous — vectorisable) ---
  for (int j = 0; j < n_los; ++j) {
    if (std::isnan(scratch.v[j]) || scratch.t_eff[j] <= 0.0) {
      scratch.out[j] = 0.0;
      continue;
    }
    double val = PLNORM(scratch.t_eff[j], scratch.v[j], scratch.s[j]);
    if      (!std::isfinite(val) || val < 0.0) val = 0.0;
    else if (val > 1.0)                         val = 1.0;
    scratch.out[j] = val;
  }

  // --- Losers: scatter ---
  // SURVIVOR! 1-CDF, not CDF
  for (int j = 0; j < n_los; ++j) ll_row[idx_los[j]] = 1-scratch.out[j];
}

#endif
