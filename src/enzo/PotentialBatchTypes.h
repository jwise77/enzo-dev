/***********************************************************************
/
/  SHARED POTENTIAL HALO BATCH & PERSISTENT MULTIGRID TYPES
/
/  PURPOSE:
/    Single-source POD descriptors and outer-shell potential-copy
/    device helper shared by Grid_CopyPotentialField, Grid_SolveForPotential,
/    PrepareDensityField, and MultigridSolver.
/
************************************************************************/

#ifndef ENZO_POTENTIAL_BATCH_TYPES_H_
#define ENZO_POTENTIAL_BATCH_TYPES_H_

#include <cstddef>
#include <vector>

#include "EnzoTarget.h"
#include "macros_and_parameters.h"

namespace enzo::grav {

struct PotOverlapDesc {
  Real *d_src = nullptr;  // Non-const to avoid non-coherent ld.global.nc across in-kernel barriers.
  Eint s0 = 0;
  Eint s1 = 0;
  Eint s2 = 0;
  Eint d0 = 0;
  Eint d1 = 0;
  Eint d2 = 0;
  Eint so0 = 0;
  Eint so1 = 0;
  Eint so2 = 0;
  Eint odim0 = 1;
  Eint odim1 = 1;
  Eint do_avg = 0;
};

struct PotDestDesc {
  Real *d_dst = nullptr;
  Eint gdim0 = 1;
  Eint gdim1 = 1;
  Eint gdim2 = 1;
  Eint n_shell = 0;
  Eint ov_off = 0;
  Eint ov_cnt = 0;
};

struct MGRhsScaleDesc {
  Real *gmf = nullptr;
  Real *rhs = nullptr;
  Real c = Real(0.0);
  Eint sz = 0;
};

ENZO_BEGIN_DECLARE_TARGET
#if defined(__clang__) || defined(__GNUC__)
[[gnu::always_inline]]
#endif
inline void apply_pot_boundary_shell_cell(const PotDestDesc &dd, const PotOverlapDesc *d_overlaps,
                                          Eint idx_in, bool override_do_avg,
                                          bool do_avg_override) noexcept {
  const int idx = static_cast<int>(idx_in);
  const int g0 = static_cast<int>(dd.gdim0);
  const int g1 = static_cast<int>(dd.gdim1);
  const int g2 = static_cast<int>(dd.gdim2);
  const int nz_in = g2 - 2;
  const int ny_in = g1 - 2;
  const int n_zface = g0 * g1;
  const int n_z = 2 * n_zface;
  const int n_yface = g0 * nz_in;
  const int n_y = 2 * n_yface;
  int i = 0;
  int j = 0;
  int k = 0;
  if (idx < n_z) {
    const int side = (idx >= n_zface) ? 1 : 0;
    const int r = idx - side * n_zface;
    j = r / g0;
    i = r - j * g0;
    k = side ? (g2 - 1) : 0;
  } else if (idx < n_z + n_y) {
    int r = idx - n_z;
    const int side = (r >= n_yface) ? 1 : 0;
    r -= side * n_yface;
    const int kk = r / g0;
    i = r - kk * g0;
    k = 1 + kk;
    j = side ? (g1 - 1) : 0;
  } else {
    int r = idx - n_z - n_y;
    const int n_xface = ny_in * nz_in;
    const int side = (r >= n_xface) ? 1 : 0;
    r -= side * n_xface;
    const int kk = r / ny_in;
    const int jj = r - kk * ny_in;
    k = 1 + kk;
    j = 1 + jj;
    i = side ? (g0 - 1) : 0;
  }
  const std::size_t tidx =
      (static_cast<std::size_t>(k) * static_cast<std::size_t>(g1) + static_cast<std::size_t>(j)) *
          static_cast<std::size_t>(g0) +
      static_cast<std::size_t>(i);
  Real val = dd.d_dst[tidx];
  bool touched = false;
  const int ov_end = static_cast<int>(dd.ov_off + dd.ov_cnt);
  for (int ov = static_cast<int>(dd.ov_off); ov < ov_end; ++ov) {
    const PotOverlapDesc &o = d_overlaps[ov];
    const int s0 = static_cast<int>(o.s0);
    const int s1 = static_cast<int>(o.s1);
    const int s2 = static_cast<int>(o.s2);
    if (i >= s0 && i < s0 + static_cast<int>(o.d0) && j >= s1 && j < s1 + static_cast<int>(o.d1) &&
        k >= s2 && k < s2 + static_cast<int>(o.d2)) {
      const std::size_t oidx = (static_cast<std::size_t>(k - s2 + static_cast<int>(o.so2)) *
                                    static_cast<std::size_t>(o.odim1) +
                                static_cast<std::size_t>(j - s1 + static_cast<int>(o.so1))) *
                                   static_cast<std::size_t>(o.odim0) +
                               static_cast<std::size_t>(i - s0 + static_cast<int>(o.so0));
      const Real sval = o.d_src[oidx];
      const bool use_avg = override_do_avg ? do_avg_override : (o.do_avg != 0);
      val = use_avg ? (Real(0.5) * (val + sval)) : sval;
      touched = true;
    }
  }
  if (touched) {
    dd.d_dst[tidx] = val;
  }
}
ENZO_END_DECLARE_TARGET

void ExtractCopyPotentialBatch(std::vector<PotDestDesc> &out_dests,
                               std::vector<PotOverlapDesc> &out_overlaps, Eint &out_max_n_shell);

int QueryPersistentMultigridTeams() noexcept;

Eint MultigridSolverPersistentDevice(Eint num_patches, Real *const d_RHS_in[],
                                     Real *const d_Sol_in[], const Eint TopDims_in[][MAX_DIMENSION],
                                     const Real tol_in[], Eint max_iter, Eint num_pot_iters,
                                     const MGRhsScaleDesc *h_rhs_scales,
                                     const PotDestDesc *h_pot_dests, Eint num_pot_dests,
                                     const PotOverlapDesc *h_pot_overlaps, Eint num_pot_overlaps,
                                     Eint max_pot_shell, Real *out_norms = nullptr,
                                     Real *out_means = nullptr);

}  // namespace enzo::grav

#endif  // ENZO_POTENTIAL_BATCH_TYPES_H_
