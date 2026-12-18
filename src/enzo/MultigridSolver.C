/***********************************************************************
/
/  MULTIGRID DRIVER
/
/  written by: Greg Bryan
/  date:       January, 1998
/  modified1:
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <vector>
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__clang__) && defined(__unix__)
#include <dlfcn.h>
#endif
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoDevicePool.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "PotentialBatchTypes.h"

/* function prototypes */

extern "C" void FORTRAN_NAME(mg_restrict)(Real *source, Real *dest, Eint *ndim, Eint *sdim1,
                                          Eint *sdim2, Eint *sdim3, Eint *ddim1, Eint *ddim2,
                                          Eint *ddim3);
extern "C" void FORTRAN_NAME(mg_prolong)(Real *source, Real *dest, Eint *ndim, Eint *sdim1,
                                         Eint *sdim2, Eint *sdim3, Eint *ddim1, Eint *ddim2,
                                         Eint *ddim3);
extern "C" void FORTRAN_NAME(mg_prolong2)(Real *source, Real *dest, Eint *ndim, Eint *sdim1,
                                          Eint *sdim2, Eint *sdim3, Eint *ddim1, Eint *ddim2,
                                          Eint *ddim3);
extern "C" void FORTRAN_NAME(mg_calc_defect)(Real *solution, Real *rhs, Real *defect, Eint *ndim,
                                             Eint *sdim1, Eint *sdim2, Eint *sdim3, Real *norm);
extern "C" void FORTRAN_NAME(mg_relax)(Real *solution, Real *rhs, Eint *ndim, Eint *sdim1,
                                       Eint *sdim2, Eint *sdim3);

#define MAX_DEPTH 100
#define PRE_SMOOTH 2
#define POST_SMOOTH 3
#define NUM_CYCLES 1

namespace {

inline constexpr Eint kMaxGpuMGDepth = 16;

struct MGFastDiv {
  std::uint32_t m = 0;
  std::uint32_t sh = 0;
};

struct MGDevicePatchDesc {
  Eint bottom = 0;
  Eint fine_bottom = 0;
  Eint active = 1;
  Eint has_shell_overlap = 0;
  Real tol = Real(0.0);
  Real inv_size0 = Real(0.0);
  Eint dims[kMaxGpuMGDepth][3];
  Eint size[kMaxGpuMGDepth];
  int nint[kMaxGpuMGDepth];
  int nhalf[kMaxGpuMGDepth];
  int sdk_i[kMaxGpuMGDepth];
  int sdj_i[kMaxGpuMGDepth];
  MGFastDiv fd_d1[kMaxGpuMGDepth];
  MGFastDiv fd_pl[kMaxGpuMGDepth];
  MGFastDiv fd_ny[kMaxGpuMGDepth];
  MGFastDiv fd_nx[kMaxGpuMGDepth];
  MGFastDiv fd_nxy[kMaxGpuMGDepth];
  MGFastDiv fd_hx[kMaxGpuMGDepth];
  MGFastDiv fd_hxy[kMaxGpuMGDepth];
  Real h3[kMaxGpuMGDepth];
  Real h3_neg[kMaxGpuMGDepth];
  Real fact_r[kMaxGpuMGDepth][3];
  Real fact_p[kMaxGpuMGDepth][3];
  Real *sol[kMaxGpuMGDepth];
  Real *rhs[kMaxGpuMGDepth];
  Real *def[kMaxGpuMGDepth];
};

struct MGWorkTile {
  int patch_idx;
  int start_idx;
};

struct MGPersistentCtrl {
  int bar_cnt = 0;
  int bar_epoch = 0;
  int any_active = 1;
  int unconverged = 0;
  int num_patches = 0;
  int num_light = 0;
  int num_heavy = 0;
  int norm_teams_per_patch = 32;
  int max_iter = 0;
  int num_pot_iters = 1;
  int min_bottom = 0;
  int max_bottom = 0;
  int coarse_cut = 0;
  int independent_patches = 0;
  int launch_nt = 1;
  int max_rhs_sz = 0;
  int num_pot_dests = 0;
  int max_pot_shell = 0;
  int max_yz[kMaxGpuMGDepth] = {};
  int max_cells[kMaxGpuMGDepth] = {};
  std::uint16_t team_frac[129] = {};
  MGDevicePatchDesc *descs = nullptr;
  Real *team_scr = nullptr;
  Real *heavy_team_scr = nullptr;
  Real *nm_part = nullptr;
  Real *nm = nullptr;
  int *light_patches = nullptr;
  int *heavy_patches = nullptr;
  enzo::grav::MGRhsScaleDesc *rhs_scales = nullptr;
  enzo::grav::PotDestDesc *pot_dests = nullptr;
  enzo::grav::PotOverlapDesc *pot_overlaps = nullptr;
};

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__clang__) && !defined(GRAVITY_4S) && \
    !defined(GRAVITY_6S)
inline MGFastDiv make_mg_fdiv(int d_in) noexcept {
  const std::uint32_t d = (d_in > 1) ? static_cast<std::uint32_t>(d_in) : 1u;
  std::uint32_t sh = 0;
  while ((1ULL << sh) < d) {
    ++sh;
  }
  if ((1u << sh) == d) {
    return {0u, sh};
  }
  const std::uint64_t m = ((1ULL << (32 + sh - 1)) / d) + 1ULL;
  return {static_cast<std::uint32_t>(m), sh - 1};
}
#endif

ENZO_BEGIN_DECLARE_TARGET

#if defined(__clang__) || defined(__GNUC__)
#define ENZO_MG_ALWAYS_INLINE [[gnu::always_inline]] inline
#else
#define ENZO_MG_ALWAYS_INLINE inline
#endif

#if defined(__clang__)
#define ENZO_MG_NO_UNROLL _Pragma("clang loop unroll(disable)")
#else
#define ENZO_MG_NO_UNROLL
#endif

template <bool CoherentL2, typename T>
ENZO_MG_ALWAYS_INLINE T mg_load_val(const T *p) noexcept {
  if constexpr (CoherentL2) {
    return enzo::grav::load_coherent(p);
  } else {
    return *p;
  }
}

template <bool CoherentL2, typename T>
ENZO_MG_ALWAYS_INLINE void mg_store_val(T *p, T val) noexcept {
  if constexpr (CoherentL2) {
    enzo::grav::store_coherent(p, val);
  } else {
    *p = val;
  }
}

template <bool CoherentL2 = false>
ENZO_MG_ALWAYS_INLINE void mg_rbgs_cell_3d(Real *__restrict__ sol, const Real *__restrict__ rhs,
                                           int idx, int d1, int plane, Real h3,
                                           Real coef3) noexcept {
  const Real val =
      coef3 * (mg_load_val<CoherentL2>(&sol[idx - 1]) + mg_load_val<CoherentL2>(&sol[idx + 1]) +
               mg_load_val<CoherentL2>(&sol[idx - d1]) + mg_load_val<CoherentL2>(&sol[idx + d1]) +
               mg_load_val<CoherentL2>(&sol[idx - plane]) +
               mg_load_val<CoherentL2>(&sol[idx + plane]) -
               h3 * mg_load_val<CoherentL2>(&rhs[idx]));
  mg_store_val<CoherentL2>(&sol[idx], val);
}

template <bool CoherentL2 = false>
ENZO_MG_ALWAYS_INLINE Real mg_defect_cell_3d(const Real *__restrict__ sol,
                                             const Real *__restrict__ rhs, int idx, int d1,
                                             int plane, Real h3_neg) noexcept {
  return h3_neg * (mg_load_val<CoherentL2>(&sol[idx - 1]) + mg_load_val<CoherentL2>(&sol[idx + 1]) +
                   mg_load_val<CoherentL2>(&sol[idx - d1]) + mg_load_val<CoherentL2>(&sol[idx + d1]) +
                   mg_load_val<CoherentL2>(&sol[idx - plane]) +
                   mg_load_val<CoherentL2>(&sol[idx + plane]) -
                   Real(6.0) * mg_load_val<CoherentL2>(&sol[idx])) +
         mg_load_val<CoherentL2>(&rhs[idx]);
}

template <bool CoherentL2 = false>
ENZO_MG_ALWAYS_INLINE Real mg_restrict_point_3d(const Real *__restrict__ src, int sd1, int sd2,
                                                int sd3, int dd1, int dd2, int dd3,
                                                const Real *fact, int i, int j, int k) noexcept {
  const Real fact1 = fact[0];
  const Real fact2 = fact[1];
  const Real fact3 = fact[2];
  const int splane = sd1 * sd2;

  if (i == 0 || i == dd1 - 1 || j == 0 || j == dd2 - 1 || k == 0 || k == dd3 - 1) {
    int i1 = static_cast<int>(static_cast<Real>(i) * fact1 + Real(0.5));
    int j1 = static_cast<int>(static_cast<Real>(j) * fact2 + Real(0.5));
    int k1 = static_cast<int>(static_cast<Real>(k) * fact3 + Real(0.5));
    if (i1 < 0)
      i1 = 0;
    if (i1 >= sd1)
      i1 = sd1 - 1;
    if (j1 < 0)
      j1 = 0;
    if (j1 >= sd2)
      j1 = sd2 - 1;
    if (k1 < 0)
      k1 = 0;
    if (k1 >= sd3)
      k1 = sd3 - 1;
    return mg_load_val<CoherentL2>(&src[k1 * splane + j1 * sd1 + i1]);
  }

  const Real z = static_cast<Real>(k) * fact3 + Real(0.5);
  const int k1 = static_cast<int>(z);
  const Real tmz = static_cast<Real>(k1 + 1) - z;
  const Real tpz = z - static_cast<Real>(k1);
  const Real dzm = Real(0.5) * tmz * tmz;
  const Real dzp = Real(0.5) * tpz * tpz;
  const Real dz0 = Real(1.0) - dzp - dzm;

  const Real y = static_cast<Real>(j) * fact2 + Real(0.5);
  const int j1 = static_cast<int>(y);
  const Real tmy = static_cast<Real>(j1 + 1) - y;
  const Real tpy = y - static_cast<Real>(j1);
  const Real dym = Real(0.5) * tmy * tmy;
  const Real dyp = Real(0.5) * tpy * tpy;
  const Real dy0 = Real(1.0) - dyp - dym;

  const Real x = static_cast<Real>(i) * fact1 + Real(0.5);
  const int i1 = static_cast<int>(x);
  const Real tmx = static_cast<Real>(i1 + 1) - x;
  const Real tpx = x - static_cast<Real>(i1);
  const Real dxm = Real(0.5) * tmx * tmx;
  const Real dxp = Real(0.5) * tpx * tpx;
  const Real dx0 = Real(1.0) - dxp - dxm;

  const int sjm = (j1 - 1) * sd1;
  const int sj0 = j1 * sd1;
  const int sjp = (j1 + 1) * sd1;
  const auto s = [&](int sidx) noexcept -> Real {
    return mg_load_val<CoherentL2>(&src[sidx]);
  };

  Real acc = Real(0.0);
  ENZO_MG_NO_UNROLL
  for (int dk = -1; dk <= 1; ++dk) {
    const Real wz = (dk < 0) ? dzm : ((dk == 0) ? dz0 : dzp);
    const int sk = (k1 + dk) * splane;
    const Real rm = s(sk + sjm + i1 - 1) * dxm + s(sk + sjm + i1) * dx0 + s(sk + sjm + i1 + 1) * dxp;
    const Real r0 = s(sk + sj0 + i1 - 1) * dxm + s(sk + sj0 + i1) * dx0 + s(sk + sj0 + i1 + 1) * dxp;
    const Real rp = s(sk + sjp + i1 - 1) * dxm + s(sk + sjp + i1) * dx0 + s(sk + sjp + i1 + 1) * dxp;
    acc += (rm * dym + r0 * dy0 + rp * dyp) * wz;
  }
  return Real(0.52) * acc;
}

template <bool CoherentL2 = false>
ENZO_MG_ALWAYS_INLINE Real mg_prolong_point_3d(const Real *__restrict__ src, int sd1, int sd2,
                                               int sd3, const Real *fact, int i, int j,
                                               int k) noexcept {
  const Real p_half = Real(0.5001);
  const Real fact1 = fact[0];
  const Real fact2 = fact[1];
  const Real fact3 = fact[2];
  const Real edge1 = static_cast<Real>(sd1) - p_half;
  const Real edge2 = static_cast<Real>(sd2) - p_half;
  const Real edge3 = static_cast<Real>(sd3) - p_half;

  const Real z = enzo::min(enzo::max(static_cast<Real>(k) * fact3 + Real(0.5), p_half), edge3);
  const int k1 = static_cast<int>(z + Real(0.5)) - 1;
  const Real dz = static_cast<Real>(k1 + 1) + Real(0.5) - z;
  const Real om_dz = Real(1.0) - dz;

  const Real y = enzo::min(enzo::max(static_cast<Real>(j) * fact2 + Real(0.5), p_half), edge2);
  const int j1 = static_cast<int>(y + Real(0.5)) - 1;
  const Real dy = static_cast<Real>(j1 + 1) + Real(0.5) - y;
  const Real om_dy = Real(1.0) - dy;

  const Real x = enzo::min(enzo::max(static_cast<Real>(i) * fact1 + Real(0.5), p_half), edge1);
  const int i1 = static_cast<int>(x + Real(0.5)) - 1;
  const Real dx = static_cast<Real>(i1 + 1) + Real(0.5) - x;
  const Real om_dx = Real(1.0) - dx;

  const int splane = sd1 * sd2;
  const int s00 = k1 * splane + j1 * sd1 + i1;
  const int s01 = s00 + sd1;
  const int s10 = s00 + splane;
  const int s11 = s01 + splane;
  const auto s = [&](int sidx) noexcept -> Real {
    return mg_load_val<CoherentL2>(&src[sidx]);
  };

  const Real w00 =
      (s(s00) * dx + s(s00 + 1) * om_dx) * dy + (s(s01) * dx + s(s01 + 1) * om_dx) * om_dy;
  const Real w10 =
      (s(s10) * dx + s(s10 + 1) * om_dx) * dy + (s(s11) * dx + s(s11 + 1) * om_dx) * om_dy;
  return w00 * dz + w10 * om_dz;
}

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__clang__) && !defined(GRAVITY_4S) && \
    !defined(GRAVITY_6S)

ENZO_MG_ALWAYS_INLINE void mg_team_sync() noexcept {
#if defined(__NVPTX__)
  __syncthreads();
#elif defined(__AMDGCN__)
  __builtin_amdgcn_s_barrier();
#endif
}

ENZO_MG_ALWAYS_INLINE int mg_fdiv_q(int x, const MGFastDiv &f) noexcept {
  const std::uint32_t ux = static_cast<std::uint32_t>(x);
  if (f.m == 0u) {
    return static_cast<int>(ux >> f.sh);
  }
  const std::uint32_t hi = static_cast<std::uint32_t>(
      (static_cast<std::uint64_t>(ux) * static_cast<std::uint64_t>(f.m)) >> 32);
  return static_cast<int>(hi >> f.sh);
}

ENZO_MG_ALWAYS_INLINE int mg_frac_idx(int n, std::uint32_t frac) noexcept {
  return static_cast<int>((static_cast<std::uint64_t>(static_cast<std::uint32_t>(n)) *
                           static_cast<std::uint64_t>(frac)) >>
                          15);
}

template <bool CoherentL2 = false>
ENZO_MG_ALWAYS_INLINE void mg_relax_1d_slice(const MGDevicePatchDesc &pd, int dep, int ipass,
                                             std::uint32_t flo, std::uint32_t fhi, int tid,
                                             int stride) noexcept {
  const int d1 = static_cast<int>(pd.dims[dep][0]);
  const int d2 = static_cast<int>(pd.dims[dep][1]);
  const int d3 = static_cast<int>(pd.dims[dep][2]);
  const int nx = d1 - 2;
  const int ny = d2 - 2;
  const int nz = d3 - 2;
  if (nx <= 0 || ny <= 0 || nz <= 0) {
    return;
  }
  const int plane = d1 * d2;
  const int hx = (nx + 1) >> 1;
  const int hxy = hx * ny;
  const int nhalf = pd.nhalf[dep];
  const int c_lo = mg_frac_idx(nhalf, flo);
  const int c_hi = mg_frac_idx(nhalf, fhi);
  Real *__restrict__ sol = pd.sol[dep];
  const Real *__restrict__ rhs = pd.rhs[dep];
  const Real h3 = pd.h3[dep];
  const Real coef3 = Real(1.0) / Real(6.0);
  const MGFastDiv fhxy = pd.fd_hxy[dep];
  const MGFastDiv fhx = pd.fd_hx[dep];
  ENZO_MG_NO_UNROLL
  for (int c = c_lo + tid; c < c_hi; c += stride) {
    const int kk = mg_fdiv_q(c, fhxy);
    const int rem = c - kk * hxy;
    const int jj = mg_fdiv_q(rem, fhx);
    const int ih = rem - jj * hx;
    const int k = kk + 1;
    const int j = jj + 1;
    const int i = 1 + (((1 + j + k) ^ ipass) & 1) + 2 * ih;
    if (i < d1 - 1) {
      mg_rbgs_cell_3d<CoherentL2>(sol, rhs, k * plane + j * d1 + i, d1, plane, h3, coef3);
    }
  }
}

template <int kTPB, bool CoherentL2 = false>
ENZO_MG_ALWAYS_INLINE void mg_relax_row_slice(const MGDevicePatchDesc &pd, int dep, int ipass,
                                              std::uint32_t flo, std::uint32_t fhi,
                                              int tid) noexcept {
  constexpr int kNWarps = kTPB >> 5;
  const int d1 = static_cast<int>(pd.dims[dep][0]);
  const int d2 = static_cast<int>(pd.dims[dep][1]);
  const int d3 = static_cast<int>(pd.dims[dep][2]);
  const int ny = d2 - 2;
  const int nz = d3 - 2;
  if (d1 <= 2 || ny <= 0 || nz <= 0) {
    return;
  }
  const int plane = d1 * d2;
  const int tot_r = ny * nz;
  const int r_lo = mg_frac_idx(tot_r, flo);
  const int r_hi = mg_frac_idx(tot_r, fhi);
  const int sdk = pd.sdk_i[dep];
  const int sdj = pd.sdj_i[dep];
  const int lane = tid & 31;
  const int tw = tid >> 5;
  const MGFastDiv fny = pd.fd_ny[dep];
  Real *__restrict__ sol = pd.sol[dep];
  const Real *__restrict__ rhs = pd.rhs[dep];
  const Real h3 = pd.h3[dep];
  const Real coef3 = Real(1.0) / Real(6.0);
  if ((ipass & 1) == 0) {
    const int r0 = r_lo + tw;
    if (r0 < r_hi) {
      int kk = mg_fdiv_q(r0, fny);
      int jj = r0 - kk * ny;
      ENZO_MG_NO_UNROLL
      for (int r = r0; r < r_hi; r += kNWarps) {
        const int k = kk + 1;
        const int j = jj + 1;
        const int base = k * plane + j * d1;
        const int x0 = 1 + ((1 + j + k) & 1);
        ENZO_MG_NO_UNROLL
        for (int x = x0 + 2 * lane; x < d1 - 1; x += 64) {
          mg_rbgs_cell_3d<CoherentL2>(sol, rhs, base + x, d1, plane, h3, coef3);
        }
        kk += sdk;
        jj += sdj;
        if (jj >= ny) {
          jj -= ny;
          ++kk;
        }
      }
    }
  } else {
    const int r0 = r_hi - 1 - tw;
    if (r0 >= r_lo) {
      int kk = mg_fdiv_q(r0, fny);
      int jj = r0 - kk * ny;
      ENZO_MG_NO_UNROLL
      for (int r = r0; r >= r_lo; r -= kNWarps) {
        const int k = kk + 1;
        const int j = jj + 1;
        const int base = k * plane + j * d1;
        const int x0 = 1 + (((1 + j + k) ^ 1) & 1);
        ENZO_MG_NO_UNROLL
        for (int x = x0 + 2 * lane; x < d1 - 1; x += 64) {
          mg_rbgs_cell_3d<CoherentL2>(sol, rhs, base + x, d1, plane, h3, coef3);
        }
        kk -= sdk;
        jj -= sdj;
        if (jj < 0) {
          jj += ny;
          --kk;
        }
      }
    }
  }
}

template <bool CoherentL2 = false>
ENZO_MG_ALWAYS_INLINE void mg_defect_1d_slice(const MGDevicePatchDesc &pd, int dep, bool zero_bdy,
                                              std::uint32_t flo, std::uint32_t fhi, int tid,
                                              int stride) noexcept {
  const int d1 = static_cast<int>(pd.dims[dep][0]);
  const int d2 = static_cast<int>(pd.dims[dep][1]);
  const int d3 = static_cast<int>(pd.dims[dep][2]);
  const int plane = d1 * d2;
  const Real *__restrict__ sol = pd.sol[dep];
  const Real *__restrict__ rhs = pd.rhs[dep];
  Real *__restrict__ def = pd.def[dep];
  const Real h3_neg = pd.h3_neg[dep];

  if (zero_bdy) {
    const int sz = static_cast<int>(pd.size[dep]);
    const int c_lo = mg_frac_idx(sz, flo);
    const int c_hi = mg_frac_idx(sz, fhi);
    const MGFastDiv fpl = pd.fd_pl[dep];
    const MGFastDiv fd1 = pd.fd_d1[dep];
    ENZO_MG_NO_UNROLL
    for (int idx = c_lo + tid; idx < c_hi; idx += stride) {
      const int k = mg_fdiv_q(idx, fpl);
      const int rem = idx - k * plane;
      const int j = mg_fdiv_q(rem, fd1);
      const int i = rem - j * d1;
      const Real dval = (k > 0 && k < d3 - 1 && j > 0 && j < d2 - 1 && i > 0 && i < d1 - 1)
                            ? mg_defect_cell_3d<CoherentL2>(sol, rhs, idx, d1, plane, h3_neg)
                            : Real(0.0);
      mg_store_val<CoherentL2>(&def[idx], dval);
    }
  } else {
    const int nx = d1 - 2;
    const int ny = d2 - 2;
    if (nx <= 0 || ny <= 0 || d3 <= 2) {
      return;
    }
    const int nxy = nx * ny;
    const int nint = pd.nint[dep];
    const int c_lo = mg_frac_idx(nint, flo);
    const int c_hi = mg_frac_idx(nint, fhi);
    const MGFastDiv fnxy = pd.fd_nxy[dep];
    const MGFastDiv fnx = pd.fd_nx[dep];
    ENZO_MG_NO_UNROLL
    for (int c = c_lo + tid; c < c_hi; c += stride) {
      const int kk = mg_fdiv_q(c, fnxy);
      const int rem = c - kk * nxy;
      const int jj = mg_fdiv_q(rem, fnx);
      const int ii = rem - jj * nx;
      const int idx = (kk + 1) * plane + (jj + 1) * d1 + (ii + 1);
      mg_store_val<CoherentL2>(&def[idx],
                               mg_defect_cell_3d<CoherentL2>(sol, rhs, idx, d1, plane, h3_neg));
    }
  }
}

template <bool CoherentL2 = false>
ENZO_MG_ALWAYS_INLINE void mg_restrict_1d_slice(const MGDevicePatchDesc &pd, int dep,
                                                std::uint32_t flo, std::uint32_t fhi, int tid,
                                                int stride) noexcept {
  const int sd1 = static_cast<int>(pd.dims[dep][0]);
  const int sd2 = static_cast<int>(pd.dims[dep][1]);
  const int sd3 = static_cast<int>(pd.dims[dep][2]);
  const int dd1 = static_cast<int>(pd.dims[dep + 1][0]);
  const int dd2 = static_cast<int>(pd.dims[dep + 1][1]);
  const int dd3 = static_cast<int>(pd.dims[dep + 1][2]);
  const int dplane = dd1 * dd2;
  const int dsz = static_cast<int>(pd.size[dep + 1]);
  const int c_lo = mg_frac_idx(dsz, flo);
  const int c_hi = mg_frac_idx(dsz, fhi);
  const Real *__restrict__ src = pd.def[dep];
  Real *__restrict__ dst = pd.rhs[dep + 1];
  Real *__restrict__ sol_nxt = pd.sol[dep + 1];
  const MGFastDiv fpl = pd.fd_pl[dep + 1];
  const MGFastDiv fd1 = pd.fd_d1[dep + 1];
  ENZO_MG_NO_UNROLL
  for (int c = c_lo + tid; c < c_hi; c += stride) {
    const int k = mg_fdiv_q(c, fpl);
    const int rem = c - k * dplane;
    const int j = mg_fdiv_q(rem, fd1);
    const int i = rem - j * dd1;
    mg_store_val<CoherentL2>(
        &dst[c],
        mg_restrict_point_3d<CoherentL2>(src, sd1, sd2, sd3, dd1, dd2, dd3, pd.fact_r[dep], i, j, k));
    mg_store_val<CoherentL2>(&sol_nxt[c], Real(0.0));
  }
}

template <bool CoherentL2 = false>
ENZO_MG_ALWAYS_INLINE void mg_prolong_1d_slice(const MGDevicePatchDesc &pd, int dep,
                                               std::uint32_t flo, std::uint32_t fhi, int tid,
                                               int stride) noexcept {
  const int sd1 = static_cast<int>(pd.dims[dep + 1][0]);
  const int sd2 = static_cast<int>(pd.dims[dep + 1][1]);
  const int sd3 = static_cast<int>(pd.dims[dep + 1][2]);
  const int dd1 = static_cast<int>(pd.dims[dep][0]);
  const int dd2 = static_cast<int>(pd.dims[dep][1]);
  const int dplane = dd1 * dd2;
  const int dsz = static_cast<int>(pd.size[dep]);
  const int c_lo = mg_frac_idx(dsz, flo);
  const int c_hi = mg_frac_idx(dsz, fhi);
  const Real *__restrict__ src = pd.sol[dep + 1];
  Real *__restrict__ dst = pd.sol[dep];
  const MGFastDiv fpl = pd.fd_pl[dep];
  const MGFastDiv fd1 = pd.fd_d1[dep];
  ENZO_MG_NO_UNROLL
  for (int c = c_lo + tid; c < c_hi; c += stride) {
    const int k = mg_fdiv_q(c, fpl);
    const int rem = c - k * dplane;
    const int j = mg_fdiv_q(rem, fd1);
    const int i = rem - j * dd1;
    mg_store_val<CoherentL2>(
        &dst[c], mg_load_val<CoherentL2>(&dst[c]) +
                     mg_prolong_point_3d<CoherentL2>(src, sd1, sd2, sd3, pd.fact_p[dep], i, j, k));
  }
}

template <bool CoherentL2 = false>
ENZO_MG_ALWAYS_INLINE void mg_norm_1d_slice(const MGDevicePatchDesc &pd, std::uint32_t flo,
                                            std::uint32_t fhi, int tid, int stride, Real &out_sq,
                                            Real &out_mn) noexcept {
  const int d1 = static_cast<int>(pd.dims[0][0]);
  const int d2 = static_cast<int>(pd.dims[0][1]);
  const int d3 = static_cast<int>(pd.dims[0][2]);
  const int plane = d1 * d2;
  const int sz0 = static_cast<int>(pd.size[0]);
  const int c_lo = mg_frac_idx(sz0, flo);
  const int c_hi = mg_frac_idx(sz0, fhi);
  const Real *__restrict__ sol = pd.sol[0];
  const Real *__restrict__ rhs = pd.rhs[0];
  const Real h3_neg = pd.h3_neg[0];
  const MGFastDiv fpl = pd.fd_pl[0];
  const MGFastDiv fd1 = pd.fd_d1[0];
  Real loc_sq = Real(0.0);
  Real loc_mn = Real(0.0);
  ENZO_MG_NO_UNROLL
  for (int idx = c_lo + tid; idx < c_hi; idx += stride) {
    loc_mn += enzo::abs(mg_load_val<CoherentL2>(&sol[idx]));
    const int k = mg_fdiv_q(idx, fpl);
    const int rem = idx - k * plane;
    const int j = mg_fdiv_q(rem, fd1);
    const int i = rem - j * d1;
    if (k > 0 && k < d3 - 1 && j > 0 && j < d2 - 1 && i > 0 && i < d1 - 1) {
      const Real dv = mg_defect_cell_3d<CoherentL2>(sol, rhs, idx, d1, plane, h3_neg);
      loc_sq += dv * dv;
    }
  }
  out_sq = loc_sq;
  out_mn = loc_mn;
}

#endif

#undef ENZO_MG_NO_UNROLL
#undef ENZO_MG_ALWAYS_INLINE

ENZO_END_DECLARE_TARGET

}  // namespace

namespace enzo::grav {

int QueryPersistentMultigridTeams() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__clang__) && defined(__unix__) && \
    !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  if (!enzo::target::gpu_active() ||
      enzo::target::device_mode() == enzo::target::DeviceMode::kHostTargetTest) {
    return 0;
  }
  static const int cached_nt = []() noexcept -> int {
    const int dev = enzo::target::target_device();
    /* 1) Try NVIDIA CUDA Driver API (already loaded by libomptarget.rtl.cuda). */
    using CuInitFn = int (*)(unsigned int);
    using CuDevGetFn = int (*)(int *, int);
    using CuAttrFn = int (*)(int *, int, int);
    auto fn_init = reinterpret_cast<CuInitFn>(dlsym(RTLD_DEFAULT, "cuInit"));
    auto fn_dev = reinterpret_cast<CuDevGetFn>(dlsym(RTLD_DEFAULT, "cuDeviceGet"));
    auto fn_attr = reinterpret_cast<CuAttrFn>(dlsym(RTLD_DEFAULT, "cuDeviceGetAttribute"));
    if (!fn_init || !fn_dev || !fn_attr) {
      void *h = dlopen("libcuda.so.1", RTLD_LAZY | RTLD_GLOBAL);
      if (h != nullptr) {
        fn_init = reinterpret_cast<CuInitFn>(dlsym(h, "cuInit"));
        fn_dev = reinterpret_cast<CuDevGetFn>(dlsym(h, "cuDeviceGet"));
        fn_attr = reinterpret_cast<CuAttrFn>(dlsym(h, "cuDeviceGetAttribute"));
      }
    }
    if (fn_init && fn_dev && fn_attr && fn_init(0) == 0) {
      int cudev = 0;
      int sms = 0;
      if (fn_dev(&cudev, dev) == 0 && fn_attr(&sms, 16, cudev) == 0 && sms > 0) {
        /* 1 block of 256 threads per SM guarantees wave-0 co-residency across all SMs
           (256 * 255 max regs = 65,280 <= 65,536 regs/SM) in both FP32 and FP64. */
        return std::min(sms, 128);
      }
    }

    /* 2) Try AMD HIP runtime attribute query (1 block per CU). */
    using HipAttrFn = int (*)(int *, int, int);
    auto fn_hip = reinterpret_cast<HipAttrFn>(dlsym(RTLD_DEFAULT, "hipDeviceGetAttribute"));
    if (!fn_hip) {
      void *h = dlopen("libamdhip64.so", RTLD_LAZY | RTLD_GLOBAL);
      if (h != nullptr) {
        fn_hip = reinterpret_cast<HipAttrFn>(dlsym(h, "hipDeviceGetAttribute"));
      }
    }
    if (fn_hip) {
      int cus = 0;
      if (fn_hip(&cus, 63, dev) == 0 && cus > 0) {
        return std::min(cus, 128);
      }
    }
    return 0;
  }();
  return cached_nt;
#else
  return 0;
#endif
}

Eint MultigridSolverPersistentDevice(
    [[maybe_unused]] Eint num_patches, [[maybe_unused]] Real *const d_RHS_in[],
    [[maybe_unused]] Real *const d_Sol_in[],
    [[maybe_unused]] const Eint TopDims_in[][MAX_DIMENSION], [[maybe_unused]] const Real tol_in[],
    [[maybe_unused]] Eint max_iter, [[maybe_unused]] Eint num_pot_iters,
    [[maybe_unused]] const MGRhsScaleDesc *h_rhs_scales,
    [[maybe_unused]] const PotDestDesc *h_pot_dests, [[maybe_unused]] Eint num_pot_dests,
    [[maybe_unused]] const PotOverlapDesc *h_pot_overlaps, [[maybe_unused]] Eint num_pot_overlaps,
    [[maybe_unused]] Eint max_pot_shell, [[maybe_unused]] Real *out_norms,
    [[maybe_unused]] Real *out_means) {
  if (num_patches <= 0 || num_pot_iters <= 0) {
    return SUCCESS;
  }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__clang__) && !defined(GRAVITY_4S) && \
    !defined(GRAVITY_6S)
  const int nt = QueryPersistentMultigridTeams();
  if (nt <= 0) {
    return FAIL;
  }
  const int dev = enzo::target::target_device();
  constexpr int kTPB = 256;
  constexpr int kLightTPB = 512;
  constexpr int kNWarps = kTPB >> 5;
  constexpr int kNormTeams = 32;

  thread_local std::vector<MGDevicePatchDesc> h_descs;
  h_descs.assign(static_cast<std::size_t>(num_patches), MGDevicePatchDesc{});
  MGPersistentCtrl h_ctrl{};
  h_ctrl.bar_cnt = 0;
  h_ctrl.bar_epoch = 0;
  h_ctrl.any_active = 1;
  h_ctrl.unconverged = 0;
  h_ctrl.num_patches = static_cast<int>(num_patches);
  h_ctrl.max_iter = static_cast<int>(max_iter);
  h_ctrl.num_pot_iters = static_cast<int>(num_pot_iters);
  h_ctrl.min_bottom = static_cast<int>(kMaxGpuMGDepth);
  h_ctrl.max_bottom = 0;
  h_ctrl.coarse_cut = static_cast<int>(kMaxGpuMGDepth);
  h_ctrl.max_rhs_sz = 0;
  h_ctrl.num_pot_dests = static_cast<int>(num_pot_dests);
  h_ctrl.max_pot_shell = static_cast<int>(max_pot_shell);

  std::size_t total_ws_elems = 0;
  Eint max_fine_bottom = 0;
  Eint max_nhalf_at_depth[kMaxGpuMGDepth] = {};
  for (Eint p = 0; p < num_patches; ++p) {
    MGDevicePatchDesc &pd = h_descs[static_cast<std::size_t>(p)];
    pd.active = 1;
    pd.tol = tol_in[p];
    pd.dims[0][0] = TopDims_in[p][0];
    pd.dims[0][1] = TopDims_in[p][1];
    pd.dims[0][2] = TopDims_in[p][2];
    pd.size[0] = pd.dims[0][0] * pd.dims[0][1] * pd.dims[0][2];
    pd.inv_size0 = (pd.size[0] > 0) ? (Real(1.0) / static_cast<Real>(pd.size[0])) : Real(0.0);
    pd.sol[0] = d_Sol_in[p];
    pd.rhs[0] = d_RHS_in[p];

    Eint dep = 0;
    for (dep = 0; dep < kMaxGpuMGDepth - 1; ++dep) {
      Eint min_d = pd.dims[dep][0];
      Eint sz = 1;
      for (Eint d = 0; d < 3; ++d) {
        pd.dims[dep + 1][d] = (pd.dims[dep][d] + 1) / 2;
        if (pd.dims[dep + 1][d] < min_d)
          min_d = pd.dims[dep + 1][d];
        sz *= pd.dims[dep + 1][d];
      }
      pd.size[dep + 1] = sz;
      if (min_d < 3)
        break;
    }
    pd.bottom = dep;

    /* Only run all-SM fine kernels at depths with > 32,768 cells; coarser depths run
       inside ONE fused 512-thread coarse_sub_vcycle launch instead of 13 fine launches. */
    Eint fb = 0;
    while (fb < pd.bottom) {
      if (pd.size[fb] <= 32768)
        break;
      fb++;
    }
    pd.fine_bottom = fb;
    if (fb > max_fine_bottom)
      max_fine_bottom = fb;

    if (static_cast<int>(dep) < h_ctrl.min_bottom)
      h_ctrl.min_bottom = static_cast<int>(dep);
    if (static_cast<int>(dep) > h_ctrl.max_bottom)
      h_ctrl.max_bottom = static_cast<int>(dep);

    for (Eint d = 0; d <= pd.bottom; ++d) {
      const int dd1 = static_cast<int>(pd.dims[d][0]);
      const int dd2 = static_cast<int>(pd.dims[d][1]);
      const int dd3 = static_cast<int>(pd.dims[d][2]);
      const int nx = std::max(dd1 - 2, 1);
      const int ny = std::max(dd2 - 2, 1);
      const int nz = std::max(dd3 - 2, 1);
      const int hx = (nx + 1) / 2;
      const Real denom =
          static_cast<Real>(dd1 - 1) * static_cast<Real>(dd2 - 1) * static_cast<Real>(dd3 - 1);
      pd.h3[d] = (denom > Real(0.0)) ? (Real(1.0) / denom) : Real(0.0);
      pd.h3_neg[d] = -denom;
      pd.nint[d] = (dd1 > 2 && dd2 > 2 && dd3 > 2) ? (nx * ny * nz) : 0;
      pd.nhalf[d] = (dd1 > 2 && dd2 > 2 && dd3 > 2) ? (hx * ny * nz) : 0;
      pd.sdk_i[d] = kNWarps / ny;
      pd.sdj_i[d] = kNWarps % ny;
      pd.fd_d1[d] = make_mg_fdiv(dd1);
      pd.fd_pl[d] = make_mg_fdiv(dd1 * dd2);
      pd.fd_ny[d] = make_mg_fdiv(ny);
      pd.fd_nx[d] = make_mg_fdiv(nx);
      pd.fd_nxy[d] = make_mg_fdiv(nx * ny);
      pd.fd_hx[d] = make_mg_fdiv(hx);
      pd.fd_hxy[d] = make_mg_fdiv(hx * ny);
      const Eint yz = enzo::max(pd.dims[d][1] - 2, Eint(0)) * enzo::max(pd.dims[d][2] - 2, Eint(0));
      if (yz > h_ctrl.max_yz[d])
        h_ctrl.max_yz[d] = static_cast<int>(yz);
      if (pd.size[d] > h_ctrl.max_cells[d])
        h_ctrl.max_cells[d] = static_cast<int>(pd.size[d]);
      if (pd.nhalf[d] > max_nhalf_at_depth[d])
        max_nhalf_at_depth[d] = pd.nhalf[d];
    }

    for (Eint d = 0; d < pd.bottom; ++d) {
      for (Eint a = 0; a < 3; ++a) {
        pd.fact_r[d][a] =
            static_cast<Real>(pd.dims[d][a] - 1) / static_cast<Real>(pd.dims[d + 1][a] - 1);
        pd.fact_p[d][a] =
            static_cast<Real>(pd.dims[d + 1][a] - 1) / static_cast<Real>(pd.dims[d][a] - 1);
      }
      total_ws_elems +=
          enzo::target::align_up_elements(static_cast<std::size_t>(pd.size[d]), sizeof(Real));
      total_ws_elems += 2 * enzo::target::align_up_elements(
                                static_cast<std::size_t>(pd.size[d + 1]), sizeof(Real));
    }
    if (h_rhs_scales != nullptr && h_rhs_scales[p].sz > h_ctrl.max_rhs_sz) {
      h_ctrl.max_rhs_sz = static_cast<int>(h_rhs_scales[p].sz);
    }
  }

  /* Mark patches whose potential boundary is actually modified by sibling CopyPotentialField,
     and build compact tiled dispatch descriptors for launch_copy_pot_shell. */
  struct PotShellTile {
    Eint dest_idx;
    Eint start_sh;
  };
  constexpr Eint kShellTile = 256;
  std::vector<PotShellTile> h_shell_tiles;
  if (num_pot_dests > 0 && h_pot_dests != nullptr && num_pot_overlaps > 0 &&
      h_pot_overlaps != nullptr && max_pot_shell > 0) {
    h_shell_tiles.reserve(static_cast<std::size_t>(num_pot_dests) * 4u);
    for (Eint d = 0; d < num_pot_dests; ++d) {
      const Eint nsh = h_pot_dests[d].n_shell;
      if (nsh > 0 && h_pot_dests[d].ov_cnt > 0) {
        for (Eint sh0 = 0; sh0 < nsh; sh0 += kShellTile) {
          h_shell_tiles.push_back({d, sh0});
        }
        const Real *dst_ptr = h_pot_dests[d].d_dst;
        for (Eint p = 0; p < num_patches; ++p) {
          if (h_descs[static_cast<std::size_t>(p)].sol[0] == dst_ptr) {
            h_descs[static_cast<std::size_t>(p)].has_shell_overlap = 1;
            break;
          }
        }
      }
    }
  }

  /* Hybrid Light + Heavy dispatch for L1-cached, zero-spin-barrier pure-SPMD GPU multigrid:
     - Light patches (size[0] <= kHeavyCellThreshold || fine_bottom == 0): 1 team per patch,
       full SM L1 cache, zero cross-SM barriers, independent per-patch early convergence.
     - Heavy patches (size[0] > kHeavyCellThreshold && fine_bottom > 0): compact 256-thread
       tiled all-SM fine depths + 1-team-per-patch coarse sub-V-cycle + GPU-side convergence
       check (4-byte pinned any_active D2H), preventing giant L4-L7 straggler patches from
       stalling 79 SMs on a single SM! */
  constexpr Eint kHeavyCellThreshold = 32768;
  constexpr int kWorkTile = 256;

  thread_local std::vector<int> h_light_patches;
  thread_local std::vector<int> h_heavy_patches;
  h_light_patches.clear();
  h_heavy_patches.clear();
  Eint max_heavy_fine_bottom = 0;
  for (Eint p = 0; p < num_patches; ++p) {
    MGDevicePatchDesc &pd = h_descs[static_cast<std::size_t>(p)];
    if (pd.size[0] > kHeavyCellThreshold && pd.fine_bottom > 0) {
      h_heavy_patches.push_back(static_cast<int>(p));
      if (pd.fine_bottom > max_heavy_fine_bottom) {
        max_heavy_fine_bottom = pd.fine_bottom;
      }
    } else {
      h_light_patches.push_back(static_cast<int>(p));
    }
  }
  const int num_light = static_cast<int>(h_light_patches.size());
  const int num_heavy = static_cast<int>(h_heavy_patches.size());
  const int norm_tpp = (num_heavy <= 4) ? kNormTeams : ((num_heavy <= 16) ? 16 : 8);
  const int launch_nt = std::max(num_light, num_heavy * norm_tpp);
  h_ctrl.independent_patches = (num_heavy == 0) ? 1 : 0;
  h_ctrl.num_light = num_light;
  h_ctrl.num_heavy = num_heavy;
  h_ctrl.norm_teams_per_patch = norm_tpp;
  h_ctrl.launch_nt = launch_nt;
  if (num_heavy > 0) {
    for (int t = 0; t < norm_tpp; ++t) {
      h_ctrl.team_frac[t] = static_cast<std::uint16_t>((static_cast<std::uint32_t>(t) << 15) /
                                                       static_cast<std::uint32_t>(norm_tpp));
    }
    h_ctrl.team_frac[norm_tpp] = 32768u;
  }

  /* Build compact 256-thread work tiles for heavy patches (zero padding waste, zero int-div). */
  thread_local std::vector<MGWorkTile> h_heavy_rhs_tiles;
  thread_local std::vector<MGWorkTile> h_relax_tiles[kMaxGpuMGDepth];
  thread_local std::vector<MGWorkTile> h_cell_tiles[kMaxGpuMGDepth];
  thread_local std::vector<MGWorkTile> h_restrict_tiles[kMaxGpuMGDepth];
  h_heavy_rhs_tiles.clear();
  for (Eint dep = 0; dep < max_heavy_fine_bottom; ++dep) {
    h_relax_tiles[dep].clear();
    h_cell_tiles[dep].clear();
    h_restrict_tiles[dep].clear();
  }
  if (num_heavy > 0) {
    for (int hp = 0; hp < num_heavy; ++hp) {
      const int p = h_heavy_patches[static_cast<std::size_t>(hp)];
      const MGDevicePatchDesc &pd = h_descs[static_cast<std::size_t>(p)];
      if (h_rhs_scales != nullptr && h_rhs_scales[p].sz > 0) {
        const int rsz = static_cast<int>(h_rhs_scales[p].sz);
        for (int s = 0; s < rsz; s += kWorkTile) {
          h_heavy_rhs_tiles.push_back({p, s});
        }
      }
      for (Eint dep = 0; dep < pd.fine_bottom; ++dep) {
        const int nh = pd.nhalf[dep];
        for (int s = 0; s < nh; s += kWorkTile) {
          h_relax_tiles[dep].push_back({p, s});
        }
        const int sz = static_cast<int>(pd.size[dep]);
        for (int s = 0; s < sz; s += kWorkTile) {
          h_cell_tiles[dep].push_back({p, s});
        }
        if (dep < pd.bottom) {
          const int csz = static_cast<int>(pd.size[dep + 1]);
          for (int s = 0; s < csz; s += kWorkTile) {
            h_restrict_tiles[dep].push_back({p, s});
          }
        }
      }
    }
  }

  /* Guard 32-bit in-kernel indexing bounds before allocating device memory. */
  constexpr std::int64_t kMaxInt32Work = 1000000000LL;
  if (static_cast<std::int64_t>(h_ctrl.max_cells[0]) > kMaxInt32Work ||
      static_cast<std::int64_t>(h_ctrl.max_rhs_sz) > kMaxInt32Work ||
      static_cast<std::int64_t>(num_pot_dests) * static_cast<std::int64_t>(max_pot_shell) >
          kMaxInt32Work) {
    return FAIL;
  }

  /* Coalesce pyramid workspace + disjoint light/heavy scratch + norms into ONE device slab. */
  const std::size_t pyramid_bytes = enzo::target::align_up_bytes(total_ws_elems * sizeof(Real));
  const std::size_t light_scr_bytes =
      (num_light > 0)
          ? enzo::target::align_up_bytes(
                static_cast<std::size_t>(2 * num_light * kLightTPB) * sizeof(Real))
          : 0;
  const std::size_t heavy_scr_bytes =
      (num_heavy > 0)
          ? enzo::target::align_up_bytes(
                static_cast<std::size_t>(2 * num_heavy * norm_tpp * kTPB) * sizeof(Real))
          : 0;
  const std::size_t team_scr_bytes = light_scr_bytes + heavy_scr_bytes;
  const std::size_t nm_part_bytes =
      (num_heavy == 0)
          ? 0
          : enzo::target::align_up_bytes(
                static_cast<std::size_t>(2 * num_heavy * norm_tpp) * sizeof(Real));
  const std::size_t nm_bytes =
      enzo::target::align_up_bytes(static_cast<std::size_t>(2 * num_patches) * sizeof(Real));

  /* Metadata + active flags + compact tiles uploaded in ONE contiguous pinned H2D. */
  const std::size_t ctrl_bytes = enzo::target::align_up_bytes(sizeof(MGPersistentCtrl));
  const std::size_t desc_bytes = enzo::target::align_up_bytes(
      static_cast<std::size_t>(num_patches) * sizeof(MGDevicePatchDesc));
  const std::size_t light_idx_bytes =
      (num_light > 0)
          ? enzo::target::align_up_bytes(static_cast<std::size_t>(num_light) * sizeof(int))
          : 0;
  const std::size_t heavy_idx_bytes =
      (num_heavy > 0)
          ? enzo::target::align_up_bytes(static_cast<std::size_t>(num_heavy) * sizeof(int))
          : 0;
  const std::size_t active_bytes =
      (num_heavy > 0)
          ? enzo::target::align_up_bytes(static_cast<std::size_t>(num_patches) * sizeof(int))
          : 0;
  const std::size_t rhs_sc_bytes =
      (h_rhs_scales != nullptr)
          ? enzo::target::align_up_bytes(static_cast<std::size_t>(num_patches) *
                                         sizeof(MGRhsScaleDesc))
          : 0;
  const std::size_t pdest_bytes =
      (num_pot_dests > 0 && h_pot_dests != nullptr)
          ? enzo::target::align_up_bytes(static_cast<std::size_t>(num_pot_dests) *
                                         sizeof(PotDestDesc))
          : 0;
  const std::size_t pov_bytes =
      (num_pot_overlaps > 0 && h_pot_overlaps != nullptr)
          ? enzo::target::align_up_bytes(static_cast<std::size_t>(num_pot_overlaps) *
                                         sizeof(PotOverlapDesc))
          : 0;
  const std::size_t psht_bytes =
      !h_shell_tiles.empty()
          ? enzo::target::align_up_bytes(h_shell_tiles.size() * sizeof(PotShellTile))
          : 0;
  const std::size_t hrhs_tiles_bytes =
      !h_heavy_rhs_tiles.empty()
          ? enzo::target::align_up_bytes(h_heavy_rhs_tiles.size() * sizeof(MGWorkTile))
          : 0;
  std::size_t work_tiles_bytes = 0;
  for (Eint dep = 0; dep < max_heavy_fine_bottom; ++dep) {
    if (!h_relax_tiles[dep].empty()) {
      work_tiles_bytes +=
          enzo::target::align_up_bytes(h_relax_tiles[dep].size() * sizeof(MGWorkTile));
    }
    if (!h_cell_tiles[dep].empty()) {
      work_tiles_bytes +=
          enzo::target::align_up_bytes(h_cell_tiles[dep].size() * sizeof(MGWorkTile));
    }
    if (!h_restrict_tiles[dep].empty()) {
      work_tiles_bytes +=
          enzo::target::align_up_bytes(h_restrict_tiles[dep].size() * sizeof(MGWorkTile));
    }
  }
  const std::size_t meta_total_bytes = ctrl_bytes + desc_bytes + light_idx_bytes +
                                       heavy_idx_bytes + active_bytes + rhs_sc_bytes +
                                       pdest_bytes + pov_bytes + psht_bytes + hrhs_tiles_bytes +
                                       work_tiles_bytes;
  const std::size_t total_slab_bytes = pyramid_bytes + team_scr_bytes + nm_part_bytes + nm_bytes;

  auto *d_slab =
      static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(total_slab_bytes));
  Real *d_pyr = reinterpret_cast<Real *>(d_slab);
  Real *d_team_scr = (light_scr_bytes > 0) ? reinterpret_cast<Real *>(d_slab + pyramid_bytes)
                                           : nullptr;
  Real *d_heavy_team_scr =
      (heavy_scr_bytes > 0) ? reinterpret_cast<Real *>(d_slab + pyramid_bytes + light_scr_bytes)
                            : nullptr;
  Real *d_nm_part = (nm_part_bytes > 0)
                        ? reinterpret_cast<Real *>(d_slab + pyramid_bytes + team_scr_bytes)
                        : nullptr;
  Real *d_nm = reinterpret_cast<Real *>(d_slab + pyramid_bytes + team_scr_bytes + nm_part_bytes);

  enzo::device_pool::ScopedStagingBuffer meta_stage(meta_total_bytes);
  std::uint8_t *h_meta_base = meta_stage.host();
  std::uint8_t *d_meta_base = meta_stage.device();

  std::size_t off = 0;
  for (Eint p = 0; p < num_patches; ++p) {
    MGDevicePatchDesc &pd = h_descs[static_cast<std::size_t>(p)];
    for (Eint d = 0; d < pd.bottom; ++d) {
      const std::size_t s_cur =
          enzo::target::align_up_elements(static_cast<std::size_t>(pd.size[d]), sizeof(Real));
      const std::size_t s_nxt =
          enzo::target::align_up_elements(static_cast<std::size_t>(pd.size[d + 1]), sizeof(Real));
      pd.def[d] = d_pyr + off;
      off += s_cur;
      pd.rhs[d + 1] = d_pyr + off;
      off += s_nxt;
      pd.sol[d + 1] = d_pyr + off;
      off += s_nxt;
    }
    pd.def[pd.bottom] = nullptr;
  }

  /* Stage contiguous pinned host metadata buffer (with embedded device pointers) and upload in 1 H2D. */
  auto *d_ctrl = reinterpret_cast<MGPersistentCtrl *>(d_meta_base);
  auto *d_descs = reinterpret_cast<MGDevicePatchDesc *>(d_meta_base + ctrl_bytes);
  std::size_t moff = ctrl_bytes + desc_bytes;
  int *d_light_patches = nullptr;
  if (light_idx_bytes > 0) {
    std::memcpy(h_meta_base + moff, h_light_patches.data(),
                static_cast<std::size_t>(num_light) * sizeof(int));
    d_light_patches = reinterpret_cast<int *>(d_meta_base + moff);
    moff += light_idx_bytes;
  }
  int *d_heavy_patches = nullptr;
  if (heavy_idx_bytes > 0) {
    std::memcpy(h_meta_base + moff, h_heavy_patches.data(),
                static_cast<std::size_t>(num_heavy) * sizeof(int));
    d_heavy_patches = reinterpret_cast<int *>(d_meta_base + moff);
    moff += heavy_idx_bytes;
  }
  int *d_active = nullptr;
  if (active_bytes > 0) {
    auto *h_act_init = reinterpret_cast<int *>(h_meta_base + moff);
    for (Eint p = 0; p < num_patches; ++p) {
      h_act_init[p] = 1;
    }
    d_active = reinterpret_cast<int *>(d_meta_base + moff);
    moff += active_bytes;
  }
  MGRhsScaleDesc *d_rhs_scales = nullptr;
  if (rhs_sc_bytes > 0) {
    std::memcpy(h_meta_base + moff, h_rhs_scales,
                static_cast<std::size_t>(num_patches) * sizeof(MGRhsScaleDesc));
    d_rhs_scales = reinterpret_cast<MGRhsScaleDesc *>(d_meta_base + moff);
    moff += rhs_sc_bytes;
  }
  PotDestDesc *d_pot_dests = nullptr;
  if (pdest_bytes > 0) {
    std::memcpy(h_meta_base + moff, h_pot_dests,
                static_cast<std::size_t>(num_pot_dests) * sizeof(PotDestDesc));
    d_pot_dests = reinterpret_cast<PotDestDesc *>(d_meta_base + moff);
    moff += pdest_bytes;
  }
  PotOverlapDesc *d_pot_overlaps = nullptr;
  if (pov_bytes > 0) {
    std::memcpy(h_meta_base + moff, h_pot_overlaps,
                static_cast<std::size_t>(num_pot_overlaps) * sizeof(PotOverlapDesc));
    d_pot_overlaps = reinterpret_cast<PotOverlapDesc *>(d_meta_base + moff);
    moff += pov_bytes;
  }
  PotShellTile *d_shell_tiles = nullptr;
  if (psht_bytes > 0) {
    std::memcpy(h_meta_base + moff, h_shell_tiles.data(),
                h_shell_tiles.size() * sizeof(PotShellTile));
    d_shell_tiles = reinterpret_cast<PotShellTile *>(d_meta_base + moff);
    moff += psht_bytes;
  }
  MGWorkTile *d_heavy_rhs_tiles = nullptr;
  if (hrhs_tiles_bytes > 0) {
    std::memcpy(h_meta_base + moff, h_heavy_rhs_tiles.data(),
                h_heavy_rhs_tiles.size() * sizeof(MGWorkTile));
    d_heavy_rhs_tiles = reinterpret_cast<MGWorkTile *>(d_meta_base + moff);
    moff += hrhs_tiles_bytes;
  }
  MGWorkTile *d_relax_tiles[kMaxGpuMGDepth] = {};
  MGWorkTile *d_cell_tiles[kMaxGpuMGDepth] = {};
  MGWorkTile *d_restrict_tiles[kMaxGpuMGDepth] = {};
  for (Eint dep = 0; dep < max_heavy_fine_bottom; ++dep) {
    if (!h_relax_tiles[dep].empty()) {
      const std::size_t nb =
          enzo::target::align_up_bytes(h_relax_tiles[dep].size() * sizeof(MGWorkTile));
      std::memcpy(h_meta_base + moff, h_relax_tiles[dep].data(),
                  h_relax_tiles[dep].size() * sizeof(MGWorkTile));
      d_relax_tiles[dep] = reinterpret_cast<MGWorkTile *>(d_meta_base + moff);
      moff += nb;
    }
    if (!h_cell_tiles[dep].empty()) {
      const std::size_t nb =
          enzo::target::align_up_bytes(h_cell_tiles[dep].size() * sizeof(MGWorkTile));
      std::memcpy(h_meta_base + moff, h_cell_tiles[dep].data(),
                  h_cell_tiles[dep].size() * sizeof(MGWorkTile));
      d_cell_tiles[dep] = reinterpret_cast<MGWorkTile *>(d_meta_base + moff);
      moff += nb;
    }
    if (!h_restrict_tiles[dep].empty()) {
      const std::size_t nb =
          enzo::target::align_up_bytes(h_restrict_tiles[dep].size() * sizeof(MGWorkTile));
      std::memcpy(h_meta_base + moff, h_restrict_tiles[dep].data(),
                  h_restrict_tiles[dep].size() * sizeof(MGWorkTile));
      d_restrict_tiles[dep] = reinterpret_cast<MGWorkTile *>(d_meta_base + moff);
      moff += nb;
    }
  }

  h_ctrl.descs = d_descs;
  h_ctrl.team_scr = d_team_scr;
  h_ctrl.heavy_team_scr = d_heavy_team_scr;
  h_ctrl.nm_part = d_nm_part;
  h_ctrl.nm = d_nm;
  h_ctrl.light_patches = d_light_patches;
  h_ctrl.heavy_patches = d_heavy_patches;
  h_ctrl.rhs_scales = d_rhs_scales;
  h_ctrl.pot_dests = d_pot_dests;
  h_ctrl.pot_overlaps = d_pot_overlaps;
  std::memcpy(h_meta_base, &h_ctrl, sizeof(MGPersistentCtrl));
  std::memcpy(h_meta_base + ctrl_bytes, h_descs.data(),
              static_cast<std::size_t>(num_patches) * sizeof(MGDevicePatchDesc));

  meta_stage.upload(meta_total_bytes, 0, enzo::target::FieldGroupIndex::kCount);

  int light_dep_tok = 0;
  int heavy_dep_tok = 0;

  auto launch_copy_pot_shell = [&](int pot_it, bool sync_mode) {
    if (d_pot_dests == nullptr || d_pot_overlaps == nullptr || d_shell_tiles == nullptr ||
        h_shell_tiles.empty()) {
      return;
    }
    const int do_avg_i = (pot_it > 0) ? 1 : 0;
    const std::size_t total_shell = h_shell_tiles.size() * static_cast<std::size_t>(kShellTile);
    const int reset_heavy = (sync_mode && num_heavy > 0) ? num_heavy : 0;
    if (sync_mode) {
#pragma omp target teams distribute parallel for thread_limit(256) device(dev)          \
    is_device_ptr(d_pot_dests, d_pot_overlaps, d_shell_tiles, d_ctrl, d_active)         \
        firstprivate(do_avg_i, total_shell, reset_heavy)
      for (std::size_t w = 0; w < total_shell; ++w) {
        const std::size_t bid = w >> 8;
        const Eint tid = static_cast<Eint>(w & 255u);
        const PotShellTile tile = d_shell_tiles[bid];
        const PotDestDesc &dd = d_pot_dests[tile.dest_idx];
        const Eint sh = tile.start_sh + tid;
        if (sh < dd.n_shell) {
          apply_pot_boundary_shell_cell<false>(dd, d_pot_overlaps, sh, true, do_avg_i != 0);
        }
        if (reset_heavy > 0) {
          for (std::size_t hp = w; hp < static_cast<std::size_t>(reset_heavy); hp += total_shell) {
            const int p = d_ctrl->heavy_patches[hp];
            d_active[p] = (d_ctrl->descs[p].has_shell_overlap != 0) ? 1 : 0;
          }
        }
      }
    } else {
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_pot_dests, d_pot_overlaps, d_shell_tiles)                  \
        firstprivate(do_avg_i, total_shell) nowait depend(inout : light_dep_tok)
      for (std::size_t w = 0; w < total_shell; ++w) {
        const std::size_t bid = w >> 8;
        const Eint tid = static_cast<Eint>(w & 255u);
        const PotShellTile tile = d_shell_tiles[bid];
        const PotDestDesc &dd = d_pot_dests[tile.dest_idx];
        const Eint sh = tile.start_sh + tid;
        if (sh < dd.n_shell) {
          apply_pot_boundary_shell_cell<false>(dd, d_pot_overlaps, sh, true, do_avg_i != 0);
        }
      }
    }
  };

  auto launch_light_patches = [&](int outer_it) {
    if (num_light <= 0) {
      return;
    }
    const int total_threads = num_light * kLightTPB;
    const int pit_base = outer_it;
#pragma omp target teams distribute parallel for num_teams(num_light) num_threads(kLightTPB) \
    thread_limit(kLightTPB) dist_schedule(static, kLightTPB) device(dev) is_device_ptr(d_ctrl) \
    firstprivate(total_threads, pit_base) nowait depend(inout : light_dep_tok)
    for (int raw_id = 0; raw_id < total_threads; ++raw_id) {
      const int actual_nth = omp_get_num_threads();
      const int team_id = omp_get_team_num();
      const int tid = omp_get_thread_num();
      if (raw_id != team_id * kLightTPB + tid) {
        continue;
      }
      if (team_id >= d_ctrl->num_light) {
        continue;
      }
      const int p = d_ctrl->light_patches[team_id];

      /* 1) Optional fused RHS scaling once before the first Schwarz iteration. */
      if (pit_base == 0 && d_ctrl->rhs_scales != nullptr && d_ctrl->max_rhs_sz > 0) {
        const MGRhsScaleDesc &sl = d_ctrl->rhs_scales[p];
        const int sz = static_cast<int>(sl.sz);
#pragma clang loop unroll(disable)
        for (int cell = tid; cell < sz; cell += actual_nth) {
          sl.rhs[cell] = sl.gmf[cell] * sl.c;
        }
        mg_team_sync();
      }

      MGDevicePatchDesc &pd = d_ctrl->descs[p];
      if (pit_base > 0 && pd.has_shell_overlap == 0) {
        continue;
      }
      const int pbot = static_cast<int>(pd.bottom);
      const int max_it = d_ctrl->max_iter;
      Real *t_sq = d_ctrl->team_scr +
                   static_cast<std::size_t>(team_id) * static_cast<std::size_t>(2 * kLightTPB);
      Real *t_mn = t_sq + kLightTPB;

      bool converged = false;
#pragma clang loop unroll(disable)
      for (int step = 0; step < max_it + 200; ++step) {
        const bool is_vcycle = (step < max_it);
        if (is_vcycle) {
#pragma clang loop unroll(disable)
          for (int dep = 0; dep <= pbot; ++dep) {
            if (dep == pbot && pd.dims[dep][0] == 3 && pd.dims[dep][1] == 3 &&
                pd.dims[dep][2] == 3) {
              if (tid == 0) {
                Real *sol = pd.sol[dep];
                const Real *rhs = pd.rhs[dep];
                const Real coef3 = Real(1.0) / Real(6.0);
                sol[13] = coef3 * (sol[12] + sol[14] + sol[10] + sol[16] + sol[4] + sol[22] -
                                   pd.h3[dep] * rhs[13]);
              }
              mg_team_sync();
            } else {
              const int nh = 2 * ((dep == pbot) ? (3 * PRE_SMOOTH) : PRE_SMOOTH);
#pragma clang loop unroll(disable)
              for (int hp = 0; hp < nh; ++hp) {
                mg_relax_1d_slice<false>(pd, dep, hp & 1, 0u, 32768u, tid, actual_nth);
                mg_team_sync();
              }
            }
            if (dep < pbot) {
              mg_defect_1d_slice<false>(pd, dep, (pit_base == 0 && step == 0), 0u, 32768u, tid,
                                        actual_nth);
              mg_team_sync();
              mg_restrict_1d_slice<false>(pd, dep, 0u, 32768u, tid, actual_nth);
              mg_team_sync();
            }
          }
        }

        const int up_start = is_vcycle ? (pbot - 1) : 0;
#pragma clang loop unroll(disable)
        for (int dep = up_start; dep >= 0; --dep) {
          if (is_vcycle) {
            mg_prolong_1d_slice<false>(pd, dep, 0u, 32768u, tid, actual_nth);
            mg_team_sync();
          }
          const int n_up_half = is_vcycle ? (2 * POST_SMOOTH) : 2;
#pragma clang loop unroll(disable)
          for (int hp = 0; hp < n_up_half; ++hp) {
            mg_relax_1d_slice<false>(pd, dep, hp & 1, 0u, 32768u, tid, actual_nth);
            mg_team_sync();
          }
        }

        Real loc_sq = Real(0.0);
        Real loc_mn = Real(0.0);
        mg_norm_1d_slice<false>(pd, 0u, 32768u, tid, actual_nth, loc_sq, loc_mn);
        t_sq[tid] = loc_sq;
        t_mn[tid] = loc_mn;
        mg_team_sync();
        if (tid < 32) {
          Real s_sq = Real(0.0);
          Real s_mn = Real(0.0);
#pragma clang loop unroll(disable)
          for (int k = tid; k < actual_nth; k += 32) {
            s_sq += t_sq[k];
            s_mn += t_mn[k];
          }
          t_sq[tid] = s_sq;
          t_mn[tid] = s_mn;
        }
        mg_team_sync();
        if (tid == 0) {
          const int nlanes = (actual_nth < 32) ? actual_nth : 32;
          Real s_sq = Real(0.0);
          Real s_mn = Real(0.0);
#pragma clang loop unroll(disable)
          for (int k = 0; k < nlanes; ++k) {
            s_sq += t_sq[k];
            s_mn += t_mn[k];
          }
          d_ctrl->nm[2 * p] = s_sq;
          d_ctrl->nm[2 * p + 1] = s_mn;
          const Real inv_sz = pd.inv_size0;
          const Real p_norm = enzo::sqrt(s_sq) * inv_sz;
          const Real p_mean = s_mn * inv_sz;
          const Real rhs_tol = (p_mean > Real(0.0)) ? (pd.tol * p_mean) : pd.tol;
          t_sq[0] = (p_norm <= rhs_tol) ? Real(0.0) : Real(1.0);
        }
        mg_team_sync();
        if (t_sq[0] == Real(0.0)) {
          converged = true;
          break;
        }
      }
      if (!converged && tid == 0) {
#pragma omp atomic write
        d_ctrl->unconverged = 1;
      }
    }
  };

  auto launch_heavy_rhs_scale = [&]() {
    if (d_rhs_scales == nullptr || d_heavy_rhs_tiles == nullptr || h_heavy_rhs_tiles.empty()) {
      return;
    }
    const std::size_t total_work =
        h_heavy_rhs_tiles.size() * static_cast<std::size_t>(kWorkTile);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_rhs_scales, d_heavy_rhs_tiles) firstprivate(total_work)    \
        nowait depend(inout : heavy_dep_tok)
    for (std::size_t w = 0; w < total_work; ++w) {
      const MGWorkTile tile = d_heavy_rhs_tiles[w >> 8];
      const int cell = tile.start_idx + static_cast<int>(w & 255u);
      const MGRhsScaleDesc sl = d_rhs_scales[tile.patch_idx];
      if (cell < static_cast<int>(sl.sz)) {
        sl.rhs[cell] = sl.gmf[cell] * sl.c;
      }
    }
  };

  auto launch_heavy_fine_relax = [&](Eint dep) {
    MGWorkTile *d_tiles = d_relax_tiles[dep];
    if (d_tiles == nullptr || h_relax_tiles[dep].empty()) {
      return;
    }
    const Real coef3 = Real(1.0) / Real(6.0);
    const std::size_t total_work =
        h_relax_tiles[dep].size() * static_cast<std::size_t>(kWorkTile);
    for (int ipass = 0; ipass < 2; ++ipass) {
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_descs, d_active, d_tiles)                                  \
    firstprivate(dep, ipass, coef3, total_work) nowait depend(inout : heavy_dep_tok)
      for (std::size_t w = 0; w < total_work; ++w) {
        const MGWorkTile tile = d_tiles[w >> 8];
        if (d_active[tile.patch_idx] == 0) {
          continue;
        }
        const MGDevicePatchDesc &pd = d_descs[tile.patch_idx];
        const int c = tile.start_idx + static_cast<int>(w & 255u);
        if (c >= pd.nhalf[dep]) {
          continue;
        }
        const int d1 = static_cast<int>(pd.dims[dep][0]);
        const int d2 = static_cast<int>(pd.dims[dep][1]);
        const int nx = d1 - 2;
        const int ny = d2 - 2;
        const int hx = (nx + 1) >> 1;
        const int hxy = hx * ny;
        const int kk = mg_fdiv_q(c, pd.fd_hxy[dep]);
        const int rem = c - kk * hxy;
        const int jj = mg_fdiv_q(rem, pd.fd_hx[dep]);
        const int ih = rem - jj * hx;
        const int k = kk + 1;
        const int j = jj + 1;
        const int i = 1 + (((1 + j + k) ^ ipass) & 1) + 2 * ih;
        if (i < d1 - 1) {
          const int plane = d1 * d2;
          mg_rbgs_cell_3d<false>(pd.sol[dep], pd.rhs[dep], k * plane + j * d1 + i, d1, plane,
                                 pd.h3[dep], coef3);
        }
      }
    }
  };

  auto launch_heavy_fine_defect = [&](Eint dep) {
    MGWorkTile *d_tiles = d_cell_tiles[dep];
    if (d_tiles == nullptr || h_cell_tiles[dep].empty()) {
      return;
    }
    const std::size_t total_work =
        h_cell_tiles[dep].size() * static_cast<std::size_t>(kWorkTile);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_descs, d_active, d_tiles) firstprivate(dep, total_work)    \
        nowait depend(inout : heavy_dep_tok)
    for (std::size_t w = 0; w < total_work; ++w) {
      const MGWorkTile tile = d_tiles[w >> 8];
      if (d_active[tile.patch_idx] == 0) {
        continue;
      }
      const MGDevicePatchDesc &pd = d_descs[tile.patch_idx];
      const int idx = tile.start_idx + static_cast<int>(w & 255u);
      if (idx >= static_cast<int>(pd.size[dep])) {
        continue;
      }
      const int d1 = static_cast<int>(pd.dims[dep][0]);
      const int d2 = static_cast<int>(pd.dims[dep][1]);
      const int d3 = static_cast<int>(pd.dims[dep][2]);
      const int plane = d1 * d2;
      const int k = mg_fdiv_q(idx, pd.fd_pl[dep]);
      const int rem = idx - k * plane;
      const int j = mg_fdiv_q(rem, pd.fd_d1[dep]);
      const int i = rem - j * d1;
      pd.def[dep][idx] = (i > 0 && i < d1 - 1 && j > 0 && j < d2 - 1 && k > 0 && k < d3 - 1)
                             ? mg_defect_cell_3d<false>(pd.sol[dep], pd.rhs[dep], idx, d1, plane,
                                                        pd.h3_neg[dep])
                             : Real(0.0);
    }
  };

  auto launch_heavy_fine_restrict_and_zero = [&](Eint dep) {
    MGWorkTile *d_tiles = d_restrict_tiles[dep];
    if (d_tiles == nullptr || h_restrict_tiles[dep].empty()) {
      return;
    }
    const std::size_t total_work =
        h_restrict_tiles[dep].size() * static_cast<std::size_t>(kWorkTile);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_descs, d_active, d_tiles) firstprivate(dep, total_work)    \
        nowait depend(inout : heavy_dep_tok)
    for (std::size_t w = 0; w < total_work; ++w) {
      const MGWorkTile tile = d_tiles[w >> 8];
      if (d_active[tile.patch_idx] == 0) {
        continue;
      }
      const MGDevicePatchDesc &pd = d_descs[tile.patch_idx];
      const int c = tile.start_idx + static_cast<int>(w & 255u);
      if (c >= static_cast<int>(pd.size[dep + 1])) {
        continue;
      }
      const int dd1 = static_cast<int>(pd.dims[dep + 1][0]);
      const int dd2 = static_cast<int>(pd.dims[dep + 1][1]);
      const int dd3 = static_cast<int>(pd.dims[dep + 1][2]);
      const int dplane = dd1 * dd2;
      const int k = mg_fdiv_q(c, pd.fd_pl[dep + 1]);
      const int rem = c - k * dplane;
      const int j = mg_fdiv_q(rem, pd.fd_d1[dep + 1]);
      const int i = rem - j * dd1;
      pd.rhs[dep + 1][c] = mg_restrict_point_3d<false>(
          pd.def[dep], static_cast<int>(pd.dims[dep][0]), static_cast<int>(pd.dims[dep][1]),
          static_cast<int>(pd.dims[dep][2]), dd1, dd2, dd3, pd.fact_r[dep], i, j, k);
      pd.sol[dep + 1][c] = Real(0.0);
    }
  };

  auto launch_heavy_fine_prolong_add = [&](Eint dep) {
    MGWorkTile *d_tiles = d_cell_tiles[dep];
    if (d_tiles == nullptr || h_cell_tiles[dep].empty()) {
      return;
    }
    const std::size_t total_work =
        h_cell_tiles[dep].size() * static_cast<std::size_t>(kWorkTile);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_descs, d_active, d_tiles) firstprivate(dep, total_work)    \
        nowait depend(inout : heavy_dep_tok)
    for (std::size_t w = 0; w < total_work; ++w) {
      const MGWorkTile tile = d_tiles[w >> 8];
      if (d_active[tile.patch_idx] == 0) {
        continue;
      }
      const MGDevicePatchDesc &pd = d_descs[tile.patch_idx];
      const int c = tile.start_idx + static_cast<int>(w & 255u);
      if (c >= static_cast<int>(pd.size[dep])) {
        continue;
      }
      const int dd1 = static_cast<int>(pd.dims[dep][0]);
      const int dd2 = static_cast<int>(pd.dims[dep][1]);
      const int dplane = dd1 * dd2;
      const int k = mg_fdiv_q(c, pd.fd_pl[dep]);
      const int rem = c - k * dplane;
      const int j = mg_fdiv_q(rem, pd.fd_d1[dep]);
      const int i = rem - j * dd1;
      pd.sol[dep][c] += mg_prolong_point_3d<false>(
          pd.sol[dep + 1], static_cast<int>(pd.dims[dep + 1][0]),
          static_cast<int>(pd.dims[dep + 1][1]), static_cast<int>(pd.dims[dep + 1][2]),
          pd.fact_p[dep], i, j, k);
    }
  };

  auto launch_heavy_coarse_sub_vcycle = [&]() {
    const int total_threads = num_heavy * kLightTPB;
#pragma omp target teams distribute parallel for num_teams(num_heavy) num_threads(kLightTPB) \
    thread_limit(kLightTPB) dist_schedule(static, kLightTPB) device(dev)                     \
    is_device_ptr(d_descs, d_active, d_heavy_patches) firstprivate(total_threads, num_heavy) \
        nowait depend(inout : heavy_dep_tok)
    for (int raw_id = 0; raw_id < total_threads; ++raw_id) {
      const int actual_nth = omp_get_num_threads();
      const int team_id = omp_get_team_num();
      const int tid = omp_get_thread_num();
      if (raw_id != team_id * kLightTPB + tid || team_id >= num_heavy) {
        continue;
      }
      const int p = d_heavy_patches[team_id];
      if (d_active[p] == 0) {
        continue;
      }
      const MGDevicePatchDesc &pd = d_descs[p];
      const int fb = static_cast<int>(pd.fine_bottom);
      const int bot = static_cast<int>(pd.bottom);

#pragma clang loop unroll(disable)
      for (int dep = fb; dep <= bot; ++dep) {
        if (dep == bot && pd.dims[dep][0] == 3 && pd.dims[dep][1] == 3 &&
            pd.dims[dep][2] == 3) {
          if (tid == 0) {
            Real *sol = pd.sol[dep];
            const Real *rhs = pd.rhs[dep];
            const Real coef3 = Real(1.0) / Real(6.0);
            sol[13] = coef3 * (sol[12] + sol[14] + sol[10] + sol[16] + sol[4] + sol[22] -
                               pd.h3[dep] * rhs[13]);
          }
          mg_team_sync();
        } else {
          const int nh = 2 * ((dep == bot) ? (3 * PRE_SMOOTH) : PRE_SMOOTH);
#pragma clang loop unroll(disable)
          for (int hp = 0; hp < nh; ++hp) {
            mg_relax_1d_slice<false>(pd, dep, hp & 1, 0u, 32768u, tid, actual_nth);
            mg_team_sync();
          }
        }
        if (dep < bot) {
          mg_defect_1d_slice<false>(pd, dep, true, 0u, 32768u, tid, actual_nth);
          mg_team_sync();
          mg_restrict_1d_slice<false>(pd, dep, 0u, 32768u, tid, actual_nth);
          mg_team_sync();
        }
      }

#pragma clang loop unroll(disable)
      for (int dep = bot - 1; dep >= fb; --dep) {
        mg_prolong_1d_slice<false>(pd, dep, 0u, 32768u, tid, actual_nth);
        mg_team_sync();
#pragma clang loop unroll(disable)
        for (int hp = 0; hp < 2 * POST_SMOOTH; ++hp) {
          mg_relax_1d_slice<false>(pd, dep, hp & 1, 0u, 32768u, tid, actual_nth);
          mg_team_sync();
        }
      }
    }
  };

  auto eval_heavy_norm_and_active = [&]() -> bool {
    const int nteams = num_heavy * norm_tpp;
    const int total_threads = nteams * kTPB;
#pragma omp target teams distribute parallel for num_teams(nteams) thread_limit(kTPB) \
    dist_schedule(static, kTPB) device(dev) is_device_ptr(d_ctrl, d_active)           \
    firstprivate(total_threads, nteams, norm_tpp) nowait depend(inout : heavy_dep_tok)
    for (int raw_id = 0; raw_id < total_threads; ++raw_id) {
      const int actual_nth = omp_get_num_threads();
      const int team_id = omp_get_team_num();
      const int tid = omp_get_thread_num();
      if (raw_id != team_id * kTPB + tid || team_id >= nteams) {
        continue;
      }
      const int hp = team_id / norm_tpp;
      const int t = team_id - hp * norm_tpp;
      const int p = d_ctrl->heavy_patches[hp];
      if (d_active[p] == 0) {
        continue;
      }
      const MGDevicePatchDesc &pd = d_ctrl->descs[p];
      const std::uint32_t flo = d_ctrl->team_frac[t];
      const std::uint32_t fhi = d_ctrl->team_frac[t + 1];
      Real loc_sq = Real(0.0);
      Real loc_mn = Real(0.0);
      mg_norm_1d_slice<false>(pd, flo, fhi, tid, actual_nth, loc_sq, loc_mn);
      Real *t_sq = d_ctrl->heavy_team_scr +
                   static_cast<std::size_t>(team_id) * static_cast<std::size_t>(2 * kTPB);
      Real *t_mn = t_sq + kTPB;
      t_sq[tid] = loc_sq;
      t_mn[tid] = loc_mn;
      mg_team_sync();
      if (tid < 32) {
        Real s_sq = Real(0.0);
        Real s_mn = Real(0.0);
#pragma clang loop unroll(disable)
        for (int k = tid; k < actual_nth; k += 32) {
          s_sq += t_sq[k];
          s_mn += t_mn[k];
        }
        t_sq[tid] = s_sq;
        t_mn[tid] = s_mn;
      }
      mg_team_sync();
      if (tid == 0) {
        const int nlanes = (actual_nth < 32) ? actual_nth : 32;
        Real s_sq = Real(0.0);
        Real s_mn = Real(0.0);
#pragma clang loop unroll(disable)
        for (int k = 0; k < nlanes; ++k) {
          s_sq += t_sq[k];
          s_mn += t_mn[k];
        }
        Real *nm_part = d_ctrl->nm_part;
        nm_part[(2 * hp) * norm_tpp + t] = s_sq;
        nm_part[(2 * hp + 1) * norm_tpp + t] = s_mn;
      }
    }

    /* Finalize norms & update d_active / d_ctrl->any_active on GPU (4-byte pinned D2H only). */
#pragma omp target teams distribute parallel for num_teams(1) thread_limit(256) \
    dist_schedule(static, 256) device(dev) is_device_ptr(d_ctrl, d_active)      \
    firstprivate(num_heavy, norm_tpp) nowait depend(inout : heavy_dep_tok)
    for (int raw_id = 0; raw_id < 256; ++raw_id) {
      const int actual_nth = omp_get_num_threads();
      const int tid = omp_get_thread_num();
      if (raw_id != tid) {
        continue;
      }
      if (tid == 0) {
        d_ctrl->any_active = 0;
      }
      mg_team_sync();
      for (int hp = tid; hp < num_heavy; hp += actual_nth) {
        const int p = d_ctrl->heavy_patches[hp];
        if (d_active[p] == 0) {
          continue;
        }
        const MGDevicePatchDesc &pd = d_ctrl->descs[p];
        const Real *sq_base = d_ctrl->nm_part + (2 * hp) * norm_tpp;
        const Real *mn_base = d_ctrl->nm_part + (2 * hp + 1) * norm_tpp;
        Real s_sq = Real(0.0);
        Real s_mn = Real(0.0);
        for (int t = 0; t < norm_tpp; ++t) {
          s_sq += sq_base[t];
          s_mn += mn_base[t];
        }
        d_ctrl->nm[2 * p] = s_sq;
        d_ctrl->nm[2 * p + 1] = s_mn;
        const Real inv_sz = pd.inv_size0;
        const Real p_norm = enzo::sqrt(s_sq) * inv_sz;
        const Real p_mean = s_mn * inv_sz;
        const Real rhs_tol = (p_mean > Real(0.0)) ? (pd.tol * p_mean) : pd.tol;
        if (p_norm <= rhs_tol) {
          d_active[p] = 0;
        } else {
          d_active[p] = 1;
#pragma omp atomic write
          d_ctrl->any_active = 1;
        }
      }
    }

#pragma omp taskwait depend(in : heavy_dep_tok)
    int h_any_active = 0;
    if (enzo::target::unified_memory_compiled()) {
      h_any_active = d_ctrl->any_active;
    } else {
      const std::size_t any_off = offsetof(MGPersistentCtrl, any_active);
      meta_stage.download_slice(any_off, sizeof(int), 0, enzo::target::FieldGroupIndex::kCount);
      std::memcpy(&h_any_active, h_meta_base + any_off, sizeof(int));
    }
    return (h_any_active != 0);
  };

  static_assert(NUM_CYCLES == 1, "Persistent GPU multigrid assumes NUM_CYCLES == 1");
  int h_unconverged = 0;
  std::vector<Real> h_nm;

  const bool has_pot_shell =
      (d_pot_dests != nullptr && d_pot_overlaps != nullptr && d_shell_tiles != nullptr &&
       !h_shell_tiles.empty());
  const int outer_launches = has_pot_shell ? static_cast<int>(num_pot_iters) : 1;
  bool any_heavy_has_shell = false;
  for (int hp = 0; hp < num_heavy; ++hp) {
    if (h_descs[static_cast<std::size_t>(h_heavy_patches[static_cast<std::size_t>(hp)])]
            .has_shell_overlap != 0) {
      any_heavy_has_shell = true;
      break;
    }
  }

  if (num_heavy > 0) {
    launch_heavy_rhs_scale();
  }

  for (int outer_it = 0; outer_it < outer_launches; ++outer_it) {
    /* 1) Light patches: 1 team (512 threads) per patch, runs CONCURRENTLY with heavy patches! */
    if (num_light > 0) {
      launch_light_patches(outer_it);
    }

    /* 2) Heavy patches: compact tiled all-SM fine + 512-thread coarse sub-V-cycle. */
    if (num_heavy > 0 && (outer_it == 0 || any_heavy_has_shell)) {
      bool any_act = true;
      for (int iter = 0; iter < static_cast<int>(max_iter) && any_act; ++iter) {
        for (Eint dep = 0; dep < max_heavy_fine_bottom; ++dep) {
          for (Eint sm = 0; sm < PRE_SMOOTH; ++sm)
            launch_heavy_fine_relax(dep);
          launch_heavy_fine_defect(dep);
          launch_heavy_fine_restrict_and_zero(dep);
        }
        launch_heavy_coarse_sub_vcycle();
        for (Eint dep = max_heavy_fine_bottom - 1; dep >= 0; --dep) {
          launch_heavy_fine_prolong_add(dep);
          for (Eint sm = 0; sm < POST_SMOOTH; ++sm)
            launch_heavy_fine_relax(dep);
        }
        any_act = eval_heavy_norm_and_active();
      }
      for (int repeat = 0; repeat < 200 && any_act; ++repeat) {
        launch_heavy_fine_relax(0);
        any_act = eval_heavy_norm_and_active();
      }
      if (any_act) {
        h_unconverged = 1;
      }
    }

    /* 3) Sibling/self potential boundary exchange between Schwarz iterations. */
    if (has_pot_shell) {
      if (num_heavy > 0) {
        /* Join both Light and Heavy streams before updating shared boundary shells. */
#pragma omp taskwait
        launch_copy_pot_shell(outer_it, true);
      } else {
        /* Light-only: keep entire Schwarz loop pipelined on light_dep_tok! */
        launch_copy_pot_shell(outer_it, false);
      }
    }
  }

#pragma omp taskwait

  if (num_light > 0) {
    int light_unconv = 0;
    if (enzo::target::unified_memory_compiled()) {
      light_unconv = d_ctrl->unconverged;
    } else {
      const std::size_t unconv_off = offsetof(MGPersistentCtrl, unconverged);
      meta_stage.download_slice(unconv_off, sizeof(int), 0, enzo::target::FieldGroupIndex::kCount);
      std::memcpy(&light_unconv, h_meta_base + unconv_off, sizeof(int));
    }
    if (light_unconv != 0) {
      h_unconverged = 1;
    }
  }

  if (out_norms != nullptr || out_means != nullptr) {
    h_nm.resize(static_cast<std::size_t>(2 * num_patches));
    if (enzo::target::unified_memory_compiled()) {
      std::memcpy(h_nm.data(), d_nm, static_cast<std::size_t>(2 * num_patches) * sizeof(Real));
    } else {
      enzo::device_pool::memcpy_d2h(h_nm.data(), d_nm,
                                    static_cast<std::size_t>(2 * num_patches) * sizeof(Real), 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }
  }

  enzo::device_pool::free_device_slab(d_slab, total_slab_bytes);

  if (out_norms != nullptr || out_means != nullptr) {
    for (Eint p = 0; p < num_patches; ++p) {
      const Real inv_sz =
          Real(1.0) / static_cast<Real>(h_descs[static_cast<std::size_t>(p)].size[0]);
      if (out_norms != nullptr)
        out_norms[p] = enzo::sqrt(h_nm[2 * p]) * inv_sz;
      if (out_means != nullptr)
        out_means[p] = h_nm[2 * p + 1] * inv_sz;
    }
  }

  if (h_unconverged != 0) {
    ENZO_VFAIL(
        "MultigridSolverPersistentDevice: failed to converge after {} V-cycles + 200 repeats\n",
        max_iter)
  }
  return SUCCESS;
#else
  return FAIL;
#endif
}

}  // namespace enzo::grav

Eint MultigridSolverBatchDevice(Eint num_patches, Real *const d_RHS_in[], Real *const d_Sol_in[],
                                const Eint TopDims_in[][MAX_DIMENSION], const Real tol_in[],
                                Eint max_iter, Real *out_norms = nullptr,
                                Real *out_means = nullptr);

Eint MultigridSolverBatchDevice(Eint num_patches, [[maybe_unused]] Real *const d_RHS_in[],
                                [[maybe_unused]] Real *const d_Sol_in[],
                                [[maybe_unused]] const Eint TopDims_in[][MAX_DIMENSION],
                                [[maybe_unused]] const Real tol_in[],
                                [[maybe_unused]] Eint max_iter, [[maybe_unused]] Real *out_norms,
                                [[maybe_unused]] Real *out_means) {
  if (num_patches <= 0) {
    return SUCCESS;
  }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  if (enzo::grav::QueryPersistentMultigridTeams() > 0) {
    const Eint pret = enzo::grav::MultigridSolverPersistentDevice(
        num_patches, d_RHS_in, d_Sol_in, TopDims_in, tol_in, max_iter, 1, nullptr, nullptr, 0,
        nullptr, 0, 0, out_norms, out_means);
    if (pret == SUCCESS) {
      return SUCCESS;
    }
  }
  const int dev = enzo::target::target_device();
  std::vector<MGDevicePatchDesc> h_descs(static_cast<std::size_t>(num_patches));
  std::size_t total_ws_elems = 0;
  Eint max_fine_bottom = 0;

  for (Eint p = 0; p < num_patches; ++p) {
    MGDevicePatchDesc &pd = h_descs[static_cast<std::size_t>(p)];
    pd.active = 1;
    pd.tol = tol_in[p];
    pd.dims[0][0] = TopDims_in[p][0];
    pd.dims[0][1] = TopDims_in[p][1];
    pd.dims[0][2] = TopDims_in[p][2];
    pd.size[0] = pd.dims[0][0] * pd.dims[0][1] * pd.dims[0][2];
    pd.sol[0] = d_Sol_in[p];
    pd.rhs[0] = d_RHS_in[p];

    Eint dep = 0;
    for (dep = 0; dep < kMaxGpuMGDepth - 1; ++dep) {
      Eint min_d = pd.dims[dep][0];
      Eint sz = 1;
      for (Eint d = 0; d < 3; ++d) {
        pd.dims[dep + 1][d] = (pd.dims[dep][d] + 1) / 2;
        if (pd.dims[dep + 1][d] < min_d)
          min_d = pd.dims[dep + 1][d];
        sz *= pd.dims[dep + 1][d];
      }
      pd.size[dep + 1] = sz;
      if (min_d < 3)
        break;
    }
    pd.bottom = dep;

    for (Eint d = 0; d <= pd.bottom; ++d) {
      const Real denom = static_cast<Real>(pd.dims[d][0] - 1) *
                         static_cast<Real>(pd.dims[d][1] - 1) *
                         static_cast<Real>(pd.dims[d][2] - 1);
      pd.h3[d] = (denom > Real(0.0)) ? (Real(1.0) / denom) : Real(0.0);
      pd.h3_neg[d] = -denom;
    }

    /* Fallback path (HOST_FALLBACK / unknown runtime): fine levels >= 25 run in multi-launch
       pure-SPMD; smaller coarse levels run inside launch_coarse_sub_vcycle. */
    /* Only run all-SM fine kernels at depths with > 32,768 cells; coarser depths run
       inside ONE fused 512-thread coarse_sub_vcycle launch instead of 13 fine launches. */
    Eint fb = 0;
    while (fb < pd.bottom) {
      if (pd.size[fb] <= 32768)
        break;
      fb++;
    }
    pd.fine_bottom = fb;
    if (fb > max_fine_bottom)
      max_fine_bottom = fb;

    for (Eint d = 0; d < pd.bottom; ++d) {
      for (Eint a = 0; a < 3; ++a) {
        pd.fact_r[d][a] =
            static_cast<Real>(pd.dims[d][a] - 1) / static_cast<Real>(pd.dims[d + 1][a] - 1);
        pd.fact_p[d][a] =
            static_cast<Real>(pd.dims[d + 1][a] - 1) / static_cast<Real>(pd.dims[d][a] - 1);
      }
      total_ws_elems +=
          enzo::target::align_up_elements(static_cast<std::size_t>(pd.size[d]), sizeof(Real));
      total_ws_elems += 2 * enzo::target::align_up_elements(
                                static_cast<std::size_t>(pd.size[d + 1]), sizeof(Real));
    }
  }

  constexpr Eint kNormThreadsPerPatch = 256;
  const std::size_t nm_part_elems =
      (num_patches > 1)
          ? enzo::target::align_up_elements(
                static_cast<std::size_t>(2 * num_patches * kNormThreadsPerPatch), sizeof(Real))
          : 0;
  const std::size_t nm_elems =
      (!enzo::target::unified_memory_compiled() && num_patches > 1)
          ? enzo::target::align_up_elements(static_cast<std::size_t>(2 * num_patches), sizeof(Real))
          : 0;
  const std::size_t ws_bytes = (total_ws_elems + nm_part_elems + nm_elems) * sizeof(Real);
  Real *d_ws = (ws_bytes > 0) ? static_cast<Real *>(enzo::device_pool::alloc_device_slab(ws_bytes))
                              : nullptr;

  std::size_t off = 0;
  for (Eint p = 0; p < num_patches; ++p) {
    MGDevicePatchDesc &pd = h_descs[static_cast<std::size_t>(p)];
    for (Eint d = 0; d < pd.bottom; ++d) {
      const std::size_t s_cur =
          enzo::target::align_up_elements(static_cast<std::size_t>(pd.size[d]), sizeof(Real));
      const std::size_t s_nxt =
          enzo::target::align_up_elements(static_cast<std::size_t>(pd.size[d + 1]), sizeof(Real));
      pd.def[d] = d_ws + off;
      off += s_cur;
      pd.rhs[d + 1] = d_ws + off;
      off += s_nxt;
      pd.sol[d + 1] = d_ws + off;
      off += s_nxt;
    }
    pd.def[pd.bottom] = nullptr;
  }

  const std::size_t nm_bytes = static_cast<std::size_t>(2 * num_patches) * sizeof(Real);
  std::vector<Real> h_nm(static_cast<std::size_t>(2 * num_patches), Real(0.0));
  Real *d_nm_part = (nm_part_elems > 0) ? (d_ws + off) : nullptr;
  off += nm_part_elems;
  Real *d_nm = enzo::target::unified_memory_compiled() ? h_nm.data()
                                                       : ((nm_elems > 0) ? (d_ws + off) : nullptr);

  const std::size_t desc_bytes = static_cast<std::size_t>(num_patches) * sizeof(MGDevicePatchDesc);
  MGDevicePatchDesc *d_descs = nullptr;
  if (enzo::target::unified_memory_compiled()) {
    d_descs = h_descs.data();
  } else {
    d_descs = static_cast<MGDevicePatchDesc *>(enzo::device_pool::alloc_device_slab(desc_bytes));
    enzo::device_pool::memcpy_h2d(d_descs, h_descs.data(), desc_bytes, 0,
                                  enzo::target::FieldGroupIndex::kCount);
  }

  /* Per-depth max interior / full cell count across patches for uniform 2D launch. */
  Eint max_cells_at_depth[kMaxGpuMGDepth] = {};
  Eint max_int_at_depth[kMaxGpuMGDepth] = {};
  for (Eint d = 0; d < kMaxGpuMGDepth; ++d) {
    Eint mc = 0, mi = 0;
    for (Eint p = 0; p < num_patches; ++p) {
      const MGDevicePatchDesc &pd = h_descs[static_cast<std::size_t>(p)];
      if (d <= pd.bottom) {
        if (pd.size[d] > mc)
          mc = pd.size[d];
        const Eint nx = enzo::max(pd.dims[d][0] - 2, Eint(0));
        const Eint ny = enzo::max(pd.dims[d][1] - 2, Eint(0));
        const Eint nz = enzo::max(pd.dims[d][2] - 2, Eint(0));
        const Eint ic = ((nx + 1) / 2) * ny * nz;
        if (ic > mi)
          mi = ic;
      }
    }
    max_cells_at_depth[d] = mc;
    max_int_at_depth[d] = mi;
  }

  auto launch_fine_relax = [&](Eint dep) {
    const Eint half_mi = max_int_at_depth[dep];
    if (half_mi <= 0)
      return;
    const Real coef3 = Real(1.0) / Real(6.0);
    for (Eint ipass = 0; ipass < 2; ++ipass) {
      const Eint total_work = num_patches * half_mi;
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_descs) firstprivate(num_patches, half_mi, dep, ipass, coef3, total_work)
      for (Eint w = 0; w < total_work; ++w) {
        const Eint p = w / half_mi;
        const MGDevicePatchDesc &pd = d_descs[p];
        if (!pd.active || dep >= pd.fine_bottom)
          continue;
        const Eint d1 = pd.dims[dep][0];
        const Eint d2 = pd.dims[dep][1];
        const Eint d3 = pd.dims[dep][2];
        const Eint nx = d1 - 2;
        const Eint ny = d2 - 2;
        const Eint nz = d3 - 2;
        const Eint hx = (nx + 1) / 2;
        const Eint nhalf = hx * ny * nz;
        const Eint c = w - p * half_mi;
        if (c >= nhalf)
          continue;
        const Eint row = c / hx;
        const Eint ih = c - row * hx;
        const Eint kk = row / ny;
        const Eint jj = row - kk * ny;
        const Eint k = kk + 1;
        const Eint j = jj + 1;
        const Eint i = 1 + (((1 + j + k) ^ ipass) & 1) + 2 * ih;
        if (i < d1 - 1) {
          const Eint plane = d1 * d2;
          mg_rbgs_cell_3d(pd.sol[dep], pd.rhs[dep], static_cast<int>(k * plane + j * d1 + i),
                          static_cast<int>(d1), static_cast<int>(plane), pd.h3[dep], coef3);
        }
      }
    }
  };

  auto launch_fine_defect = [&](Eint dep) {
    const Eint mc = max_cells_at_depth[dep];
    if (mc <= 0)
      return;
    const Eint total_work = num_patches * mc;
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_descs) firstprivate(num_patches, mc, dep, total_work)
    for (Eint w = 0; w < total_work; ++w) {
      const Eint p = w / mc;
      const MGDevicePatchDesc &pd = d_descs[p];
      if (!pd.active || dep >= pd.fine_bottom)
        continue;
      const Eint idx = w - p * mc;
      if (idx >= pd.size[dep])
        continue;
      const Eint d1 = pd.dims[dep][0];
      const Eint d2 = pd.dims[dep][1];
      const Eint d3 = pd.dims[dep][2];
      const Eint plane = d1 * d2;
      const Eint k = idx / plane;
      const Eint rem = idx - k * plane;
      const Eint j = rem / d1;
      const Eint i = rem - j * d1;
      if (i > 0 && i < d1 - 1 && j > 0 && j < d2 - 1 && k > 0 && k < d3 - 1) {
        pd.def[dep][idx] =
            mg_defect_cell_3d(pd.sol[dep], pd.rhs[dep], static_cast<int>(idx), static_cast<int>(d1),
                              static_cast<int>(plane), pd.h3_neg[dep]);
      } else {
        pd.def[dep][idx] = Real(0.0);
      }
    }
  };

  auto launch_fine_restrict_and_zero = [&](Eint dep) {
    const Eint mc = max_cells_at_depth[dep + 1];
    if (mc <= 0)
      return;
    const Eint total_work = num_patches * mc;
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_descs) firstprivate(num_patches, mc, dep, total_work)
    for (Eint w = 0; w < total_work; ++w) {
      const Eint p = w / mc;
      const MGDevicePatchDesc &pd = d_descs[p];
      if (!pd.active || dep >= pd.fine_bottom || dep >= pd.bottom)
        continue;
      const Eint c = w - p * mc;
      if (c >= pd.size[dep + 1])
        continue;
      const Eint dd1 = pd.dims[dep + 1][0];
      const Eint dd2 = pd.dims[dep + 1][1];
      const Eint dd3 = pd.dims[dep + 1][2];
      const Eint dplane = dd1 * dd2;
      const Eint k = c / dplane;
      const Eint rem = c - k * dplane;
      const Eint j = rem / dd1;
      const Eint i = rem - j * dd1;
      pd.rhs[dep + 1][c] = mg_restrict_point_3d(
          pd.def[dep], static_cast<int>(pd.dims[dep][0]), static_cast<int>(pd.dims[dep][1]),
          static_cast<int>(pd.dims[dep][2]), static_cast<int>(dd1), static_cast<int>(dd2),
          static_cast<int>(dd3), pd.fact_r[dep], static_cast<int>(i), static_cast<int>(j),
          static_cast<int>(k));
      pd.sol[dep + 1][c] = Real(0.0);
    }
  };

  auto launch_fine_prolong_add = [&](Eint dep) {
    const Eint mc = max_cells_at_depth[dep];
    if (mc <= 0)
      return;
    const Eint total_work = num_patches * mc;
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_descs) firstprivate(num_patches, mc, dep, total_work)
    for (Eint w = 0; w < total_work; ++w) {
      const Eint p = w / mc;
      const MGDevicePatchDesc &pd = d_descs[p];
      if (!pd.active || dep >= pd.fine_bottom || dep >= pd.bottom)
        continue;
      const Eint c = w - p * mc;
      if (c >= pd.size[dep])
        continue;
      const Eint dd1 = pd.dims[dep][0];
      const Eint dd2 = pd.dims[dep][1];
      const Eint dplane = dd1 * dd2;
      const Eint k = c / dplane;
      const Eint rem = c - k * dplane;
      const Eint j = rem / dd1;
      const Eint i = rem - j * dd1;
      pd.sol[dep][c] += mg_prolong_point_3d(
          pd.sol[dep + 1], static_cast<int>(pd.dims[dep + 1][0]),
          static_cast<int>(pd.dims[dep + 1][1]), static_cast<int>(pd.dims[dep + 1][2]),
          pd.fact_p[dep], static_cast<int>(i), static_cast<int>(j), static_cast<int>(k));
    }
  };

  /* 1-team-per-active-patch coarse sub-V-cycle (levels fine_bottom .. bottom in ONE launch!). */
  auto launch_coarse_sub_vcycle = [&]() {
    const Real coef3 = Real(1.0) / Real(6.0);
#pragma omp target teams distribute thread_limit(128) device(dev) is_device_ptr(d_descs) \
    firstprivate(num_patches, coef3)
    for (Eint p = 0; p < num_patches; ++p) {
      const MGDevicePatchDesc &pd = d_descs[p];
      if (!pd.active)
        continue;
      const Eint fb = pd.fine_bottom;
      const Eint bot = pd.bottom;
#pragma omp parallel
      {
        /* Coarse down-sweep: fb .. bot - 1 */
        for (Eint dep = fb; dep < bot; ++dep) {
          const Eint d1 = pd.dims[dep][0];
          const Eint d2 = pd.dims[dep][1];
          const Eint d3 = pd.dims[dep][2];
          const Eint plane = d1 * d2;
          const Real h3 = pd.h3[dep];
          const Real h3_neg = pd.h3_neg[dep];
          const Eint nx = d1 - 2;
          const Eint ny = d2 - 2;
          const Eint nz = d3 - 2;
          const Eint hx = (nx + 1) / 2;
          const Eint nhalf = hx * ny * nz;
          Real *sol = pd.sol[dep];
          Real *rhs = pd.rhs[dep];
          Real *def = pd.def[dep];

          for (Eint sm = 0; sm < PRE_SMOOTH; ++sm) {
            for (Eint ipass = 0; ipass < 2; ++ipass) {
#pragma omp for schedule(static)
              for (Eint c = 0; c < nhalf; ++c) {
                const Eint row = c / hx;
                const Eint ih = c - row * hx;
                const Eint kk = row / ny;
                const Eint jj = row - kk * ny;
                const Eint k = kk + 1;
                const Eint j = jj + 1;
                const Eint i = 1 + (((1 + j + k) ^ ipass) & 1) + 2 * ih;
                if (i < d1 - 1) {
                  mg_rbgs_cell_3d(sol, rhs, static_cast<int>(k * plane + j * d1 + i),
                                  static_cast<int>(d1), static_cast<int>(plane), h3, coef3);
                }
              }
            }
          }
#pragma omp for schedule(static)
          for (Eint idx = 0; idx < pd.size[dep]; ++idx) {
            const Eint k = idx / plane;
            const Eint rem = idx - k * plane;
            const Eint j = rem / d1;
            const Eint i = rem - j * d1;
            if (i > 0 && i < d1 - 1 && j > 0 && j < d2 - 1 && k > 0 && k < d3 - 1) {
              def[idx] = mg_defect_cell_3d(sol, rhs, static_cast<int>(idx), static_cast<int>(d1),
                                           static_cast<int>(plane), h3_neg);
            } else {
              def[idx] = Real(0.0);
            }
          }

          const Eint dd1 = pd.dims[dep + 1][0];
          const Eint dd2 = pd.dims[dep + 1][1];
          const Eint dd3 = pd.dims[dep + 1][2];
          const Eint dplane = dd1 * dd2;
          const Eint dsz = pd.size[dep + 1];
          Real *nrhs = pd.rhs[dep + 1];
          Real *nsol = pd.sol[dep + 1];
#pragma omp for schedule(static)
          for (Eint c = 0; c < dsz; ++c) {
            const Eint k = c / dplane;
            const Eint rem = c - k * dplane;
            const Eint j = rem / dd1;
            const Eint i = rem - j * dd1;
            nrhs[c] = mg_restrict_point_3d(
                def, static_cast<int>(d1), static_cast<int>(d2), static_cast<int>(d3),
                static_cast<int>(dd1), static_cast<int>(dd2), static_cast<int>(dd3), pd.fact_r[dep],
                static_cast<int>(i), static_cast<int>(j), static_cast<int>(k));
            nsol[c] = Real(0.0);
          }
        }

        /* Bottom solve */
        {
          const Eint d1 = pd.dims[bot][0];
          const Eint d2 = pd.dims[bot][1];
          const Eint d3 = pd.dims[bot][2];
          const Eint plane = d1 * d2;
          const Real h3 = pd.h3[bot];
          const Eint nx = d1 - 2;
          const Eint ny = d2 - 2;
          const Eint nz = d3 - 2;
          const Eint hx = (nx + 1) / 2;
          const Eint nhalf = hx * ny * nz;
          Real *sol = pd.sol[bot];
          Real *rhs = pd.rhs[bot];
          for (Eint sm = 0; sm < 3 * PRE_SMOOTH; ++sm) {
            for (Eint ipass = 0; ipass < 2; ++ipass) {
#pragma omp for schedule(static)
              for (Eint c = 0; c < nhalf; ++c) {
                const Eint row = c / hx;
                const Eint ih = c - row * hx;
                const Eint kk = row / ny;
                const Eint jj = row - kk * ny;
                const Eint k = kk + 1;
                const Eint j = jj + 1;
                const Eint i = 1 + (((1 + j + k) ^ ipass) & 1) + 2 * ih;
                if (i < d1 - 1) {
                  mg_rbgs_cell_3d(sol, rhs, static_cast<int>(k * plane + j * d1 + i),
                                  static_cast<int>(d1), static_cast<int>(plane), h3, coef3);
                }
              }
            }
          }
        }

        /* Coarse up-sweep: bot - 1 .. fb */
        for (Eint dep = bot - 1; dep >= fb; --dep) {
          const Eint d1 = pd.dims[dep][0];
          const Eint d2 = pd.dims[dep][1];
          const Eint d3 = pd.dims[dep][2];
          const Eint plane = d1 * d2;
          const Eint sz = pd.size[dep];
          const Eint sd1 = pd.dims[dep + 1][0];
          const Eint sd2 = pd.dims[dep + 1][1];
          const Eint sd3 = pd.dims[dep + 1][2];
          Real *sol = pd.sol[dep];
          Real *csol = pd.sol[dep + 1];
          Real *rhs = pd.rhs[dep];
#pragma omp for schedule(static)
          for (Eint c = 0; c < sz; ++c) {
            const Eint k = c / plane;
            const Eint rem = c - k * plane;
            const Eint j = rem / d1;
            const Eint i = rem - j * d1;
            sol[c] += mg_prolong_point_3d(
                csol, static_cast<int>(sd1), static_cast<int>(sd2), static_cast<int>(sd3),
                pd.fact_p[dep], static_cast<int>(i), static_cast<int>(j), static_cast<int>(k));
          }

          const Real h3 = pd.h3[dep];
          const Eint nx = d1 - 2;
          const Eint ny = d2 - 2;
          const Eint nz = d3 - 2;
          const Eint hx = (nx + 1) / 2;
          const Eint nhalf = hx * ny * nz;
          for (Eint sm = 0; sm < POST_SMOOTH; ++sm) {
            for (Eint ipass = 0; ipass < 2; ++ipass) {
#pragma omp for schedule(static)
              for (Eint c = 0; c < nhalf; ++c) {
                const Eint row = c / hx;
                const Eint ih = c - row * hx;
                const Eint kk = row / ny;
                const Eint jj = row - kk * ny;
                const Eint k = kk + 1;
                const Eint j = jj + 1;
                const Eint i = 1 + (((1 + j + k) ^ ipass) & 1) + 2 * ih;
                if (i < d1 - 1) {
                  mg_rbgs_cell_3d(sol, rhs, static_cast<int>(k * plane + j * d1 + i),
                                  static_cast<int>(d1), static_cast<int>(plane), h3, coef3);
                }
              }
            }
          }
        }
      }
    }
  };

  auto launch_norm_and_mean = [&]() -> bool {
    if (num_patches == 1) {
      if (h_descs[0].active) {
        const Eint sz0 = h_descs[0].size[0];
        constexpr Eint kMaxSingleWorkers = 8192;
        const Eint nw = (sz0 < kMaxSingleWorkers) ? sz0 : kMaxSingleWorkers;
        Real lsq = Real(0.0);
        Real lmn = Real(0.0);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_descs) reduction(+ : lsq, lmn) firstprivate(sz0, nw)
        for (Eint wid = 0; wid < nw; ++wid) {
          const MGDevicePatchDesc &pd = d_descs[0];
          const Eint d1 = pd.dims[0][0];
          const Eint d2 = pd.dims[0][1];
          const Eint d3 = pd.dims[0][2];
          const Eint plane = d1 * d2;
          Real *sol = pd.sol[0];
          Real *rhs = pd.rhs[0];
          const Real h3_neg = pd.h3_neg[0];
          Real loc_sq = Real(0.0);
          Real loc_mn = Real(0.0);
          for (Eint idx = wid; idx < sz0; idx += nw) {
            loc_mn += enzo::abs(sol[idx]);
            const Eint k = idx / plane;
            const Eint rem = idx - k * plane;
            const Eint j = rem / d1;
            const Eint i = rem - j * d1;
            if (i > 0 && i < d1 - 1 && j > 0 && j < d2 - 1 && k > 0 && k < d3 - 1) {
              const Real dv =
                  mg_defect_cell_3d(sol, rhs, static_cast<int>(idx), static_cast<int>(d1),
                                    static_cast<int>(plane), h3_neg);
              loc_sq += dv * dv;
            }
          }
          lsq += loc_sq;
          lmn += loc_mn;
        }
        h_nm[0] = lsq;
        h_nm[1] = lmn;
      }
    } else {
      const Eint total_workers = num_patches * kNormThreadsPerPatch;
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_descs, d_nm_part) firstprivate(num_patches, total_workers)
      for (Eint w = 0; w < total_workers; ++w) {
        const Eint p = w / kNormThreadsPerPatch;
        const Eint tid = w - p * kNormThreadsPerPatch;
        const MGDevicePatchDesc &pd = d_descs[p];
        Real lsq = Real(0.0);
        Real lmn = Real(0.0);
        if (pd.active) {
          const Eint d1 = pd.dims[0][0];
          const Eint d2 = pd.dims[0][1];
          const Eint d3 = pd.dims[0][2];
          const Eint plane = d1 * d2;
          const Eint sz = pd.size[0];
          Real *sol = pd.sol[0];
          Real *rhs = pd.rhs[0];
          const Real h3_neg = pd.h3_neg[0];
          for (Eint idx = tid; idx < sz; idx += kNormThreadsPerPatch) {
            lmn += enzo::abs(sol[idx]);
            const Eint k = idx / plane;
            const Eint rem = idx - k * plane;
            const Eint j = rem / d1;
            const Eint i = rem - j * d1;
            if (i > 0 && i < d1 - 1 && j > 0 && j < d2 - 1 && k > 0 && k < d3 - 1) {
              const Real dv =
                  mg_defect_cell_3d(sol, rhs, static_cast<int>(idx), static_cast<int>(d1),
                                    static_cast<int>(plane), h3_neg);
              lsq += dv * dv;
            }
          }
        }
        d_nm_part[(2 * p) * kNormThreadsPerPatch + tid] = lsq;
        d_nm_part[(2 * p + 1) * kNormThreadsPerPatch + tid] = lmn;
      }

      const Eint num_q = 2 * num_patches;
#pragma omp target teams distribute parallel for device(dev) is_device_ptr(d_nm_part, d_nm) \
    firstprivate(num_q)
      for (Eint q = 0; q < num_q; ++q) {
        const Real *base = d_nm_part + q * kNormThreadsPerPatch;
        Real sum = Real(0.0);
        for (Eint t = 0; t < kNormThreadsPerPatch; ++t) {
          sum += base[t];
        }
        d_nm[q] = sum;
      }

      if (!enzo::target::unified_memory_compiled()) {
        enzo::device_pool::memcpy_d2h(h_nm.data(), d_nm, nm_bytes, 0,
                                      enzo::target::FieldGroupIndex::kCount);
      }
    }

    bool any_active = false;
    bool active_changed = false;
    for (Eint p = 0; p < num_patches; ++p) {
      MGDevicePatchDesc &pd = h_descs[static_cast<std::size_t>(p)];
      if (!pd.active)
        continue;
      const Real inv_sz = Real(1.0) / static_cast<Real>(pd.size[0]);
      const Real p_norm = enzo::sqrt(h_nm[2 * p]) * inv_sz;
      const Real p_mean = h_nm[2 * p + 1] * inv_sz;
      if (out_norms != nullptr)
        out_norms[p] = p_norm;
      if (out_means != nullptr)
        out_means[p] = p_mean;
      const Real ratio = (p_mean > Real(0.0)) ? (p_norm / p_mean) : p_norm;
      if (ratio <= tol_in[p]) {
        pd.active = 0;
        active_changed = true;
      } else {
        any_active = true;
      }
    }

    if (any_active && active_changed && !enzo::target::unified_memory_compiled()) {
      enzo::device_pool::memcpy_h2d(d_descs, h_descs.data(), desc_bytes, 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }
    return any_active;
  };

  /* Main V-cycle iteration loop (multi-launch fallback path) */
  bool any_active = true;
  Eint iter = 0;
  Eint repeat = 0;
  while (iter < max_iter && any_active) {
    for (Eint cyc = 0; cyc < NUM_CYCLES; ++cyc) {
      for (Eint dep = 0; dep < max_fine_bottom; ++dep) {
        for (Eint sm = 0; sm < PRE_SMOOTH; ++sm)
          launch_fine_relax(dep);
        launch_fine_defect(dep);
        launch_fine_restrict_and_zero(dep);
      }
      launch_coarse_sub_vcycle();
      for (Eint dep = max_fine_bottom - 1; dep >= 0; --dep) {
        launch_fine_prolong_add(dep);
        for (Eint sm = 0; sm < POST_SMOOTH; ++sm)
          launch_fine_relax(dep);
      }
    }
    iter++;
    any_active = launch_norm_and_mean();
  }

  /* Post-V-cycle top-level RB-GS polish for any remaining active patches */
  while (repeat < 200 && any_active) {
    const Eint half_mi = max_int_at_depth[0];
    const Real coef3 = Real(1.0) / Real(6.0);
    for (Eint ipass = 0; ipass < 2; ++ipass) {
      const Eint total_work = num_patches * half_mi;
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_descs) firstprivate(num_patches, half_mi, ipass, coef3, total_work)
      for (Eint w = 0; w < total_work; ++w) {
        const Eint p = w / half_mi;
        const MGDevicePatchDesc &pd = d_descs[p];
        if (!pd.active)
          continue;
        const Eint d1 = pd.dims[0][0];
        const Eint d2 = pd.dims[0][1];
        const Eint d3 = pd.dims[0][2];
        const Eint nx = d1 - 2;
        const Eint ny = d2 - 2;
        const Eint nz = d3 - 2;
        const Eint hx = (nx + 1) / 2;
        const Eint nhalf = hx * ny * nz;
        const Eint c = w - p * half_mi;
        if (c >= nhalf)
          continue;
        const Eint row = c / hx;
        const Eint ih = c - row * hx;
        const Eint kk = row / ny;
        const Eint jj = row - kk * ny;
        const Eint k = kk + 1;
        const Eint j = jj + 1;
        const Eint i = 1 + (((1 + j + k) ^ ipass) & 1) + 2 * ih;
        if (i < d1 - 1) {
          const Eint plane = d1 * d2;
          mg_rbgs_cell_3d(pd.sol[0], pd.rhs[0], static_cast<int>(k * plane + j * d1 + i),
                          static_cast<int>(d1), static_cast<int>(plane), pd.h3[0], coef3);
        }
      }
    }
    repeat++;
    any_active = launch_norm_and_mean();
  }

  if (!enzo::target::unified_memory_compiled()) {
    enzo::device_pool::free_device_slab(d_descs, desc_bytes);
  }
  if (d_ws != nullptr && ws_bytes > 0) {
    enzo::device_pool::free_device_slab(d_ws, ws_bytes);
  }

  if (any_active) {
    ENZO_VFAIL("MultigridSolverBatchDevice: failed to converge after {} V-cycles + {} repeats\n",
               iter, repeat)
  }
  return SUCCESS;
#else
  ENZO_FAIL("MultigridSolverBatchDevice called without ENZO_OMP_OFFLOAD support.\n");
#endif
}

Eint MultigridSolver(Real *TopRHS, Real *TopSolution, Eint Rank, Eint TopDims[], Real &norm,
                     Real &mean, Eint start_depth, Real tolerance, Eint max_iter) {
  /* declarations. */

  Eint i, dim, MinDim, bottom, cycle, smooth, Dims[MAX_DIMENSION][MAX_DEPTH], Size[MAX_DEPTH];
  Real *Solution[MAX_DEPTH], *RHS[MAX_DEPTH], *defect[MAX_DEPTH];
  double lmean = 0.0;
  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();

  for (Size[0] = 1, dim = 0; dim < Rank; dim++)
    Size[0] *= (Dims[dim][0] = TopDims[dim]);
  for (dim = Rank; dim < MAX_DIMENSION; dim++)
    Dims[dim][0] = 1;

  Solution[0] = TopSolution;
  RHS[0] = TopRHS;

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  if (enzo::target::gpu_active() && Rank == 3 && start_depth == 0) {
    const std::size_t bytes = static_cast<std::size_t>(Size[0]) * sizeof(Real);
    Real *d_rhs = nullptr;
    Real *d_sol = nullptr;
    if (enzo::target::unified_memory_compiled()) {
      d_rhs = TopRHS;
      d_sol = TopSolution;
    } else {
      d_rhs = static_cast<Real *>(enzo::device_pool::alloc_device_slab(bytes));
      d_sol = static_cast<Real *>(enzo::device_pool::alloc_device_slab(bytes));
      enzo::device_pool::memcpy_h2d(d_rhs, TopRHS, bytes, 0,
                                    enzo::target::FieldGroupIndex::kGravMass);
      enzo::device_pool::memcpy_h2d(d_sol, TopSolution, bytes, 0,
                                    enzo::target::FieldGroupIndex::kPotential);
    }
    Eint dims_arr[1][MAX_DIMENSION] = {{TopDims[0], TopDims[1], TopDims[2]}};
    Real *rhs_arr[1] = {d_rhs};
    Real *sol_arr[1] = {d_sol};
    Real tol_arr[1] = {tolerance};
    const Eint ret =
        MultigridSolverBatchDevice(1, rhs_arr, sol_arr, dims_arr, tol_arr, max_iter, &norm, &mean);
    if (!enzo::target::unified_memory_compiled()) {
      enzo::device_pool::memcpy_d2h(TopSolution, d_sol, bytes, 0,
                                    enzo::target::FieldGroupIndex::kPotential);
      enzo::device_pool::free_device_slab(d_rhs, bytes);
      enzo::device_pool::free_device_slab(d_sol, bytes);
    }
    return ret;
  }
#endif

  /* Compute dimensions and depth of V-cycle. */

  Eint depth = 0;
  for (depth = 0; depth < MAX_DEPTH; depth++) {
    /* Reduce size of dimensions. */

    Size[depth + 1] = 1;
    for (MinDim = Dims[0][depth], dim = 0; dim < Rank; dim++) {
      Dims[dim][depth + 1] = (Dims[dim][depth] + 1) / 2;
      /*      if (Dims[dim][depth+1]*2-1 != Dims[dim][depth]+1) {
	ENZO_VFAIL("Dims[%" ISYM"]=%" ISYM" not of form 2^j+1\n", dim, Dims[dim][0])
      }
*/
      MinDim = enzo::min(Dims[dim][depth + 1], MinDim);
      Size[depth + 1] *= Dims[dim][depth + 1];
    }
    for (dim = Rank; dim < MAX_DIMENSION; dim++)
      Dims[dim][depth + 1] = 1;

    /* Check if this is the bottom (i.e. one dimension is too small). */

    if (MinDim < 3)
      break;
  }
  bottom = depth;

  /* Error check */

  if (depth == MAX_DEPTH) {
    ENZO_VFAIL("Depth({}) > MAX_DEPTH\n", depth)
  }

  if (start_depth > bottom) {
    ENZO_VFAIL("Start depth({}) > bottom({})!\n", start_depth, bottom)
  }

  /* Initial smoothing of density field, if requested. */

  for (depth = 0; depth < start_depth; depth++) {
    RHS[depth + 1] = new Real[Size[depth + 1]];
    FORTRAN_NAME(mg_prolong2)(RHS[depth], RHS[depth + 1], &Rank, &Dims[0][depth], &Dims[1][depth],
                              &Dims[2][depth], &Dims[0][depth + 1], &Dims[1][depth + 1],
                              &Dims[2][depth + 1]);
  }
  for (depth = start_depth; depth > 0; depth--) {
    FORTRAN_NAME(mg_prolong2)(RHS[depth], RHS[depth - 1], &Rank, &Dims[0][depth], &Dims[1][depth],
                              &Dims[2][depth], &Dims[0][depth - 1], &Dims[1][depth - 1],
                              &Dims[2][depth - 1]);
    delete[] RHS[depth];
  }

  //  if (start_depth == bottom)
  //    defect[bottom] = new float[Size[bottom]];

  /* Pre-allocate V-cycle buffers from a single reusable thread-local workspace
     to eliminate repeated per-solve heap allocations and lock contention. */
  std::size_t total_ws = 0;
  for (depth = 0; depth < bottom; depth++) {
    total_ws +=
        static_cast<std::size_t>(Size[depth]) + 2 * static_cast<std::size_t>(Size[depth + 1]);
  }
  thread_local std::vector<Real> mg_workspace;
  if (mg_workspace.size() < total_ws) {
    mg_workspace.resize(total_ws);
  }
  Real *ws_ptr = mg_workspace.data();
  for (depth = 0; depth < bottom; depth++) {
    defect[depth] = ws_ptr;
    ws_ptr += Size[depth];
    RHS[depth + 1] = ws_ptr;
    ws_ptr += Size[depth + 1];
    Solution[depth + 1] = ws_ptr;
    ws_ptr += Size[depth + 1];
  }

  /* Iterate to convergence */

  Eint iter = 0;
  Real tol_check = 2 * tolerance;

#if !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  if (Rank == 3 && inner_nt > 1 && Size[0] >= 2048) {
    const Real coef3 = Real(1.0) / Real(6.0);
    const Real r_coef3 = Real(0.52);
    const Real p_half = Real(0.5001);
    const Eint par_thresh = 2048;
    // Pre-zero all defect boundaries once (interior is overwritten each defect call).
    for (Eint dep = 0; dep < bottom; dep++) {
      const Eint d1 = Dims[0][dep], d2 = Dims[1][dep], d3 = Dims[2][dep];
      const Eint plane = d1 * d2;
      Real *def = defect[dep];
      for (Eint j = 0; j < d2; j++) {
        for (Eint ii = 0; ii < d1; ii++) {
          def[j * d1 + ii] = 0.0;
          def[(d3 - 1) * plane + j * d1 + ii] = 0.0;
        }
      }
      for (Eint k = 1; k < d3 - 1; k++) {
        for (Eint ii = 0; ii < d1; ii++) {
          def[k * plane + ii] = 0.0;
          def[k * plane + (d2 - 1) * d1 + ii] = 0.0;
        }
        for (Eint j = 1; j < d2 - 1; j++) {
          def[k * plane + j * d1] = 0.0;
          def[k * plane + j * d1 + d1 - 1] = 0.0;
        }
      }
    }

    // Find deepest level that runs in parallel; everything below runs in ONE single block.
    Eint par_bottom = 0;
    while (par_bottom < bottom && Size[par_bottom] >= par_thresh) {
      par_bottom++;
    }

    struct PaddedAccum {
      double sq;
      double mean;
      double pad[6];
    };
    PaddedAccum tacc[64];

#ifdef _OPENMP
#pragma omp parallel num_threads(inner_nt)
#endif
    {
#ifdef _OPENMP
      const int tid = omp_get_thread_num();
      const int nt = omp_get_num_threads();
#else
      const int tid = 0;
      const int nt = 1;
#endif
      Eint loc_iter = 0;
      Eint loc_repeat = 0;
      Real loc_tol = 2 * tolerance;
      auto relax_3d = [&](Eint dep) {
        const Eint d1 = Dims[0][dep];
        const Eint d2 = Dims[1][dep];
        const Eint d3 = Dims[2][dep];
        Real *__restrict__ sol = Solution[dep];
        const Real *__restrict__ rhs = RHS[dep];
        const Real h3 = Real(1.0) / (Real(d1 - 1) * Real(d2 - 1) * Real(d3 - 1));
        const Eint plane = d1 * d2;
        for (Eint ipass = 0; ipass < 2; ipass++) {
#ifdef _OPENMP
#pragma omp for collapse(2) schedule(static)
#endif
          for (Eint k = 1; k < d3 - 1; k++) {
            for (Eint j = 1; j < d2 - 1; j++) {
              const Eint base = (k * d2 + j) * d1;
              const Eint istart = 1 + ((k + j + ipass) & 1);
#ifdef _OPENMP
#pragma omp simd
#endif
              for (Eint ii = istart; ii < d1 - 1; ii += 2) {
                const Eint idx = base + ii;
                sol[idx] = coef3 * (sol[idx - 1] + sol[idx + 1] + sol[idx - d1] + sol[idx + d1] +
                                    sol[idx - plane] + sol[idx + plane] - h3 * rhs[idx]);
              }
            }
          }
        }
      };

      auto calc_defect_3d = [&](Eint dep) {
        const Eint d1 = Dims[0][dep];
        const Eint d2 = Dims[1][dep];
        const Eint d3 = Dims[2][dep];
        const Real *__restrict__ sol = Solution[dep];
        const Real *__restrict__ rhs = RHS[dep];
        Real *__restrict__ def = defect[dep];
        const Real h3 = -Real(d1 - 1) * Real(d2 - 1) * Real(d3 - 1);
        const Eint plane = d1 * d2;
#ifdef _OPENMP
#pragma omp for collapse(2) schedule(static)
#endif
        for (Eint k = 1; k < d3 - 1; k++) {
          for (Eint j = 1; j < d2 - 1; j++) {
            const Eint base = (k * d2 + j) * d1;
#ifdef _OPENMP
#pragma omp simd
#endif
            for (Eint ii = 1; ii < d1 - 1; ii++) {
              const Eint idx = base + ii;
              def[idx] = h3 * (sol[idx - 1] + sol[idx + 1] + sol[idx - d1] + sol[idx + d1] +
                               sol[idx - plane] + sol[idx + plane] - Real(6.0) * sol[idx]) +
                         rhs[idx];
            }
          }
        }
      };

      auto calc_norm_and_mean_0 = [&](bool inc_iter, bool inc_repeat) {
        const Eint d1 = Dims[0][0], d2 = Dims[1][0], d3 = Dims[2][0];
        const Real *sol = Solution[0];
        const Real *rhs = RHS[0];
        const Real h3 = -Real(d1 - 1) * Real(d2 - 1) * Real(d3 - 1);
        const Eint plane = d1 * d2;
        double lsq = 0.0;
        double lmn = 0.0;
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
        for (Eint k = 0; k < d3; k++) {
          const bool k_in = (k > 0 && k < d3 - 1);
          for (Eint j = 0; j < d2; j++) {
            const bool kj_in = k_in && (j > 0 && j < d2 - 1);
            const Eint base = (k * d2 + j) * d1;
            if (kj_in) {
              lmn += fabs(sol[base]) + fabs(sol[base + d1 - 1]);
              for (Eint ii = 1; ii < d1 - 1; ii++) {
                const Eint idx = base + ii;
                const Real s0 = sol[idx];
                lmn += fabs(s0);
                const Real dv = h3 * (sol[idx - 1] + sol[idx + 1] + sol[idx - d1] + sol[idx + d1] +
                                      sol[idx - plane] + sol[idx + plane] - Real(6.0) * s0) +
                                rhs[idx];
                lsq += static_cast<double>(dv) * static_cast<double>(dv);
              }
            } else {
              for (Eint ii = 0; ii < d1; ii++) {
                lmn += fabs(sol[base + ii]);
              }
            }
          }
        }
        tacc[tid].sq = lsq;
        tacc[tid].mean = lmn;
#ifdef _OPENMP
#pragma omp barrier
#endif
        double ssq = 0.0, smn = 0.0;
        for (int t = 0; t < nt; t++) {
          ssq += tacc[t].sq;
          smn += tacc[t].mean;
        }
        const Real loc_norm = static_cast<Real>(sqrt(ssq) / static_cast<double>(Size[0]));
        const Real loc_mean = static_cast<Real>(smn / static_cast<double>(Size[0]));
        loc_tol = loc_norm / loc_mean;
        if (inc_iter)
          loc_iter++;
        if (inc_repeat)
          loc_repeat++;
        if (tid == 0) {
          norm = loc_norm;
          mean = loc_mean;
          tol_check = loc_tol;
          iter = loc_iter;
        }
      };

      auto restrict_3d = [&](Eint dep, bool do_edges_and_zero) {
        const Eint sd1 = Dims[0][dep], sd2 = Dims[1][dep], sd3 = Dims[2][dep];
        const Eint dd1 = Dims[0][dep + 1], dd2 = Dims[1][dep + 1], dd3 = Dims[2][dep + 1];
        const Real *src = defect[dep];
        Real *dst = RHS[dep + 1];
        const Real fact1 = Real(sd1 - 1) / Real(dd1 - 1);
        const Real fact2 = Real(sd2 - 1) / Real(dd2 - 1);
        const Real fact3 = Real(sd3 - 1) / Real(dd3 - 1);
        const Eint splane = sd1 * sd2;
        const Eint dplane = dd1 * dd2;
        if (do_edges_and_zero) {
#ifdef _OPENMP
#pragma omp for collapse(2) schedule(static) nowait
#endif
          for (Eint k = 1; k < dd3 - 1; k++) {
            for (Eint j = 1; j < dd2 - 1; j++) {
              const Real z = Real(k) * fact3 + Real(0.5);
              const Eint k1 = static_cast<Eint>(z);
              const Real tmz = Real(k1 + 1) - z;
              const Real tpz = z - Real(k1);
              const Real dzm = Real(0.5) * tmz * tmz;
              const Real dzp = Real(0.5) * tpz * tpz;
              const Real dz0 = Real(1.0) - dzp - dzm;

              const Real y = Real(j) * fact2 + Real(0.5);
              const Eint j1 = static_cast<Eint>(y);
              const Real tmy = Real(j1 + 1) - y;
              const Real tpy = y - Real(j1);
              const Real dym = Real(0.5) * tmy * tmy;
              const Real dyp = Real(0.5) * tpy * tpy;
              const Real dy0 = Real(1.0) - dyp - dym;

              const Eint dbase = k * dplane + j * dd1;
              const Eint skm = (k1 - 1) * splane;
              const Eint sk0 = k1 * splane;
              const Eint skp = (k1 + 1) * splane;
              const Eint sjm = (j1 - 1) * sd1;
              const Eint sj0 = j1 * sd1;
              const Eint sjp = (j1 + 1) * sd1;

              for (Eint ii = 1; ii < dd1 - 1; ii++) {
                const Real x = Real(ii) * fact1 + Real(0.5);
                const Eint i1 = static_cast<Eint>(x);
                const Real tmx = Real(i1 + 1) - x;
                const Real tpx = x - Real(i1);
                const Real dxm = Real(0.5) * tmx * tmx;
                const Real dxp = Real(0.5) * tpx * tpx;
                const Real dx0 = Real(1.0) - dxp - dxm;

                const Real p_km = (src[skm + sjm + i1 - 1] * dxm + src[skm + sjm + i1] * dx0 +
                                   src[skm + sjm + i1 + 1] * dxp) *
                                      dym +
                                  (src[skm + sj0 + i1 - 1] * dxm + src[skm + sj0 + i1] * dx0 +
                                   src[skm + sj0 + i1 + 1] * dxp) *
                                      dy0 +
                                  (src[skm + sjp + i1 - 1] * dxm + src[skm + sjp + i1] * dx0 +
                                   src[skm + sjp + i1 + 1] * dxp) *
                                      dyp;
                const Real p_k0 = (src[sk0 + sjm + i1 - 1] * dxm + src[sk0 + sjm + i1] * dx0 +
                                   src[sk0 + sjm + i1 + 1] * dxp) *
                                      dym +
                                  (src[sk0 + sj0 + i1 - 1] * dxm + src[sk0 + sj0 + i1] * dx0 +
                                   src[sk0 + sj0 + i1 + 1] * dxp) *
                                      dy0 +
                                  (src[sk0 + sjp + i1 - 1] * dxm + src[sk0 + sjp + i1] * dx0 +
                                   src[sk0 + sjp + i1 + 1] * dxp) *
                                      dyp;
                const Real p_kp = (src[skp + sjm + i1 - 1] * dxm + src[skp + sjm + i1] * dx0 +
                                   src[skp + sjm + i1 + 1] * dxp) *
                                      dym +
                                  (src[skp + sj0 + i1 - 1] * dxm + src[skp + sj0 + i1] * dx0 +
                                   src[skp + sj0 + i1 + 1] * dxp) *
                                      dy0 +
                                  (src[skp + sjp + i1 - 1] * dxm + src[skp + sjp + i1] * dx0 +
                                   src[skp + sjp + i1 + 1] * dxp) *
                                      dyp;
                dst[dbase + ii] = r_coef3 * (p_km * dzm + p_k0 * dz0 + p_kp * dzp);
              }
              dst[dbase] = src[sk0 + sj0];
              dst[dbase + dd1 - 1] = src[sk0 + sj0 + sd1 - 1];
            }
          }
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
          for (Eint k = 1; k < dd3 - 1; k++) {
            const Eint k1 = static_cast<Eint>(Real(k) * fact3 + Real(0.5));
            const Eint sk0 = k1 * splane;
            const Eint dbase0 = k * dplane;
            const Eint dbase1 = dbase0 + (dd2 - 1) * dd1;
            for (Eint ii = 0; ii < dd1; ii++) {
              Eint i1 = static_cast<Eint>(Real(ii) * fact1 + Real(0.5));
              if (i1 < 0)
                i1 = 0;
              if (i1 >= sd1)
                i1 = sd1 - 1;
              dst[dbase0 + ii] = src[sk0 + i1];
              dst[dbase1 + ii] = src[sk0 + (sd2 - 1) * sd1 + i1];
            }
          }
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
          for (Eint j = 0; j < dd2; j++) {
            Eint j1 = static_cast<Eint>(Real(j) * fact2 + Real(0.5));
            if (j1 < 0)
              j1 = 0;
            if (j1 >= sd2)
              j1 = sd2 - 1;
            const Eint dbase0 = j * dd1;
            const Eint dbase1 = (dd3 - 1) * dplane + dbase0;
            for (Eint ii = 0; ii < dd1; ii++) {
              Eint i1 = static_cast<Eint>(Real(ii) * fact1 + Real(0.5));
              if (i1 < 0)
                i1 = 0;
              if (i1 >= sd1)
                i1 = sd1 - 1;
              dst[dbase0 + ii] = src[j1 * sd1 + i1];
              dst[dbase1 + ii] = src[(sd3 - 1) * splane + j1 * sd1 + i1];
            }
          }
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
          for (Eint ii = 0; ii < Size[dep + 1]; ii++)
            Solution[dep + 1][ii] = 0;
        } else {
#ifdef _OPENMP
#pragma omp for collapse(2) schedule(static)
#endif
          for (Eint k = 1; k < dd3 - 1; k++) {
            for (Eint j = 1; j < dd2 - 1; j++) {
              const Real z = Real(k) * fact3 + Real(0.5);
              const Eint k1 = static_cast<Eint>(z);
              const Real tmz = Real(k1 + 1) - z;
              const Real tpz = z - Real(k1);
              const Real dzm = Real(0.5) * tmz * tmz;
              const Real dzp = Real(0.5) * tpz * tpz;
              const Real dz0 = Real(1.0) - dzp - dzm;

              const Real y = Real(j) * fact2 + Real(0.5);
              const Eint j1 = static_cast<Eint>(y);
              const Real tmy = Real(j1 + 1) - y;
              const Real tpy = y - Real(j1);
              const Real dym = Real(0.5) * tmy * tmy;
              const Real dyp = Real(0.5) * tpy * tpy;
              const Real dy0 = Real(1.0) - dyp - dym;

              const Eint dbase = k * dplane + j * dd1;
              const Eint skm = (k1 - 1) * splane;
              const Eint sk0 = k1 * splane;
              const Eint skp = (k1 + 1) * splane;
              const Eint sjm = (j1 - 1) * sd1;
              const Eint sj0 = j1 * sd1;
              const Eint sjp = (j1 + 1) * sd1;

              for (Eint ii = 1; ii < dd1 - 1; ii++) {
                const Real x = Real(ii) * fact1 + Real(0.5);
                const Eint i1 = static_cast<Eint>(x);
                const Real tmx = Real(i1 + 1) - x;
                const Real tpx = x - Real(i1);
                const Real dxm = Real(0.5) * tmx * tmx;
                const Real dxp = Real(0.5) * tpx * tpx;
                const Real dx0 = Real(1.0) - dxp - dxm;

                const Real p_km = (src[skm + sjm + i1 - 1] * dxm + src[skm + sjm + i1] * dx0 +
                                   src[skm + sjm + i1 + 1] * dxp) *
                                      dym +
                                  (src[skm + sj0 + i1 - 1] * dxm + src[skm + sj0 + i1] * dx0 +
                                   src[skm + sj0 + i1 + 1] * dxp) *
                                      dy0 +
                                  (src[skm + sjp + i1 - 1] * dxm + src[skm + sjp + i1] * dx0 +
                                   src[skm + sjp + i1 + 1] * dxp) *
                                      dyp;
                const Real p_k0 = (src[sk0 + sjm + i1 - 1] * dxm + src[sk0 + sjm + i1] * dx0 +
                                   src[sk0 + sjm + i1 + 1] * dxp) *
                                      dym +
                                  (src[sk0 + sj0 + i1 - 1] * dxm + src[sk0 + sj0 + i1] * dx0 +
                                   src[sk0 + sj0 + i1 + 1] * dxp) *
                                      dy0 +
                                  (src[sk0 + sjp + i1 - 1] * dxm + src[sk0 + sjp + i1] * dx0 +
                                   src[sk0 + sjp + i1 + 1] * dxp) *
                                      dyp;
                const Real p_kp = (src[skp + sjm + i1 - 1] * dxm + src[skp + sjm + i1] * dx0 +
                                   src[skp + sjm + i1 + 1] * dxp) *
                                      dym +
                                  (src[skp + sj0 + i1 - 1] * dxm + src[skp + sj0 + i1] * dx0 +
                                   src[skp + sj0 + i1 + 1] * dxp) *
                                      dy0 +
                                  (src[skp + sjp + i1 - 1] * dxm + src[skp + sjp + i1] * dx0 +
                                   src[skp + sjp + i1 + 1] * dxp) *
                                      dyp;
                dst[dbase + ii] = r_coef3 * (p_km * dzm + p_k0 * dz0 + p_kp * dzp);
              }
              dst[dbase] = src[sk0 + sj0];
              dst[dbase + dd1 - 1] = src[sk0 + sj0 + sd1 - 1];
            }
          }
        }
      };

      auto prolong_add_3d = [&](Eint dep) {
        const Eint sd1 = Dims[0][dep + 1], sd2 = Dims[1][dep + 1], sd3 = Dims[2][dep + 1];
        const Eint dd1 = Dims[0][dep], dd2 = Dims[1][dep], dd3 = Dims[2][dep];
        const Real *src = Solution[dep + 1];
        Real *dst = Solution[dep];
        const Real fact1 = Real(sd1 - 1) / Real(dd1 - 1);
        const Real fact2 = Real(sd2 - 1) / Real(dd2 - 1);
        const Real fact3 = Real(sd3 - 1) / Real(dd3 - 1);
        const Real edge1 = Real(sd1) - p_half;
        const Real edge2 = Real(sd2) - p_half;
        const Real edge3 = Real(sd3) - p_half;
        const Eint splane = sd1 * sd2;
        const Eint dplane = dd1 * dd2;
#ifdef _OPENMP
#pragma omp for collapse(2) schedule(static)
#endif
        for (Eint k = 0; k < dd3; k++) {
          for (Eint j = 0; j < dd2; j++) {
            const Real z = enzo::min(enzo::max(Real(k) * fact3 + Real(0.5), p_half), edge3);
            const Eint k1 = static_cast<Eint>(z + Real(0.5)) - 1;
            const Real dz = Real(k1 + 1) + Real(0.5) - z;
            const Real om_dz = Real(1.0) - dz;

            const Real y = enzo::min(enzo::max(Real(j) * fact2 + Real(0.5), p_half), edge2);
            const Eint j1 = static_cast<Eint>(y + Real(0.5)) - 1;
            const Real dy = Real(j1 + 1) + Real(0.5) - y;
            const Real om_dy = Real(1.0) - dy;

            const Eint dbase = k * dplane + j * dd1;
            const Eint s00 = k1 * splane + j1 * sd1;
            const Eint s01 = s00 + sd1;
            const Eint s10 = s00 + splane;
            const Eint s11 = s01 + splane;

            for (Eint ii = 0; ii < dd1; ii++) {
              const Real x = enzo::min(enzo::max(Real(ii) * fact1 + Real(0.5), p_half), edge1);
              const Eint i1 = static_cast<Eint>(x + Real(0.5)) - 1;
              const Real dx = Real(i1 + 1) + Real(0.5) - x;
              const Real om_dx = Real(1.0) - dx;

              const Real w00 = (src[s00 + i1] * dx + src[s00 + i1 + 1] * om_dx) * dy +
                               (src[s01 + i1] * dx + src[s01 + i1 + 1] * om_dx) * om_dy;
              const Real w10 = (src[s10 + i1] * dx + src[s10 + i1 + 1] * om_dx) * dy +
                               (src[s11 + i1] * dx + src[s11 + i1 + 1] * om_dx) * om_dy;
              dst[dbase + ii] += w00 * dz + w10 * om_dz;
            }
          }
        }
      };

      while (loc_iter < max_iter && loc_tol > tolerance) {
        for (Eint cyc = 0; cyc < NUM_CYCLES; cyc++) {
          // Parallel down-sweep including restriction into par_bottom!
          for (Eint dep = 0; dep < par_bottom; dep++) {
            for (Eint sm = 0; sm < PRE_SMOOTH; sm++)
              relax_3d(dep);
            calc_defect_3d(dep);
            if (dep < bottom) {
              restrict_3d(dep, (dep + 1 < par_bottom));
            }
          }

          // Fused coarse sub-V-cycle (finish RHS[par_bottom] edges + zero Solution[par_bottom]
          // + all coarse depths par_bottom..bottom) in ONE single block!
#ifdef _OPENMP
#pragma omp single
#endif
          {
            if (par_bottom > 0 && par_bottom <= bottom) {
              const Eint dep0 = par_bottom - 1;
              const Eint sd1 = Dims[0][dep0], sd2 = Dims[1][dep0], sd3 = Dims[2][dep0];
              const Eint dd1 = Dims[0][par_bottom], dd2 = Dims[1][par_bottom],
                         dd3 = Dims[2][par_bottom];
              const Real *src = defect[dep0];
              Real *dst = RHS[par_bottom];
              const Real fact1 = Real(sd1 - 1) / Real(dd1 - 1);
              const Real fact2 = Real(sd2 - 1) / Real(dd2 - 1);
              const Real fact3 = Real(sd3 - 1) / Real(dd3 - 1);
              const Eint splane = sd1 * sd2;
              const Eint dplane = dd1 * dd2;
              for (Eint k = 1; k < dd3 - 1; k++) {
                const Eint k1 = static_cast<Eint>(Real(k) * fact3 + Real(0.5));
                const Eint sk0 = k1 * splane;
                const Eint dbase0 = k * dplane;
                const Eint dbase1 = dbase0 + (dd2 - 1) * dd1;
                for (Eint ii = 0; ii < dd1; ii++) {
                  Eint i1 = static_cast<Eint>(Real(ii) * fact1 + Real(0.5));
                  if (i1 < 0)
                    i1 = 0;
                  if (i1 >= sd1)
                    i1 = sd1 - 1;
                  dst[dbase0 + ii] = src[sk0 + i1];
                  dst[dbase1 + ii] = src[sk0 + (sd2 - 1) * sd1 + i1];
                }
              }
              for (Eint j = 0; j < dd2; j++) {
                Eint j1 = static_cast<Eint>(Real(j) * fact2 + Real(0.5));
                if (j1 < 0)
                  j1 = 0;
                if (j1 >= sd2)
                  j1 = sd2 - 1;
                const Eint dbase0 = j * dd1;
                const Eint dbase1 = (dd3 - 1) * dplane + dbase0;
                for (Eint ii = 0; ii < dd1; ii++) {
                  Eint i1 = static_cast<Eint>(Real(ii) * fact1 + Real(0.5));
                  if (i1 < 0)
                    i1 = 0;
                  if (i1 >= sd1)
                    i1 = sd1 - 1;
                  dst[dbase0 + ii] = src[j1 * sd1 + i1];
                  dst[dbase1 + ii] = src[(sd3 - 1) * splane + j1 * sd1 + i1];
                }
              }
              for (Eint ii = 0; ii < Size[par_bottom]; ii++)
                Solution[par_bottom][ii] = 0;
            }
            for (Eint dep = par_bottom; dep < bottom; dep++) {
              for (Eint sm = 0; sm < PRE_SMOOTH; sm++)
                FORTRAN_NAME(mg_relax)(Solution[dep], RHS[dep], &Rank, &Dims[0][dep], &Dims[1][dep],
                                       &Dims[2][dep]);
              Real dummy_norm = 0.0;
              FORTRAN_NAME(mg_calc_defect)(Solution[dep], RHS[dep], defect[dep], &Rank,
                                           &Dims[0][dep], &Dims[1][dep], &Dims[2][dep],
                                           &dummy_norm);
              FORTRAN_NAME(mg_restrict)(defect[dep], RHS[dep + 1], &Rank, &Dims[0][dep],
                                        &Dims[1][dep], &Dims[2][dep], &Dims[0][dep + 1],
                                        &Dims[1][dep + 1], &Dims[2][dep + 1]);
              for (Eint ii = 0; ii < Size[dep + 1]; ii++)
                Solution[dep + 1][ii] = 0;
            }
            for (Eint sm = 0; sm < 3 * PRE_SMOOTH; sm++)
              FORTRAN_NAME(mg_relax)(Solution[bottom], RHS[bottom], &Rank, &Dims[0][bottom],
                                     &Dims[1][bottom], &Dims[2][bottom]);
            for (Eint dep = bottom - 1; dep >= par_bottom; dep--) {
              FORTRAN_NAME(mg_prolong)(Solution[dep + 1], defect[dep], &Rank, &Dims[0][dep + 1],
                                       &Dims[1][dep + 1], &Dims[2][dep + 1], &Dims[0][dep],
                                       &Dims[1][dep], &Dims[2][dep]);
              for (Eint ii = 0; ii < Size[dep]; ii++)
                Solution[dep][ii] += defect[dep][ii];
              for (Eint sm = 0; sm < POST_SMOOTH; sm++)
                FORTRAN_NAME(mg_relax)(Solution[dep], RHS[dep], &Rank, &Dims[0][dep], &Dims[1][dep],
                                       &Dims[2][dep]);
            }
          }

          // Parallel up-sweep from par_bottom - 1 down to 0
          for (Eint dep = par_bottom - 1; dep >= 0; dep--) {
            prolong_add_3d(dep);
            for (Eint sm = 0; sm < POST_SMOOTH; sm++)
              relax_3d(dep);
          }
        }

        calc_norm_and_mean_0(true, false);
      }

      while (loc_repeat < 200 && loc_tol > tolerance) {
        relax_3d(0);
        calc_norm_and_mean_0(false, true);
      }
    }

    if (tol_check > tolerance) {
      ENZO_VFAIL("Too many iterations ({}): tol={:g}, check={:g}\n", iter, tolerance, tol_check)
    }
    return SUCCESS;
  }
#endif

  while (iter < max_iter && tol_check > tolerance) {
    /* Loop over number of V-cycles. */

    for (cycle = 0; cycle < NUM_CYCLES; cycle++) {
      /* Down first half of V-cycle. */

      for (depth = 0; depth < bottom; depth++) {
        /* Pre-smoothing. */

        for (smooth = 0; smooth < PRE_SMOOTH; smooth++)
          FORTRAN_NAME(mg_relax)(Solution[depth], RHS[depth], &Rank, &Dims[0][depth],
                                 &Dims[1][depth], &Dims[2][depth]);

        /* Compute the defect. */

        FORTRAN_NAME(mg_calc_defect)(Solution[depth], RHS[depth], defect[depth], &Rank,
                                     &Dims[0][depth], &Dims[1][depth], &Dims[2][depth], &norm);

        /* Restrict the defect. */

        //    printf("restricting defect %" ISYM" -> %" ISYM"\n",Dims[0][depth],Dims[0][depth+1]);
        FORTRAN_NAME(mg_restrict)(
            defect[depth], RHS[depth + 1], &Rank,
            //      FORTRAN_NAME(mg_prolong2)(defect[depth], RHS[depth+1], &Rank,
            &Dims[0][depth], &Dims[1][depth], &Dims[2][depth], &Dims[0][depth + 1],
            &Dims[1][depth + 1], &Dims[2][depth + 1]);

        /* Set guess to correction equal to zero. */

        for (i = 0; i < Size[depth + 1]; i++)
          Solution[depth + 1][i] = 0;

      }  // end of first half of V-cycle

      /* Smooth on bottom level. */

      for (smooth = 0; smooth < 3 * PRE_SMOOTH; smooth++)
        FORTRAN_NAME(mg_relax)(Solution[bottom], RHS[bottom], &Rank, &Dims[0][bottom],
                               &Dims[1][bottom], &Dims[2][bottom]);

      /* Back up second half of V-cycle. */

      for (depth = bottom - 1; depth >= 0; depth--) {
        /* Prolong coarse correction to next level. */

        //    printf("prolonging Solution %" ISYM" -> %" ISYM"\n",Dims[0][depth+1],Dims[0][depth]);
        FORTRAN_NAME(mg_prolong)(Solution[depth + 1], defect[depth], &Rank, &Dims[0][depth + 1],
                                 &Dims[1][depth + 1], &Dims[2][depth + 1], &Dims[0][depth],
                                 &Dims[1][depth], &Dims[2][depth]);

        /* Add solution correction to the one on this level. */

#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && Size[depth] >= 16384) num_threads(inner_nt) \
    schedule(static)
#endif
        for (i = 0; i < Size[depth]; i++)
          Solution[depth][i] += defect[depth][i];

        /* Post-prolongation smoothing. */

        for (smooth = 0; smooth < POST_SMOOTH; smooth++)
          FORTRAN_NAME(mg_relax)(Solution[depth], RHS[depth], &Rank, &Dims[0][depth],
                                 &Dims[1][depth], &Dims[2][depth]);

      }  // end loop over second-half of V-cycle

    }  // end loop over V-cycles

    /* Calculate norm. */

    FORTRAN_NAME(mg_calc_defect)(Solution[0], RHS[0], defect[0], &Rank, &Dims[0][0], &Dims[1][0],
                                 &Dims[2][0], &norm);

    /* Calculate mean. */

    lmean = 0;
#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && Size[0] >= 16384) num_threads(inner_nt) \
    reduction(+ : lmean) schedule(static)
#endif
    for (i = 0; i < Size[0]; i++)
      lmean += fabs(Solution[0][i]);
    lmean /= Real(Size[0]);
    mean = lmean;

    iter++;
    tol_check = norm / mean;

    //  printf("%" ISYM" (%" ISYM" %" ISYM" %" ISYM") %" GSYM" %" GSYM" %" GSYM"\n", iter, Dims[0][0], Dims[1][0],
    //	 Dims[2][0], norm, mean, tol_check);

  }  // end: iteration loop

  Eint repeat = 0;
  while (repeat < 200 && tol_check > tolerance) {
    FORTRAN_NAME(mg_relax)(Solution[0], RHS[0], &Rank, &Dims[0][0], &Dims[1][0], &Dims[2][0]);
    FORTRAN_NAME(mg_calc_defect)(Solution[0], RHS[0], defect[0], &Rank, &Dims[0][0], &Dims[1][0],
                                 &Dims[2][0], &norm);
    lmean = 0;
    for (i = 0; i < Size[0]; i++)
      lmean += fabs(Solution[0][i]);
    lmean /= Real(Size[0]);
    mean = lmean;
    tol_check = norm / mean;
    //    printf("%" ISYM" (%" ISYM" %" ISYM" %" ISYM") %" GSYM" %" GSYM" %" GSYM"\n", repeat, Dims[0][0], Dims[1][0],
    //	   Dims[2][0], norm, mean, tol_check);
    repeat++;
  }

  if (tol_check > tolerance) {
    ENZO_VFAIL("Too many iterations ({}): tol={:g}, check={:g}\n", iter, tolerance, tol_check)
  }

  return SUCCESS;
}

Eint MultigridSolverBatch(Eint num_patches, Real *const RHS_in[], Real *const Sol_in[],
                          const Eint TopDims_in[][MAX_DIMENSION], const Real tol_in[],
                          Eint max_iter) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  if (enzo::target::gpu_active() && num_patches >= 1) {
    std::vector<Real *> d_rhs(static_cast<std::size_t>(num_patches), nullptr);
    std::vector<Real *> d_sol(static_cast<std::size_t>(num_patches), nullptr);
    std::vector<std::size_t> bytes(static_cast<std::size_t>(num_patches), 0);
    for (Eint p = 0; p < num_patches; ++p) {
      const std::size_t sz = static_cast<std::size_t>(TopDims_in[p][0]) *
                             static_cast<std::size_t>(TopDims_in[p][1]) *
                             static_cast<std::size_t>(TopDims_in[p][2]);
      bytes[static_cast<std::size_t>(p)] = sz * sizeof(Real);
      if (enzo::target::unified_memory_compiled()) {
        d_rhs[static_cast<std::size_t>(p)] = RHS_in[p];
        d_sol[static_cast<std::size_t>(p)] = Sol_in[p];
      } else {
        d_rhs[static_cast<std::size_t>(p)] =
            static_cast<Real *>(enzo::device_pool::alloc_device_slab(bytes[p]));
        d_sol[static_cast<std::size_t>(p)] =
            static_cast<Real *>(enzo::device_pool::alloc_device_slab(bytes[p]));
        enzo::device_pool::memcpy_h2d(d_rhs[p], RHS_in[p], bytes[p], 0,
                                      enzo::target::FieldGroupIndex::kGravMass);
        enzo::device_pool::memcpy_h2d(d_sol[p], Sol_in[p], bytes[p], 0,
                                      enzo::target::FieldGroupIndex::kPotential);
      }
    }
    const Eint ret = MultigridSolverBatchDevice(num_patches, d_rhs.data(), d_sol.data(), TopDims_in,
                                                tol_in, max_iter);
    if (!enzo::target::unified_memory_compiled()) {
      for (Eint p = 0; p < num_patches; ++p) {
        enzo::device_pool::memcpy_d2h(Sol_in[p], d_sol[p], bytes[p], 0,
                                      enzo::target::FieldGroupIndex::kPotential);
        enzo::device_pool::free_device_slab(d_rhs[p], bytes[p]);
        enzo::device_pool::free_device_slab(d_sol[p], bytes[p]);
      }
    }
    return ret;
  }
#endif
#if !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  static constexpr Eint kMaxBatch = 16;
  const int max_t = enzo_omp::max_threads();
  if (max_t <= 1 || num_patches < 2 || num_patches > kMaxBatch) {
    Eint Rank = 3;
    for (Eint b = 0; b < num_patches; b++) {
      Eint td[MAX_DIMENSION] = {TopDims_in[b][0], TopDims_in[b][1], TopDims_in[b][2]};
      Real norm = Real(1.0e20), mean = norm;
      if (MultigridSolver(RHS_in[b], Sol_in[b], Rank, td, norm, mean, 0, tol_in[b], max_iter) ==
          FAIL)
        return FAIL;
    }
    return SUCCESS;
  }

  Eint Dims[kMaxBatch][MAX_DIMENSION][MAX_DEPTH];
  Eint Size[kMaxBatch][MAX_DEPTH];
  Eint Bottom[kMaxBatch];
  Real *RHS[kMaxBatch][MAX_DEPTH];
  Real *Solution[kMaxBatch][MAX_DEPTH];
  Real *defect[kMaxBatch][MAX_DEPTH];

  std::size_t total_ws = 0;
  for (Eint b = 0; b < num_patches; b++) {
    Size[b][0] = 1;
    for (Eint d = 0; d < 3; d++) {
      Dims[b][d][0] = TopDims_in[b][d];
      Size[b][0] *= Dims[b][d][0];
    }
    RHS[b][0] = RHS_in[b];
    Solution[b][0] = Sol_in[b];
    Eint dep = 0;
    while (dep + 1 < MAX_DEPTH) {
      Eint min_dim = 1000000;
      for (Eint d = 0; d < 3; d++) {
        Dims[b][d][dep + 1] = Dims[b][d][dep] / 2 + 1;
        if (Dims[b][d][dep + 1] < min_dim)
          min_dim = Dims[b][d][dep + 1];
      }
      if (min_dim < 4)
        break;
      dep++;
      Size[b][dep] = Dims[b][0][dep] * Dims[b][1][dep] * Dims[b][2][dep];
    }
    Bottom[b] = dep;
    if (Bottom[b] < 1) {
      // Fallback if any patch is too small for multigrid coarsening.
      Eint Rank = 3;
      for (Eint bb = 0; bb < num_patches; bb++) {
        Eint td[MAX_DIMENSION] = {TopDims_in[bb][0], TopDims_in[bb][1], TopDims_in[bb][2]};
        Real norm = Real(1.0e20), mean = norm;
        if (MultigridSolver(RHS_in[bb], Sol_in[bb], Rank, td, norm, mean, 0, tol_in[bb],
                            max_iter) == FAIL)
          return FAIL;
      }
      return SUCCESS;
    }
    for (Eint d = 0; d < Bottom[b]; d++) {
      total_ws +=
          static_cast<std::size_t>(Size[b][d]) + 2 * static_cast<std::size_t>(Size[b][d + 1]);
    }
  }

  static std::vector<Real> mg_batch_ws;
  if (mg_batch_ws.size() < total_ws)
    mg_batch_ws.resize(total_ws);
  Real *ws_ptr = mg_batch_ws.data();
  for (Eint b = 0; b < num_patches; b++) {
    for (Eint d = 0; d < Bottom[b]; d++) {
      defect[b][d] = ws_ptr;
      ws_ptr += Size[b][d];
      RHS[b][d + 1] = ws_ptr;
      ws_ptr += Size[b][d + 1];
      Solution[b][d + 1] = ws_ptr;
      ws_ptr += Size[b][d + 1];
    }
    // Pre-zero defect[b][0] boundary faces once.
    const Eint d1 = Dims[b][0][0], d2 = Dims[b][1][0], d3 = Dims[b][2][0];
    const Eint plane = d1 * d2;
    Real *def = defect[b][0];
    for (Eint j = 0; j < d2; j++) {
      for (Eint ii = 0; ii < d1; ii++) {
        def[j * d1 + ii] = 0.0;
        def[(d3 - 1) * plane + j * d1 + ii] = 0.0;
      }
    }
    for (Eint k = 1; k < d3 - 1; k++) {
      for (Eint ii = 0; ii < d1; ii++) {
        def[k * plane + ii] = 0.0;
        def[k * plane + (d2 - 1) * d1 + ii] = 0.0;
      }
      for (Eint j = 1; j < d2 - 1; j++) {
        def[k * plane + j * d1] = 0.0;
        def[k * plane + j * d1 + d1 - 1] = 0.0;
      }
    }
  }

  struct BatchLine {
    Eint b;
    Eint k;
    Eint j;
  };
  std::vector<BatchLine> fine_int_lines;
  std::vector<BatchLine> fine_all_lines;
  std::vector<BatchLine> coarse_int_lines;
  std::size_t n_fi = 0, n_fa = 0, n_ci = 0;
  for (Eint b = 0; b < num_patches; b++) {
    n_fi += static_cast<std::size_t>(Dims[b][2][0] - 2) * (Dims[b][1][0] - 2);
    n_fa += static_cast<std::size_t>(Dims[b][2][0]) * Dims[b][1][0];
    n_ci += static_cast<std::size_t>(Dims[b][2][1] - 2) * (Dims[b][1][1] - 2);
  }
  fine_int_lines.reserve(n_fi);
  fine_all_lines.reserve(n_fa);
  coarse_int_lines.reserve(n_ci);
  for (Eint b = 0; b < num_patches; b++) {
    const Eint d2 = Dims[b][1][0], d3 = Dims[b][2][0];
    for (Eint k = 1; k < d3 - 1; k++)
      for (Eint j = 1; j < d2 - 1; j++)
        fine_int_lines.push_back({b, k, j});
    for (Eint k = 0; k < d3; k++)
      for (Eint j = 0; j < d2; j++)
        fine_all_lines.push_back({b, k, j});
    const Eint cd2 = Dims[b][1][1], cd3 = Dims[b][2][1];
    for (Eint k = 1; k < cd3 - 1; k++)
      for (Eint j = 1; j < cd2 - 1; j++)
        coarse_int_lines.push_back({b, k, j});
  }
  Eint n_fine_int = static_cast<Eint>(fine_int_lines.size());
  Eint n_fine_all = static_cast<Eint>(fine_all_lines.size());
  Eint n_coarse_int = static_cast<Eint>(coarse_int_lines.size());

  const Real coef3 = Real(1.0) / Real(6.0);
  const Real r_coef3 = Real(0.52);
  const Real p_half = Real(0.5001);
  Eint Rank = 3;

  Real tol_check[kMaxBatch];
  bool active[kMaxBatch];
  for (Eint b = 0; b < num_patches; b++) {
    tol_check[b] = 2 * tol_in[b];
    active[b] = true;
  }
  bool any_active = true;
  Eint iter = 0;
  Eint repeat = 0;

  struct BatchAccum {
    double sq[kMaxBatch];
    double mean[kMaxBatch];
  };
  BatchAccum tacc[64];

#ifdef _OPENMP
#pragma omp parallel num_threads(max_t)
#endif
  {
#ifdef _OPENMP
    const int tid = omp_get_thread_num();
    const int nt = omp_get_num_threads();
#else
    const int tid = 0;
    const int nt = 1;
#endif
    auto relax_batch_0 = [&]() {
      for (Eint ipass = 0; ipass < 2; ipass++) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (Eint li = 0; li < n_fine_int; li++) {
          const Eint b = fine_int_lines[li].b;
          if (!active[b])
            continue;
          const Eint k = fine_int_lines[li].k;
          const Eint j = fine_int_lines[li].j;
          const Eint d1 = Dims[b][0][0], d2 = Dims[b][1][0], d3 = Dims[b][2][0];
          const Eint plane = d1 * d2;
          const Real h3 = Real(1.0) / (Real(d1 - 1) * Real(d2 - 1) * Real(d3 - 1));
          Real *__restrict__ sol = Solution[b][0];
          const Real *__restrict__ rhs = RHS[b][0];
          const Eint base = (k * d2 + j) * d1;
          const Eint istart = 1 + ((k + j + ipass) & 1);
#ifdef _OPENMP
#pragma omp simd
#endif
          for (Eint ii = istart; ii < d1 - 1; ii += 2) {
            const Eint idx = base + ii;
            sol[idx] = coef3 * (sol[idx - 1] + sol[idx + 1] + sol[idx - d1] + sol[idx + d1] +
                                sol[idx - plane] + sol[idx + plane] - h3 * rhs[idx]);
          }
        }
      }
    };

    auto norm_batch_0 = [&](bool inc_iter, bool inc_repeat) {
      double lsq[kMaxBatch], lmn[kMaxBatch];
      for (Eint b = 0; b < num_patches; b++) {
        lsq[b] = 0.0;
        lmn[b] = 0.0;
      }
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
      for (Eint li = 0; li < n_fine_all; li++) {
        const Eint b = fine_all_lines[li].b;
        if (!active[b])
          continue;
        const Eint k = fine_all_lines[li].k;
        const Eint j = fine_all_lines[li].j;
        const Eint d1 = Dims[b][0][0], d2 = Dims[b][1][0], d3 = Dims[b][2][0];
        const Eint plane = d1 * d2;
        const Real h3 = -Real(d1 - 1) * Real(d2 - 1) * Real(d3 - 1);
        const Real *sol = Solution[b][0];
        const Real *rhs = RHS[b][0];
        const Eint base = (k * d2 + j) * d1;
        const bool kj_in = (k > 0 && k < d3 - 1 && j > 0 && j < d2 - 1);
        if (kj_in) {
          lmn[b] += fabs(sol[base]) + fabs(sol[base + d1 - 1]);
          for (Eint ii = 1; ii < d1 - 1; ii++) {
            const Eint idx = base + ii;
            const Real s0 = sol[idx];
            lmn[b] += fabs(s0);
            const Real dv = h3 * (sol[idx - 1] + sol[idx + 1] + sol[idx - d1] + sol[idx + d1] +
                                  sol[idx - plane] + sol[idx + plane] - Real(6.0) * s0) +
                            rhs[idx];
            lsq[b] += static_cast<double>(dv) * static_cast<double>(dv);
          }
        } else {
          for (Eint ii = 0; ii < d1; ii++)
            lmn[b] += fabs(sol[base + ii]);
        }
      }
      for (Eint b = 0; b < num_patches; b++) {
        tacc[tid].sq[b] = lsq[b];
        tacc[tid].mean[b] = lmn[b];
      }
#ifdef _OPENMP
#pragma omp barrier
#pragma omp single
#endif
      {
        bool any = false;
        bool changed = false;
        for (Eint b = 0; b < num_patches; b++) {
          if (!active[b])
            continue;
          double ssq = 0.0, smn = 0.0;
          for (int t = 0; t < nt; t++) {
            ssq += tacc[t].sq[b];
            smn += tacc[t].mean[b];
          }
          const Real nm = static_cast<Real>(sqrt(ssq) / static_cast<double>(Size[b][0]));
          const Real mn = static_cast<Real>(smn / static_cast<double>(Size[b][0]));
          tol_check[b] = nm / mn;
          const bool still = (tol_check[b] > tol_in[b]);
          if (!still)
            changed = true;
          active[b] = still;
          if (still)
            any = true;
        }
        if (changed && any) {
          Eint w_fi = 0;
          for (Eint li = 0; li < n_fine_int; li++)
            if (active[fine_int_lines[li].b])
              fine_int_lines[w_fi++] = fine_int_lines[li];
          n_fine_int = w_fi;
          Eint w_fa = 0;
          for (Eint li = 0; li < n_fine_all; li++)
            if (active[fine_all_lines[li].b])
              fine_all_lines[w_fa++] = fine_all_lines[li];
          n_fine_all = w_fa;
          Eint w_ci = 0;
          for (Eint li = 0; li < n_coarse_int; li++)
            if (active[coarse_int_lines[li].b])
              coarse_int_lines[w_ci++] = coarse_int_lines[li];
          n_coarse_int = w_ci;
        }
        any_active = any;
        if (inc_iter)
          iter++;
        if (inc_repeat)
          repeat++;
      }
    };

    while (iter < max_iter && any_active) {
      for (Eint cyc = 0; cyc < NUM_CYCLES; cyc++) {
        for (Eint sm = 0; sm < PRE_SMOOTH; sm++)
          relax_batch_0();

        // Calc defect[b][0] across all active patches
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (Eint li = 0; li < n_fine_int; li++) {
          const Eint b = fine_int_lines[li].b;
          if (!active[b])
            continue;
          const Eint k = fine_int_lines[li].k;
          const Eint j = fine_int_lines[li].j;
          const Eint d1 = Dims[b][0][0], d2 = Dims[b][1][0], d3 = Dims[b][2][0];
          const Eint plane = d1 * d2;
          const Real h3 = -Real(d1 - 1) * Real(d2 - 1) * Real(d3 - 1);
          const Real *sol = Solution[b][0];
          const Real *rhs = RHS[b][0];
          Real *def = defect[b][0];
          const Eint base = (k * d2 + j) * d1;
          for (Eint ii = 1; ii < d1 - 1; ii++) {
            const Eint idx = base + ii;
            def[idx] = h3 * (sol[idx - 1] + sol[idx + 1] + sol[idx - d1] + sol[idx + d1] +
                             sol[idx - plane] + sol[idx + plane] - Real(6.0) * sol[idx]) +
                       rhs[idx];
          }
        }

        // Restrict defect[b][0] -> RHS[b][1] interior in parallel across all active patches
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (Eint li = 0; li < n_coarse_int; li++) {
          const Eint b = coarse_int_lines[li].b;
          if (!active[b])
            continue;
          const Eint k = coarse_int_lines[li].k;
          const Eint j = coarse_int_lines[li].j;
          const Eint sd1 = Dims[b][0][0], sd2 = Dims[b][1][0], sd3 = Dims[b][2][0];
          const Eint dd1 = Dims[b][0][1], dd2 = Dims[b][1][1], dd3 = Dims[b][2][1];
          const Real *src = defect[b][0];
          Real *dst = RHS[b][1];
          const Real fact1 = Real(sd1 - 1) / Real(dd1 - 1);
          const Real fact2 = Real(sd2 - 1) / Real(dd2 - 1);
          const Real fact3 = Real(sd3 - 1) / Real(dd3 - 1);
          const Eint splane = sd1 * sd2;
          const Eint dplane = dd1 * dd2;

          const Real z = Real(k) * fact3 + Real(0.5);
          const Eint k1 = static_cast<Eint>(z);
          const Real tmz = Real(k1 + 1) - z, tpz = z - Real(k1);
          const Real dzm = Real(0.5) * tmz * tmz, dzp = Real(0.5) * tpz * tpz;
          const Real dz0 = Real(1.0) - dzp - dzm;

          const Real y = Real(j) * fact2 + Real(0.5);
          const Eint j1 = static_cast<Eint>(y);
          const Real tmy = Real(j1 + 1) - y, tpy = y - Real(j1);
          const Real dym = Real(0.5) * tmy * tmy, dyp = Real(0.5) * tpy * tpy;
          const Real dy0 = Real(1.0) - dyp - dym;

          const Eint dbase = k * dplane + j * dd1;
          const Eint skm = (k1 - 1) * splane, sk0 = k1 * splane, skp = (k1 + 1) * splane;
          const Eint sjm = (j1 - 1) * sd1, sj0 = j1 * sd1, sjp = (j1 + 1) * sd1;

          for (Eint ii = 1; ii < dd1 - 1; ii++) {
            const Real x = Real(ii) * fact1 + Real(0.5);
            const Eint i1 = static_cast<Eint>(x);
            const Real tmx = Real(i1 + 1) - x, tpx = x - Real(i1);
            const Real dxm = Real(0.5) * tmx * tmx, dxp = Real(0.5) * tpx * tpx;
            const Real dx0 = Real(1.0) - dxp - dxm;

            const Real p_km = (src[skm + sjm + i1 - 1] * dxm + src[skm + sjm + i1] * dx0 +
                               src[skm + sjm + i1 + 1] * dxp) *
                                  dym +
                              (src[skm + sj0 + i1 - 1] * dxm + src[skm + sj0 + i1] * dx0 +
                               src[skm + sj0 + i1 + 1] * dxp) *
                                  dy0 +
                              (src[skm + sjp + i1 - 1] * dxm + src[skm + sjp + i1] * dx0 +
                               src[skm + sjp + i1 + 1] * dxp) *
                                  dyp;
            const Real p_k0 = (src[sk0 + sjm + i1 - 1] * dxm + src[sk0 + sjm + i1] * dx0 +
                               src[sk0 + sjm + i1 + 1] * dxp) *
                                  dym +
                              (src[sk0 + sj0 + i1 - 1] * dxm + src[sk0 + sj0 + i1] * dx0 +
                               src[sk0 + sj0 + i1 + 1] * dxp) *
                                  dy0 +
                              (src[sk0 + sjp + i1 - 1] * dxm + src[sk0 + sjp + i1] * dx0 +
                               src[sk0 + sjp + i1 + 1] * dxp) *
                                  dyp;
            const Real p_kp = (src[skp + sjm + i1 - 1] * dxm + src[skp + sjm + i1] * dx0 +
                               src[skp + sjm + i1 + 1] * dxp) *
                                  dym +
                              (src[skp + sj0 + i1 - 1] * dxm + src[skp + sj0 + i1] * dx0 +
                               src[skp + sj0 + i1 + 1] * dxp) *
                                  dy0 +
                              (src[skp + sjp + i1 - 1] * dxm + src[skp + sjp + i1] * dx0 +
                               src[skp + sjp + i1 + 1] * dxp) *
                                  dyp;
            dst[dbase + ii] = r_coef3 * (p_km * dzm + p_k0 * dz0 + p_kp * dzp);
          }
          dst[dbase] = src[sk0 + sj0];
          dst[dbase + dd1 - 1] = src[sk0 + sj0 + sd1 - 1];
        }

        // Complete RHS[b][1] boundary faces, zero Solution[b][1], and run coarse sub-V-cycles
        // concurrently across patches!
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (Eint b = 0; b < num_patches; b++) {
          if (!active[b])
            continue;
          const Eint sd1 = Dims[b][0][0], sd2 = Dims[b][1][0], sd3 = Dims[b][2][0];
          const Eint dd1 = Dims[b][0][1], dd2 = Dims[b][1][1], dd3 = Dims[b][2][1];
          const Real *src = defect[b][0];
          Real *dst = RHS[b][1];
          const Real fact1 = Real(sd1 - 1) / Real(dd1 - 1);
          const Real fact2 = Real(sd2 - 1) / Real(dd2 - 1);
          const Real fact3 = Real(sd3 - 1) / Real(dd3 - 1);
          const Eint splane = sd1 * sd2;
          const Eint dplane = dd1 * dd2;
          for (Eint k = 1; k < dd3 - 1; k++) {
            const Eint k1 = static_cast<Eint>(Real(k) * fact3 + Real(0.5));
            const Eint sk0 = k1 * splane;
            const Eint dbase0 = k * dplane;
            const Eint dbase1 = dbase0 + (dd2 - 1) * dd1;
            for (Eint ii = 0; ii < dd1; ii++) {
              Eint i1 = static_cast<Eint>(Real(ii) * fact1 + Real(0.5));
              if (i1 < 0)
                i1 = 0;
              if (i1 >= sd1)
                i1 = sd1 - 1;
              dst[dbase0 + ii] = src[sk0 + i1];
              dst[dbase1 + ii] = src[sk0 + (sd2 - 1) * sd1 + i1];
            }
          }
          for (Eint j = 0; j < dd2; j++) {
            Eint j1 = static_cast<Eint>(Real(j) * fact2 + Real(0.5));
            if (j1 < 0)
              j1 = 0;
            if (j1 >= sd2)
              j1 = sd2 - 1;
            const Eint dbase0 = j * dd1;
            const Eint dbase1 = (dd3 - 1) * dplane + dbase0;
            for (Eint ii = 0; ii < dd1; ii++) {
              Eint i1 = static_cast<Eint>(Real(ii) * fact1 + Real(0.5));
              if (i1 < 0)
                i1 = 0;
              if (i1 >= sd1)
                i1 = sd1 - 1;
              dst[dbase0 + ii] = src[j1 * sd1 + i1];
              dst[dbase1 + ii] = src[(sd3 - 1) * splane + j1 * sd1 + i1];
            }
          }
          for (Eint ii = 0; ii < Size[b][1]; ii++)
            Solution[b][1][ii] = 0;

          const Eint bot = Bottom[b];
          for (Eint dep = 1; dep < bot; dep++) {
            for (Eint sm = 0; sm < PRE_SMOOTH; sm++)
              FORTRAN_NAME(mg_relax)(Solution[b][dep], RHS[b][dep], &Rank, &Dims[b][0][dep],
                                     &Dims[b][1][dep], &Dims[b][2][dep]);
            Real dummy_norm = 0.0;
            FORTRAN_NAME(mg_calc_defect)(Solution[b][dep], RHS[b][dep], defect[b][dep], &Rank,
                                         &Dims[b][0][dep], &Dims[b][1][dep], &Dims[b][2][dep],
                                         &dummy_norm);
            FORTRAN_NAME(mg_restrict)(defect[b][dep], RHS[b][dep + 1], &Rank, &Dims[b][0][dep],
                                      &Dims[b][1][dep], &Dims[b][2][dep], &Dims[b][0][dep + 1],
                                      &Dims[b][1][dep + 1], &Dims[b][2][dep + 1]);
            for (Eint ii = 0; ii < Size[b][dep + 1]; ii++)
              Solution[b][dep + 1][ii] = 0;
          }
          for (Eint sm = 0; sm < 3 * PRE_SMOOTH; sm++)
            FORTRAN_NAME(mg_relax)(Solution[b][bot], RHS[b][bot], &Rank, &Dims[b][0][bot],
                                   &Dims[b][1][bot], &Dims[b][2][bot]);
          for (Eint dep = bot - 1; dep >= 1; dep--) {
            FORTRAN_NAME(mg_prolong)(Solution[b][dep + 1], defect[b][dep], &Rank,
                                     &Dims[b][0][dep + 1], &Dims[b][1][dep + 1],
                                     &Dims[b][2][dep + 1], &Dims[b][0][dep], &Dims[b][1][dep],
                                     &Dims[b][2][dep]);
            for (Eint ii = 0; ii < Size[b][dep]; ii++)
              Solution[b][dep][ii] += defect[b][dep][ii];
            for (Eint sm = 0; sm < POST_SMOOTH; sm++)
              FORTRAN_NAME(mg_relax)(Solution[b][dep], RHS[b][dep], &Rank, &Dims[b][0][dep],
                                     &Dims[b][1][dep], &Dims[b][2][dep]);
          }
        }

        // Parallel prolong_add into Solution[b][0] across all active patches
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (Eint li = 0; li < n_fine_all; li++) {
          const Eint b = fine_all_lines[li].b;
          if (!active[b])
            continue;
          const Eint k = fine_all_lines[li].k;
          const Eint j = fine_all_lines[li].j;
          const Eint sd1 = Dims[b][0][1], sd2 = Dims[b][1][1], sd3 = Dims[b][2][1];
          const Eint dd1 = Dims[b][0][0], dd2 = Dims[b][1][0], dd3 = Dims[b][2][0];
          const Real *src = Solution[b][1];
          Real *dst = Solution[b][0];
          const Real fact1 = Real(sd1 - 1) / Real(dd1 - 1);
          const Real fact2 = Real(sd2 - 1) / Real(dd2 - 1);
          const Real fact3 = Real(sd3 - 1) / Real(dd3 - 1);
          const Real edge1 = Real(sd1) - p_half;
          const Real edge2 = Real(sd2) - p_half;
          const Real edge3 = Real(sd3) - p_half;
          const Eint splane = sd1 * sd2;
          const Eint dplane = dd1 * dd2;

          const Real z = enzo::min(enzo::max(Real(k) * fact3 + Real(0.5), p_half), edge3);
          const Eint k1 = static_cast<Eint>(z + Real(0.5)) - 1;
          const Real dz = Real(k1 + 1) + Real(0.5) - z;
          const Real om_dz = Real(1.0) - dz;

          const Real y = enzo::min(enzo::max(Real(j) * fact2 + Real(0.5), p_half), edge2);
          const Eint j1 = static_cast<Eint>(y + Real(0.5)) - 1;
          const Real dy = Real(j1 + 1) + Real(0.5) - y;
          const Real om_dy = Real(1.0) - dy;

          const Eint dbase = k * dplane + j * dd1;
          const Eint s00 = k1 * splane + j1 * sd1;
          const Eint s01 = s00 + sd1;
          const Eint s10 = s00 + splane;
          const Eint s11 = s01 + splane;

          for (Eint ii = 0; ii < dd1; ii++) {
            const Real x = enzo::min(enzo::max(Real(ii) * fact1 + Real(0.5), p_half), edge1);
            const Eint i1 = static_cast<Eint>(x + Real(0.5)) - 1;
            const Real dx = Real(i1 + 1) + Real(0.5) - x;
            const Real om_dx = Real(1.0) - dx;

            const Real w00 = (src[s00 + i1] * dx + src[s00 + i1 + 1] * om_dx) * dy +
                             (src[s01 + i1] * dx + src[s01 + i1 + 1] * om_dx) * om_dy;
            const Real w10 = (src[s10 + i1] * dx + src[s10 + i1 + 1] * om_dx) * dy +
                             (src[s11 + i1] * dx + src[s11 + i1 + 1] * om_dx) * om_dy;
            dst[dbase + ii] += w00 * dz + w10 * om_dz;
          }
        }

        for (Eint sm = 0; sm < POST_SMOOTH; sm++)
          relax_batch_0();
      }

      norm_batch_0(true, false);
    }

    while (repeat < 200 && any_active) {
      relax_batch_0();
      norm_batch_0(false, true);
    }
  }

  for (Eint b = 0; b < num_patches; b++) {
    if (tol_check[b] > tol_in[b]) {
      ENZO_VFAIL("Too many iterations ({}): tol={:g}, check={:g}\n", iter, tol_in[b], tol_check[b])
    }
  }
  return SUCCESS;
#else
  Eint Rank = 3;
  for (Eint b = 0; b < num_patches; b++) {
    Eint td[MAX_DIMENSION] = {TopDims_in[b][0], TopDims_in[b][1], TopDims_in[b][2]};
    Real norm = Real(1.0e20), mean = norm;
    if (MultigridSolver(RHS_in[b], Sol_in[b], Rank, td, norm, mean, 0, tol_in[b], max_iter) == FAIL)
      return FAIL;
  }
  return SUCCESS;
#endif
}
