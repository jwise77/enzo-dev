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
#include <mutex>
#include <unordered_map>
#include <vector>
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__clang__) && defined(__unix__)
#include <dlfcn.h>
#endif
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "EnzoBoxGeometry.h"
#include "PotentialBatchTypes.h"

/* function prototypes */

extern "C" void FORTRAN_NAME(mg_restrict)(Real *source, Real *dest, int *ndim, int *sdim1,
                                          int *sdim2, int *sdim3, int *ddim1, int *ddim2,
                                          int *ddim3);
extern "C" void FORTRAN_NAME(mg_prolong)(Real *source, Real *dest, int *ndim, int *sdim1,
                                         int *sdim2, int *sdim3, int *ddim1, int *ddim2,
                                         int *ddim3);
extern "C" void FORTRAN_NAME(mg_prolong2)(Real *source, Real *dest, int *ndim, int *sdim1,
                                          int *sdim2, int *sdim3, int *ddim1, int *ddim2,
                                          int *ddim3);
extern "C" void FORTRAN_NAME(mg_calc_defect)(Real *solution, Real *rhs, Real *defect, int *ndim,
                                             int *sdim1, int *sdim2, int *sdim3, Real *norm);
extern "C" void FORTRAN_NAME(mg_relax)(Real *solution, Real *rhs, int *ndim, int *sdim1, int *sdim2,
                                       int *sdim3);

#define MAX_DEPTH 100
#define PRE_SMOOTH 2
#define POST_SMOOTH 3
#define NUM_CYCLES 1

namespace {

inline constexpr int kMaxGpuMGDepth = 16;

struct MGFastDiv {
  std::uint32_t m = 0;
  std::uint32_t sh = 0;
};

struct MGDevicePatchDesc {
  int bottom = 0;
  int fine_bottom = 0;
  int active = 1;
  int has_shell_overlap = 0;
  int pot_dest_idx = -1;
  Real tol = Real(0.0);
  Real inv_size0 = Real(0.0);
  int dims[kMaxGpuMGDepth][3];
  int size[kMaxGpuMGDepth];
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
  int num_light_shell = 0;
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
  int *light_shell_patches = nullptr;
  int *heavy_patches = nullptr;
  int *persist_patches = nullptr;
  int persist_beg[128] = {};
  int persist_shell_end[128] = {};
  int persist_all_end[128] = {};
  int work_idx[32] = {};
  int team_cur_k[128] = {};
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
#define ENZO_MG_NOINLINE [[gnu::noinline]]
#else
#define ENZO_MG_ALWAYS_INLINE inline
#define ENZO_MG_NOINLINE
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

template <bool CoherentL2 = false, typename IdxT = int>
ENZO_MG_ALWAYS_INLINE void mg_rbgs_cell_3d(Real *__restrict__ sol, const Real *__restrict__ rhs,
                                           IdxT idx, IdxT d1, IdxT plane, Real h3,
                                           Real coef3) noexcept {
  const Real val =
      coef3 *
      (mg_load_val<CoherentL2>(&sol[idx - 1]) + mg_load_val<CoherentL2>(&sol[idx + 1]) +
       mg_load_val<CoherentL2>(&sol[idx - d1]) + mg_load_val<CoherentL2>(&sol[idx + d1]) +
       mg_load_val<CoherentL2>(&sol[idx - plane]) + mg_load_val<CoherentL2>(&sol[idx + plane]) -
       h3 * mg_load_val<CoherentL2>(&rhs[idx]));
  mg_store_val<CoherentL2>(&sol[idx], val);
}

template <bool CoherentL2 = false, typename IdxT = int>
ENZO_MG_ALWAYS_INLINE Real mg_defect_cell_3d(const Real *__restrict__ sol,
                                             const Real *__restrict__ rhs, IdxT idx, IdxT d1,
                                             IdxT plane, Real h3_neg) noexcept {
  return h3_neg *
             (mg_load_val<CoherentL2>(&sol[idx - 1]) + mg_load_val<CoherentL2>(&sol[idx + 1]) +
              mg_load_val<CoherentL2>(&sol[idx - d1]) + mg_load_val<CoherentL2>(&sol[idx + d1]) +
              mg_load_val<CoherentL2>(&sol[idx - plane]) +
              mg_load_val<CoherentL2>(&sol[idx + plane]) -
              Real(6.0) * mg_load_val<CoherentL2>(&sol[idx])) +
         mg_load_val<CoherentL2>(&rhs[idx]);
}

template <bool CoherentL2 = false, typename IdxT = int>
ENZO_MG_ALWAYS_INLINE Real mg_trilinear_interp_3d(const Real *__restrict__ src, IdxT s00, IdxT s01,
                                                  IdxT s10, IdxT s11, Real dx, Real om_dx, Real dy,
                                                  Real om_dy, Real dz, Real om_dz) noexcept {
  const Real w00 =
      (mg_load_val<CoherentL2>(&src[s00]) * dx + mg_load_val<CoherentL2>(&src[s00 + 1]) * om_dx) *
          dy +
      (mg_load_val<CoherentL2>(&src[s01]) * dx + mg_load_val<CoherentL2>(&src[s01 + 1]) * om_dx) *
          om_dy;
  const Real w10 =
      (mg_load_val<CoherentL2>(&src[s10]) * dx + mg_load_val<CoherentL2>(&src[s10 + 1]) * om_dx) *
          dy +
      (mg_load_val<CoherentL2>(&src[s11]) * dx + mg_load_val<CoherentL2>(&src[s11 + 1]) * om_dx) *
          om_dy;
  return w00 * dz + w10 * om_dz;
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
  const auto s = [&](int sidx) noexcept -> Real { return mg_load_val<CoherentL2>(&src[sidx]); };

  Real acc = Real(0.0);
  ENZO_MG_NO_UNROLL
  for (int dk = -1; dk <= 1; ++dk) {
    const Real wz = (dk < 0) ? dzm : ((dk == 0) ? dz0 : dzp);
    const int sk = (k1 + dk) * splane;
    const Real rm =
        s(sk + sjm + i1 - 1) * dxm + s(sk + sjm + i1) * dx0 + s(sk + sjm + i1 + 1) * dxp;
    const Real r0 =
        s(sk + sj0 + i1 - 1) * dxm + s(sk + sj0 + i1) * dx0 + s(sk + sj0 + i1 + 1) * dxp;
    const Real rp =
        s(sk + sjp + i1 - 1) * dxm + s(sk + sjp + i1) * dx0 + s(sk + sjp + i1 + 1) * dxp;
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
  return mg_trilinear_interp_3d<CoherentL2>(src, s00, s01, s10, s11, dx, om_dx, dy, om_dy, dz,
                                            om_dz);
}

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__clang__) && !defined(GRAVITY_4S) && \
    !defined(GRAVITY_6S)

ENZO_MG_ALWAYS_INLINE void mg_relax_rbgs_cell_div_3d(const MGDevicePatchDesc &pd, int dep,
                                                     int ipass, int c, Real coef3) noexcept {
  const int d1 = pd.dims[dep][0];
  const int d2 = pd.dims[dep][1];
  const int d3 = pd.dims[dep][2];
  const int nx = d1 - 2;
  const int ny = d2 - 2;
  const int nz = d3 - 2;
  const int hx = (nx + 1) / 2;
  const int nhalf = hx * ny * nz;
  if (c >= nhalf) {
    return;
  }
  int ih = 0, jj = 0, kk = 0;
  enzo::geo::unflatten_3d_plane(c, hx, hx * ny, ih, jj, kk);
  const int k = kk + 1;
  const int j = jj + 1;
  const int i = 1 + (((1 + j + k) ^ ipass) & 1) + 2 * ih;
  if (i < d1 - 1) {
    const int plane = d1 * d2;
    mg_rbgs_cell_3d(pd.sol[dep], pd.rhs[dep], static_cast<int>(k * plane + j * d1 + i),
                    static_cast<int>(d1), static_cast<int>(plane), pd.h3[dep], coef3);
  }
}

ENZO_MG_ALWAYS_INLINE void mg_defect_cell_div_3d(const MGDevicePatchDesc &pd, int dep,
                                                 int idx) noexcept {
  const int d1 = pd.dims[dep][0];
  const int d2 = pd.dims[dep][1];
  const int d3 = pd.dims[dep][2];
  const int plane = d1 * d2;
  int i = 0, j = 0, k = 0;
  enzo::geo::unflatten_3d_plane(idx, d1, plane, i, j, k);
  pd.def[dep][idx] =
      (i > 0 && i < d1 - 1 && j > 0 && j < d2 - 1 && k > 0 && k < d3 - 1)
          ? mg_defect_cell_3d(pd.sol[dep], pd.rhs[dep], static_cast<int>(idx), static_cast<int>(d1),
                              static_cast<int>(plane), pd.h3_neg[dep])
          : Real(0.0);
}

ENZO_MG_ALWAYS_INLINE void mg_restrict_cell_div_3d(const MGDevicePatchDesc &pd, int dep,
                                                   int c) noexcept {
  const int dd1 = pd.dims[dep + 1][0];
  const int dd2 = pd.dims[dep + 1][1];
  const int dd3 = pd.dims[dep + 1][2];
  const int dplane = dd1 * dd2;
  int i = 0, j = 0, k = 0;
  enzo::geo::unflatten_3d_plane(c, dd1, dplane, i, j, k);
  pd.rhs[dep + 1][c] = mg_restrict_point_3d(
      pd.def[dep], static_cast<int>(pd.dims[dep][0]), static_cast<int>(pd.dims[dep][1]),
      static_cast<int>(pd.dims[dep][2]), static_cast<int>(dd1), static_cast<int>(dd2),
      static_cast<int>(dd3), pd.fact_r[dep], static_cast<int>(i), static_cast<int>(j),
      static_cast<int>(k));
  pd.sol[dep + 1][c] = Real(0.0);
}

ENZO_MG_ALWAYS_INLINE void mg_prolong_add_cell_div_3d(const MGDevicePatchDesc &pd, int dep,
                                                      int c) noexcept {
  const int dd1 = pd.dims[dep][0];
  const int dd2 = pd.dims[dep][1];
  const int dplane = dd1 * dd2;
  int i = 0, j = 0, k = 0;
  enzo::geo::unflatten_3d_plane(c, dd1, dplane, i, j, k);
  pd.sol[dep][c] += mg_prolong_point_3d(
      pd.sol[dep + 1], static_cast<int>(pd.dims[dep + 1][0]), static_cast<int>(pd.dims[dep + 1][1]),
      static_cast<int>(pd.dims[dep + 1][2]), pd.fact_p[dep], static_cast<int>(i),
      static_cast<int>(j), static_cast<int>(k));
}

ENZO_MG_ALWAYS_INLINE void mg_norm_accum_cell_div_3d(const MGDevicePatchDesc &pd, int idx,
                                                     Real &lsq, Real &lmn) noexcept {
  const int d1 = pd.dims[0][0];
  const int d2 = pd.dims[0][1];
  const int d3 = pd.dims[0][2];
  const int plane = d1 * d2;
  const Real *sol = pd.sol[0];
  const Real *rhs = pd.rhs[0];
  lmn += enzo::abs(sol[idx]);
  int i = 0, j = 0, k = 0;
  enzo::geo::unflatten_3d_plane(idx, d1, plane, i, j, k);
  if (i > 0 && i < d1 - 1 && j > 0 && j < d2 - 1 && k > 0 && k < d3 - 1) {
    const Real dv = mg_defect_cell_3d(sol, rhs, static_cast<int>(idx), static_cast<int>(d1),
                                      static_cast<int>(plane), pd.h3_neg[0]);
    lsq += dv * dv;
  }
}

ENZO_MG_ALWAYS_INLINE void mg_team_sync() noexcept {
#if defined(__NVPTX__)
  __syncthreads();
#elif defined(__AMDGCN__)
  __builtin_amdgcn_s_barrier();
#else
#ifdef _OPENMP
#pragma omp barrier
#endif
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

ENZO_MG_ALWAYS_INLINE void mg_fdiv_unflatten_3d(int flat, int d1, int plane, const MGFastDiv &fd1,
                                                const MGFastDiv &fpl, int &i, int &j,
                                                int &k) noexcept {
  k = mg_fdiv_q(flat, fpl);
  const int rem = flat - k * plane;
  j = mg_fdiv_q(rem, fd1);
  i = rem - j * d1;
}

template <bool CoherentL2 = false>
ENZO_MG_ALWAYS_INLINE void mg_relax_gs_point_fdiv_3d(const MGDevicePatchDesc &pd, int dep,
                                                     int ipass, int c, Real coef3) noexcept {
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
    mg_rbgs_cell_3d<CoherentL2>(pd.sol[dep], pd.rhs[dep], k * plane + j * d1 + i, d1, plane,
                                pd.h3[dep], coef3);
  }
}

template <bool CoherentL2 = false>
ENZO_MG_ALWAYS_INLINE void mg_defect_cell_fdiv_3d(const MGDevicePatchDesc &pd, int dep,
                                                  int idx) noexcept {
  const int d1 = static_cast<int>(pd.dims[dep][0]);
  const int d2 = static_cast<int>(pd.dims[dep][1]);
  const int d3 = static_cast<int>(pd.dims[dep][2]);
  const int plane = d1 * d2;
  int i = 0, j = 0, k = 0;
  mg_fdiv_unflatten_3d(idx, d1, plane, pd.fd_d1[dep], pd.fd_pl[dep], i, j, k);
  const Real dval =
      (k > 0 && k < d3 - 1 && j > 0 && j < d2 - 1 && i > 0 && i < d1 - 1)
          ? mg_defect_cell_3d<CoherentL2>(pd.sol[dep], pd.rhs[dep], idx, d1, plane, pd.h3_neg[dep])
          : Real(0.0);
  mg_store_val<CoherentL2>(&pd.def[dep][idx], dval);
}

template <bool CoherentL2 = false>
ENZO_MG_ALWAYS_INLINE void mg_restrict_cell_fdiv_3d(const MGDevicePatchDesc &pd, int dep,
                                                    int c) noexcept {
  const int sd1 = static_cast<int>(pd.dims[dep][0]);
  const int sd2 = static_cast<int>(pd.dims[dep][1]);
  const int sd3 = static_cast<int>(pd.dims[dep][2]);
  const int dd1 = static_cast<int>(pd.dims[dep + 1][0]);
  const int dd2 = static_cast<int>(pd.dims[dep + 1][1]);
  const int dd3 = static_cast<int>(pd.dims[dep + 1][2]);
  const int dplane = dd1 * dd2;
  int i = 0, j = 0, k = 0;
  mg_fdiv_unflatten_3d(c, dd1, dplane, pd.fd_d1[dep + 1], pd.fd_pl[dep + 1], i, j, k);
  mg_store_val<CoherentL2>(&pd.rhs[dep + 1][c],
                           mg_restrict_point_3d<CoherentL2>(pd.def[dep], sd1, sd2, sd3, dd1, dd2,
                                                            dd3, pd.fact_r[dep], i, j, k));
  mg_store_val<CoherentL2>(&pd.sol[dep + 1][c], Real(0.0));
}

template <bool CoherentL2 = false>
ENZO_MG_ALWAYS_INLINE void mg_prolong_add_cell_fdiv_3d(const MGDevicePatchDesc &pd, int dep,
                                                       int c) noexcept {
  const int sd1 = static_cast<int>(pd.dims[dep + 1][0]);
  const int sd2 = static_cast<int>(pd.dims[dep + 1][1]);
  const int sd3 = static_cast<int>(pd.dims[dep + 1][2]);
  const int dd1 = static_cast<int>(pd.dims[dep][0]);
  const int dd2 = static_cast<int>(pd.dims[dep][1]);
  const int dplane = dd1 * dd2;
  int i = 0, j = 0, k = 0;
  mg_fdiv_unflatten_3d(c, dd1, dplane, pd.fd_d1[dep], pd.fd_pl[dep], i, j, k);
  Real *__restrict__ dst = pd.sol[dep];
  mg_store_val<CoherentL2>(
      &dst[c],
      mg_load_val<CoherentL2>(&dst[c]) +
          mg_prolong_point_3d<CoherentL2>(pd.sol[dep + 1], sd1, sd2, sd3, pd.fact_p[dep], i, j, k));
}

template <bool CoherentL2 = false>
ENZO_MG_ALWAYS_INLINE void mg_relax_1d_slice(const MGDevicePatchDesc &pd, int dep, int ipass,
                                             std::uint32_t flo, std::uint32_t fhi, int tid,
                                             int stride) noexcept {
  const int d1 = static_cast<int>(pd.dims[dep][0]);
  const int d2 = static_cast<int>(pd.dims[dep][1]);
  const int d3 = static_cast<int>(pd.dims[dep][2]);
  if (d1 <= 2 || d2 <= 2 || d3 <= 2) {
    return;
  }
  const int nx = d1 - 2;
  const int ny = d2 - 2;
  const int hx = (nx + 1) >> 1;
  const int hxy = hx * ny;
  const int plane = d1 * d2;
  const int nhalf = pd.nhalf[dep];
  const int c_lo = mg_frac_idx(nhalf, flo);
  const int c_hi = mg_frac_idx(nhalf, fhi);
  const MGFastDiv fhxy = pd.fd_hxy[dep];
  const MGFastDiv fhx = pd.fd_hx[dep];
  Real *__restrict__ sol = pd.sol[dep];
  const Real *__restrict__ rhs = pd.rhs[dep];
  const Real h3 = pd.h3[dep];
  const Real coef3 = Real(1.0) / Real(6.0);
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
    ENZO_MG_NO_UNROLL
    for (int idx = c_lo + tid; idx < c_hi; idx += stride) {
      mg_defect_cell_fdiv_3d<CoherentL2>(pd, dep, idx);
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
      int ii = 0, jj = 0, kk = 0;
      mg_fdiv_unflatten_3d(c, nx, nxy, fnx, fnxy, ii, jj, kk);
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
  const MGFastDiv fd1 = pd.fd_d1[dep + 1];
  const MGFastDiv fpl = pd.fd_pl[dep + 1];
  const Real *__restrict__ def_src = pd.def[dep];
  Real *__restrict__ rhs_dst = pd.rhs[dep + 1];
  Real *__restrict__ sol_dst = pd.sol[dep + 1];
  const Real *fact = pd.fact_r[dep];
  ENZO_MG_NO_UNROLL
  for (int c = c_lo + tid; c < c_hi; c += stride) {
    int i = 0, j = 0, k = 0;
    mg_fdiv_unflatten_3d(c, dd1, dplane, fd1, fpl, i, j, k);
    mg_store_val<CoherentL2>(
        &rhs_dst[c], mg_restrict_point_3d<CoherentL2>(def_src, sd1, sd2, sd3, dd1, dd2, dd3, fact,
                                                      i, j, k));
    mg_store_val<CoherentL2>(&sol_dst[c], Real(0.0));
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
  const MGFastDiv fd1 = pd.fd_d1[dep];
  const MGFastDiv fpl = pd.fd_pl[dep];
  const Real *__restrict__ src = pd.sol[dep + 1];
  Real *__restrict__ dst = pd.sol[dep];
  const Real *fact = pd.fact_p[dep];
  ENZO_MG_NO_UNROLL
  for (int c = c_lo + tid; c < c_hi; c += stride) {
    int i = 0, j = 0, k = 0;
    mg_fdiv_unflatten_3d(c, dd1, dplane, fd1, fpl, i, j, k);
    mg_store_val<CoherentL2>(
        &dst[c], mg_load_val<CoherentL2>(&dst[c]) +
                     mg_prolong_point_3d<CoherentL2>(src, sd1, sd2, sd3, fact, i, j, k));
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
    int i = 0, j = 0, k = 0;
    mg_fdiv_unflatten_3d(idx, d1, plane, fd1, fpl, i, j, k);
    if (k > 0 && k < d3 - 1 && j > 0 && j < d2 - 1 && i > 0 && i < d1 - 1) {
      const Real dv = mg_defect_cell_3d<CoherentL2>(sol, rhs, idx, d1, plane, h3_neg);
      loc_sq += dv * dv;
    }
  }
  out_sq = loc_sq;
  out_mn = loc_mn;
}

template <bool CoherentL2 = false, int kFuseMode = 0>
// kFuseMode: 0 = smooth only, 1 = smooth + fused dep=0 defect, 2 = smooth + fused dep=0 norm
ENZO_MG_ALWAYS_INLINE void mg_relax_wavefront_sweeps(const MGDevicePatchDesc &pd, int dep,
                                                     int nsweeps, bool zero_bdy, int tid,
                                                     int stride, Real &out_sq,
                                                     Real &out_mn) noexcept {
  const int d1 = static_cast<int>(pd.dims[dep][0]);
  const int d2 = static_cast<int>(pd.dims[dep][1]);
  const int d3 = static_cast<int>(pd.dims[dep][2]);
  const int nx = d1 - 2;
  const int ny = d2 - 2;
  const int nz = d3 - 2;
  if (nx <= 0 || ny <= 0 || nz <= 0) {
    return;
  }
  const int hx = (nx + 1) >> 1;
  const int hxy = hx * ny;
  const int nxy = nx * ny;
  const int plane = d1 * d2;
  const MGFastDiv fhx = pd.fd_hx[dep];
  const MGFastDiv fnx = pd.fd_nx[dep];
  const MGFastDiv fd1 = pd.fd_d1[dep];
  Real *__restrict__ sol = pd.sol[dep];
  const Real *__restrict__ rhs = pd.rhs[dep];
  Real *__restrict__ def = (kFuseMode == 1) ? pd.def[dep] : nullptr;
  const Real h3 = pd.h3[dep];
  const Real h3_neg = pd.h3_neg[dep];
  const Real coef3 = Real(1.0) / Real(6.0);

  Real loc_sq = Real(0.0);
  Real loc_mn = Real(0.0);

  if constexpr (kFuseMode == 1) {
    if (zero_bdy) {
      // Zero k=0 and k=d3-1 boundary planes up front.
      const int last_off = (d3 - 1) * plane;
      ENZO_MG_NO_UNROLL
      for (int p = tid; p < plane; p += stride) {
        mg_store_val<CoherentL2>(&def[p], Real(0.0));
        mg_store_val<CoherentL2>(&def[last_off + p], Real(0.0));
      }
    }
  } else if constexpr (kFuseMode == 2) {
    // Accumulate |sol| on k=0 and k=d3-1 boundary planes.
    const int last_off = (d3 - 1) * plane;
    ENZO_MG_NO_UNROLL
    for (int p = tid; p < plane; p += stride) {
      loc_mn += enzo::abs(mg_load_val<CoherentL2>(&sol[p])) +
                enzo::abs(mg_load_val<CoherentL2>(&sol[last_off + p]));
    }
  }

  const int extra_tail = (kFuseMode != 0) ? 1 : 0;
  const int max_step = nz + 3 * (nsweeps - 1) + 1 + extra_tail;
  ENZO_MG_NO_UNROLL
  for (int step_k = 1; step_k <= max_step; ++step_k) {
    // Phase 0 (Red): update planes k = step_k - 3*s in [1, nz] simultaneously (L1-resident).
    int ks_r[4];
    int n_r = 0;
    for (int s = 0; s < nsweeps; ++s) {
      const int k = step_k - 3 * s;
      if (k >= 1 && k <= nz) {
        ks_r[n_r++] = k;
      }
    }
    if (n_r > 0) {
      const int tot_r = n_r * hxy;
      ENZO_MG_NO_UNROLL
      for (int c = tid; c < tot_r; c += stride) {
        int pslot = 0;
        int c2d = c;
        while (c2d >= hxy) {
          c2d -= hxy;
          ++pslot;
        }
        const int k = ks_r[pslot];
        const int jj = mg_fdiv_q(c2d, fhx);
        const int ih = c2d - jj * hx;
        const int j = jj + 1;
        const int i = 1 + ((1 + j + k) & 1) + 2 * ih;
        if (i < d1 - 1) {
          mg_rbgs_cell_3d<CoherentL2>(sol, rhs, k * plane + j * d1 + i, d1, plane, h3, coef3);
        }
      }
      mg_team_sync();
    }

    // Phase 1 (Black): update planes k = (step_k - 1) - 3*s in [1, nz] simultaneously.
    int ks_b[4];
    int n_b = 0;
    for (int s = 0; s < nsweeps; ++s) {
      const int k = (step_k - 1) - 3 * s;
      if (k >= 1 && k <= nz) {
        ks_b[n_b++] = k;
      }
    }
    if (n_b > 0) {
      const int tot_b = n_b * hxy;
      ENZO_MG_NO_UNROLL
      for (int c = tid; c < tot_b; c += stride) {
        int pslot = 0;
        int c2d = c;
        while (c2d >= hxy) {
          c2d -= hxy;
          ++pslot;
        }
        const int k = ks_b[pslot];
        const int jj = mg_fdiv_q(c2d, fhx);
        const int ih = c2d - jj * hx;
        const int j = jj + 1;
        const int i = 1 + (((1 + j + k) ^ 1) & 1) + 2 * ih;
        if (i < d1 - 1) {
          mg_rbgs_cell_3d<CoherentL2>(sol, rhs, k * plane + j * d1 + i, d1, plane, h3, coef3);
        }
      }
      mg_team_sync();
    }

    // Fused L1-hot defect (kFuseMode == 1) or norm (kFuseMode == 2) on completed plane k_fin.
    if constexpr (kFuseMode == 1 || kFuseMode == 2) {
      const int k_fin = step_k - 3 * (nsweeps - 1) - 2;
      if (k_fin >= 1 && k_fin <= nz) {
        const int kbase = k_fin * plane;
        if constexpr (kFuseMode == 1) {
          if (zero_bdy) {
            ENZO_MG_NO_UNROLL
            for (int p = tid; p < plane; p += stride) {
              const int j = mg_fdiv_q(p, fd1);
              const int i = p - j * d1;
              const int idx = kbase + p;
              const Real dv = (j > 0 && j < d2 - 1 && i > 0 && i < d1 - 1)
                                  ? mg_defect_cell_3d<CoherentL2>(sol, rhs, idx, d1, plane, h3_neg)
                                  : Real(0.0);
              mg_store_val<CoherentL2>(&def[idx], dv);
            }
          } else {
            ENZO_MG_NO_UNROLL
            for (int c = tid; c < nxy; c += stride) {
              const int jj = mg_fdiv_q(c, fnx);
              const int ii = c - jj * nx;
              const int idx = kbase + (jj + 1) * d1 + (ii + 1);
              mg_store_val<CoherentL2>(
                  &def[idx], mg_defect_cell_3d<CoherentL2>(sol, rhs, idx, d1, plane, h3_neg));
            }
          }
        } else {
          ENZO_MG_NO_UNROLL
          for (int p = tid; p < plane; p += stride) {
            const int idx = kbase + p;
            loc_mn += enzo::abs(mg_load_val<CoherentL2>(&sol[idx]));
            const int j = mg_fdiv_q(p, fd1);
            const int i = p - j * d1;
            if (j > 0 && j < d2 - 1 && i > 0 && i < d1 - 1) {
              const Real dv = mg_defect_cell_3d<CoherentL2>(sol, rhs, idx, d1, plane, h3_neg);
              loc_sq += dv * dv;
            }
          }
        }
      }
    }
  }
  if constexpr (kFuseMode == 2) {
    out_sq = loc_sq;
    out_mn = loc_mn;
  }
}

template <bool CoherentL2 = false, bool FuseTopNorm = false>
ENZO_MG_ALWAYS_INLINE bool mg_team_sub_vcycle(const MGDevicePatchDesc &pd, int start_dep,
                                              bool zero_bdy, int tid, int actual_nth,
                                              Real &out_sq, Real &out_mn) noexcept {
  const int bot = static_cast<int>(pd.bottom);
  const bool use_wf0 =
      (start_dep == 0 && bot > 0 && pd.size[0] >= 16384 &&
       (pd.dims[0][0] - 2) * (pd.dims[0][1] - 2) >= 256 && pd.dims[0][2] >= 12);
  Real dummy_sq = Real(0.0);
  Real dummy_mn = Real(0.0);
  ENZO_MG_NO_UNROLL
  for (int dep = start_dep; dep <= bot; ++dep) {
    bool did_defect = false;
    if (dep == bot && pd.dims[dep][0] == 3 && pd.dims[dep][1] == 3 && pd.dims[dep][2] == 3) {
      if (tid == 0) {
        mg_rbgs_cell_3d<CoherentL2>(pd.sol[dep], pd.rhs[dep], 13, 3, 9, pd.h3[dep],
                                    Real(1.0) / Real(6.0));
      }
      mg_team_sync();
    } else if (dep == 0 && use_wf0) {
      mg_relax_wavefront_sweeps<CoherentL2, 1>(pd, 0, PRE_SMOOTH, zero_bdy, tid, actual_nth,
                                               dummy_sq, dummy_mn);
      mg_team_sync();
      did_defect = true;
    } else {
      const int nh = 2 * ((dep == bot) ? (3 * PRE_SMOOTH) : PRE_SMOOTH);
      ENZO_MG_NO_UNROLL
      for (int hp = 0; hp < nh; ++hp) {
        mg_relax_1d_slice<CoherentL2>(pd, dep, hp & 1, 0u, 32768u, tid, actual_nth);
        mg_team_sync();
      }
    }
    if (dep < bot) {
      if (!did_defect) {
        mg_defect_1d_slice<CoherentL2>(pd, dep, zero_bdy, 0u, 32768u, tid, actual_nth);
        mg_team_sync();
      }
      mg_restrict_1d_slice<CoherentL2>(pd, dep, 0u, 32768u, tid, actual_nth);
      mg_team_sync();
    }
  }
  bool computed_norm = false;
  ENZO_MG_NO_UNROLL
  for (int dep = bot - 1; dep >= start_dep; --dep) {
    mg_prolong_1d_slice<CoherentL2>(pd, dep, 0u, 32768u, tid, actual_nth);
    mg_team_sync();
    if (dep == 0 && use_wf0) {
      if constexpr (FuseTopNorm) {
        mg_relax_wavefront_sweeps<CoherentL2, 2>(pd, 0, POST_SMOOTH, false, tid, actual_nth,
                                                 out_sq, out_mn);
        computed_norm = true;
      } else {
        mg_relax_wavefront_sweeps<CoherentL2, 0>(pd, 0, POST_SMOOTH, false, tid, actual_nth,
                                                 dummy_sq, dummy_mn);
      }
    } else {
      ENZO_MG_NO_UNROLL
      for (int hp = 0; hp < 2 * POST_SMOOTH; ++hp) {
        mg_relax_1d_slice<CoherentL2>(pd, dep, hp & 1, 0u, 32768u, tid, actual_nth);
        mg_team_sync();
      }
    }
  }
  return computed_norm;
}

ENZO_MG_ALWAYS_INLINE void mg_team_reduce_sq_mn(Real *t_sq, Real *t_mn, Real loc_sq, Real loc_mn,
                                                int tid, int actual_nth, Real &out_sq,
                                                Real &out_mn) noexcept {
#if defined(__NVPTX__)
  if constexpr (sizeof(Real) == 4) {
    if (actual_nth >= 32 && (actual_nth & 31) == 0 && actual_nth <= 1024) {
      float s_sq = static_cast<float>(loc_sq);
      float s_mn = static_cast<float>(loc_mn);
      for (int off = 16; off >= 1; off >>= 1) {
        s_sq += __nvvm_shfl_sync_bfly_f32(0xFFFFFFFFu, s_sq, off, 31);
        s_mn += __nvvm_shfl_sync_bfly_f32(0xFFFFFFFFu, s_mn, off, 31);
      }
      const int lane = tid & 31;
      const int warp = tid >> 5;
      const int nwarps = actual_nth >> 5;
      if (lane == 0) {
        t_sq[warp] = static_cast<Real>(s_sq);
        t_mn[warp] = static_cast<Real>(s_mn);
      }
      mg_team_sync();
      if (tid < 32) {
        float w_sq = (tid < nwarps) ? static_cast<float>(t_sq[tid]) : 0.0f;
        float w_mn = (tid < nwarps) ? static_cast<float>(t_mn[tid]) : 0.0f;
        for (int off = 16; off >= 1; off >>= 1) {
          w_sq += __nvvm_shfl_sync_bfly_f32(0xFFFFFFFFu, w_sq, off, 31);
          w_mn += __nvvm_shfl_sync_bfly_f32(0xFFFFFFFFu, w_mn, off, 31);
        }
        if (tid == 0) {
          out_sq = static_cast<Real>(w_sq);
          out_mn = static_cast<Real>(w_mn);
        }
      }
      return;
    }
  }
#endif
  t_sq[tid] = loc_sq;
  t_mn[tid] = loc_mn;
  mg_team_sync();
  if (tid < 32) {
    Real s_sq = Real(0.0);
    Real s_mn = Real(0.0);
    ENZO_MG_NO_UNROLL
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
    ENZO_MG_NO_UNROLL
    for (int k = 0; k < nlanes; ++k) {
      s_sq += t_sq[k];
      s_mn += t_mn[k];
    }
    out_sq = s_sq;
    out_mn = s_mn;
  }
}

ENZO_MG_ALWAYS_INLINE bool mg_patch_converged(const MGDevicePatchDesc &pd, Real s_sq,
                                              Real s_mn) noexcept {
  const Real inv_sz = pd.inv_size0;
  const Real p_norm = enzo::sqrt(s_sq) * inv_sz;
  const Real p_mean = s_mn * inv_sz;
  const Real rhs_tol = (p_mean > Real(0.0)) ? (pd.tol * p_mean) : pd.tol;
  return (p_norm <= rhs_tol);
}

ENZO_MG_ALWAYS_INLINE void mg_grid_barrier(MGPersistentCtrl *d_ctrl, int n_teams, int tid,
                                           int &epoch) noexcept {
  mg_team_sync();
  if (n_teams <= 1) {
    ++epoch;
    return;
  }
#if defined(__NVPTX__)
  if (tid == 0) {
    __nvvm_membar_gl();
    int arrived = 0;
    asm volatile("atom.add.s32 %0, [%1], 1;" : "=r"(arrived) : "l"(&d_ctrl->bar_cnt) : "memory");
    const int target = epoch + 1;
    if (arrived == n_teams - 1) {
      enzo::grav::store_coherent(&d_ctrl->bar_cnt, 0);
      __nvvm_membar_gl();
      enzo::grav::store_coherent(&d_ctrl->bar_epoch, target);
    } else {
      while (enzo::grav::load_coherent(&d_ctrl->bar_epoch) != target) {
      }
    }
    __nvvm_membar_gl();
  }
#elif defined(__AMDGCN__)
  if (tid == 0) {
    __atomic_thread_fence(__ATOMIC_RELEASE);
    const int arrived = __atomic_fetch_add(&d_ctrl->bar_cnt, 1, __ATOMIC_ACQ_REL);
    const int target = epoch + 1;
    if (arrived == n_teams - 1) {
      __atomic_store_n(&d_ctrl->bar_cnt, 0, __ATOMIC_RELAXED);
      __atomic_store_n(&d_ctrl->bar_epoch, target, __ATOMIC_RELEASE);
    } else {
      while (__atomic_load_n(&d_ctrl->bar_epoch, __ATOMIC_ACQUIRE) != target) {
      }
    }
  }
#endif
  ++epoch;
  mg_team_sync();
}

ENZO_MG_ALWAYS_INLINE void mg_light_patch_team_body(MGPersistentCtrl *d_ctrl, int p, int scr_slot,
                                                    int tid, int actual_nth, int pit_base,
                                                    int scr_stride) noexcept {
  /* 1) Optional fused RHS scaling once before the first Schwarz iteration. */
  if (pit_base == 0 && d_ctrl->rhs_scales != nullptr && d_ctrl->max_rhs_sz > 0) {
    const enzo::grav::MGRhsScaleDesc &sl = d_ctrl->rhs_scales[p];
    const int sz = static_cast<int>(sl.sz);
#pragma clang loop unroll(disable)
    for (int cell = tid; cell < sz; cell += actual_nth) {
      sl.rhs[cell] = sl.gmf[cell] * sl.c;
    }
    mg_team_sync();
  }

  MGDevicePatchDesc &pd = d_ctrl->descs[p];
  const int max_it = d_ctrl->max_iter;
  Real *t_sq = d_ctrl->team_scr +
               static_cast<std::size_t>(scr_slot) * static_cast<std::size_t>(2 * scr_stride);
  Real *t_mn = t_sq + scr_stride;

  /* 2) Single-loop convergence check + V-cycle (zero duplicated norm/reduction code).
        On subsequent Schwarz iterations (pit_base > 0) or single-pass re-solves
        (pot_dests == nullptr, e.g. EL_Grav after PrepareDensityField), check residual at
        step == -1 first so patches already within tol skip the V-cycle entirely. */
  const bool is_single_pass_resolve =
      (d_ctrl->num_pot_iters == 1 && d_ctrl->pot_dests == nullptr);
  const int start_step =
      (is_single_pass_resolve || (pit_base > 0 && d_ctrl->num_light <= 1500)) ? -1 : 0;
  bool converged = false;
#pragma clang loop unroll(disable)
  for (int step = start_step; step < max_it + 200; ++step) {
    Real loc_sq = Real(0.0);
    Real loc_mn = Real(0.0);
    bool have_norm = false;
    if (step >= 0) {
      const bool is_vcycle = (step < max_it);
      if (is_vcycle) {
        have_norm = mg_team_sub_vcycle<false, true>(pd, 0, (pit_base == 0 && step == 0), tid,
                                                    actual_nth, loc_sq, loc_mn);
      } else {
        for (int hp = 0; hp < 2; ++hp) {
          mg_relax_1d_slice<false>(pd, 0, hp & 1, 0u, 32768u, tid, actual_nth);
          mg_team_sync();
        }
      }
    }

    if (!have_norm) {
      mg_norm_1d_slice<false>(pd, 0u, 32768u, tid, actual_nth, loc_sq, loc_mn);
    }
    Real s_sq = Real(0.0);
    Real s_mn = Real(0.0);
    mg_team_reduce_sq_mn(t_sq, t_mn, loc_sq, loc_mn, tid, actual_nth, s_sq, s_mn);
    if (tid == 0) {
      d_ctrl->nm[2 * p] = s_sq;
      d_ctrl->nm[2 * p + 1] = s_mn;
      t_sq[0] = mg_patch_converged(pd, s_sq, s_mn) ? Real(0.0) : Real(1.0);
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

#endif

#undef ENZO_MG_NO_UNROLL
#undef ENZO_MG_NOINLINE
#undef ENZO_MG_ALWAYS_INLINE

ENZO_END_DECLARE_TARGET

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
inline void init_mg_device_patch_pyramid(MGDevicePatchDesc &pd, Real *d_rhs0, Real *d_sol0,
                                         const int top_dims[MAX_DIMENSION], Real tol,
                                         std::size_t &total_ws_elems,
                                         int &max_fine_bottom) noexcept {
  pd.active = 1;
  pd.tol = tol;
  pd.dims[0][0] = top_dims[0];
  pd.dims[0][1] = top_dims[1];
  pd.dims[0][2] = top_dims[2];
  pd.size[0] = pd.dims[0][0] * pd.dims[0][1] * pd.dims[0][2];
  pd.inv_size0 = (pd.size[0] > 0) ? (Real(1.0) / static_cast<Real>(pd.size[0])) : Real(0.0);
  pd.sol[0] = d_sol0;
  pd.rhs[0] = d_rhs0;

  int dep = 0;
  for (dep = 0; dep < kMaxGpuMGDepth - 1; ++dep) {
    int min_d = pd.dims[dep][0];
    int sz = 1;
    for (int d = 0; d < 3; ++d) {
      pd.dims[dep + 1][d] = (pd.dims[dep][d] + 1) / 2;
      if (pd.dims[dep + 1][d] < min_d) {
        min_d = pd.dims[dep + 1][d];
      }
      sz *= pd.dims[dep + 1][d];
    }
    pd.size[dep + 1] = sz;
    if (min_d < 3) {
      break;
    }
  }
  pd.bottom = dep;

  /* Only run all-SM fine kernels at depths with > 32,768 cells; coarser depths run
     inside ONE fused coarse sub-V-cycle launch instead of many fine launches. */
  int fb = 0;
  while (fb < pd.bottom) {
    if (pd.size[fb] <= 32768) {
      break;
    }
    ++fb;
  }
  pd.fine_bottom = fb;
  if (fb > max_fine_bottom) {
    max_fine_bottom = fb;
  }

  for (int d = 0; d <= pd.bottom; ++d) {
    const Real denom = static_cast<Real>(pd.dims[d][0] - 1) * static_cast<Real>(pd.dims[d][1] - 1) *
                       static_cast<Real>(pd.dims[d][2] - 1);
    pd.h3[d] = (denom > Real(0.0)) ? (Real(1.0) / denom) : Real(0.0);
    pd.h3_neg[d] = -denom;
  }

  for (int d = 0; d < pd.bottom; ++d) {
    for (int a = 0; a < 3; ++a) {
      pd.fact_r[d][a] =
          static_cast<Real>(pd.dims[d][a] - 1) / static_cast<Real>(pd.dims[d + 1][a] - 1);
      pd.fact_p[d][a] =
          static_cast<Real>(pd.dims[d + 1][a] - 1) / static_cast<Real>(pd.dims[d][a] - 1);
    }
    total_ws_elems +=
        enzo::target::align_up_elements(static_cast<std::size_t>(pd.size[d]), sizeof(Real));
    total_ws_elems +=
        2 * enzo::target::align_up_elements(static_cast<std::size_t>(pd.size[d + 1]), sizeof(Real));
  }
}

inline void bind_mg_device_pyramid_ptrs(MGDevicePatchDesc &pd, Real *d_pyr,
                                        std::size_t &off) noexcept {
  for (int d = 0; d < pd.bottom; ++d) {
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
#endif

#if !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
inline void zero_3d_boundary_faces(Real *def, int d1, int d2, int d3) noexcept {
  const int plane = d1 * d2;
  for (int j = 0; j < d2; j++) {
    for (int ii = 0; ii < d1; ii++) {
      def[j * d1 + ii] = Real(0.0);
      def[(d3 - 1) * plane + j * d1 + ii] = Real(0.0);
    }
  }
  for (int k = 1; k < d3 - 1; k++) {
    for (int ii = 0; ii < d1; ii++) {
      def[k * plane + ii] = Real(0.0);
      def[k * plane + (d2 - 1) * d1 + ii] = Real(0.0);
    }
    for (int j = 1; j < d2 - 1; j++) {
      def[k * plane + j * d1] = Real(0.0);
      def[k * plane + j * d1 + d1 - 1] = Real(0.0);
    }
  }
}

inline Real mg_restrict_plane_row_host(const Real *src, int sk, int sjm, int sj0, int sjp, int i1,
                                       Real dxm, Real dx0, Real dxp, Real dym, Real dy0,
                                       Real dyp) noexcept {
  const Real ym =
      src[sk + sjm + i1 - 1] * dxm + src[sk + sjm + i1] * dx0 + src[sk + sjm + i1 + 1] * dxp;
  const Real y0 =
      src[sk + sj0 + i1 - 1] * dxm + src[sk + sj0 + i1] * dx0 + src[sk + sj0 + i1 + 1] * dxp;
  const Real yp =
      src[sk + sjp + i1 - 1] * dxm + src[sk + sjp + i1] * dx0 + src[sk + sjp + i1 + 1] * dxp;
  return ym * dym + y0 * dy0 + yp * dyp;
}

inline void mg_restrict_interior_row_host(const Real *src, Real *dst, int sd1, int splane, int dd1,
                                          int dplane, int k, int j, Real fact1, Real fact2,
                                          Real fact3) noexcept {
  const Real r_coef3 = Real(0.52);
  const Real z = Real(k) * fact3 + Real(0.5);
  const int k1 = static_cast<int>(z);
  const Real tmz = Real(k1 + 1) - z;
  const Real tpz = z - Real(k1);
  const Real dzm = Real(0.5) * tmz * tmz;
  const Real dzp = Real(0.5) * tpz * tpz;
  const Real dz0 = Real(1.0) - dzp - dzm;

  const Real y = Real(j) * fact2 + Real(0.5);
  const int j1 = static_cast<int>(y);
  const Real tmy = Real(j1 + 1) - y;
  const Real tpy = y - Real(j1);
  const Real dym = Real(0.5) * tmy * tmy;
  const Real dyp = Real(0.5) * tpy * tpy;
  const Real dy0 = Real(1.0) - dyp - dym;

  const int dbase = k * dplane + j * dd1;
  const int skm = (k1 - 1) * splane;
  const int sk0 = k1 * splane;
  const int skp = (k1 + 1) * splane;
  const int sjm = (j1 - 1) * sd1;
  const int sj0 = j1 * sd1;
  const int sjp = (j1 + 1) * sd1;

#ifdef _OPENMP
#pragma omp simd
#endif
  for (int ii = 1; ii < dd1 - 1; ii++) {
    const Real x = Real(ii) * fact1 + Real(0.5);
    const int i1 = static_cast<int>(x);
    const Real tmx = Real(i1 + 1) - x;
    const Real tpx = x - Real(i1);
    const Real dxm = Real(0.5) * tmx * tmx;
    const Real dxp = Real(0.5) * tpx * tpx;
    const Real dx0 = Real(1.0) - dxp - dxm;

    const Real p_km =
        mg_restrict_plane_row_host(src, skm, sjm, sj0, sjp, i1, dxm, dx0, dxp, dym, dy0, dyp);
    const Real p_k0 =
        mg_restrict_plane_row_host(src, sk0, sjm, sj0, sjp, i1, dxm, dx0, dxp, dym, dy0, dyp);
    const Real p_kp =
        mg_restrict_plane_row_host(src, skp, sjm, sj0, sjp, i1, dxm, dx0, dxp, dym, dy0, dyp);
    dst[dbase + ii] = r_coef3 * (p_km * dzm + p_k0 * dz0 + p_kp * dzp);
  }
  dst[dbase] = src[sk0 + sj0];
  dst[dbase + dd1 - 1] = src[sk0 + sj0 + sd1 - 1];
}

inline void mg_restrict_y_faces_k_row(const Real *src, Real *dst, int sd1, int sd2, int splane,
                                      int dd1, int dd2, int dplane, int k, Real fact1,
                                      Real fact3) noexcept {
  const int k1 = static_cast<int>(Real(k) * fact3 + Real(0.5));
  const int sk0 = k1 * splane;
  const int dbase0 = k * dplane;
  const int dbase1 = dbase0 + (dd2 - 1) * dd1;
  for (int ii = 0; ii < dd1; ii++) {
    int i1 = static_cast<int>(Real(ii) * fact1 + Real(0.5));
    if (i1 < 0)
      i1 = 0;
    if (i1 >= sd1)
      i1 = sd1 - 1;
    dst[dbase0 + ii] = src[sk0 + i1];
    dst[dbase1 + ii] = src[sk0 + (sd2 - 1) * sd1 + i1];
  }
}

inline void mg_restrict_z_faces_j_row(const Real *src, Real *dst, int sd1, int sd2, int sd3,
                                      int splane, int dd1, int dd3, int dplane, int j, Real fact1,
                                      Real fact2) noexcept {
  int j1 = static_cast<int>(Real(j) * fact2 + Real(0.5));
  if (j1 < 0)
    j1 = 0;
  if (j1 >= sd2)
    j1 = sd2 - 1;
  const int dbase0 = j * dd1;
  const int dbase1 = (dd3 - 1) * dplane + dbase0;
  for (int ii = 0; ii < dd1; ii++) {
    int i1 = static_cast<int>(Real(ii) * fact1 + Real(0.5));
    if (i1 < 0)
      i1 = 0;
    if (i1 >= sd1)
      i1 = sd1 - 1;
    dst[dbase0 + ii] = src[j1 * sd1 + i1];
    dst[dbase1 + ii] = src[(sd3 - 1) * splane + j1 * sd1 + i1];
  }
}

inline void mg_prolong_add_row_host(const Real *src, Real *dst, int sd1, int sd2, int sd3, int dd1,
                                    int dplane, int k, int j, Real fact1, Real fact2,
                                    Real fact3) noexcept {
  const Real p_half = Real(0.5001);
  const Real edge1 = Real(sd1) - p_half;
  const Real edge2 = Real(sd2) - p_half;
  const Real edge3 = Real(sd3) - p_half;
  const int splane = sd1 * sd2;

  const Real z = enzo::min(enzo::max(Real(k) * fact3 + Real(0.5), p_half), edge3);
  const int k1 = static_cast<int>(z + Real(0.5)) - 1;
  const Real dz = Real(k1 + 1) + Real(0.5) - z;
  const Real om_dz = Real(1.0) - dz;

  const Real y = enzo::min(enzo::max(Real(j) * fact2 + Real(0.5), p_half), edge2);
  const int j1 = static_cast<int>(y + Real(0.5)) - 1;
  const Real dy = Real(j1 + 1) + Real(0.5) - y;
  const Real om_dy = Real(1.0) - dy;

  const int dbase = k * dplane + j * dd1;
  const int s00 = k1 * splane + j1 * sd1;
  const int s01 = s00 + sd1;
  const int s10 = s00 + splane;
  const int s11 = s01 + splane;

#ifdef _OPENMP
#pragma omp simd
#endif
  for (int ii = 0; ii < dd1; ii++) {
    const Real x = enzo::min(enzo::max(Real(ii) * fact1 + Real(0.5), p_half), edge1);
    const int i1 = static_cast<int>(x + Real(0.5)) - 1;
    const Real dx = Real(i1 + 1) + Real(0.5) - x;
    const Real om_dx = Real(1.0) - dx;
    dst[dbase + ii] += mg_trilinear_interp_3d<false, int>(
        src, s00 + i1, s01 + i1, s10 + i1, s11 + i1, dx, om_dx, dy, om_dy, dz, om_dz);
  }
}

inline void mg_relax_3d_serial_host(Real *__restrict__ sol, const Real *__restrict__ rhs, int d1,
                                    int d2, int d3) noexcept {
  if (d1 <= 2 || d2 <= 2 || d3 <= 2) {
    return;
  }
  const Real h3 = Real(1.0) / (Real(d1 - 1) * Real(d2 - 1) * Real(d3 - 1));
  const Real coef3 = Real(1.0) / Real(6.0);
  const int plane = d1 * d2;

  // Cache-aware fused red-black Gauss-Seidel sweep (streams memory once per sweep).
  for (int j = 1; j < d2 - 1; ++j) {
    const int base = plane + j * d1;
    const int istart = 1 + ((1 + j) & 1);
#ifdef _OPENMP
#pragma omp simd
#endif
    for (int ii = istart; ii < d1 - 1; ii += 2) {
      mg_rbgs_cell_3d<false, int>(sol, rhs, base + ii, d1, plane, h3, coef3);
    }
  }
  for (int k = 2; k < d3 - 1; ++k) {
    for (int j = 1; j < d2 - 1; ++j) {
      const int base_k = (k * d2 + j) * d1;
      const int base_km1 = base_k - plane;
      const int istart = 1 + ((k + j) & 1);
#ifdef _OPENMP
#pragma omp simd
#endif
      for (int ii = istart; ii < d1 - 1; ii += 2) {
        mg_rbgs_cell_3d<false, int>(sol, rhs, base_k + ii, d1, plane, h3, coef3);
        mg_rbgs_cell_3d<false, int>(sol, rhs, base_km1 + ii, d1, plane, h3, coef3);
      }
    }
  }
  const int k_last = d3 - 2;
  for (int j = 1; j < d2 - 1; ++j) {
    const int base = (k_last * d2 + j) * d1;
    const int istart = 1 + ((k_last + j + 1) & 1);
#ifdef _OPENMP
#pragma omp simd
#endif
    for (int ii = istart; ii < d1 - 1; ii += 2) {
      mg_rbgs_cell_3d<false, int>(sol, rhs, base + ii, d1, plane, h3, coef3);
    }
  }
}

inline void mg_calc_defect_3d_serial_host(const Real *__restrict__ sol,
                                          const Real *__restrict__ rhs, Real *__restrict__ def,
                                          int d1, int d2, int d3) noexcept {
  const Real h3 = -Real(d1 - 1) * Real(d2 - 1) * Real(d3 - 1);
  const int plane = d1 * d2;
  for (int k = 1; k < d3 - 1; ++k) {
    for (int j = 1; j < d2 - 1; ++j) {
      const int base = (k * d2 + j) * d1;
#ifdef _OPENMP
#pragma omp simd
#endif
      for (int ii = 1; ii < d1 - 1; ++ii) {
        def[base + ii] = mg_defect_cell_3d<false, int>(sol, rhs, base + ii, d1, plane, h3);
      }
    }
  }
}

inline void mg_calc_norm_mean_3d_serial_host(const Real *__restrict__ sol,
                                             const Real *__restrict__ rhs, int d1, int d2, int d3,
                                             Real &norm_out, Real &mean_out) noexcept {
  const Real h3 = -Real(d1 - 1) * Real(d2 - 1) * Real(d3 - 1);
  const int plane = d1 * d2;
  double ssq = 0.0;
  double smn = 0.0;
  for (int k = 0; k < d3; ++k) {
    const bool k_in = (k > 0 && k < d3 - 1);
    for (int j = 0; j < d2; ++j) {
      const bool kj_in = k_in && (j > 0 && j < d2 - 1);
      const int base = (k * d2 + j) * d1;
      if (kj_in) {
        smn += std::fabs(static_cast<double>(sol[base])) +
               std::fabs(static_cast<double>(sol[base + d1 - 1]));
#ifdef _OPENMP
#pragma omp simd reduction(+ : ssq, smn)
#endif
        for (int ii = 1; ii < d1 - 1; ++ii) {
          const int idx = base + ii;
          smn += std::fabs(static_cast<double>(sol[idx]));
          const double dv =
              static_cast<double>(mg_defect_cell_3d<false, int>(sol, rhs, idx, d1, plane, h3));
          ssq += dv * dv;
        }
      } else {
        for (int ii = 0; ii < d1; ++ii) {
          smn += std::fabs(static_cast<double>(sol[base + ii]));
        }
      }
    }
  }
  const double inv_sz = 1.0 / static_cast<double>(d1 * d2 * d3);
  norm_out = static_cast<Real>(std::sqrt(ssq) * inv_sz);
  mean_out = static_cast<Real>(smn * inv_sz);
}

inline void mg_restrict_3d_serial_host(const Real *src, Real *dst, int sd1, int sd2, int sd3,
                                       int dd1, int dd2, int dd3) noexcept {
  const Real fact1 = Real(sd1 - 1) / Real(dd1 - 1);
  const Real fact2 = Real(sd2 - 1) / Real(dd2 - 1);
  const Real fact3 = Real(sd3 - 1) / Real(dd3 - 1);
  const int splane = sd1 * sd2;
  const int dplane = dd1 * dd2;
  for (int k = 1; k < dd3 - 1; ++k) {
    for (int j = 1; j < dd2 - 1; ++j) {
      mg_restrict_interior_row_host(src, dst, sd1, splane, dd1, dplane, k, j, fact1, fact2, fact3);
    }
    mg_restrict_y_faces_k_row(src, dst, sd1, sd2, splane, dd1, dd2, dplane, k, fact1, fact3);
  }
  for (int j = 0; j < dd2; ++j) {
    mg_restrict_z_faces_j_row(src, dst, sd1, sd2, sd3, splane, dd1, dd3, dplane, j, fact1, fact2);
  }
}

inline void mg_prolong_add_3d_serial_host(const Real *src, Real *dst, int sd1, int sd2, int sd3,
                                          int dd1, int dd2, int dd3) noexcept {
  const Real fact1 = Real(sd1 - 1) / Real(dd1 - 1);
  const Real fact2 = Real(sd2 - 1) / Real(dd2 - 1);
  const Real fact3 = Real(sd3 - 1) / Real(dd3 - 1);
  const int dplane = dd1 * dd2;
  for (int k = 0; k < dd3; ++k) {
    for (int j = 0; j < dd2; ++j) {
      mg_prolong_add_row_host(src, dst, sd1, sd2, sd3, dd1, dplane, k, j, fact1, fact2, fact3);
    }
  }
}

inline void mg_coarse_sub_vcycle_3d_serial_host(Real *const Sol[], Real *const Rhs[],
                                                Real *const Def[],
                                                const int Dims[MAX_DIMENSION][MAX_DEPTH],
                                                const int Sz[], int start_dep,
                                                int bottom) noexcept {
  for (int dep = start_dep; dep < bottom; ++dep) {
    const int d1 = Dims[0][dep];
    const int d2 = Dims[1][dep];
    const int d3 = Dims[2][dep];
    for (int sm = 0; sm < PRE_SMOOTH; ++sm) {
      mg_relax_3d_serial_host(Sol[dep], Rhs[dep], d1, d2, d3);
    }
    mg_calc_defect_3d_serial_host(Sol[dep], Rhs[dep], Def[dep], d1, d2, d3);
    mg_restrict_3d_serial_host(Def[dep], Rhs[dep + 1], d1, d2, d3, Dims[0][dep + 1],
                               Dims[1][dep + 1], Dims[2][dep + 1]);
    std::memset(Sol[dep + 1], 0, static_cast<std::size_t>(Sz[dep + 1]) * sizeof(Real));
  }
  for (int sm = 0; sm < 3 * PRE_SMOOTH; ++sm) {
    mg_relax_3d_serial_host(Sol[bottom], Rhs[bottom], Dims[0][bottom], Dims[1][bottom],
                            Dims[2][bottom]);
  }
  for (int dep = bottom - 1; dep >= start_dep; --dep) {
    mg_prolong_add_3d_serial_host(Sol[dep + 1], Sol[dep], Dims[0][dep + 1], Dims[1][dep + 1],
                                  Dims[2][dep + 1], Dims[0][dep], Dims[1][dep], Dims[2][dep]);
    for (int sm = 0; sm < POST_SMOOTH; ++sm) {
      mg_relax_3d_serial_host(Sol[dep], Rhs[dep], Dims[0][dep], Dims[1][dep], Dims[2][dep]);
    }
  }
}
#endif

}  // namespace

namespace enzo::grav {

int QueryPersistentMultigridTeams() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__clang__) && defined(__unix__) && \
    !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  if (!enzo::target::gpu_active() ||
      enzo::target::device_mode() == enzo::target::DeviceMode::kHostTargetTest) {
    return 0;
  }
  const int dev = enzo::target::target_device();
  static std::mutex probe_mtx;
  static int cached_dev = -999;
  static int cached_nt = 0;
  std::lock_guard<std::mutex> lock(probe_mtx);
  if (cached_dev == dev) {
    return cached_nt;
  }
  cached_dev = dev;

  /* Verify the active device image actually compiled a hardware intra-team barrier
     (__NVPTX__ or __AMDGCN__) before enabling persistent team-sync multigrid. */
  int hw_sync = 0;
#pragma omp target device(dev) map(from : hw_sync)
  {
#if defined(__NVPTX__) || defined(__AMDGCN__)
    hw_sync = 1;
#else
    hw_sync = 0;
#endif
  }
  if (hw_sync == 0) {
    cached_nt = 0;
    return 0;
  }

  auto query_teams = [dev]() noexcept -> int {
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
  };
  cached_nt = query_teams();
  return cached_nt;
#else
  return 0;
#endif
}

int MultigridSolverPersistentDevice(
    [[maybe_unused]] int num_patches, [[maybe_unused]] Real *const d_RHS_in[],
    [[maybe_unused]] Real *const d_Sol_in[], [[maybe_unused]] const int TopDims_in[][MAX_DIMENSION],
    [[maybe_unused]] const Real tol_in[], [[maybe_unused]] int max_iter,
    [[maybe_unused]] int num_pot_iters, [[maybe_unused]] const MGRhsScaleDesc *h_rhs_scales,
    [[maybe_unused]] const PotDestDesc *h_pot_dests, [[maybe_unused]] int num_pot_dests,
    [[maybe_unused]] const PotOverlapDesc *h_pot_overlaps, [[maybe_unused]] int num_pot_overlaps,
    [[maybe_unused]] int max_pot_shell, [[maybe_unused]] Real *out_norms,
    [[maybe_unused]] Real *out_means,
    [[maybe_unused]] int (*between_iters_cb)(void *, int),
    [[maybe_unused]] void *between_iters_ctx,
    [[maybe_unused]] const std::uint8_t *h_patch_has_overlap) {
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
  int max_fine_bottom = 0;
  for (int p = 0; p < num_patches; ++p) {
    MGDevicePatchDesc &pd = h_descs[static_cast<std::size_t>(p)];
    init_mg_device_patch_pyramid(pd, d_RHS_in[p], d_Sol_in[p], TopDims_in[p], tol_in[p],
                                 total_ws_elems, max_fine_bottom);
    const int dep = static_cast<int>(pd.bottom);
    if (dep < h_ctrl.min_bottom)
      h_ctrl.min_bottom = dep;
    if (dep > h_ctrl.max_bottom)
      h_ctrl.max_bottom = dep;

    for (int d = 0; d <= pd.bottom; ++d) {
      const int dd1 = static_cast<int>(pd.dims[d][0]);
      const int dd2 = static_cast<int>(pd.dims[d][1]);
      const int dd3 = static_cast<int>(pd.dims[d][2]);
      const int nx = std::max(dd1 - 2, 1);
      const int ny = std::max(dd2 - 2, 1);
      const int nz = std::max(dd3 - 2, 1);
      const int hx = (nx + 1) / 2;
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
      const int yz = enzo::max(pd.dims[d][1] - 2, int(0)) * enzo::max(pd.dims[d][2] - 2, int(0));
      if (yz > h_ctrl.max_yz[d])
        h_ctrl.max_yz[d] = static_cast<int>(yz);
      if (pd.size[d] > h_ctrl.max_cells[d])
        h_ctrl.max_cells[d] = static_cast<int>(pd.size[d]);
    }
    if (h_rhs_scales != nullptr && h_rhs_scales[p].sz > h_ctrl.max_rhs_sz) {
      h_ctrl.max_rhs_sz = static_cast<int>(h_rhs_scales[p].sz);
    }
  }

  /* Mark patches whose potential boundary is actually modified by sibling CopyPotentialField,
     and build compact tiled dispatch descriptors for launch_copy_pot_shell. */
  struct PotShellTile {
    int dest_idx;
    int start_sh;
  };
  constexpr int kShellTile = 256;
  std::vector<PotShellTile> h_shell_tiles;
  bool all_pot_dests_matched = true;
  if (num_pot_dests > 0 && h_pot_dests != nullptr && num_pot_overlaps > 0 &&
      h_pot_overlaps != nullptr && max_pot_shell > 0) {
    std::unordered_map<const Real *, int> sol_to_patch;
    sol_to_patch.reserve(static_cast<std::size_t>(num_patches) * 2u);
    for (int p = 0; p < num_patches; ++p) {
      sol_to_patch[h_descs[static_cast<std::size_t>(p)].sol[0]] = p;
    }
    h_shell_tiles.reserve(static_cast<std::size_t>(num_pot_dests) * 4u);
    for (int d = 0; d < num_pot_dests; ++d) {
      const int nsh = h_pot_dests[d].n_shell;
      if (nsh > 0 && h_pot_dests[d].ov_cnt > 0) {
        for (int sh0 = 0; sh0 < nsh; sh0 += kShellTile) {
          h_shell_tiles.push_back({d, sh0});
        }
        auto it = sol_to_patch.find(h_pot_dests[d].d_dst);
        if (it != sol_to_patch.end()) {
          MGDevicePatchDesc &pd = h_descs[static_cast<std::size_t>(it->second)];
          pd.has_shell_overlap = 1;
          if (pd.pot_dest_idx >= 0) {
            all_pot_dests_matched = false;
          } else {
            pd.pot_dest_idx = d;
          }
        } else {
          all_pot_dests_matched = false;
        }
      }
    }
  }

  if (h_patch_has_overlap != nullptr) {
    for (int p = 0; p < num_patches; ++p) {
      if (h_patch_has_overlap[p] != 0) {
        h_descs[static_cast<std::size_t>(p)].has_shell_overlap = 1;
      }
    }
  }

  /* Hybrid Light + Heavy dispatch for L1-cached, zero-spin-barrier pure-SPMD GPU multigrid:
     - Light patches (size[0] <= heavy_cell_threshold || fine_bottom == 0): 1 team per patch,
       full SM L1 cache, zero cross-SM barriers, independent per-patch early convergence.
     - Heavy patches (size[0] > heavy_cell_threshold && fine_bottom > 0): compact 256-thread
       tiled all-SM fine depths + 1-team-per-patch coarse sub-V-cycle + GPU-side convergence
       check (4-byte pinned any_active D2H), preventing giant L4-L7 straggler patches from
       stalling 79 SMs on a single SM! When many patches already saturate all SMs, raise the
       heavy threshold so medium-large patches avoid per-depth host launch/sync overhead. */
  const int heavy_cell_threshold = (num_patches >= 80) ? 2097152 : 524288;
  constexpr int kWorkTile = 256;

  thread_local std::vector<int> h_light_patches;
  thread_local std::vector<int> h_light_shell_patches;
  thread_local std::vector<int> h_heavy_patches;
  h_light_patches.clear();
  h_light_shell_patches.clear();
  h_heavy_patches.clear();
  int max_heavy_fine_bottom = 0;
  for (int p = 0; p < num_patches; ++p) {
    MGDevicePatchDesc &pd = h_descs[static_cast<std::size_t>(p)];
    if (pd.size[0] > heavy_cell_threshold && pd.fine_bottom > 0) {
      h_heavy_patches.push_back(static_cast<int>(p));
      if (pd.fine_bottom > max_heavy_fine_bottom) {
        max_heavy_fine_bottom = pd.fine_bottom;
      }
    } else {
      h_light_patches.push_back(static_cast<int>(p));
      if (pd.has_shell_overlap != 0) {
        h_light_shell_patches.push_back(static_cast<int>(p));
      }
    }
  }
  // Longest-processing-time-first (LPT) ordering eliminates SM tail stragglers.
  auto cmp_desc_size = [&](int a, int b) noexcept {
    return h_descs[static_cast<std::size_t>(a)].size[0] >
           h_descs[static_cast<std::size_t>(b)].size[0];
  };
  if (h_light_patches.size() > 1) {
    std::sort(h_light_patches.begin(), h_light_patches.end(), cmp_desc_size);
  }
  if (h_light_shell_patches.size() > 1) {
    std::sort(h_light_shell_patches.begin(), h_light_shell_patches.end(), cmp_desc_size);
  }
  const int num_light = static_cast<int>(h_light_patches.size());
  const int num_light_shell = static_cast<int>(h_light_shell_patches.size());
  const int num_heavy = static_cast<int>(h_heavy_patches.size());

  /* Single-launch persistent grid-stride Schwarz loop when all patches are light and
     sibling boundary exchange is active across multiple Schwarz iterations: keeps each
     patch permanently owned by one SM (100% L1-coherent across Schwarz iterations +
     boundary updates) and replaces 2*num_pot_iters host launches with <2us GPU barriers. */
  const bool has_pot_shell_pre = (num_pot_dests > 0 && h_pot_dests != nullptr &&
                                  num_pot_overlaps > 0 && h_pot_overlaps != nullptr &&
                                  !h_shell_tiles.empty());
  const bool use_persistent_schwarz =
      (between_iters_cb == nullptr && num_heavy == 0 && has_pot_shell_pre && num_pot_iters > 1 &&
       num_light > 0 && all_pot_dests_matched && nt > 0 && nt <= 128);
  const bool use_grid_stride_light =
      (!use_persistent_schwarz && between_iters_cb != nullptr && num_heavy == 0 &&
       num_light > nt && nt > 0 && nt <= 128);
  const bool use_persist_bins = use_persistent_schwarz || use_grid_stride_light;
  const int n_persist = use_persist_bins ? std::min(nt, num_light) : 0;

  thread_local std::vector<int> h_persist_patches;
  h_persist_patches.clear();
  if (use_persist_bins) {
    thread_local std::vector<std::vector<int>> team_sh;
    thread_local std::vector<std::vector<int>> team_ns;
    team_sh.resize(static_cast<std::size_t>(n_persist));
    team_ns.resize(static_cast<std::size_t>(n_persist));
    std::int64_t team_load[128] = {};
    for (int t = 0; t < n_persist; ++t) {
      team_sh[static_cast<std::size_t>(t)].clear();
      team_ns[static_cast<std::size_t>(t)].clear();
    }
    auto pick_min_team = [&](int n_t) noexcept -> int {
      int best = 0;
      std::int64_t best_ld = team_load[0];
      for (int t = 1; t < n_t; ++t) {
        if (team_load[t] < best_ld) {
          best_ld = team_load[t];
          best = t;
        }
      }
      return best;
    };
    for (int p : h_light_shell_patches) {
      const int bt = pick_min_team(n_persist);
      team_sh[static_cast<std::size_t>(bt)].push_back(p);
      team_load[bt] += static_cast<std::int64_t>(h_descs[static_cast<std::size_t>(p)].size[0]);
    }
    for (int p : h_light_patches) {
      if (h_descs[static_cast<std::size_t>(p)].has_shell_overlap != 0) {
        continue;
      }
      const int bt = pick_min_team(n_persist);
      team_ns[static_cast<std::size_t>(bt)].push_back(p);
      team_load[bt] += static_cast<std::int64_t>(h_descs[static_cast<std::size_t>(p)].size[0]);
    }
    h_persist_patches.reserve(static_cast<std::size_t>(num_light));
    for (int t = 0; t < n_persist; ++t) {
      h_ctrl.persist_beg[t] = static_cast<int>(h_persist_patches.size());
      for (int p : team_sh[static_cast<std::size_t>(t)]) {
        h_persist_patches.push_back(p);
      }
      h_ctrl.persist_shell_end[t] = static_cast<int>(h_persist_patches.size());
      for (int p : team_ns[static_cast<std::size_t>(t)]) {
        h_persist_patches.push_back(p);
      }
      h_ctrl.persist_all_end[t] = static_cast<int>(h_persist_patches.size());
    }
  }
  const int norm_tpp = (num_heavy <= 4) ? kNormTeams : ((num_heavy <= 16) ? 16 : 8);
  const int launch_nt = std::max(num_light, num_heavy * norm_tpp);
  h_ctrl.independent_patches = (num_heavy == 0) ? 1 : 0;
  h_ctrl.num_light = num_light;
  h_ctrl.num_light_shell = num_light_shell;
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
  for (int dep = 0; dep < max_heavy_fine_bottom; ++dep) {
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
      for (int dep = 0; dep < pd.fine_bottom; ++dep) {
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
  const int light_scr_teams = use_persist_bins ? n_persist : num_light;
  const std::size_t pyramid_bytes = enzo::target::align_up_bytes(total_ws_elems * sizeof(Real));
  const std::size_t light_scr_bytes =
      (light_scr_teams > 0) ? enzo::target::align_up_bytes(
                                  static_cast<std::size_t>(2 * light_scr_teams * kLightTPB) *
                                  sizeof(Real))
                            : 0;
  const std::size_t heavy_scr_bytes =
      (num_heavy > 0)
          ? enzo::target::align_up_bytes(static_cast<std::size_t>(2 * num_heavy * norm_tpp * kTPB) *
                                         sizeof(Real))
          : 0;
  const std::size_t team_scr_bytes = light_scr_bytes + heavy_scr_bytes;
  const std::size_t nm_part_bytes =
      (num_heavy == 0) ? 0
                       : enzo::target::align_up_bytes(
                             static_cast<std::size_t>(2 * num_heavy * norm_tpp) * sizeof(Real));
  const std::size_t nm_bytes =
      enzo::target::align_up_bytes(static_cast<std::size_t>(2 * num_patches) * sizeof(Real));

  /* Metadata + active flags + compact tiles uploaded in ONE contiguous pinned H2D. */
  enzo::staging::StagingPack meta_pack;
  const auto sl_ctrl = meta_pack.reserve<MGPersistentCtrl>(1);
  const auto sl_descs = meta_pack.reserve<MGDevicePatchDesc>(static_cast<std::size_t>(num_patches));
  const auto sl_light = meta_pack.reserve(h_light_patches);
  const auto sl_light_shell = meta_pack.reserve(h_light_shell_patches);
  const auto sl_heavy = meta_pack.reserve(h_heavy_patches);
  const auto sl_persist = meta_pack.reserve(h_persist_patches);
  const auto sl_active =
      meta_pack.reserve<int>((num_heavy > 0) ? static_cast<std::size_t>(num_patches) : 0);
  const auto sl_rhs_sc = meta_pack.reserve<MGRhsScaleDesc>(
      (h_rhs_scales != nullptr) ? static_cast<std::size_t>(num_patches) : 0);
  const auto sl_pdest = meta_pack.reserve<PotDestDesc>(
      (num_pot_dests > 0 && h_pot_dests != nullptr) ? static_cast<std::size_t>(num_pot_dests) : 0);
  const auto sl_pov =
      meta_pack.reserve<PotOverlapDesc>((num_pot_overlaps > 0 && h_pot_overlaps != nullptr)
                                            ? static_cast<std::size_t>(num_pot_overlaps)
                                            : 0);
  if (use_persistent_schwarz) {
    h_shell_tiles.clear();
  }
  const auto sl_psht = meta_pack.reserve(h_shell_tiles);
  const auto sl_hrhs_tiles = meta_pack.reserve(h_heavy_rhs_tiles);
  std::vector<enzo::staging::Slice<MGWorkTile>> sl_relax_tiles(
      static_cast<std::size_t>(max_heavy_fine_bottom));
  std::vector<enzo::staging::Slice<MGWorkTile>> sl_cell_tiles(
      static_cast<std::size_t>(max_heavy_fine_bottom));
  std::vector<enzo::staging::Slice<MGWorkTile>> sl_restrict_tiles(
      static_cast<std::size_t>(max_heavy_fine_bottom));
  for (int dep = 0; dep < max_heavy_fine_bottom; ++dep) {
    sl_relax_tiles[dep] = meta_pack.reserve(h_relax_tiles[dep]);
    sl_cell_tiles[dep] = meta_pack.reserve(h_cell_tiles[dep]);
    sl_restrict_tiles[dep] = meta_pack.reserve(h_restrict_tiles[dep]);
  }
  const std::size_t total_slab_bytes = pyramid_bytes + team_scr_bytes + nm_part_bytes + nm_bytes;

  auto *d_slab =
      static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(total_slab_bytes));
  Real *d_pyr = reinterpret_cast<Real *>(d_slab);
  Real *d_team_scr =
      (light_scr_bytes > 0) ? reinterpret_cast<Real *>(d_slab + pyramid_bytes) : nullptr;
  Real *d_heavy_team_scr = (heavy_scr_bytes > 0)
                               ? reinterpret_cast<Real *>(d_slab + pyramid_bytes + light_scr_bytes)
                               : nullptr;
  Real *d_nm_part = (nm_part_bytes > 0)
                        ? reinterpret_cast<Real *>(d_slab + pyramid_bytes + team_scr_bytes)
                        : nullptr;
  Real *d_nm = reinterpret_cast<Real *>(d_slab + pyramid_bytes + team_scr_bytes + nm_part_bytes);

  meta_pack.allocate();

  std::size_t off = 0;
  for (int p = 0; p < num_patches; ++p) {
    bind_mg_device_pyramid_ptrs(h_descs[static_cast<std::size_t>(p)], d_pyr, off);
  }

  /* Stage contiguous pinned host metadata buffer (with embedded device pointers) and upload in 1 H2D. */
  auto *d_ctrl = meta_pack.device_ptr(sl_ctrl);
  auto *d_descs = meta_pack.device_ptr(sl_descs);
  int *d_light_patches = meta_pack.device_ptr(sl_light);
  int *d_light_shell_patches = meta_pack.device_ptr(sl_light_shell);
  int *d_heavy_patches = meta_pack.device_ptr(sl_heavy);
  int *d_persist_patches = meta_pack.device_ptr(sl_persist);
  int *d_active = meta_pack.device_ptr(sl_active);
  MGRhsScaleDesc *d_rhs_scales = meta_pack.device_ptr(sl_rhs_sc);
  PotDestDesc *d_pot_dests = meta_pack.device_ptr(sl_pdest);
  PotOverlapDesc *d_pot_overlaps = meta_pack.device_ptr(sl_pov);
  PotShellTile *d_shell_tiles = meta_pack.device_ptr(sl_psht);
  MGWorkTile *d_heavy_rhs_tiles = meta_pack.device_ptr(sl_hrhs_tiles);

  meta_pack.copy_in(sl_light, h_light_patches);
  meta_pack.copy_in(sl_light_shell, h_light_shell_patches);
  meta_pack.copy_in(sl_heavy, h_heavy_patches);
  meta_pack.copy_in(sl_persist, h_persist_patches);
  if (!sl_active.empty()) {
    int *h_act_init = meta_pack.host_ptr(sl_active);
    for (int p = 0; p < num_patches; ++p) {
      h_act_init[p] = 1;
    }
  }
  meta_pack.copy_in(sl_rhs_sc, h_rhs_scales, sl_rhs_sc.count);
  meta_pack.copy_in(sl_pdest, h_pot_dests, sl_pdest.count);
  meta_pack.copy_in(sl_pov, h_pot_overlaps, sl_pov.count);
  meta_pack.copy_in(sl_psht, h_shell_tiles);
  meta_pack.copy_in(sl_hrhs_tiles, h_heavy_rhs_tiles);

  MGWorkTile *d_relax_tiles[kMaxGpuMGDepth] = {};
  MGWorkTile *d_cell_tiles[kMaxGpuMGDepth] = {};
  MGWorkTile *d_restrict_tiles[kMaxGpuMGDepth] = {};
  for (int dep = 0; dep < max_heavy_fine_bottom; ++dep) {
    meta_pack.copy_in(sl_relax_tiles[dep], h_relax_tiles[dep]);
    d_relax_tiles[dep] = meta_pack.device_ptr(sl_relax_tiles[dep]);
    meta_pack.copy_in(sl_cell_tiles[dep], h_cell_tiles[dep]);
    d_cell_tiles[dep] = meta_pack.device_ptr(sl_cell_tiles[dep]);
    meta_pack.copy_in(sl_restrict_tiles[dep], h_restrict_tiles[dep]);
    d_restrict_tiles[dep] = meta_pack.device_ptr(sl_restrict_tiles[dep]);
  }

  h_ctrl.descs = d_descs;
  h_ctrl.team_scr = d_team_scr;
  h_ctrl.heavy_team_scr = d_heavy_team_scr;
  h_ctrl.nm_part = d_nm_part;
  h_ctrl.nm = d_nm;
  h_ctrl.light_patches = d_light_patches;
  h_ctrl.light_shell_patches = d_light_shell_patches;
  h_ctrl.heavy_patches = d_heavy_patches;
  h_ctrl.persist_patches = d_persist_patches;
  h_ctrl.rhs_scales = d_rhs_scales;
  h_ctrl.pot_dests = d_pot_dests;
  h_ctrl.pot_overlaps = d_pot_overlaps;
  meta_pack.copy_in_scalar(sl_ctrl, h_ctrl);
  meta_pack.copy_in(sl_descs, h_descs.data(), sl_descs.count);

  meta_pack.upload(0, enzo::target::FieldGroupIndex::kCount);

#define ENZO_MG_PRAGMA_IMPL(x) _Pragma(#x)
#if defined(__INTEL_LLVM_COMPILER)
/* Intel oneAPI icpx 2026.0 emits invalid LLVM IR (dominance error) for
   `nowait depend(...)` on `#pragma omp target` inside capturing lambdas.
   Execute those target launches synchronously on IntelLLVM while keeping
   asynchronous task dependencies unchanged for NVIDIA, AMD, and CPU builds. */
#define ENZO_MG_TARGET_DEP(tok, ...) ENZO_MG_PRAGMA_IMPL(omp target __VA_ARGS__)
#else
#define ENZO_MG_TARGET_DEP(tok, ...) \
  ENZO_MG_PRAGMA_IMPL(omp target __VA_ARGS__ nowait depend(inout : tok))
#endif

#if !defined(__INTEL_LLVM_COMPILER)
  int light_dep_tok = 0;
  int heavy_dep_tok = 0;
#endif

  auto launch_copy_pot_shell = [&](int pot_it, bool sync_mode) {
    if (d_pot_dests == nullptr || d_pot_overlaps == nullptr || d_shell_tiles == nullptr ||
        h_shell_tiles.empty()) {
      return;
    }
    const int do_avg_i = (pot_it > 0) ? 1 : 0;
    const std::size_t total_shell = h_shell_tiles.size() * static_cast<std::size_t>(kShellTile);
    const int reset_heavy = (sync_mode && num_heavy > 0) ? num_heavy : 0;
    if (sync_mode) {
#pragma omp target teams distribute parallel for thread_limit(256) device(dev)  \
    is_device_ptr(d_pot_dests, d_pot_overlaps, d_shell_tiles, d_ctrl, d_active) \
    firstprivate(do_avg_i, total_shell, reset_heavy)
      for (std::size_t w = 0; w < total_shell; ++w) {
        const std::size_t bid = w >> 8;
        const int tid = static_cast<int>(w & 255u);
        const PotShellTile tile = d_shell_tiles[bid];
        const PotDestDesc &dd = d_pot_dests[tile.dest_idx];
        const int sh = tile.start_sh + tid;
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
      ENZO_MG_TARGET_DEP(light_dep_tok,
                         teams distribute parallel for thread_limit(256) device(dev)
                             is_device_ptr(d_pot_dests, d_pot_overlaps, d_shell_tiles)
                                 firstprivate(do_avg_i, total_shell))
      for (std::size_t w = 0; w < total_shell; ++w) {
        const std::size_t bid = w >> 8;
        const int tid = static_cast<int>(w & 255u);
        const PotShellTile tile = d_shell_tiles[bid];
        const PotDestDesc &dd = d_pot_dests[tile.dest_idx];
        const int sh = tile.start_sh + tid;
        if (sh < dd.n_shell) {
          apply_pot_boundary_shell_cell<false>(dd, d_pot_overlaps, sh, true, do_avg_i != 0);
        }
      }
    }
  };

  auto launch_light_patches = [&](int outer_it) {
    if (use_grid_stride_light) {
      const int total_threads = n_persist * kLightTPB;
      const int pit_base = outer_it;
      const int active_light = (pit_base == 0) ? num_light : num_light_shell;
      if (active_light <= 0) {
        return;
      }
      ENZO_MG_TARGET_DEP(
          light_dep_tok,
          teams distribute parallel for num_teams(n_persist) num_threads(kLightTPB)
              thread_limit(kLightTPB) dist_schedule(static, kLightTPB) schedule(static, 1)
                  device(dev) is_device_ptr(d_ctrl)
                      firstprivate(total_threads, pit_base, n_persist, active_light))
      for (int raw_id = 0; raw_id < total_threads; ++raw_id) {
        const int actual_nth = omp_get_num_threads();
        const int team_id = omp_get_team_num();
        const int tid = omp_get_thread_num();
        if (raw_id != team_id * kLightTPB + tid || team_id >= n_persist) {
          continue;
        }
        if (pit_base < 32) {
          const int *plist =
              (pit_base == 0) ? d_ctrl->light_patches : d_ctrl->light_shell_patches;
#pragma clang loop unroll(disable)
          for (;;) {
            if (tid == 0) {
              int next_k = 0;
#if defined(__NVPTX__)
              asm volatile("atom.add.s32 %0, [%1], 1;"
                           : "=r"(next_k)
                           : "l"(&d_ctrl->work_idx[pit_base])
                           : "memory");
#elif defined(__AMDGCN__)
              next_k = __atomic_fetch_add(&d_ctrl->work_idx[pit_base], 1, __ATOMIC_RELAXED);
#else
#ifdef _OPENMP
#pragma omp atomic capture
#endif
              next_k = d_ctrl->work_idx[pit_base]++;
#endif
              d_ctrl->team_cur_k[team_id] = next_k;
            }
            mg_team_sync();
            const int k = d_ctrl->team_cur_k[team_id];
            if (k >= active_light) {
              break;
            }
            const int p = plist[k];
            mg_light_patch_team_body(d_ctrl, p, team_id, tid, actual_nth, pit_base, kLightTPB);
            mg_team_sync();
          }
        } else {
          const int beg = d_ctrl->persist_beg[team_id];
          const int end_k = (pit_base == 0) ? d_ctrl->persist_all_end[team_id]
                                            : d_ctrl->persist_shell_end[team_id];
#pragma clang loop unroll(disable)
          for (int k = beg; k < end_k; ++k) {
            const int p = d_ctrl->persist_patches[k];
            mg_light_patch_team_body(d_ctrl, p, team_id, tid, actual_nth, pit_base, kLightTPB);
            mg_team_sync();
          }
        }
      }
      return;
    }
    const int active_light = (outer_it == 0) ? num_light : num_light_shell;
    if (active_light <= 0) {
      return;
    }
    const int pit_base = outer_it;
    const int total_threads = active_light * kLightTPB;
    ENZO_MG_TARGET_DEP(
        light_dep_tok,
        teams distribute parallel for num_teams(active_light) num_threads(kLightTPB)
            thread_limit(kLightTPB) dist_schedule(static, kLightTPB) schedule(static, 1)
                device(dev) is_device_ptr(d_ctrl)
                    firstprivate(total_threads, pit_base, active_light))
    for (int raw_id = 0; raw_id < total_threads; ++raw_id) {
      const int actual_nth = omp_get_num_threads();
      const int team_id = omp_get_team_num();
      const int tid = omp_get_thread_num();
      if (raw_id != team_id * kLightTPB + tid || team_id >= active_light) {
        continue;
      }
      const int p =
          (pit_base == 0) ? d_ctrl->light_patches[team_id] : d_ctrl->light_shell_patches[team_id];
      mg_light_patch_team_body(d_ctrl, p, team_id, tid, actual_nth, pit_base, kLightTPB);
    }
  };

  auto launch_heavy_rhs_scale = [&]() {
    if (d_rhs_scales == nullptr || d_heavy_rhs_tiles == nullptr || h_heavy_rhs_tiles.empty()) {
      return;
    }
    const std::size_t total_work = h_heavy_rhs_tiles.size() * static_cast<std::size_t>(kWorkTile);
    ENZO_MG_TARGET_DEP(heavy_dep_tok,
                       teams distribute parallel for thread_limit(256) device(dev)
                           is_device_ptr(d_rhs_scales, d_heavy_rhs_tiles) firstprivate(total_work))
    for (std::size_t w = 0; w < total_work; ++w) {
      const MGWorkTile tile = d_heavy_rhs_tiles[w >> 8];
      const int cell = tile.start_idx + static_cast<int>(w & 255u);
      const MGRhsScaleDesc sl = d_rhs_scales[tile.patch_idx];
      if (cell < static_cast<int>(sl.sz)) {
        sl.rhs[cell] = sl.gmf[cell] * sl.c;
      }
    }
  };

  auto launch_heavy_fine_relax = [&](int dep) {
    MGWorkTile *d_tiles = d_relax_tiles[dep];
    if (d_tiles == nullptr || h_relax_tiles[dep].empty()) {
      return;
    }
    const Real coef3 = Real(1.0) / Real(6.0);
    const std::size_t total_work = h_relax_tiles[dep].size() * static_cast<std::size_t>(kWorkTile);
    for (int ipass = 0; ipass < 2; ++ipass) {
      ENZO_MG_TARGET_DEP(heavy_dep_tok,
                         teams distribute parallel for thread_limit(256) device(dev)
                             is_device_ptr(d_descs, d_active, d_tiles)
                                 firstprivate(dep, ipass, coef3, total_work))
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
        mg_relax_gs_point_fdiv_3d<false>(pd, static_cast<int>(dep), ipass, c, coef3);
      }
    }
  };

  auto launch_heavy_fine_defect = [&](int dep) {
    MGWorkTile *d_tiles = d_cell_tiles[dep];
    if (d_tiles == nullptr || h_cell_tiles[dep].empty()) {
      return;
    }
    const std::size_t total_work = h_cell_tiles[dep].size() * static_cast<std::size_t>(kWorkTile);
    ENZO_MG_TARGET_DEP(heavy_dep_tok,
                       teams distribute parallel for thread_limit(256) device(dev)
                           is_device_ptr(d_descs, d_active, d_tiles) firstprivate(dep, total_work))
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
      mg_defect_cell_fdiv_3d<false>(pd, static_cast<int>(dep), idx);
    }
  };

  auto launch_heavy_fine_restrict_and_zero = [&](int dep) {
    MGWorkTile *d_tiles = d_restrict_tiles[dep];
    if (d_tiles == nullptr || h_restrict_tiles[dep].empty()) {
      return;
    }
    const std::size_t total_work =
        h_restrict_tiles[dep].size() * static_cast<std::size_t>(kWorkTile);
    ENZO_MG_TARGET_DEP(heavy_dep_tok,
                       teams distribute parallel for thread_limit(256) device(dev)
                           is_device_ptr(d_descs, d_active, d_tiles) firstprivate(dep, total_work))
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
      mg_restrict_cell_fdiv_3d<false>(pd, static_cast<int>(dep), c);
    }
  };

  auto launch_heavy_fine_prolong_add = [&](int dep) {
    MGWorkTile *d_tiles = d_cell_tiles[dep];
    if (d_tiles == nullptr || h_cell_tiles[dep].empty()) {
      return;
    }
    const std::size_t total_work = h_cell_tiles[dep].size() * static_cast<std::size_t>(kWorkTile);
    ENZO_MG_TARGET_DEP(heavy_dep_tok,
                       teams distribute parallel for thread_limit(256) device(dev)
                           is_device_ptr(d_descs, d_active, d_tiles) firstprivate(dep, total_work))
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
      mg_prolong_add_cell_fdiv_3d<false>(pd, static_cast<int>(dep), c);
    }
  };

  auto launch_heavy_coarse_sub_vcycle = [&]() {
    const int total_threads = num_heavy * kLightTPB;
    ENZO_MG_TARGET_DEP(heavy_dep_tok,
                       teams distribute parallel for num_teams(num_heavy) num_threads(kLightTPB)
                           thread_limit(kLightTPB) dist_schedule(static, kLightTPB)
                               schedule(static, 1) device(dev)
                                   is_device_ptr(d_descs, d_active, d_heavy_patches)
                                       firstprivate(total_threads, num_heavy))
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
      Real dummy_sq = Real(0.0);
      Real dummy_mn = Real(0.0);
      (void)mg_team_sub_vcycle<false, false>(pd, static_cast<int>(pd.fine_bottom), true, tid,
                                             actual_nth, dummy_sq, dummy_mn);
    }
  };

  auto eval_heavy_norm_and_active = [&]() -> bool {
    const int nteams = num_heavy * norm_tpp;
    const int total_threads = nteams * kTPB;
    ENZO_MG_TARGET_DEP(heavy_dep_tok,
                       teams distribute parallel for num_teams(nteams) thread_limit(kTPB)
                           dist_schedule(static, kTPB) schedule(static, 1) device(dev)
                               is_device_ptr(d_ctrl, d_active)
                                   firstprivate(total_threads, nteams, norm_tpp))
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
      Real s_sq = Real(0.0);
      Real s_mn = Real(0.0);
      mg_team_reduce_sq_mn(t_sq, t_mn, loc_sq, loc_mn, tid, actual_nth, s_sq, s_mn);
      if (tid == 0) {
        Real *nm_part = d_ctrl->nm_part;
        nm_part[(2 * hp) * norm_tpp + t] = s_sq;
        nm_part[(2 * hp + 1) * norm_tpp + t] = s_mn;
      }
    }

    /* Finalize norms & update d_active / d_ctrl->any_active on GPU (4-byte pinned D2H only). */
    ENZO_MG_TARGET_DEP(heavy_dep_tok,
                       teams distribute parallel for num_teams(1) num_threads(256)
                           thread_limit(256) dist_schedule(static, 256) schedule(static, 1)
                               device(dev) is_device_ptr(d_ctrl, d_active)
                                   firstprivate(num_heavy, norm_tpp))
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
        if (mg_patch_converged(pd, s_sq, s_mn)) {
          d_active[p] = 0;
        } else {
          d_active[p] = 1;
#pragma omp atomic write
          d_ctrl->any_active = 1;
        }
      }
    }

#if !defined(__INTEL_LLVM_COMPILER)
#pragma omp taskwait depend(in : heavy_dep_tok)
#endif
    int h_any_active = 0;
    if (enzo::target::unified_memory_compiled()) {
      h_any_active = d_ctrl->any_active;
    } else {
      const enzo::staging::Slice<int> sl_any{
          sl_ctrl.offset + offsetof(MGPersistentCtrl, any_active), sizeof(int), 1};
      h_any_active = meta_pack.download_scalar(sl_any, 0, enzo::target::FieldGroupIndex::kCount);
    }
    return (h_any_active != 0);
  };

  static_assert(NUM_CYCLES == 1, "Persistent GPU multigrid assumes NUM_CYCLES == 1");
  int h_unconverged = 0;
  std::vector<Real> h_nm;

  const bool has_pot_shell =
      use_persistent_schwarz || (d_pot_dests != nullptr && d_pot_overlaps != nullptr &&
                                 d_shell_tiles != nullptr && !h_shell_tiles.empty());
  const int outer_launches =
      (has_pot_shell || between_iters_cb != nullptr) ? static_cast<int>(num_pot_iters) : 1;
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

  if (use_persistent_schwarz) {
    const int total_threads = n_persist * kLightTPB;
#pragma omp target teams distribute parallel for num_teams(n_persist) num_threads(kLightTPB) \
    thread_limit(kLightTPB) dist_schedule(static, kLightTPB) schedule(static, 1) device(dev) \
    is_device_ptr(d_ctrl) firstprivate(total_threads, n_persist, outer_launches)
    for (int raw_id = 0; raw_id < total_threads; ++raw_id) {
      const int actual_nth = omp_get_num_threads();
      const int team_id = omp_get_team_num();
      const int tid = omp_get_thread_num();
      if (raw_id != team_id * kLightTPB + tid || team_id >= n_persist) {
        continue;
      }
      const int beg = d_ctrl->persist_beg[team_id];
      const int sh_end = d_ctrl->persist_shell_end[team_id];
      const int all_end = d_ctrl->persist_all_end[team_id];
      int epoch = 0;
#pragma clang loop unroll(disable)
      for (int outer_it = 0; outer_it < outer_launches; ++outer_it) {
        const int end_k = (outer_it == 0) ? all_end : sh_end;
#pragma clang loop unroll(disable)
        for (int k = beg; k < end_k; ++k) {
          const int p = d_ctrl->persist_patches[k];
          mg_light_patch_team_body(d_ctrl, p, team_id, tid, actual_nth, outer_it, kLightTPB);
          mg_team_sync();
        }
        mg_grid_barrier(d_ctrl, n_persist, tid, epoch);
#pragma clang loop unroll(disable)
        for (int k = beg; k < sh_end; ++k) {
          const int p = d_ctrl->persist_patches[k];
          const int didx = d_ctrl->descs[p].pot_dest_idx;
          if (didx >= 0) {
            const enzo::grav::PotDestDesc &dd = d_ctrl->pot_dests[didx];
            const int nsh = dd.n_shell;
            for (int sh = tid; sh < nsh; sh += actual_nth) {
              enzo::grav::apply_pot_boundary_shell_cell<true>(dd, d_ctrl->pot_overlaps, sh, true,
                                                              outer_it > 0);
            }
          }
        }
        if (outer_it + 1 < outer_launches) {
          mg_grid_barrier(d_ctrl, n_persist, tid, epoch);
        }
      }
    }
  } else
  for (int outer_it = 0; outer_it < outer_launches; ++outer_it) {
    /* 1) Light patches: 1 team (512 threads) per patch, runs CONCURRENTLY with heavy patches! */
    if (num_light > 0) {
      launch_light_patches(outer_it);
    }

    /* 2) Heavy patches: compact tiled all-SM fine + 512-thread coarse sub-V-cycle. */
    if (num_heavy > 0 && (outer_it == 0 || any_heavy_has_shell)) {
      bool any_act = true;
      for (int iter = 0; iter < static_cast<int>(max_iter) && any_act; ++iter) {
        for (int dep = 0; dep < max_heavy_fine_bottom; ++dep) {
          for (int sm = 0; sm < PRE_SMOOTH; ++sm)
            launch_heavy_fine_relax(dep);
          launch_heavy_fine_defect(dep);
          launch_heavy_fine_restrict_and_zero(dep);
        }
        launch_heavy_coarse_sub_vcycle();
        for (int dep = max_heavy_fine_bottom - 1; dep >= 0; --dep) {
          launch_heavy_fine_prolong_add(dep);
          for (int sm = 0; sm < POST_SMOOTH; ++sm)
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
    if (between_iters_cb != nullptr) {
#if !defined(__INTEL_LLVM_COMPILER)
#pragma omp taskwait
#endif
      if (between_iters_cb(between_iters_ctx, outer_it) == FAIL) {
        enzo::device_pool::free_device_slab(d_slab, total_slab_bytes);
        return FAIL;
      }
    } else if (has_pot_shell) {
      if (num_heavy > 0) {
        /* Join both Light and Heavy streams before updating shared boundary shells. */
#if !defined(__INTEL_LLVM_COMPILER)
#pragma omp taskwait
#endif
        launch_copy_pot_shell(outer_it, true);
      } else {
        /* Light-only: keep entire Schwarz loop pipelined on light_dep_tok! */
        launch_copy_pot_shell(outer_it, false);
      }
    }
  }

#if !defined(__INTEL_LLVM_COMPILER)
#pragma omp taskwait
#endif

#undef ENZO_MG_TARGET_DEP
#undef ENZO_MG_PRAGMA_IMPL

  if (num_light > 0) {
    int light_unconv = 0;
    if (enzo::target::unified_memory_compiled()) {
      light_unconv = d_ctrl->unconverged;
    } else {
      const enzo::staging::Slice<int> sl_unconv{
          sl_ctrl.offset + offsetof(MGPersistentCtrl, unconverged), sizeof(int), 1};
      light_unconv = meta_pack.download_scalar(sl_unconv, 0, enzo::target::FieldGroupIndex::kCount);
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
    for (int p = 0; p < num_patches; ++p) {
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

int MultigridSolverBatchDevice(int num_patches, Real *const d_RHS_in[], Real *const d_Sol_in[],
                               const int TopDims_in[][MAX_DIMENSION], const Real tol_in[],
                               int max_iter, Real *out_norms = nullptr, Real *out_means = nullptr);

int MultigridSolverBatchDevice(int num_patches, [[maybe_unused]] Real *const d_RHS_in[],
                               [[maybe_unused]] Real *const d_Sol_in[],
                               [[maybe_unused]] const int TopDims_in[][MAX_DIMENSION],
                               [[maybe_unused]] const Real tol_in[], [[maybe_unused]] int max_iter,
                               [[maybe_unused]] Real *out_norms, [[maybe_unused]] Real *out_means) {
  if (num_patches <= 0) {
    return SUCCESS;
  }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  if (enzo::grav::QueryPersistentMultigridTeams() > 0) {
    const int pret = enzo::grav::MultigridSolverPersistentDevice(
        num_patches, d_RHS_in, d_Sol_in, TopDims_in, tol_in, max_iter, 1, nullptr, nullptr, 0,
        nullptr, 0, 0, out_norms, out_means);
    if (pret == SUCCESS) {
      return SUCCESS;
    }
  }
  const int dev = enzo::target::target_device();
  std::vector<MGDevicePatchDesc> h_descs(static_cast<std::size_t>(num_patches));
  std::size_t total_ws_elems = 0;
  int max_fine_bottom = 0;

  for (int p = 0; p < num_patches; ++p) {
    init_mg_device_patch_pyramid(h_descs[static_cast<std::size_t>(p)], d_RHS_in[p], d_Sol_in[p],
                                 TopDims_in[p], tol_in[p], total_ws_elems, max_fine_bottom);
#if defined(__INTEL_LLVM_COMPILER)
    /* Intel oneAPI icpx Level Zero miscompiles nested `#pragma omp parallel` inside
       non-SPMD `#pragma omp target teams distribute` (launch_coarse_sub_vcycle).
       Keep every V-cycle depth on pure SPMD `target teams distribute parallel for`. */
    h_descs[static_cast<std::size_t>(p)].fine_bottom = h_descs[static_cast<std::size_t>(p)].bottom;
    if (h_descs[static_cast<std::size_t>(p)].fine_bottom > max_fine_bottom) {
      max_fine_bottom = h_descs[static_cast<std::size_t>(p)].fine_bottom;
    }
#endif
  }

  constexpr int kNormThreadsPerPatch = 256;
#if defined(__INTEL_LLVM_COMPILER)
  constexpr bool kUseScratchNorm = true;
#else
  const bool kUseScratchNorm = (num_patches > 1);
#endif
  const std::size_t nm_part_elems =
      kUseScratchNorm
          ? enzo::target::align_up_elements(
                static_cast<std::size_t>(2 * num_patches * kNormThreadsPerPatch), sizeof(Real))
          : 0;
  const std::size_t nm_elems =
      (!enzo::target::unified_memory_compiled() && kUseScratchNorm)
          ? enzo::target::align_up_elements(static_cast<std::size_t>(2 * num_patches), sizeof(Real))
          : 0;
  const std::size_t ws_bytes = (total_ws_elems + nm_part_elems + nm_elems) * sizeof(Real);
  Real *d_ws = (ws_bytes > 0) ? static_cast<Real *>(enzo::device_pool::alloc_device_slab(ws_bytes))
                              : nullptr;

  std::size_t off = 0;
  for (int p = 0; p < num_patches; ++p) {
    bind_mg_device_pyramid_ptrs(h_descs[static_cast<std::size_t>(p)], d_ws, off);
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
  int max_cells_at_depth[kMaxGpuMGDepth] = {};
  int max_int_at_depth[kMaxGpuMGDepth] = {};
  for (int d = 0; d < kMaxGpuMGDepth; ++d) {
    int mc = 0, mi = 0;
    for (int p = 0; p < num_patches; ++p) {
      const MGDevicePatchDesc &pd = h_descs[static_cast<std::size_t>(p)];
      if (d <= pd.bottom) {
        if (pd.size[d] > mc)
          mc = pd.size[d];
        const int nx = enzo::max(pd.dims[d][0] - 2, int(0));
        const int ny = enzo::max(pd.dims[d][1] - 2, int(0));
        const int nz = enzo::max(pd.dims[d][2] - 2, int(0));
        const int ic = ((nx + 1) / 2) * ny * nz;
        if (ic > mi)
          mi = ic;
      }
    }
    max_cells_at_depth[d] = mc;
    max_int_at_depth[d] = mi;
  }

  auto launch_fine_relax = [&](int dep) {
    const int half_mi = max_int_at_depth[dep];
    if (half_mi <= 0)
      return;
    const Real coef3 = Real(1.0) / Real(6.0);
    MGDevicePatchDesc *const descs_p = d_descs;
    const int np = num_patches;
    const int dev_id = dev;
    for (int ipass = 0; ipass < 2; ++ipass) {
      const int total_work = np * half_mi;
#pragma omp target teams distribute parallel for thread_limit(256) device(dev_id) \
    is_device_ptr(descs_p) firstprivate(np, half_mi, dep, ipass, coef3, total_work)
      for (int w = 0; w < total_work; ++w) {
        const int p = w / half_mi;
        const MGDevicePatchDesc &pd = descs_p[p];
        if (!pd.active || dep >= pd.fine_bottom)
          continue;
        mg_relax_rbgs_cell_div_3d(pd, dep, ipass, w - p * half_mi, coef3);
      }
    }
  };

  auto launch_fine_defect = [&](int dep) {
    const int mc = max_cells_at_depth[dep];
    if (mc <= 0)
      return;
    MGDevicePatchDesc *const descs_p = d_descs;
    const int np = num_patches;
    const int dev_id = dev;
    const int total_work = np * mc;
#pragma omp target teams distribute parallel for thread_limit(256) device(dev_id) \
    is_device_ptr(descs_p) firstprivate(np, mc, dep, total_work)
    for (int w = 0; w < total_work; ++w) {
      const int p = w / mc;
      const MGDevicePatchDesc &pd = descs_p[p];
      if (!pd.active || dep >= pd.fine_bottom)
        continue;
      const int idx = w - p * mc;
      if (idx >= pd.size[dep])
        continue;
      mg_defect_cell_div_3d(pd, dep, idx);
    }
  };

  auto launch_fine_restrict_and_zero = [&](int dep) {
    const int mc = max_cells_at_depth[dep + 1];
    if (mc <= 0)
      return;
    MGDevicePatchDesc *const descs_p = d_descs;
    const int np = num_patches;
    const int dev_id = dev;
    const int total_work = np * mc;
#pragma omp target teams distribute parallel for thread_limit(256) device(dev_id) \
    is_device_ptr(descs_p) firstprivate(np, mc, dep, total_work)
    for (int w = 0; w < total_work; ++w) {
      const int p = w / mc;
      const MGDevicePatchDesc &pd = descs_p[p];
      if (!pd.active || dep >= pd.fine_bottom || dep >= pd.bottom)
        continue;
      const int c = w - p * mc;
      if (c >= pd.size[dep + 1])
        continue;
      mg_restrict_cell_div_3d(pd, dep, c);
    }
  };

  auto launch_fine_prolong_add = [&](int dep) {
    const int mc = max_cells_at_depth[dep];
    if (mc <= 0)
      return;
    MGDevicePatchDesc *const descs_p = d_descs;
    const int np = num_patches;
    const int dev_id = dev;
    const int total_work = np * mc;
#pragma omp target teams distribute parallel for thread_limit(256) device(dev_id) \
    is_device_ptr(descs_p) firstprivate(np, mc, dep, total_work)
    for (int w = 0; w < total_work; ++w) {
      const int p = w / mc;
      const MGDevicePatchDesc &pd = descs_p[p];
      if (!pd.active || dep >= pd.fine_bottom || dep >= pd.bottom)
        continue;
      const int c = w - p * mc;
      if (c >= pd.size[dep])
        continue;
      mg_prolong_add_cell_div_3d(pd, dep, c);
    }
  };

  /* 1-team-per-active-patch coarse sub-V-cycle (levels fine_bottom .. bottom in ONE launch!). */
  auto launch_coarse_sub_vcycle = [&]() {
    const Real coef3 = Real(1.0) / Real(6.0);
    MGDevicePatchDesc *const descs_p = d_descs;
    const int np = num_patches;
    const int dev_id = dev;
#if defined(__INTEL_LLVM_COMPILER)
    /* Pure SPMD bottom-level RB-GS solve (all levels < bottom ran via launch_fine_*). */
    int max_bot_half = 0;
    for (int p = 0; p < np; ++p) {
      const MGDevicePatchDesc &pd = h_descs[static_cast<std::size_t>(p)];
      const int bot = pd.bottom;
      const int nx = enzo::max(pd.dims[bot][0] - 2, int(0));
      const int ny = enzo::max(pd.dims[bot][1] - 2, int(0));
      const int nz = enzo::max(pd.dims[bot][2] - 2, int(0));
      const int hc = ((nx + 1) / 2) * ny * nz;
      if (hc > max_bot_half) {
        max_bot_half = hc;
      }
    }
    if (max_bot_half <= 0) {
      return;
    }
    const std::int64_t total_work =
        static_cast<std::int64_t>(np) * static_cast<std::int64_t>(max_bot_half);
    for (int sm = 0; sm < 3 * PRE_SMOOTH; ++sm) {
      for (int ipass = 0; ipass < 2; ++ipass) {
#pragma omp target teams distribute parallel for thread_limit(256) device(dev_id) \
    is_device_ptr(descs_p) firstprivate(np, max_bot_half, ipass, coef3, total_work)
        for (std::int64_t w = 0; w < total_work; ++w) {
          const int p = static_cast<int>(w / max_bot_half);
          const MGDevicePatchDesc &pd = descs_p[p];
          if (!pd.active)
            continue;
          mg_relax_rbgs_cell_div_3d(
              pd, pd.bottom, ipass,
              static_cast<int>(w - static_cast<std::int64_t>(p) * max_bot_half), coef3);
        }
      }
    }
#else
#pragma omp target teams distribute thread_limit(128) device(dev_id) is_device_ptr(descs_p) \
    firstprivate(np, coef3)
    for (int p = 0; p < np; ++p) {
      const MGDevicePatchDesc &pd = descs_p[p];
      if (!pd.active)
        continue;
      const int fb = pd.fine_bottom;
      const int bot = pd.bottom;
#pragma omp parallel
      {
        auto calc_nhalf = [&](int dep) -> int {
          const int nx = pd.dims[dep][0] - 2;
          const int ny = pd.dims[dep][1] - 2;
          const int nz = pd.dims[dep][2] - 2;
          return ((nx + 1) / 2) * ny * nz;
        };
        /* Coarse down-sweep: fb .. bot - 1 */
        for (int dep = fb; dep < bot; ++dep) {
          const int nhalf = calc_nhalf(dep);
          for (int sm = 0; sm < PRE_SMOOTH; ++sm) {
            for (int ipass = 0; ipass < 2; ++ipass) {
#pragma omp for schedule(static)
              for (int c = 0; c < nhalf; ++c) {
                mg_relax_rbgs_cell_div_3d(pd, dep, ipass, c, coef3);
              }
            }
          }
#pragma omp for schedule(static)
          for (int idx = 0; idx < pd.size[dep]; ++idx) {
            mg_defect_cell_div_3d(pd, dep, idx);
          }

          const int dsz = pd.size[dep + 1];
#pragma omp for schedule(static)
          for (int c = 0; c < dsz; ++c) {
            mg_restrict_cell_div_3d(pd, dep, c);
          }
        }

        /* Bottom solve */
        {
          const int nhalf = calc_nhalf(bot);
          for (int sm = 0; sm < 3 * PRE_SMOOTH; ++sm) {
            for (int ipass = 0; ipass < 2; ++ipass) {
#pragma omp for schedule(static)
              for (int c = 0; c < nhalf; ++c) {
                mg_relax_rbgs_cell_div_3d(pd, bot, ipass, c, coef3);
              }
            }
          }
        }

        /* Coarse up-sweep: bot - 1 .. fb */
        for (int dep = bot - 1; dep >= fb; --dep) {
          const int sz = pd.size[dep];
#pragma omp for schedule(static)
          for (int c = 0; c < sz; ++c) {
            mg_prolong_add_cell_div_3d(pd, dep, c);
          }

          const int nhalf = calc_nhalf(dep);
          for (int sm = 0; sm < POST_SMOOTH; ++sm) {
            for (int ipass = 0; ipass < 2; ++ipass) {
#pragma omp for schedule(static)
              for (int c = 0; c < nhalf; ++c) {
                mg_relax_rbgs_cell_div_3d(pd, dep, ipass, c, coef3);
              }
            }
          }
        }
      }
    }
#endif
  };

  auto launch_norm_and_mean = [&]() -> bool {
    MGDevicePatchDesc *const descs_p = d_descs;
    Real *const nm_part_p = d_nm_part;
    Real *const nm_p = d_nm;
    const int np = num_patches;
    const int dev_id = dev;
    if (!kUseScratchNorm) {
      if (h_descs[0].active) {
        const int sz0 = h_descs[0].size[0];
        constexpr int kMaxSingleWorkers = 8192;
        const int nw = (sz0 < kMaxSingleWorkers) ? sz0 : kMaxSingleWorkers;
        Real lsq = Real(0.0);
        Real lmn = Real(0.0);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev_id) \
    is_device_ptr(descs_p) reduction(+ : lsq, lmn) firstprivate(sz0, nw)
        for (int wid = 0; wid < nw; ++wid) {
          const MGDevicePatchDesc &pd = descs_p[0];
          Real loc_sq = Real(0.0);
          Real loc_mn = Real(0.0);
          for (int idx = wid; idx < sz0; idx += nw) {
            mg_norm_accum_cell_div_3d(pd, idx, loc_sq, loc_mn);
          }
          lsq += loc_sq;
          lmn += loc_mn;
        }
        h_nm[0] = lsq;
        h_nm[1] = lmn;
      }
    } else {
      const int total_workers = np * kNormThreadsPerPatch;
#pragma omp target teams distribute parallel for thread_limit(256) device(dev_id) \
    is_device_ptr(descs_p, nm_part_p) firstprivate(np, total_workers)
      for (int w = 0; w < total_workers; ++w) {
        const int p = w / kNormThreadsPerPatch;
        const int tid = w - p * kNormThreadsPerPatch;
        const MGDevicePatchDesc &pd = descs_p[p];
        Real lsq = Real(0.0);
        Real lmn = Real(0.0);
        if (pd.active) {
          const int sz = pd.size[0];
          for (int idx = tid; idx < sz; idx += kNormThreadsPerPatch) {
            mg_norm_accum_cell_div_3d(pd, idx, lsq, lmn);
          }
        }
        nm_part_p[(2 * p) * kNormThreadsPerPatch + tid] = lsq;
        nm_part_p[(2 * p + 1) * kNormThreadsPerPatch + tid] = lmn;
      }

      const int num_q = 2 * np;
#pragma omp target teams distribute parallel for device(dev_id) is_device_ptr(nm_part_p, nm_p) \
    firstprivate(num_q)
      for (int q = 0; q < num_q; ++q) {
        const Real *base = nm_part_p + q * kNormThreadsPerPatch;
        Real sum = Real(0.0);
        for (int t = 0; t < kNormThreadsPerPatch; ++t) {
          sum += base[t];
        }
        nm_p[q] = sum;
      }

      if (!enzo::target::unified_memory_compiled()) {
        enzo::device_pool::memcpy_d2h(h_nm.data(), d_nm, nm_bytes, 0,
                                      enzo::target::FieldGroupIndex::kCount);
      }
    }

    bool any_active = false;
    bool active_changed = false;
    for (int p = 0; p < num_patches; ++p) {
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
  int iter = 0;
  int repeat = 0;
  while (iter < max_iter && any_active) {
    for (int cyc = 0; cyc < NUM_CYCLES; ++cyc) {
      for (int dep = 0; dep < max_fine_bottom; ++dep) {
        for (int sm = 0; sm < PRE_SMOOTH; ++sm)
          launch_fine_relax(dep);
        launch_fine_defect(dep);
        launch_fine_restrict_and_zero(dep);
      }
      launch_coarse_sub_vcycle();
      for (int dep = max_fine_bottom - 1; dep >= 0; --dep) {
        launch_fine_prolong_add(dep);
        for (int sm = 0; sm < POST_SMOOTH; ++sm)
          launch_fine_relax(dep);
      }
    }
    iter++;
    any_active = launch_norm_and_mean();
  }

  /* Post-V-cycle top-level RB-GS polish for any remaining active patches */
  while (repeat < 200 && any_active) {
    const int half_mi = max_int_at_depth[0];
    const Real coef3 = Real(1.0) / Real(6.0);
    for (int ipass = 0; ipass < 2; ++ipass) {
      const int total_work = num_patches * half_mi;
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_descs) firstprivate(num_patches, half_mi, ipass, coef3, total_work)
      for (int w = 0; w < total_work; ++w) {
        const int p = w / half_mi;
        const MGDevicePatchDesc &pd = d_descs[p];
        if (!pd.active)
          continue;
        mg_relax_rbgs_cell_div_3d(pd, 0, ipass, w - p * half_mi, coef3);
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
    int first_p = -1;
    Real first_norm = Real(0.0), first_mean = Real(0.0), first_ratio = Real(0.0),
         first_tol = Real(0.0);
    for (int p = 0; p < num_patches; ++p) {
      if (h_descs[static_cast<std::size_t>(p)].active) {
        first_p = p;
        const Real inv_sz =
            Real(1.0) / static_cast<Real>(h_descs[static_cast<std::size_t>(p)].size[0]);
        first_norm = enzo::sqrt(h_nm[2 * p]) * inv_sz;
        first_mean = h_nm[2 * p + 1] * inv_sz;
        first_ratio = (first_mean > Real(0.0)) ? (first_norm / first_mean) : first_norm;
        first_tol = tol_in[p];
        break;
      }
    }
    ENZO_VFAIL(
        "MultigridSolverBatchDevice: failed to converge after {} V-cycles + {} repeats "
        "(patch {} norm={:g}, mean={:g}, ratio={:g}, tol={:g})\n",
        iter, repeat, first_p, first_norm, first_mean, first_ratio, first_tol)
  }
  return SUCCESS;
#else
  ENZO_FAIL("MultigridSolverBatchDevice called without ENZO_OMP_OFFLOAD support.\n");
#endif
}

int MultigridSolver(Real *TopRHS, Real *TopSolution, int Rank, int TopDims[], Real &norm,
                    Real &mean, int start_depth, Real tolerance, int max_iter) {
  /* declarations. */

  int i, dim, MinDim, bottom, cycle, smooth, Dims[MAX_DIMENSION][MAX_DEPTH], Size[MAX_DEPTH];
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
    int dims_arr[1][MAX_DIMENSION] = {{TopDims[0], TopDims[1], TopDims[2]}};
    Real *rhs_arr[1] = {d_rhs};
    Real *sol_arr[1] = {d_sol};
    Real tol_arr[1] = {tolerance};
    const int ret =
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

  int depth = 0;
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

  int iter = 0;
  Real tol_check = 2 * tolerance;

#if !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  const int mg_work_nt = enzo::max(1, Size[0] / 8192);
  const int mg_eff_nt = enzo::min(inner_nt, mg_work_nt);
  if (Rank == 3 && mg_eff_nt > 1 && Size[0] >= 16384) {
    const Real coef3 = Real(1.0) / Real(6.0);
    const int par_thresh = 16384;
    // Pre-zero all defect boundaries once (interior is overwritten each defect call).
    for (int dep = 0; dep < bottom; dep++) {
      zero_3d_boundary_faces(defect[dep], Dims[0][dep], Dims[1][dep], Dims[2][dep]);
    }

    // Find deepest level that runs in parallel; everything below runs in ONE single block.
    int par_bottom = 0;
    while (par_bottom < bottom && Size[par_bottom] >= par_thresh) {
      par_bottom++;
    }

    struct PaddedAccum {
      double sq;
      double mean;
      double pad[6];
    };
    const int max_tacc = (mg_eff_nt > 0) ? mg_eff_nt : 1;
    std::vector<PaddedAccum> tacc_buf(static_cast<std::size_t>(max_tacc),
                                      PaddedAccum{0.0, 0.0, {}});
    PaddedAccum *tacc = tacc_buf.data();

#ifdef _OPENMP
#pragma omp parallel num_threads(mg_eff_nt)
#endif
    {
#ifdef _OPENMP
      const int tid = omp_get_thread_num();
      const int nt = omp_get_num_threads();
#else
      const int tid = 0;
      const int nt = 1;
#endif
      int loc_iter = 0;
      int loc_repeat = 0;
      Real loc_tol = 2 * tolerance;
      auto relax_3d = [&](int dep) {
        const int d1 = Dims[0][dep];
        const int d2 = Dims[1][dep];
        const int d3 = Dims[2][dep];
        Real *__restrict__ sol = Solution[dep];
        const Real *__restrict__ rhs = RHS[dep];
        const Real h3 = Real(1.0) / (Real(d1 - 1) * Real(d2 - 1) * Real(d3 - 1));
        const int plane = d1 * d2;
        for (int ipass = 0; ipass < 2; ipass++) {
#ifdef _OPENMP
#pragma omp for collapse(2) schedule(static)
#endif
          for (int k = 1; k < d3 - 1; k++) {
            for (int j = 1; j < d2 - 1; j++) {
              const int base = (k * d2 + j) * d1;
              const int istart = 1 + ((k + j + ipass) & 1);
#ifdef _OPENMP
#pragma omp simd
#endif
              for (int ii = istart; ii < d1 - 1; ii += 2) {
                mg_rbgs_cell_3d<false, int>(sol, rhs, base + ii, d1, plane, h3, coef3);
              }
            }
          }
        }
      };

      auto calc_defect_3d = [&](int dep) {
        const int d1 = Dims[0][dep];
        const int d2 = Dims[1][dep];
        const int d3 = Dims[2][dep];
        const Real *__restrict__ sol = Solution[dep];
        const Real *__restrict__ rhs = RHS[dep];
        Real *__restrict__ def = defect[dep];
        const Real h3 = -Real(d1 - 1) * Real(d2 - 1) * Real(d3 - 1);
        const int plane = d1 * d2;
#ifdef _OPENMP
#pragma omp for collapse(2) schedule(static)
#endif
        for (int k = 1; k < d3 - 1; k++) {
          for (int j = 1; j < d2 - 1; j++) {
            const int base = (k * d2 + j) * d1;
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int ii = 1; ii < d1 - 1; ii++) {
              def[base + ii] = mg_defect_cell_3d<false, int>(sol, rhs, base + ii, d1, plane, h3);
            }
          }
        }
      };

      auto calc_norm_and_mean_0 = [&](bool inc_iter, bool inc_repeat) {
        const int d1 = Dims[0][0], d2 = Dims[1][0], d3 = Dims[2][0];
        const Real *sol = Solution[0];
        const Real *rhs = RHS[0];
        const Real h3 = -Real(d1 - 1) * Real(d2 - 1) * Real(d3 - 1);
        const int plane = d1 * d2;
        double lsq = 0.0;
        double lmn = 0.0;
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
        for (int k = 0; k < d3; k++) {
          const bool k_in = (k > 0 && k < d3 - 1);
          for (int j = 0; j < d2; j++) {
            const bool kj_in = k_in && (j > 0 && j < d2 - 1);
            const int base = (k * d2 + j) * d1;
            if (kj_in) {
              lmn += fabs(sol[base]) + fabs(sol[base + d1 - 1]);
#ifdef _OPENMP
#pragma omp simd reduction(+ : lmn, lsq)
#endif
              for (int ii = 1; ii < d1 - 1; ii++) {
                const int idx = base + ii;
                lmn += fabs(sol[idx]);
                const Real dv = mg_defect_cell_3d<false, int>(sol, rhs, idx, d1, plane, h3);
                lsq += static_cast<double>(dv) * static_cast<double>(dv);
              }
            } else {
              for (int ii = 0; ii < d1; ii++) {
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
        loc_tol = (loc_mean > enzo::real_epsilon) ? (loc_norm / loc_mean) : loc_norm;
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

      auto restrict_3d = [&](int dep, bool do_edges_and_zero) {
        const int sd1 = Dims[0][dep], sd2 = Dims[1][dep], sd3 = Dims[2][dep];
        const int dd1 = Dims[0][dep + 1], dd2 = Dims[1][dep + 1], dd3 = Dims[2][dep + 1];
        const Real *src = defect[dep];
        Real *dst = RHS[dep + 1];
        const Real fact1 = Real(sd1 - 1) / Real(dd1 - 1);
        const Real fact2 = Real(sd2 - 1) / Real(dd2 - 1);
        const Real fact3 = Real(sd3 - 1) / Real(dd3 - 1);
        const int splane = sd1 * sd2;
        const int dplane = dd1 * dd2;
        if (do_edges_and_zero) {
#ifdef _OPENMP
#pragma omp for collapse(2) schedule(static) nowait
#endif
          for (int k = 1; k < dd3 - 1; k++) {
            for (int j = 1; j < dd2 - 1; j++) {
              mg_restrict_interior_row_host(src, dst, sd1, splane, dd1, dplane, k, j, fact1, fact2,
                                            fact3);
            }
          }
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
          for (int k = 1; k < dd3 - 1; k++) {
            mg_restrict_y_faces_k_row(src, dst, sd1, sd2, splane, dd1, dd2, dplane, k, fact1,
                                      fact3);
          }
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
          for (int j = 0; j < dd2; j++) {
            mg_restrict_z_faces_j_row(src, dst, sd1, sd2, sd3, splane, dd1, dd3, dplane, j, fact1,
                                      fact2);
          }
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
          for (int ii = 0; ii < Size[dep + 1]; ii++)
            Solution[dep + 1][ii] = 0;
        } else {
#ifdef _OPENMP
#pragma omp for collapse(2) schedule(static)
#endif
          for (int k = 1; k < dd3 - 1; k++) {
            for (int j = 1; j < dd2 - 1; j++) {
              mg_restrict_interior_row_host(src, dst, sd1, splane, dd1, dplane, k, j, fact1, fact2,
                                            fact3);
            }
          }
        }
      };

      auto prolong_add_3d = [&](int dep) {
        const int sd1 = Dims[0][dep + 1], sd2 = Dims[1][dep + 1], sd3 = Dims[2][dep + 1];
        const int dd1 = Dims[0][dep], dd2 = Dims[1][dep], dd3 = Dims[2][dep];
        const Real *src = Solution[dep + 1];
        Real *dst = Solution[dep];
        const Real fact1 = Real(sd1 - 1) / Real(dd1 - 1);
        const Real fact2 = Real(sd2 - 1) / Real(dd2 - 1);
        const Real fact3 = Real(sd3 - 1) / Real(dd3 - 1);
        const int dplane = dd1 * dd2;
#ifdef _OPENMP
#pragma omp for collapse(2) schedule(static)
#endif
        for (int k = 0; k < dd3; k++) {
          for (int j = 0; j < dd2; j++) {
            mg_prolong_add_row_host(src, dst, sd1, sd2, sd3, dd1, dplane, k, j, fact1, fact2,
                                    fact3);
          }
        }
      };

      while (loc_iter < max_iter && loc_tol > tolerance) {
        for (int cyc = 0; cyc < NUM_CYCLES; cyc++) {
          // Parallel down-sweep including restriction into par_bottom!
          for (int dep = 0; dep < par_bottom; dep++) {
            for (int sm = 0; sm < PRE_SMOOTH; sm++)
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
              const int dep0 = par_bottom - 1;
              const int sd1 = Dims[0][dep0], sd2 = Dims[1][dep0], sd3 = Dims[2][dep0];
              const int dd1 = Dims[0][par_bottom], dd2 = Dims[1][par_bottom],
                        dd3 = Dims[2][par_bottom];
              const Real *src = defect[dep0];
              Real *dst = RHS[par_bottom];
              const Real fact1 = Real(sd1 - 1) / Real(dd1 - 1);
              const Real fact2 = Real(sd2 - 1) / Real(dd2 - 1);
              const Real fact3 = Real(sd3 - 1) / Real(dd3 - 1);
              const int splane = sd1 * sd2;
              const int dplane = dd1 * dd2;
              for (int k = 1; k < dd3 - 1; k++) {
                mg_restrict_y_faces_k_row(src, dst, sd1, sd2, splane, dd1, dd2, dplane, k, fact1,
                                          fact3);
              }
              for (int j = 0; j < dd2; j++) {
                mg_restrict_z_faces_j_row(src, dst, sd1, sd2, sd3, splane, dd1, dd3, dplane, j,
                                          fact1, fact2);
              }
              std::memset(Solution[par_bottom], 0,
                          static_cast<std::size_t>(Size[par_bottom]) * sizeof(Real));
            }
            mg_coarse_sub_vcycle_3d_serial_host(Solution, RHS, defect, Dims, Size, par_bottom,
                                                bottom);
          }

          // Parallel up-sweep from par_bottom - 1 down to 0
          for (int dep = par_bottom - 1; dep >= 0; dep--) {
            prolong_add_3d(dep);
            for (int sm = 0; sm < POST_SMOOTH; sm++)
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
  } else if (Rank == 3) {
    for (int dep = 0; dep < bottom; ++dep) {
      zero_3d_boundary_faces(defect[dep], Dims[0][dep], Dims[1][dep], Dims[2][dep]);
    }
    while (iter < max_iter && tol_check > tolerance) {
      for (cycle = 0; cycle < NUM_CYCLES; ++cycle) {
        mg_coarse_sub_vcycle_3d_serial_host(Solution, RHS, defect, Dims, Size, 0, bottom);
      }
      mg_calc_norm_mean_3d_serial_host(Solution[0], RHS[0], Dims[0][0], Dims[1][0], Dims[2][0],
                                       norm, mean);
      ++iter;
      tol_check = (mean > enzo::real_epsilon) ? (norm / mean) : norm;
    }
    int repeat = 0;
    while (repeat < 200 && tol_check > tolerance) {
      mg_relax_3d_serial_host(Solution[0], RHS[0], Dims[0][0], Dims[1][0], Dims[2][0]);
      mg_calc_norm_mean_3d_serial_host(Solution[0], RHS[0], Dims[0][0], Dims[1][0], Dims[2][0],
                                       norm, mean);
      tol_check = (mean > enzo::real_epsilon) ? (norm / mean) : norm;
      ++repeat;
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
    tol_check = (mean > enzo::real_epsilon) ? (norm / mean) : norm;

    //  printf("%" ISYM" (%" ISYM" %" ISYM" %" ISYM") %" GSYM" %" GSYM" %" GSYM"\n", iter, Dims[0][0], Dims[1][0],
    //	 Dims[2][0], norm, mean, tol_check);

  }  // end: iteration loop

  int repeat = 0;
  while (repeat < 200 && tol_check > tolerance) {
    FORTRAN_NAME(mg_relax)(Solution[0], RHS[0], &Rank, &Dims[0][0], &Dims[1][0], &Dims[2][0]);
    FORTRAN_NAME(mg_calc_defect)(Solution[0], RHS[0], defect[0], &Rank, &Dims[0][0], &Dims[1][0],
                                 &Dims[2][0], &norm);
    lmean = 0;
    for (i = 0; i < Size[0]; i++)
      lmean += fabs(Solution[0][i]);
    lmean /= Real(Size[0]);
    mean = lmean;
    tol_check = (mean > enzo::real_epsilon) ? (norm / mean) : norm;
    //    printf("%" ISYM" (%" ISYM" %" ISYM" %" ISYM") %" GSYM" %" GSYM" %" GSYM"\n", repeat, Dims[0][0], Dims[1][0],
    //	   Dims[2][0], norm, mean, tol_check);
    repeat++;
  }

  if (tol_check > tolerance) {
    ENZO_VFAIL("Too many iterations ({}): tol={:g}, check={:g}\n", iter, tolerance, tol_check)
  }

  return SUCCESS;
}

int MultigridSolverBatch(int num_patches, Real *const RHS_in[], Real *const Sol_in[],
                         const int TopDims_in[][MAX_DIMENSION], const Real tol_in[], int max_iter) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  if (enzo::target::gpu_active() && num_patches >= 1) {
    std::vector<Real *> d_rhs(static_cast<std::size_t>(num_patches), nullptr);
    std::vector<Real *> d_sol(static_cast<std::size_t>(num_patches), nullptr);
    std::vector<std::size_t> bytes(static_cast<std::size_t>(num_patches), 0);
    for (int p = 0; p < num_patches; ++p) {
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
    const int ret = MultigridSolverBatchDevice(num_patches, d_rhs.data(), d_sol.data(), TopDims_in,
                                               tol_in, max_iter);
    if (!enzo::target::unified_memory_compiled()) {
      for (int p = 0; p < num_patches; ++p) {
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
  static constexpr int kMaxBatch = 32;
  const int max_t = enzo_omp::max_threads();
  if (max_t <= 1 || num_patches < 2 || num_patches > kMaxBatch) {
    int Rank = 3;
    for (int b = 0; b < num_patches; b++) {
      int td[MAX_DIMENSION] = {TopDims_in[b][0], TopDims_in[b][1], TopDims_in[b][2]};
      Real norm = Real(1.0e20), mean = norm;
      if (MultigridSolver(RHS_in[b], Sol_in[b], Rank, td, norm, mean, 0, tol_in[b], max_iter) ==
          FAIL)
        return FAIL;
    }
    return SUCCESS;
  }

  int Dims[kMaxBatch][MAX_DIMENSION][MAX_DEPTH];
  int Size[kMaxBatch][MAX_DEPTH];
  int Bottom[kMaxBatch];
  Real *RHS[kMaxBatch][MAX_DEPTH];
  Real *Solution[kMaxBatch][MAX_DEPTH];
  Real *defect[kMaxBatch][MAX_DEPTH];

  std::size_t total_ws = 0;
  for (int b = 0; b < num_patches; b++) {
    Size[b][0] = 1;
    for (int d = 0; d < 3; d++) {
      Dims[b][d][0] = TopDims_in[b][d];
      Size[b][0] *= Dims[b][d][0];
    }
    RHS[b][0] = RHS_in[b];
    Solution[b][0] = Sol_in[b];
    int dep = 0;
    while (dep + 1 < MAX_DEPTH) {
      int min_dim = 1000000;
      for (int d = 0; d < 3; d++) {
        Dims[b][d][dep + 1] = (Dims[b][d][dep] + 1) / 2;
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
      int Rank = 3;
      for (int bb = 0; bb < num_patches; bb++) {
        int td[MAX_DIMENSION] = {TopDims_in[bb][0], TopDims_in[bb][1], TopDims_in[bb][2]};
        Real norm = Real(1.0e20), mean = norm;
        if (MultigridSolver(RHS_in[bb], Sol_in[bb], Rank, td, norm, mean, 0, tol_in[bb],
                            max_iter) == FAIL)
          return FAIL;
      }
      return SUCCESS;
    }
    for (int d = 0; d < Bottom[b]; d++) {
      total_ws +=
          static_cast<std::size_t>(Size[b][d]) + 2 * static_cast<std::size_t>(Size[b][d + 1]);
    }
  }

  static std::vector<Real> mg_batch_ws;
  if (mg_batch_ws.size() < total_ws)
    mg_batch_ws.resize(total_ws);
  Real *ws_ptr = mg_batch_ws.data();
  for (int b = 0; b < num_patches; b++) {
    for (int d = 0; d < Bottom[b]; d++) {
      defect[b][d] = ws_ptr;
      ws_ptr += Size[b][d];
      RHS[b][d + 1] = ws_ptr;
      ws_ptr += Size[b][d + 1];
      Solution[b][d + 1] = ws_ptr;
      ws_ptr += Size[b][d + 1];
      // Pre-zero defect[b][d] boundary faces once across all depths.
      zero_3d_boundary_faces(defect[b][d], Dims[b][0][d], Dims[b][1][d], Dims[b][2][d]);
    }
  }

  struct BatchLine {
    int b;
    int k;
    int j;
  };
  static std::vector<BatchLine> fine_int_lines;
  static std::vector<BatchLine> fine_all_lines;
  static std::vector<BatchLine> coarse_int_lines;
  fine_int_lines.clear();
  fine_all_lines.clear();
  coarse_int_lines.clear();
  std::size_t n_fi = 0, n_fa = 0, n_ci = 0;
  for (int b = 0; b < num_patches; b++) {
    n_fi += static_cast<std::size_t>(Dims[b][2][0] - 2) * (Dims[b][1][0] - 2);
    n_fa += static_cast<std::size_t>(Dims[b][2][0]) * Dims[b][1][0];
    n_ci += static_cast<std::size_t>(Dims[b][2][1] - 2) * (Dims[b][1][1] - 2);
  }
  fine_int_lines.reserve(n_fi);
  fine_all_lines.reserve(n_fa);
  coarse_int_lines.reserve(n_ci);
  for (int b = 0; b < num_patches; b++) {
    const int d2 = Dims[b][1][0], d3 = Dims[b][2][0];
    for (int k = 1; k < d3 - 1; k++)
      for (int j = 1; j < d2 - 1; j++)
        fine_int_lines.push_back({b, k, j});
    for (int k = 0; k < d3; k++)
      for (int j = 0; j < d2; j++)
        fine_all_lines.push_back({b, k, j});
    const int cd2 = Dims[b][1][1], cd3 = Dims[b][2][1];
    for (int k = 1; k < cd3 - 1; k++)
      for (int j = 1; j < cd2 - 1; j++)
        coarse_int_lines.push_back({b, k, j});
  }
  int n_fine_int = static_cast<int>(fine_int_lines.size());
  int n_fine_all = static_cast<int>(fine_all_lines.size());
  int n_coarse_int = static_cast<int>(coarse_int_lines.size());

  const Real coef3 = Real(1.0) / Real(6.0);

  Real tol_check[kMaxBatch];
  bool active[kMaxBatch];
  for (int b = 0; b < num_patches; b++) {
    tol_check[b] = 2 * tol_in[b];
    active[b] = true;
  }
  bool any_active = true;
  int iter = 0;
  int repeat = 0;

  std::size_t total_fine_cells = 0;
  for (int b = 0; b < num_patches; b++) {
    total_fine_cells += static_cast<std::size_t>(Size[b][0]);
  }
  const int work_threads =
      static_cast<int>(total_fine_cells / static_cast<std::size_t>(8192));
  const int batch_t = enzo::max(1, enzo::min(max_t, work_threads));

  struct BatchAccum {
    double sq[kMaxBatch];
    double mean[kMaxBatch];
  };
  const int max_batch_tacc = (batch_t > 0) ? batch_t : 1;
  static std::vector<BatchAccum> tacc_buf;
  if (static_cast<int>(tacc_buf.size()) < max_batch_tacc) {
    tacc_buf.resize(static_cast<std::size_t>(max_batch_tacc));
  }
  BatchAccum *tacc = tacc_buf.data();

#ifdef _OPENMP
#pragma omp parallel if (batch_t > 1) num_threads(batch_t)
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
      for (int ipass = 0; ipass < 2; ipass++) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int li = 0; li < n_fine_int; li++) {
          const int b = fine_int_lines[li].b;
          if (!active[b])
            continue;
          const int k = fine_int_lines[li].k;
          const int j = fine_int_lines[li].j;
          const int d1 = Dims[b][0][0], d2 = Dims[b][1][0], d3 = Dims[b][2][0];
          const int plane = d1 * d2;
          const Real h3 = Real(1.0) / (Real(d1 - 1) * Real(d2 - 1) * Real(d3 - 1));
          Real *__restrict__ sol = Solution[b][0];
          const Real *__restrict__ rhs = RHS[b][0];
          const int base = (k * d2 + j) * d1;
          const int istart = 1 + ((k + j + ipass) & 1);
#ifdef _OPENMP
#pragma omp simd
#endif
          for (int ii = istart; ii < d1 - 1; ii += 2) {
            mg_rbgs_cell_3d<false, int>(sol, rhs, base + ii, d1, plane, h3, coef3);
          }
        }
      }
    };

    auto norm_batch_0 = [&](bool inc_iter, bool inc_repeat) {
      double lsq[kMaxBatch], lmn[kMaxBatch];
      for (int b = 0; b < num_patches; b++) {
        lsq[b] = 0.0;
        lmn[b] = 0.0;
      }
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
      for (int li = 0; li < n_fine_all; li++) {
        const int b = fine_all_lines[li].b;
        if (!active[b])
          continue;
        const int k = fine_all_lines[li].k;
        const int j = fine_all_lines[li].j;
        const int d1 = Dims[b][0][0], d2 = Dims[b][1][0], d3 = Dims[b][2][0];
        const int plane = d1 * d2;
        const Real h3 = -Real(d1 - 1) * Real(d2 - 1) * Real(d3 - 1);
        const Real *sol = Solution[b][0];
        const Real *rhs = RHS[b][0];
        const int base = (k * d2 + j) * d1;
        const bool kj_in = (k > 0 && k < d3 - 1 && j > 0 && j < d2 - 1);
        if (kj_in) {
          double smn_r = fabs(sol[base]) + fabs(sol[base + d1 - 1]);
          double ssq_r = 0.0;
#ifdef _OPENMP
#pragma omp simd reduction(+ : smn_r, ssq_r)
#endif
          for (int ii = 1; ii < d1 - 1; ii++) {
            const int idx = base + ii;
            smn_r += fabs(sol[idx]);
            const Real dv = mg_defect_cell_3d<false, int>(sol, rhs, idx, d1, plane, h3);
            ssq_r += static_cast<double>(dv) * static_cast<double>(dv);
          }
          lmn[b] += smn_r;
          lsq[b] += ssq_r;
        } else {
          for (int ii = 0; ii < d1; ii++)
            lmn[b] += fabs(sol[base + ii]);
        }
      }
      for (int b = 0; b < num_patches; b++) {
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
        for (int b = 0; b < num_patches; b++) {
          if (!active[b])
            continue;
          double ssq = 0.0, smn = 0.0;
          for (int t = 0; t < nt; t++) {
            ssq += tacc[t].sq[b];
            smn += tacc[t].mean[b];
          }
          const Real nm = static_cast<Real>(sqrt(ssq) / static_cast<double>(Size[b][0]));
          const Real mn = static_cast<Real>(smn / static_cast<double>(Size[b][0]));
          tol_check[b] = (mn > enzo::real_epsilon) ? (nm / mn) : nm;
          const bool still = (tol_check[b] > tol_in[b]);
          if (!still)
            changed = true;
          active[b] = still;
          if (still)
            any = true;
        }
        if (changed && any) {
          int w_fi = 0;
          for (int li = 0; li < n_fine_int; li++)
            if (active[fine_int_lines[li].b])
              fine_int_lines[w_fi++] = fine_int_lines[li];
          n_fine_int = w_fi;
          int w_fa = 0;
          for (int li = 0; li < n_fine_all; li++)
            if (active[fine_all_lines[li].b])
              fine_all_lines[w_fa++] = fine_all_lines[li];
          n_fine_all = w_fa;
          int w_ci = 0;
          for (int li = 0; li < n_coarse_int; li++)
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
      for (int cyc = 0; cyc < NUM_CYCLES; cyc++) {
        for (int sm = 0; sm < PRE_SMOOTH; sm++)
          relax_batch_0();

        // Calc defect[b][0] across all active patches
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int li = 0; li < n_fine_int; li++) {
          const int b = fine_int_lines[li].b;
          if (!active[b])
            continue;
          const int k = fine_int_lines[li].k;
          const int j = fine_int_lines[li].j;
          const int d1 = Dims[b][0][0], d2 = Dims[b][1][0], d3 = Dims[b][2][0];
          const int plane = d1 * d2;
          const Real h3 = -Real(d1 - 1) * Real(d2 - 1) * Real(d3 - 1);
          const Real *sol = Solution[b][0];
          const Real *rhs = RHS[b][0];
          Real *def = defect[b][0];
          const int base = (k * d2 + j) * d1;
          for (int ii = 1; ii < d1 - 1; ii++) {
            def[base + ii] = mg_defect_cell_3d<false, int>(sol, rhs, base + ii, d1, plane, h3);
          }
        }

        // Restrict defect[b][0] -> RHS[b][1] interior in parallel across all active patches
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int li = 0; li < n_coarse_int; li++) {
          const int b = coarse_int_lines[li].b;
          if (!active[b])
            continue;
          const int k = coarse_int_lines[li].k;
          const int j = coarse_int_lines[li].j;
          const int sd1 = Dims[b][0][0], sd2 = Dims[b][1][0], sd3 = Dims[b][2][0];
          const int dd1 = Dims[b][0][1], dd2 = Dims[b][1][1], dd3 = Dims[b][2][1];
          const Real *src = defect[b][0];
          Real *dst = RHS[b][1];
          const Real fact1 = Real(sd1 - 1) / Real(dd1 - 1);
          const Real fact2 = Real(sd2 - 1) / Real(dd2 - 1);
          const Real fact3 = Real(sd3 - 1) / Real(dd3 - 1);
          const int splane = sd1 * sd2;
          const int dplane = dd1 * dd2;
          mg_restrict_interior_row_host(src, dst, sd1, splane, dd1, dplane, k, j, fact1, fact2,
                                        fact3);
        }

        // Complete RHS[b][1] boundary faces, zero Solution[b][1], and run coarse sub-V-cycles
        // concurrently across patches!
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (int b = 0; b < num_patches; b++) {
          if (!active[b])
            continue;
          const int sd1 = Dims[b][0][0], sd2 = Dims[b][1][0], sd3 = Dims[b][2][0];
          const int dd1 = Dims[b][0][1], dd2 = Dims[b][1][1], dd3 = Dims[b][2][1];
          const Real *src = defect[b][0];
          Real *dst = RHS[b][1];
          const Real fact1 = Real(sd1 - 1) / Real(dd1 - 1);
          const Real fact2 = Real(sd2 - 1) / Real(dd2 - 1);
          const Real fact3 = Real(sd3 - 1) / Real(dd3 - 1);
          const int splane = sd1 * sd2;
          const int dplane = dd1 * dd2;
          for (int k = 1; k < dd3 - 1; k++) {
            mg_restrict_y_faces_k_row(src, dst, sd1, sd2, splane, dd1, dd2, dplane, k, fact1,
                                      fact3);
          }
          for (int j = 0; j < dd2; j++) {
            mg_restrict_z_faces_j_row(src, dst, sd1, sd2, sd3, splane, dd1, dd3, dplane, j, fact1,
                                      fact2);
          }
          std::memset(Solution[b][1], 0, static_cast<std::size_t>(Size[b][1]) * sizeof(Real));
          mg_coarse_sub_vcycle_3d_serial_host(Solution[b], RHS[b], defect[b], Dims[b], Size[b], 1,
                                              Bottom[b]);
        }

        // Parallel prolong_add into Solution[b][0] across all active patches
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int li = 0; li < n_fine_all; li++) {
          const int b = fine_all_lines[li].b;
          if (!active[b])
            continue;
          const int k = fine_all_lines[li].k;
          const int j = fine_all_lines[li].j;
          const int sd1 = Dims[b][0][1], sd2 = Dims[b][1][1], sd3 = Dims[b][2][1];
          const int dd1 = Dims[b][0][0], dd2 = Dims[b][1][0], dd3 = Dims[b][2][0];
          const Real *src = Solution[b][1];
          Real *dst = Solution[b][0];
          const Real fact1 = Real(sd1 - 1) / Real(dd1 - 1);
          const Real fact2 = Real(sd2 - 1) / Real(dd2 - 1);
          const Real fact3 = Real(sd3 - 1) / Real(dd3 - 1);
          const int dplane = dd1 * dd2;
          mg_prolong_add_row_host(src, dst, sd1, sd2, sd3, dd1, dplane, k, j, fact1, fact2, fact3);
        }

        for (int sm = 0; sm < POST_SMOOTH; sm++)
          relax_batch_0();
      }

      norm_batch_0(true, false);
    }

    while (repeat < 200 && any_active) {
      relax_batch_0();
      norm_batch_0(false, true);
    }
  }

  for (int b = 0; b < num_patches; b++) {
    if (tol_check[b] > tol_in[b]) {
      ENZO_VFAIL("Too many iterations ({}): tol={:g}, check={:g}\n", iter, tol_in[b], tol_check[b])
    }
  }
  return SUCCESS;
#else
  int Rank = 3;
  for (int b = 0; b < num_patches; b++) {
    int td[MAX_DIMENSION] = {TopDims_in[b][0], TopDims_in[b][1], TopDims_in[b][2]};
    Real norm = Real(1.0e20), mean = norm;
    if (MultigridSolver(RHS_in[b], Sol_in[b], Rank, td, norm, mean, 0, tol_in[b], max_iter) == FAIL)
      return FAIL;
  }
  return SUCCESS;
#endif
}
