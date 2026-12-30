/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU 3D MULTIGRID POISSON KERNELS & DESCRIPTORS
/
/  PURPOSE:
/    Pure-value device-offloadable multigrid stencils, 3-plane temporal
/    wavefront RB-GS smoother, single-team sub-V-cycle, and pyramid
/    descriptors shared across:
/      - OpenMP target offload & CPU (`MultigridSolver.C`)
/      - Intel Level Zero SPIR-V GPU graphs (`EnzoGraphKernels_MG.clcpp`)
/      - NVIDIA CUDA / AMD HIP GPU graphs (`EnzoGraphKernels_MG.cu`)
/
************************************************************************/

#ifndef ENZO_GRAPH_MG_DEVICE_KERNELS_H_
#define ENZO_GRAPH_MG_DEVICE_KERNELS_H_

#include "EnzoBoxGeometry.h"
#include "EnzoDeviceIntrinsics.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#include "PotentialBatchTypes.h"

#ifndef PRE_SMOOTH
#define PRE_SMOOTH 2
#endif
#ifndef POST_SMOOTH
#define POST_SMOOTH 3
#endif
#ifndef NUM_CYCLES
#define NUM_CYCLES 1
#endif

namespace enzo::grav {

inline constexpr int kMaxGpuMGDepth = 16;
// Supports modern GPUs beyond 128 SMs/CUs (e.g., H100 132, B200 160, MI300X 304).
inline constexpr int kMaxPersistentTeams = 512;

using MGFastDiv = enzo::device::FastDiv32;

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
  MGFastDiv fd_d1[kMaxGpuMGDepth];
  MGFastDiv fd_pl[kMaxGpuMGDepth];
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

struct PotShellTile {
  int dest_idx;
  int start_sh;
};

struct MGPersistentCtrl {
  enzo::device::CooperativeBarrierState barrier{};
  int any_active = 1;
  int unconverged = 0;
  int any_shell_changed[2] = {};
  int num_patches = 0;
  int num_light = 0;
  int num_light_shell = 0;
  int num_heavy = 0;
  int norm_teams_per_patch = 32;
  int max_iter = 0;
  int num_pot_iters = 1;
  int max_rhs_sz = 0;
  int num_pot_dests = 0;
  int max_pot_shell = 0;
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
  int persist_beg[kMaxPersistentTeams] = {};
  int persist_shell_end[kMaxPersistentTeams] = {};
  int persist_all_end[kMaxPersistentTeams] = {};
  int work_idx[32] = {};
  int team_cur_k[kMaxPersistentTeams] = {};
  MGRhsScaleDesc *rhs_scales = nullptr;
  const Real *rhs_c_override = nullptr;
  PotDestDesc *pot_dests = nullptr;
  PotOverlapDesc *pot_overlaps = nullptr;
  int *d_unconv_ext = nullptr;
};

// Fixed-address device binding descriptor refreshed via 64-byte async H2D so a tiny set
// of persistent bucketed Tier A CUDA WHILE graphs can serve all AMR levels across
// RebuildHierarchy mutations with zero cuGraphInstantiate / cuGraphExecDestroy churn.
struct MgGraphLiveBind {
  MGPersistentCtrl *d_ctrl = nullptr;
  const PotDestDesc *d_pot_dests = nullptr;
  const PotOverlapDesc *d_pot_overlaps = nullptr;
  const PotShellTile *d_shell_tiles = nullptr;
  const std::int32_t *d_dest_to_patch = nullptr;
  std::int32_t num_light = 0;
  std::int32_t num_light_shell = 0;
  std::int32_t num_shell_tiles = 0;
  std::int32_t skip_final_shell_copy = 0;
  std::int32_t use_persistent = 0;
  std::int32_t n_persist = 0;
  std::int32_t persist_outer_launches = 1;
  std::int32_t persist_skip_last_shell = 0;
  std::int32_t num_coop = 0;
  std::int32_t num_coop_shell = 0;
  std::int32_t coop_k = 0;
  Real rhs_scale_mult = Real(1.0);
};

#if !defined(ENZO_GPU_GRAPH_DEVICE)
inline MGFastDiv make_mg_fdiv(int d_in) noexcept {
  return enzo::device::make_fast_div32(d_in);
}
#endif

ENZO_BEGIN_DECLARE_TARGET

// Minimum fine-level patch cell count to enable the z-plane temporal wavefront RB-GS
// smoother. Patches under 1M cells (<=8 MiB sol+rhs) stay L2-resident on modern GPUs
// where full-volume 1D RB-GS (4-6 team syncs vs ~100 z-plane syncs) is 1.6-2.0x faster.
inline constexpr int kMgWavefrontMinCells = 1048576;

#if defined(__clang__) || defined(__GNUC__)
#define ENZO_MG_ALWAYS_INLINE [[gnu::always_inline]] ENZO_HD inline
#else
#define ENZO_MG_ALWAYS_INLINE ENZO_HD inline
#endif

#if defined(__clang__)
#define ENZO_MG_NO_UNROLL _Pragma("clang loop unroll(disable)")
#else
#define ENZO_MG_NO_UNROLL
#endif

ENZO_MG_ALWAYS_INLINE void mg_atomic_store_i32(int *ptr, int val) noexcept {
#if defined(ENZO_GRAPH_OPENCL_CPP)
  atomic_store_explicit(reinterpret_cast<volatile atomic_int *>(ptr), val, memory_order_relaxed);
#elif defined(ENZO_GPU_GRAPH_DEVICE) && (defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__))
  atomicExch(ptr, val);
#elif defined(_OPENMP)
#pragma omp atomic write
  *ptr = val;
#else
  *ptr = val;
#endif
}

template <bool CoherentL2, typename T>
ENZO_MG_ALWAYS_INLINE T mg_load_val(const T *p) noexcept {
  if constexpr (CoherentL2) {
    return enzo::grav::load_coherent(p);
  } else {
    return *p;
  }
}

template <bool CoherentL2, typename PtrT, typename ValT>
ENZO_MG_ALWAYS_INLINE void mg_store_val(PtrT *p, ValT val) noexcept {
  if constexpr (CoherentL2) {
    enzo::grav::store_coherent(p, val);
  } else {
    *p = val;
  }
}

template <bool CoherentL2 = false, typename IdxT = int>
ENZO_MG_ALWAYS_INLINE void mg_rbgs_cell_3d(enzo::RestrictPtr<Real> sol,
                                           enzo::RestrictPtr<const Real> rhs, IdxT idx, IdxT d1,
                                           IdxT plane, Real h3, Real coef3) noexcept {
  const Real val =
      coef3 *
      (mg_load_val<CoherentL2>(&sol[idx - 1]) + mg_load_val<CoherentL2>(&sol[idx + 1]) +
       mg_load_val<CoherentL2>(&sol[idx - d1]) + mg_load_val<CoherentL2>(&sol[idx + d1]) +
       mg_load_val<CoherentL2>(&sol[idx - plane]) + mg_load_val<CoherentL2>(&sol[idx + plane]) -
       h3 * mg_load_val<CoherentL2>(&rhs[idx]));
  mg_store_val<CoherentL2>(&sol[idx], val);
}

template <bool CoherentL2 = false, typename IdxT = int>
ENZO_MG_ALWAYS_INLINE Real mg_defect_cell_3d(enzo::RestrictPtr<const Real> sol,
                                             enzo::RestrictPtr<const Real> rhs, IdxT idx, IdxT d1,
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
ENZO_MG_ALWAYS_INLINE Real mg_trilinear_interp_3d(enzo::RestrictPtr<const Real> src, IdxT s00,
                                                  IdxT s01, IdxT s10, IdxT s11, Real dx, Real om_dx,
                                                  Real dy, Real om_dy, Real dz,
                                                  Real om_dz) noexcept {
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

template <bool CoherentL2 = false, bool SkipBlack = false>
ENZO_MG_ALWAYS_INLINE Real mg_restrict_point_3d(enzo::RestrictPtr<const Real> src, int sd1, int sd2,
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

  // Exact 2:1 coarsening fast path (fact == 2.0 on all 3 axes -> weights 1/8, 3/4, 1/8).
  // When SkipBlack is true (immediately after Black RB-GS), all 14 odd-parity stencil
  // neighbors have zero residual, collapsing the 27-point stencil to 13 exact Red loads.
  if constexpr (SkipBlack) {
    if (sd1 == 2 * dd1 - 1 && sd2 == 2 * dd2 - 1 && sd3 == 2 * dd3 - 1) {
      const int i1 = i << 1;
      const int j1 = j << 1;
      const int k1 = k << 1;
      const int skm = (k1 - 1) * splane;
      const int sk0 = k1 * splane;
      const int skp = (k1 + 1) * splane;
      const int sjm = (j1 - 1) * sd1;
      const int sj0 = j1 * sd1;
      const int sjp = (j1 + 1) * sd1;
      const Real center = mg_load_val<CoherentL2>(&src[sk0 + sj0 + i1]);
      const Real edges = mg_load_val<CoherentL2>(&src[skm + sjm + i1]) +
                         mg_load_val<CoherentL2>(&src[skm + sj0 + i1 - 1]) +
                         mg_load_val<CoherentL2>(&src[skm + sj0 + i1 + 1]) +
                         mg_load_val<CoherentL2>(&src[skm + sjp + i1]) +
                         mg_load_val<CoherentL2>(&src[sk0 + sjm + i1 - 1]) +
                         mg_load_val<CoherentL2>(&src[sk0 + sjm + i1 + 1]) +
                         mg_load_val<CoherentL2>(&src[sk0 + sjp + i1 - 1]) +
                         mg_load_val<CoherentL2>(&src[sk0 + sjp + i1 + 1]) +
                         mg_load_val<CoherentL2>(&src[skp + sjm + i1]) +
                         mg_load_val<CoherentL2>(&src[skp + sj0 + i1 - 1]) +
                         mg_load_val<CoherentL2>(&src[skp + sj0 + i1 + 1]) +
                         mg_load_val<CoherentL2>(&src[skp + sjp + i1]);
      return Real(0.52 * 27.0 / 64.0) * center + Real(0.52 * 3.0 / 256.0) * edges;
    }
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

  Real acc = Real(0.0);
  ENZO_MG_NO_UNROLL
  for (int dk = -1; dk <= 1; ++dk) {
    const Real wz = (dk < 0) ? dzm : ((dk == 0) ? dz0 : dzp);
    const int sk = (k1 + dk) * splane;
    const Real rm = mg_load_val<CoherentL2>(&src[sk + sjm + i1 - 1]) * dxm +
                    mg_load_val<CoherentL2>(&src[sk + sjm + i1]) * dx0 +
                    mg_load_val<CoherentL2>(&src[sk + sjm + i1 + 1]) * dxp;
    const Real r0 = mg_load_val<CoherentL2>(&src[sk + sj0 + i1 - 1]) * dxm +
                    mg_load_val<CoherentL2>(&src[sk + sj0 + i1]) * dx0 +
                    mg_load_val<CoherentL2>(&src[sk + sj0 + i1 + 1]) * dxp;
    const Real rp = mg_load_val<CoherentL2>(&src[sk + sjp + i1 - 1]) * dxm +
                    mg_load_val<CoherentL2>(&src[sk + sjp + i1]) * dx0 +
                    mg_load_val<CoherentL2>(&src[sk + sjp + i1 + 1]) * dxp;
    acc += (rm * dym + r0 * dy0 + rp * dyp) * wz;
  }
  return Real(0.52) * acc;
}

template <bool CoherentL2 = false>
ENZO_MG_ALWAYS_INLINE Real mg_prolong_point_3d(enzo::RestrictPtr<const Real> src, int sd1, int sd2,
                                               int sd3, const Real *fact, int i, int j, int k,
                                               int dd1 = 0, int dd2 = 0, int dd3 = 0) noexcept {
  const int splane = sd1 * sd2;
  // Exact 2:1 interior fast path (dd == 2*sd - 1 -> fact == 0.5, strictly inside [1, sd-1] so
  // clamping never triggers): uses 1/2/4/8 loads instead of 8 and skips all float coord math.
  if (dd1 == 2 * sd1 - 1 && dd2 == 2 * sd2 - 1 && dd3 == 2 * sd3 - 1 && i > 0 && i < dd1 - 1 &&
      j > 0 && j < dd2 - 1 && k > 0 && k < dd3 - 1) {
    const int i1 = i >> 1;
    const int j1 = j >> 1;
    const int k1 = k >> 1;
    const int oi = i & 1;
    const int oj = j & 1;
    const int ok = k & 1;
    const int s00 = k1 * splane + j1 * sd1 + i1;
    if (ok == 0) {
      if (oj == 0) {
        return (oi == 0) ? mg_load_val<CoherentL2>(&src[s00])
                         : Real(0.5) * (mg_load_val<CoherentL2>(&src[s00]) +
                                        mg_load_val<CoherentL2>(&src[s00 + 1]));
      }
      if (oi == 0) {
        return Real(0.5) *
               (mg_load_val<CoherentL2>(&src[s00]) + mg_load_val<CoherentL2>(&src[s00 + sd1]));
      }
      return Real(0.25) *
             (mg_load_val<CoherentL2>(&src[s00]) + mg_load_val<CoherentL2>(&src[s00 + 1]) +
              mg_load_val<CoherentL2>(&src[s00 + sd1]) +
              mg_load_val<CoherentL2>(&src[s00 + sd1 + 1]));
    }
    const int s10 = s00 + splane;
    if (oj == 0) {
      if (oi == 0) {
        return Real(0.5) *
               (mg_load_val<CoherentL2>(&src[s00]) + mg_load_val<CoherentL2>(&src[s10]));
      }
      return Real(0.25) *
             (mg_load_val<CoherentL2>(&src[s00]) + mg_load_val<CoherentL2>(&src[s00 + 1]) +
              mg_load_val<CoherentL2>(&src[s10]) + mg_load_val<CoherentL2>(&src[s10 + 1]));
    }
    if (oi == 0) {
      return Real(0.25) *
             (mg_load_val<CoherentL2>(&src[s00]) + mg_load_val<CoherentL2>(&src[s00 + sd1]) +
              mg_load_val<CoherentL2>(&src[s10]) + mg_load_val<CoherentL2>(&src[s10 + sd1]));
    }
    return Real(0.125) *
           (mg_load_val<CoherentL2>(&src[s00]) + mg_load_val<CoherentL2>(&src[s00 + 1]) +
            mg_load_val<CoherentL2>(&src[s00 + sd1]) +
            mg_load_val<CoherentL2>(&src[s00 + sd1 + 1]) + mg_load_val<CoherentL2>(&src[s10]) +
            mg_load_val<CoherentL2>(&src[s10 + 1]) + mg_load_val<CoherentL2>(&src[s10 + sd1]) +
            mg_load_val<CoherentL2>(&src[s10 + sd1 + 1]));
  }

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

  const int s00 = k1 * splane + j1 * sd1 + i1;
  const int s01 = s00 + sd1;
  const int s10 = s00 + splane;
  const int s11 = s01 + splane;
  return mg_trilinear_interp_3d<CoherentL2>(src, s00, s01, s10, s11, dx, om_dx, dy, om_dy, dz,
                                            om_dz);
}

#if !defined(GRAVITY_4S) && !defined(GRAVITY_6S)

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
  enzo::device::team_barrier();
}

ENZO_MG_ALWAYS_INLINE int mg_fdiv_q(int x, const MGFastDiv &f) noexcept {
  return enzo::device::fast_div_q(x, f);
}

ENZO_MG_ALWAYS_INLINE int mg_frac_idx(int n, std::uint32_t frac) noexcept {
  return enzo::device::fast_q15_idx(n, frac);
}

ENZO_MG_ALWAYS_INLINE void mg_fdiv_unflatten_3d(int flat, int d1, int plane, const MGFastDiv &fd1,
                                                const MGFastDiv &fpl, int &i, int &j,
                                                int &k) noexcept {
  enzo::device::unflatten_3d_fast(flat, d1, plane, fd1, fpl, i, j, k);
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

template <bool CoherentL2 = false, bool SkipBlack = false>
ENZO_MG_ALWAYS_INLINE void mg_defect_cell_fdiv_3d(const MGDevicePatchDesc &pd, int dep,
                                                  int idx) noexcept {
  const int d1 = static_cast<int>(pd.dims[dep][0]);
  const int d2 = static_cast<int>(pd.dims[dep][1]);
  const int d3 = static_cast<int>(pd.dims[dep][2]);
  const int plane = d1 * d2;
  int i = 0, j = 0, k = 0;
  mg_fdiv_unflatten_3d(idx, d1, plane, pd.fd_d1[dep], pd.fd_pl[dep], i, j, k);
  const bool is_int = (k > 0 && k < d3 - 1 && j > 0 && j < d2 - 1 && i > 0 && i < d1 - 1);
  const bool eval_cell = is_int && (!SkipBlack || (((i + j + k) & 1) == 0));
  const Real dval = eval_cell ? mg_defect_cell_3d<CoherentL2>(pd.sol[dep], pd.rhs[dep], idx, d1,
                                                              plane, pd.h3_neg[dep])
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
  enzo::RestrictPtr<Real> dst = pd.sol[dep];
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
  enzo::RestrictPtr<Real> sol = pd.sol[dep];
  enzo::RestrictPtr<const Real> rhs = pd.rhs[dep];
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

template <bool CoherentL2 = false, bool SkipBlack = false>
ENZO_MG_ALWAYS_INLINE void mg_defect_1d_slice(const MGDevicePatchDesc &pd, int dep, bool zero_bdy,
                                              std::uint32_t flo, std::uint32_t fhi, int tid,
                                              int stride) noexcept {
  const int d1 = static_cast<int>(pd.dims[dep][0]);
  const int d2 = static_cast<int>(pd.dims[dep][1]);
  const int d3 = static_cast<int>(pd.dims[dep][2]);
  const int plane = d1 * d2;
  enzo::RestrictPtr<const Real> sol = pd.sol[dep];
  enzo::RestrictPtr<const Real> rhs = pd.rhs[dep];
  enzo::RestrictPtr<Real> def = pd.def[dep];
  const Real h3_neg = pd.h3_neg[dep];

  if (zero_bdy) {
    const int sz = static_cast<int>(pd.size[dep]);
    const int c_lo = mg_frac_idx(sz, flo);
    const int c_hi = mg_frac_idx(sz, fhi);
    ENZO_MG_NO_UNROLL
    for (int idx = c_lo + tid; idx < c_hi; idx += stride) {
      mg_defect_cell_fdiv_3d<CoherentL2, SkipBlack>(pd, dep, idx);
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
      if constexpr (SkipBlack) {
        const Real dv = (((ii + jj + kk + 3) & 1) == 0)
                            ? mg_defect_cell_3d<CoherentL2>(sol, rhs, idx, d1, plane, h3_neg)
                            : Real(0.0);
        mg_store_val<CoherentL2>(&def[idx], dv);
      } else {
        mg_store_val<CoherentL2>(&def[idx],
                                 mg_defect_cell_3d<CoherentL2>(sol, rhs, idx, d1, plane, h3_neg));
      }
    }
  }
}

template <bool CoherentL2 = false, bool SkipBlack = false>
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
  enzo::RestrictPtr<const Real> def_src = pd.def[dep];
  enzo::RestrictPtr<Real> rhs_dst = pd.rhs[dep + 1];
  enzo::RestrictPtr<Real> sol_dst = pd.sol[dep + 1];
  const Real *fact = pd.fact_r[dep];
  ENZO_MG_NO_UNROLL
  for (int c = c_lo + tid; c < c_hi; c += stride) {
    int i = 0, j = 0, k = 0;
    mg_fdiv_unflatten_3d(c, dd1, dplane, fd1, fpl, i, j, k);
    mg_store_val<CoherentL2>(
        &rhs_dst[c], mg_restrict_point_3d<CoherentL2, SkipBlack>(def_src, sd1, sd2, sd3, dd1, dd2,
                                                                 dd3, fact, i, j, k));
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
  const int dd3 = static_cast<int>(pd.dims[dep][2]);
  const int dplane = dd1 * dd2;
  const int dsz = static_cast<int>(pd.size[dep]);
  const int c_lo = mg_frac_idx(dsz, flo);
  const int c_hi = mg_frac_idx(dsz, fhi);
  const MGFastDiv fd1 = pd.fd_d1[dep];
  const MGFastDiv fpl = pd.fd_pl[dep];
  enzo::RestrictPtr<const Real> src = pd.sol[dep + 1];
  enzo::RestrictPtr<Real> dst = pd.sol[dep];
  const Real *fact = pd.fact_p[dep];
  ENZO_MG_NO_UNROLL
  for (int c = c_lo + tid; c < c_hi; c += stride) {
    int i = 0, j = 0, k = 0;
    mg_fdiv_unflatten_3d(c, dd1, dplane, fd1, fpl, i, j, k);
    mg_store_val<CoherentL2>(&dst[c], mg_load_val<CoherentL2>(&dst[c]) +
                                          mg_prolong_point_3d<CoherentL2>(src, sd1, sd2, sd3, fact,
                                                                          i, j, k, dd1, dd2, dd3));
  }
}

template <bool CoherentL2 = false, bool SkipBlack = false>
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
  enzo::RestrictPtr<const Real> sol = pd.sol[0];
  enzo::RestrictPtr<const Real> rhs = pd.rhs[0];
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
    if (k > 0 && k < d3 - 1 && j > 0 && j < d2 - 1 && i > 0 && i < d1 - 1 &&
        (!SkipBlack || (((i + j + k) & 1) == 0))) {
      const Real dv = mg_defect_cell_3d<CoherentL2>(sol, rhs, idx, d1, plane, h3_neg);
      loc_sq += dv * dv;
    }
  }
  out_sq = loc_sq;
  out_mn = loc_mn;
}

template <bool CoherentL2 = false, int kFuseMode = 0>
ENZO_MG_ALWAYS_INLINE void mg_relax_wavefront_sweeps(const MGDevicePatchDesc &pd, int dep,
                                                     int nsweeps, bool zero_bdy, int tid,
                                                     int stride, Real &out_sq,
                                                     Real &out_mn) noexcept {
  static_assert(PRE_SMOOTH <= 4 && POST_SMOOTH <= 4,
                "mg_relax_wavefront_sweeps stack arrays require nsweeps <= 4");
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
  enzo::RestrictPtr<Real> sol = pd.sol[dep];
  enzo::RestrictPtr<const Real> rhs = pd.rhs[dep];
  enzo::RestrictPtr<Real> def = (kFuseMode == 1) ? pd.def[dep] : nullptr;
  const Real h3 = pd.h3[dep];
  const Real h3_neg = pd.h3_neg[dep];
  const Real coef3 = Real(1.0) / Real(6.0);

  Real loc_sq = Real(0.0);
  Real loc_mn = Real(0.0);

  if constexpr (kFuseMode == 1) {
    if (zero_bdy) {
      const int last_off = (d3 - 1) * plane;
      ENZO_MG_NO_UNROLL
      for (int p = tid; p < plane; p += stride) {
        mg_store_val<CoherentL2>(&def[p], Real(0.0));
        mg_store_val<CoherentL2>(&def[last_off + p], Real(0.0));
      }
    }
  } else if constexpr (kFuseMode == 2) {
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
    // Phase 0 (Red): update planes k = step_k - 3*s in [1, nz] simultaneously (0 stack arrays).
    const int sr_lo = (step_k > nz) ? ((step_k - nz + 2) / 3) : 0;
    const int sr_hi_raw = (step_k >= 1) ? ((step_k - 1) / 3) : -1;
    const int sr_hi = (sr_hi_raw < nsweeps - 1) ? sr_hi_raw : (nsweeps - 1);
    const int n_r = sr_hi - sr_lo + 1;
    if (n_r > 0) {
      const int k0_r = step_k - 3 * sr_lo;
      const int tot_r = n_r * hxy;
      ENZO_MG_NO_UNROLL
      for (int c = tid; c < tot_r; c += stride) {
        int pslot = 0;
        int c2d = c;
        while (c2d >= hxy) {
          c2d -= hxy;
          ++pslot;
        }
        const int k = k0_r - 3 * pslot;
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
    const int sb_k = step_k - 1;
    const int sb_lo = (sb_k > nz) ? ((sb_k - nz + 2) / 3) : 0;
    const int sb_hi_raw = (sb_k >= 1) ? ((sb_k - 1) / 3) : -1;
    const int sb_hi = (sb_hi_raw < nsweeps - 1) ? sb_hi_raw : (nsweeps - 1);
    const int n_b = sb_hi - sb_lo + 1;
    if (n_b > 0) {
      const int k0_b = sb_k - 3 * sb_lo;
      const int tot_b = n_b * hxy;
      ENZO_MG_NO_UNROLL
      for (int c = tid; c < tot_b; c += stride) {
        int pslot = 0;
        int c2d = c;
        while (c2d >= hxy) {
          c2d -= hxy;
          ++pslot;
        }
        const int k = k0_b - 3 * pslot;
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
              const Real dv =
                  (j > 0 && j < d2 - 1 && i > 0 && i < d1 - 1 && (((i + j + k_fin) & 1) == 0))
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
              const Real dv = ((((ii + 1) + (jj + 1) + k_fin) & 1) == 0)
                                  ? mg_defect_cell_3d<CoherentL2>(sol, rhs, idx, d1, plane, h3_neg)
                                  : Real(0.0);
              mg_store_val<CoherentL2>(&def[idx], dv);
            }
          }
        } else {
          ENZO_MG_NO_UNROLL
          for (int p = tid; p < plane; p += stride) {
            const int idx = kbase + p;
            loc_mn += enzo::abs(mg_load_val<CoherentL2>(&sol[idx]));
            const int j = mg_fdiv_q(p, fd1);
            const int i = p - j * d1;
            if (j > 0 && j < d2 - 1 && i > 0 && i < d1 - 1 && (((i + j + k_fin) & 1) == 0)) {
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

template <bool CoherentL2 = false, bool FuseTopNorm = false, bool AllowWavefront = true>
ENZO_MG_ALWAYS_INLINE bool mg_team_sub_vcycle(const MGDevicePatchDesc &pd, int start_dep,
                                              bool zero_bdy, int tid, int actual_nth, Real &out_sq,
                                              Real &out_mn) noexcept {
  const int bot = static_cast<int>(pd.bottom);
  const bool use_wf0 =
      AllowWavefront && (start_dep == 0 && bot > 0 && pd.size[0] >= kMgWavefrontMinCells &&
                         (pd.dims[0][0] - 2) * (pd.dims[0][1] - 2) >= 256 &&
                         pd.dims[0][2] >= 12);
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
    } else if (AllowWavefront && dep == 0 && use_wf0) {
      if constexpr (AllowWavefront) {
        mg_relax_wavefront_sweeps<CoherentL2, 1>(pd, 0, PRE_SMOOTH, zero_bdy, tid, actual_nth,
                                                 dummy_sq, dummy_mn);
        mg_team_sync();
        did_defect = true;
      }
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
        mg_defect_1d_slice<CoherentL2, true>(pd, dep, zero_bdy, 0u, 32768u, tid, actual_nth);
        mg_team_sync();
      }
      mg_restrict_1d_slice<CoherentL2, true>(pd, dep, 0u, 32768u, tid, actual_nth);
      mg_team_sync();
    }
  }
  bool computed_norm = false;
  ENZO_MG_NO_UNROLL
  for (int dep = bot - 1; dep >= start_dep; --dep) {
    mg_prolong_1d_slice<CoherentL2>(pd, dep, 0u, 32768u, tid, actual_nth);
    mg_team_sync();
    if (AllowWavefront && dep == 0 && use_wf0) {
      if constexpr (AllowWavefront) {
        if constexpr (FuseTopNorm) {
          mg_relax_wavefront_sweeps<CoherentL2, 2>(pd, 0, POST_SMOOTH, false, tid, actual_nth,
                                                   out_sq, out_mn);
          computed_norm = true;
        } else {
          mg_relax_wavefront_sweeps<CoherentL2, 0>(pd, 0, POST_SMOOTH, false, tid, actual_nth,
                                                   dummy_sq, dummy_mn);
        }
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
  enzo::device::team_reduce_pair_sum(t_sq, t_mn, loc_sq, loc_mn, tid, actual_nth, out_sq, out_mn);
}

ENZO_MG_ALWAYS_INLINE bool mg_patch_converged(const MGDevicePatchDesc &pd, Real s_sq,
                                              Real s_mn) noexcept {
  const Real inv_sz = pd.inv_size0;
  const Real p_norm = enzo::sqrt(s_sq) * inv_sz;
  const Real p_mean = s_mn * inv_sz;
  const Real rhs_tol = (p_mean > enzo::real_epsilon) ? (pd.tol * p_mean) : pd.tol;
  return (p_norm <= rhs_tol);
}

#if !defined(ENZO_GRAPH_OPENCL_CPP)
ENZO_MG_ALWAYS_INLINE void mg_grid_barrier(MGPersistentCtrl *d_ctrl, int n_teams, int tid,
                                           int &epoch) noexcept {
  enzo::device::grid_barrier(d_ctrl->barrier, n_teams, tid, epoch);
}
#endif

template <bool AllowWavefront = true>
ENZO_MG_ALWAYS_INLINE void mg_light_patch_team_body(MGPersistentCtrl *d_ctrl, int p, int scr_slot,
                                                    int tid, int actual_nth, int pit_base,
                                                    int scr_stride,
                                                    Real rhs_scale_mult = Real(1.0),
                                                    Real *sh_sq = nullptr,
                                                    Real *sh_mn = nullptr) noexcept {
  /* 1) Optional fused RHS scaling once before the first Schwarz iteration. */
  if (pit_base == 0 && d_ctrl->rhs_scales != nullptr && d_ctrl->max_rhs_sz > 0) {
    const MGRhsScaleDesc &sl = d_ctrl->rhs_scales[p];
    const int sz = static_cast<int>(sl.sz);
    const Real c_base = (d_ctrl->rhs_c_override != nullptr) ? d_ctrl->rhs_c_override[p] : sl.c;
    const Real c_eff = c_base * rhs_scale_mult;
    ENZO_MG_NO_UNROLL
    for (int cell = tid; cell < sz; cell += actual_nth) {
      sl.rhs[cell] = sl.gmf[cell] * c_eff;
    }
    mg_team_sync();
  }

  MGDevicePatchDesc &pd = d_ctrl->descs[p];
  const int max_it = d_ctrl->max_iter;
  Real *t_sq = (sh_sq != nullptr)
                   ? sh_sq
                   : (d_ctrl->team_scr +
                      static_cast<std::size_t>(scr_slot) * static_cast<std::size_t>(2 * scr_stride));
  Real *t_mn = (sh_mn != nullptr) ? sh_mn : (t_sq + scr_stride);

  const bool is_single_pass_resolve = (d_ctrl->num_pot_iters == 1 && d_ctrl->pot_dests == nullptr);
  const int start_step = (is_single_pass_resolve || pit_base >= 1) ? -1 : 0;
  bool converged = false;
  ENZO_MG_NO_UNROLL
  for (int step = start_step; step < max_it + 200; ++step) {
    Real loc_sq = Real(0.0);
    Real loc_mn = Real(0.0);
    bool have_norm = false;
    if (step >= 0) {
      const bool is_vcycle = (step < max_it);
      if (is_vcycle) {
        have_norm = mg_team_sub_vcycle<false, true, AllowWavefront>(
            pd, 0, (pit_base == 0 && step == 0), tid, actual_nth, loc_sq, loc_mn);
      } else {
        for (int hp = 0; hp < 2; ++hp) {
          mg_relax_1d_slice<false>(pd, 0, hp & 1, 0u, 32768u, tid, actual_nth);
          mg_team_sync();
        }
      }
    }

    if (!have_norm) {
      if (step >= 0) {
        mg_norm_1d_slice<false, true>(pd, 0u, 32768u, tid, actual_nth, loc_sq, loc_mn);
      } else {
        mg_norm_1d_slice<false, false>(pd, 0u, 32768u, tid, actual_nth, loc_sq, loc_mn);
      }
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
    mg_atomic_store_i32(&d_ctrl->unconverged, 1);
    if (d_ctrl->d_unconv_ext != nullptr) {
      mg_atomic_store_i32(d_ctrl->d_unconv_ext, 1);
    }
  }
}

#if !defined(ENZO_GRAPH_OPENCL_CPP)
// Multi-SM cooperative straggler patch solver: partitions fine-depth (dep == 0)
// sweeps, defect, restriction, prolongation, and norm across `coop_k` co-resident
// thread blocks (`slot` in `[0, 15]`) using a per-patch sense-reversing barrier in
// `d_ctrl->work_idx[2*slot .. 2*slot+1]` and L2-coherent loads/stores, while `sub_id == 0`
// executes the small coarse sub-V-cycle (`dep = 1..bot`) with zero cross-SM barriers.
ENZO_MG_ALWAYS_INLINE void mg_coop_patch_body(MGPersistentCtrl *d_ctrl, int p, int slot,
                                              int sub_id, int coop_k, int tid, int actual_nth,
                                              int pit_base, Real rhs_scale_mult, Real *sh_sq,
                                              Real *sh_mn) noexcept {
  const std::uint32_t flo = static_cast<std::uint32_t>((sub_id * 32768) / coop_k);
  const std::uint32_t fhi = static_cast<std::uint32_t>(((sub_id + 1) * 32768) / coop_k);
  int *const bar_cnt = &d_ctrl->work_idx[2 * slot];
  int *const bar_epoch = &d_ctrl->work_idx[2 * slot + 1];
  int epoch = enzo::device::load_coherent(bar_epoch);

  auto patch_barrier = [&]() noexcept {
    enzo::device::grid_barrier(bar_cnt, bar_epoch, coop_k, tid, epoch);
  };

  /* 1) Optional fused RHS scaling once before the first Schwarz iteration. */
  if (pit_base == 0 && d_ctrl->rhs_scales != nullptr && d_ctrl->max_rhs_sz > 0) {
    const MGRhsScaleDesc &sl = d_ctrl->rhs_scales[p];
    const int sz = static_cast<int>(sl.sz);
    const int c_lo = mg_frac_idx(sz, flo);
    const int c_hi = mg_frac_idx(sz, fhi);
    const Real c_base = (d_ctrl->rhs_c_override != nullptr) ? d_ctrl->rhs_c_override[p] : sl.c;
    const Real c_eff = c_base * rhs_scale_mult;
    ENZO_MG_NO_UNROLL
    for (int cell = c_lo + tid; cell < c_hi; cell += actual_nth) {
      mg_store_val<true>(&sl.rhs[cell], sl.gmf[cell] * c_eff);
    }
    patch_barrier();
  }

  MGDevicePatchDesc &pd = d_ctrl->descs[p];
  const int max_it = d_ctrl->max_iter;
  const int bot = static_cast<int>(pd.bottom);
  const bool is_single_pass_resolve = (d_ctrl->num_pot_iters == 1 && d_ctrl->pot_dests == nullptr);
  const int start_step = (is_single_pass_resolve || pit_base >= 1) ? -1 : 0;
  Real *const part_base = d_ctrl->nm_part + static_cast<std::size_t>(slot * coop_k * 2);
  bool converged = false;

  ENZO_MG_NO_UNROLL
  for (int step = start_step; step < max_it + 200; ++step) {
    if (step >= 0) {
      if (step < max_it) {
        const int nh_pre = 2 * ((bot == 0) ? (3 * PRE_SMOOTH) : PRE_SMOOTH);
        ENZO_MG_NO_UNROLL
        for (int hp = 0; hp < nh_pre; ++hp) {
          mg_relax_1d_slice<true>(pd, 0, hp & 1, flo, fhi, tid, actual_nth);
          patch_barrier();
        }
        if (bot > 0) {
          mg_defect_1d_slice<true, true>(pd, 0, (pit_base == 0 && step == 0), flo, fhi, tid,
                                         actual_nth);
          patch_barrier();
          mg_restrict_1d_slice<true, true>(pd, 0, flo, fhi, tid, actual_nth);
          patch_barrier();
          if (sub_id == 0) {
            Real dummy_sq = Real(0.0);
            Real dummy_mn = Real(0.0);
            if (bot == 1) {
              mg_team_sub_vcycle<true, false, false>(pd, 1, false, tid, actual_nth, dummy_sq,
                                                     dummy_mn);
            } else {
              // dep = 1 exchanges rhs[1]/sol[1] with all K blocks (L2-coherent);
              // dep >= 2 is private to sub_id == 0 and stays L1-cached (CoherentL2=false).
              ENZO_MG_NO_UNROLL
              for (int hp = 0; hp < 2 * PRE_SMOOTH; ++hp) {
                mg_relax_1d_slice<true>(pd, 1, hp & 1, 0u, 32768u, tid, actual_nth);
                mg_team_sync();
              }
              mg_defect_1d_slice<true, true>(pd, 1, false, 0u, 32768u, tid, actual_nth);
              mg_team_sync();
              mg_restrict_1d_slice<false, true>(pd, 1, 0u, 32768u, tid, actual_nth);
              mg_team_sync();
              mg_team_sub_vcycle<false, false, false>(pd, 2, false, tid, actual_nth, dummy_sq,
                                                      dummy_mn);
              mg_prolong_1d_slice<true>(pd, 1, 0u, 32768u, tid, actual_nth);
              mg_team_sync();
              ENZO_MG_NO_UNROLL
              for (int hp = 0; hp < 2 * POST_SMOOTH; ++hp) {
                mg_relax_1d_slice<true>(pd, 1, hp & 1, 0u, 32768u, tid, actual_nth);
                mg_team_sync();
              }
            }
          }
          patch_barrier();
          mg_prolong_1d_slice<true>(pd, 0, flo, fhi, tid, actual_nth);
          patch_barrier();
          ENZO_MG_NO_UNROLL
          for (int hp = 0; hp < 2 * POST_SMOOTH; ++hp) {
            mg_relax_1d_slice<true>(pd, 0, hp & 1, flo, fhi, tid, actual_nth);
            patch_barrier();
          }
        }
      } else {
        for (int hp = 0; hp < 2; ++hp) {
          mg_relax_1d_slice<true>(pd, 0, hp & 1, flo, fhi, tid, actual_nth);
          patch_barrier();
        }
      }
    }

    Real loc_sq = Real(0.0);
    Real loc_mn = Real(0.0);
    if (step >= 0) {
      mg_norm_1d_slice<true, true>(pd, flo, fhi, tid, actual_nth, loc_sq, loc_mn);
    } else {
      mg_norm_1d_slice<true, false>(pd, flo, fhi, tid, actual_nth, loc_sq, loc_mn);
    }
    Real blk_sq = Real(0.0);
    Real blk_mn = Real(0.0);
    mg_team_reduce_sq_mn(sh_sq, sh_mn, loc_sq, loc_mn, tid, actual_nth, blk_sq, blk_mn);
    if (tid == 0) {
      mg_store_val<true>(&part_base[2 * sub_id], blk_sq);
      mg_store_val<true>(&part_base[2 * sub_id + 1], blk_mn);
    }
    patch_barrier();
    if (tid == 0) {
      Real s_sq = Real(0.0);
      Real s_mn = Real(0.0);
      for (int k = 0; k < coop_k; ++k) {
        s_sq += mg_load_val<true>(&part_base[2 * k]);
        s_mn += mg_load_val<true>(&part_base[2 * k + 1]);
      }
      if (sub_id == 0) {
        d_ctrl->nm[2 * p] = s_sq;
        d_ctrl->nm[2 * p + 1] = s_mn;
      }
      sh_sq[0] = mg_patch_converged(pd, s_sq, s_mn) ? Real(0.0) : Real(1.0);
    }
    mg_team_sync();
    if (sh_sq[0] == Real(0.0)) {
      converged = true;
      break;
    }
  }
  if (!converged && sub_id == 0 && tid == 0) {
    mg_atomic_store_i32(&d_ctrl->unconverged, 1);
    if (d_ctrl->d_unconv_ext != nullptr) {
      mg_atomic_store_i32(d_ctrl->d_unconv_ext, 1);
    }
  }
}
#endif

#endif  // !defined(GRAVITY_4S) && !defined(GRAVITY_6S)

#undef ENZO_MG_NO_UNROLL
#undef ENZO_MG_ALWAYS_INLINE

ENZO_END_DECLARE_TARGET

#if !defined(ENZO_GPU_GRAPH_DEVICE) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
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

}  // namespace enzo::grav

#endif  // ENZO_GRAPH_MG_DEVICE_KERNELS_H_
