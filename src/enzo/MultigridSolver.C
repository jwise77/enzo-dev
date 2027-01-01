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
#if defined(__AVX512F__)
#include <immintrin.h>
#endif
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoDeviceIntrinsics.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "EnzoBoxGeometry.h"
#include "LevelAdjacencyCache.h"
#include "PotentialBatchTypes.h"
#include "graph/GpuGraphBackend.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/GraphCacheUtils.h"
#endif
#include "graph/GravityLevelGraphCache.h"
#include "graph/HfLevelCacheSnapshots.h"
#include "graph/MgDeviceKernels.h"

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

using namespace enzo::grav;

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__clang__) && !defined(GRAVITY_4S) && \
    !defined(GRAVITY_6S)
// Persistent single-launch cooperative Schwarz kernel parameterized by team size `kPersistTPB`.
// Defined as an out-of-line function template (not a generic lambda) to keep Clang 23's
// OpenMP target loop emitter cleanly separated from local captures.
template <int kPersistTPB>
void launch_mg_persistent_schwarz(MGPersistentCtrl *d_ctrl, int n_persist, int outer_launches,
                                  int skip_last_shell, int light_tpb_stride, int dev,
                                  Real rhs_scale_mult = Real(1.0),
                                  [[maybe_unused]] bool allow_wavefront = true,
                                  [[maybe_unused]] bool do_sync = false) {
#if defined(ENZO_GPU_GRAPHS)
  if constexpr (kPersistTPB == 1024) {
    if (enzo::graph::try_launch_mg_persistent_schwarz_direct(
            d_ctrl, n_persist, outer_launches, skip_last_shell, light_tpb_stride, rhs_scale_mult,
            allow_wavefront, do_sync)) {
      return;
    }
  }
#endif
  enzo::device_pool::sync_async_stream_if_dirty();
  const int total_threads = n_persist * kPersistTPB;
#pragma omp target teams distribute parallel for num_teams(n_persist) num_threads(kPersistTPB)    \
    thread_limit(kPersistTPB) dist_schedule(static, kPersistTPB) schedule(static, 1) device(dev)  \
    is_device_ptr(d_ctrl) firstprivate(total_threads, n_persist, outer_launches, skip_last_shell, \
                                           light_tpb_stride, rhs_scale_mult)
  for (int raw_id = 0; raw_id < total_threads; ++raw_id) {
    const int actual_nth = omp_get_num_threads();
    const int team_id = omp_get_team_num();
    const int tid = omp_get_thread_num();
    if (raw_id != team_id * kPersistTPB + tid || team_id >= n_persist) {
      continue;
    }
    const int beg = d_ctrl->persist_beg[team_id];
    const int sh_end = d_ctrl->persist_shell_end[team_id];
    const int all_end = d_ctrl->persist_all_end[team_id];
    int epoch = enzo::device::load_coherent(&d_ctrl->barrier.bar_epoch);
#pragma clang loop unroll(disable)
    for (int outer_it = 0; outer_it < outer_launches; ++outer_it) {
      const int slot = outer_it & 1;
      const bool has_post_barrier = (!skip_last_shell || outer_it + 1 < outer_launches);
      const int active_steal = (outer_it == 0) ? d_ctrl->num_light : d_ctrl->num_light_shell;
      const bool do_steal = (active_steal > n_persist);
      if (do_steal) {
        // Dynamic atomic work-stealing across LPT-ordered patches on outer_it >= 0 eliminates
        // SM tail stragglers across varying per-patch V-cycle counts and converged skips.
        const int *plist = (outer_it == 0) ? d_ctrl->light_patches : d_ctrl->light_shell_patches;
#pragma clang loop unroll(disable)
        for (;;) {
          if (tid == 0) {
            d_ctrl->team_cur_k[team_id] =
                enzo::device::atomic_fetch_add_i32(&d_ctrl->work_idx[slot], 1);
          }
          mg_team_sync();
          const int k = d_ctrl->team_cur_k[team_id];
          if (k >= active_steal) {
            break;
          }
          const int p = plist[k];
          if (outer_it >= 1 && d_ctrl->descs[p].active == 0) {
            continue;
          }
          mg_light_patch_team_body(d_ctrl, p, team_id, tid, actual_nth, outer_it, light_tpb_stride,
                                   rhs_scale_mult);
          mg_team_sync();
        }
      } else {
        const int end_k = (outer_it == 0) ? all_end : sh_end;
#pragma clang loop unroll(disable)
        for (int k = beg; k < end_k; ++k) {
          const int p = d_ctrl->persist_patches[k];
          // Skip patches whose boundary shell changed by 0 ULPs since their last solve.
          if (outer_it >= 1 && d_ctrl->descs[p].active == 0) {
            continue;
          }
          mg_light_patch_team_body(d_ctrl, p, team_id, tid, actual_nth, outer_it, light_tpb_stride,
                                   rhs_scale_mult);
          mg_team_sync();
        }
      }
      if (has_post_barrier) {
        // Drain L1-private patch solves before L2-coherent (CoherentL2=true) shell copies.
        mg_grid_barrier(d_ctrl, n_persist, tid, epoch);
        if (team_id == 0 && tid == 0) {
          enzo::device::store_coherent(&d_ctrl->any_shell_changed[slot ^ 1], 0);
          // Reset this iteration's work-stealing cursor after all teams pass the post-solve
          // barrier so persistent VRAM-cached MGPersistentCtrl requires 0 bytes H2D on reuse.
          enzo::device::store_coherent(&d_ctrl->work_idx[slot], 0);
        }
        bool team_shell_ch = false;
#pragma clang loop unroll(disable)
        for (int k = beg; k < sh_end; ++k) {
          const int p = d_ctrl->persist_patches[k];
          if (tid == 0) {
            d_ctrl->descs[p].active = 0;
          }
          mg_team_sync();
          const int didx = d_ctrl->descs[p].pot_dest_idx;
          bool patch_ch = false;
          if (didx >= 0) {
            const enzo::grav::PotDestDesc &dd = d_ctrl->pot_dests[didx];
            const int nsh = dd.n_shell;
            for (int sh = tid; sh < nsh; sh += actual_nth) {
              if (enzo::grav::apply_pot_boundary_shell_cell<true>(dd, d_ctrl->pot_overlaps, sh,
                                                                  true, outer_it > 0)) {
                patch_ch = true;
              }
            }
          }
          if (patch_ch) {
            d_ctrl->descs[p].active = 1;
            team_shell_ch = true;
          }
          mg_team_sync();
        }
        if (team_shell_ch) {
          enzo::device::store_coherent(&d_ctrl->any_shell_changed[slot], 1);
        }
        if (outer_it + 1 < outer_launches) {
          mg_grid_barrier(d_ctrl, n_persist, tid, epoch);
          // Exact Schwarz fixed-point exit once do_avg=true (outer_it >= 1) changes 0 cells.
          if (outer_it >= 1 && enzo::device::load_coherent(&d_ctrl->any_shell_changed[slot]) == 0) {
            break;
          }
        }
      } else if (do_steal) {
        // Final iteration with skip_last_shell: synchronize and reset work_idx[slot]
        // so persistent VRAM-cached MGPersistentCtrl stays clean with 0 B H2D on reuse.
        mg_grid_barrier(d_ctrl, n_persist, tid, epoch);
        if (team_id == 0 && tid == 0) {
          enzo::device::store_coherent(&d_ctrl->work_idx[slot], 0);
        }
      }
    }
  }
}

#endif

#if !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
// Zeroes all six outer boundary faces of a d1 x d2 x d3 host buffer once before
// V-cycles so interior-only defect kernels never leak stale face data into restriction.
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

// Contracts the separable 3x3 quadratic TSC-like restriction stencil in (x, y) on
// one source z-plane sk around fine cell (i1, j1) with weights dx* and dy*.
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

// Restricts one interior coarse (j, k) row (1 <= ii < dd1 - 1) using separable
// 3x3x3 quadratic TSC-like weights scaled by empirical 0.52 (matching Fortran
// mg_restrict), and copies the two x-boundary endpoints via nearest-neighbor lookup.
// Contracts the 9 fine (y, z) rows with unit-stride SIMD into an L1 stack row
// before horizontal x contraction so no 27-point gathers are emitted.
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

  // Contract 9 fine (y, z) rows with unit-stride SIMD into L1 stack buffer row_yz on FP32;
  // FP64 retains exact (x -> y -> z) contraction order for strict bitwise answer parity.
  constexpr int kMaxStackRow = 1024;
  if constexpr (sizeof(Real) == 4) {
    if (sd1 <= kMaxStackRow) {
      alignas(64) Real row_yz[kMaxStackRow];
      const Real w00 = dzm * dym;
      const Real w01 = dzm * dy0;
      const Real w02 = dzm * dyp;
      const Real w10 = dz0 * dym;
      const Real w11 = dz0 * dy0;
      const Real w12 = dz0 * dyp;
      const Real w20 = dzp * dym;
      const Real w21 = dzp * dy0;
      const Real w22 = dzp * dyp;
      const Real *r00 = src + skm + sjm;
      const Real *r01 = src + skm + sj0;
      const Real *r02 = src + skm + sjp;
      const Real *r10 = src + sk0 + sjm;
      const Real *r11 = src + sk0 + sj0;
      const Real *r12 = src + sk0 + sjp;
      const Real *r20 = src + skp + sjm;
      const Real *r21 = src + skp + sj0;
      const Real *r22 = src + skp + sjp;
#ifdef _OPENMP
#pragma omp simd
#endif
      for (int i = 0; i < sd1; ++i) {
        row_yz[i] = w00 * r00[i] + w01 * r01[i] + w02 * r02[i] + w10 * r10[i] + w11 * r11[i] +
                    w12 * r12[i] + w20 * r20[i] + w21 * r21[i] + w22 * r22[i];
      }

      if (sd1 == 2 * dd1 - 1) {
        const Real c0 = r_coef3 * Real(0.75);
        const Real c1 = r_coef3 * Real(0.125);
#if defined(__AVX512F__)
        const __m512 vc0 = _mm512_set1_ps(c0);
        const __m512 vc1 = _mm512_set1_ps(c1);
        const __m512i idx_even =
            _mm512_setr_epi32(0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30);
        const __m512i idx_odd =
            _mm512_setr_epi32(1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31);
        int ii = 1;
        for (; ii + 16 <= dd1 - 1; ii += 16) {
          // Load row_yz[2*ii - 1 .. 2*ii + 32] (34 elements = 2 full ZMM + 2 scalars).
          const Real *p = row_yz + (2 * ii - 1);
          const __m512 v0 = _mm512_loadu_ps(p);
          const __m512 v1 = _mm512_loadu_ps(p + 16);
          const __m512 v2 = _mm512_loadu_ps(p + 2);
          const __m512 v3 = _mm512_loadu_ps(p + 18);
          const __m512 vm = _mm512_permutex2var_ps(v0, idx_even, v1);
          const __m512 vmid = _mm512_permutex2var_ps(v0, idx_odd, v1);
          const __m512 vp = _mm512_permutex2var_ps(v2, idx_even, v3);
          const __m512 out = _mm512_fmadd_ps(vc0, vmid, _mm512_mul_ps(vc1, _mm512_add_ps(vm, vp)));
          _mm512_storeu_ps(&dst[dbase + ii], out);
        }
        for (; ii < dd1 - 1; ++ii) {
          const int i1 = 2 * ii;
          dst[dbase + ii] = c0 * row_yz[i1] + c1 * (row_yz[i1 - 1] + row_yz[i1 + 1]);
        }
        dst[dbase] = src[sk0 + sj0];
        dst[dbase + dd1 - 1] = src[sk0 + sj0 + sd1 - 1];
        return;
#endif
#if defined(__clang__)
#pragma clang loop vectorize(disable)
#endif
        for (int ii = 1; ii < dd1 - 1; ++ii) {
          const int i1 = 2 * ii;
          dst[dbase + ii] = c0 * row_yz[i1] + c1 * (row_yz[i1 - 1] + row_yz[i1 + 1]);
        }
        // General non-2x refinement ratio fallback along x using pre-contracted row_yz.
      } else {
#if defined(__clang__)
#pragma clang loop vectorize(disable)
#endif
        for (int ii = 1; ii < dd1 - 1; ++ii) {
          const Real x = Real(ii) * fact1 + Real(0.5);
          const int i1 = static_cast<int>(x);
          const Real tmx = Real(i1 + 1) - x;
          const Real tpx = x - Real(i1);
          const Real dxm = Real(0.5) * tmx * tmx;
          const Real dxp = Real(0.5) * tpx * tpx;
          const Real dx0 = Real(1.0) - dxp - dxm;
          dst[dbase + ii] =
              r_coef3 * (row_yz[i1 - 1] * dxm + row_yz[i1] * dx0 + row_yz[i1 + 1] * dxp);
        }
      }
      dst[dbase] = src[sk0 + sj0];
      dst[dbase + dd1 - 1] = src[sk0 + sj0 + sd1 - 1];
      return;
    }
  }

  // Large-grid fallback (sd1 > kMaxStackRow) when L1 stack row cannot hold the x-line.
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

// Populates coarse y-boundary rows (j = 0, dd2 - 1) on slice k by clamped
// nearest-neighbor sampling of src at mapped fine coordinates (i1, 0/sd2-1, k1).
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

// Populates coarse z-boundary planes (k = 0, dd3 - 1) along row j by clamped
// nearest-neighbor sampling of src at mapped fine coordinates (i1, j1, 0/sd3-1).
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

// Trilinearly interpolates coarse correction src onto one fine (j, k) row of dst
// and adds it in place. Contracts the 4 coarse (y, z) rows with unit-stride SIMD
// into an L1 stack row before horizontal x interpolation (zero gathers).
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

  // Contract 4 coarse (y, z) rows with unit-stride SIMD into L1 stack buffer row_yz on FP32;
  // FP64 retains exact (x -> y -> z) trilinear contraction order for strict bitwise parity.
  constexpr int kMaxStackRow = 1024;
  if constexpr (sizeof(Real) == 4) {
    if (sd1 <= kMaxStackRow) {
      alignas(64) Real row_yz[kMaxStackRow];
      const Real w00 = dy * dz;
      const Real w01 = om_dy * dz;
      const Real w10 = dy * om_dz;
      const Real w11 = om_dy * om_dz;
      const Real *r00 = src + s00;
      const Real *r01 = src + s01;
      const Real *r10 = src + s10;
      const Real *r11 = src + s11;
#ifdef _OPENMP
#pragma omp simd
#endif
      for (int i = 0; i < sd1; ++i) {
        row_yz[i] = w00 * r00[i] + w01 * r01[i] + w10 * r10[i] + w11 * r11[i];
      }

      // 2x prolongation fast path: AVX-512 interleaved midpoint+copy update into fine row.
      if (dd1 == 2 * sd1 - 1 && sd1 >= 2) {
        dst[dbase] += row_yz[0] * Real(0.9999) + row_yz[1] * Real(0.0001);
        int m = 0;
#if defined(__AVX512F__)
        const __m512 vhalf = _mm512_set1_ps(0.5f);
        const __m512i lo_idx =
            _mm512_setr_epi32(0, 16, 1, 17, 2, 18, 3, 19, 4, 20, 5, 21, 6, 22, 7, 23);
        const __m512i hi_idx =
            _mm512_setr_epi32(8, 24, 9, 25, 10, 26, 11, 27, 12, 28, 13, 29, 14, 30, 15, 31);
        for (; m + 16 <= sd1 - 2; m += 16) {
          const __m512 va = _mm512_loadu_ps(row_yz + m);
          const __m512 vb = _mm512_loadu_ps(row_yz + m + 1);
          const __m512 vavg = _mm512_mul_ps(vhalf, _mm512_add_ps(va, vb));
          const __m512 out0 = _mm512_permutex2var_ps(vavg, lo_idx, vb);
          const __m512 out1 = _mm512_permutex2var_ps(vavg, hi_idx, vb);
          Real *dptr = dst + dbase + 2 * m + 1;
          _mm512_storeu_ps(dptr, _mm512_add_ps(_mm512_loadu_ps(dptr), out0));
          _mm512_storeu_ps(dptr + 16, _mm512_add_ps(_mm512_loadu_ps(dptr + 16), out1));
        }
#endif
        for (; m < sd1 - 2; ++m) {
          dst[dbase + 2 * m + 1] += Real(0.5) * (row_yz[m] + row_yz[m + 1]);
          dst[dbase + 2 * m + 2] += row_yz[m + 1];
        }
        dst[dbase + 2 * (sd1 - 2) + 1] += Real(0.5) * (row_yz[sd1 - 2] + row_yz[sd1 - 1]);
        dst[dbase + dd1 - 1] += row_yz[sd1 - 2] * Real(0.0001) + row_yz[sd1 - 1] * Real(0.9999);
        return;
      }

      // General non-2x refinement ratio fallback along x using pre-contracted row_yz.
#if defined(__clang__)
#pragma clang loop vectorize(disable)
#endif
      for (int ii = 0; ii < dd1; ++ii) {
        const Real x = enzo::min(enzo::max(Real(ii) * fact1 + Real(0.5), p_half), edge1);
        const int i1 = static_cast<int>(x + Real(0.5)) - 1;
        const Real dx = Real(i1 + 1) + Real(0.5) - x;
        const Real om_dx = Real(1.0) - dx;
        dst[dbase + ii] += row_yz[i1] * dx + row_yz[i1 + 1] * om_dx;
      }
      return;
    }
  }

  for (int ii = 0; ii < dd1; ii++) {
    const Real x = enzo::min(enzo::max(Real(ii) * fact1 + Real(0.5), p_half), edge1);
    const int i1 = static_cast<int>(x + Real(0.5)) - 1;
    const Real dx = Real(i1 + 1) + Real(0.5) - x;
    const Real om_dx = Real(1.0) - dx;
    dst[dbase + ii] += mg_trilinear_interp_3d<false, int>(
        src, s00 + i1, s01 + i1, s10 + i1, s11 + i1, dx, om_dx, dy, om_dy, dz, om_dz);
  }
}

// Unit-stride masked AVX-512 single-row RB-GS update (zero gathers/scatters on FP32).
inline void mg_rbgs_row_host(enzo::RestrictPtr<Real> sol, enzo::RestrictPtr<const Real> rhs,
                             int base, int d1, int plane, int istart, Real h3,
                             Real coef3) noexcept {
#if defined(__AVX512F__)
  if constexpr (sizeof(Real) == 4) {
    const __mmask16 kmask =
        (istart == 1) ? static_cast<__mmask16>(0x5555u) : static_cast<__mmask16>(0xAAAAu);
    const __m512 vh3 = _mm512_set1_ps(h3);
    const __m512 vcoef3 = _mm512_set1_ps(coef3);
    int ii = 1;
    for (; ii + 16 <= d1 - 1; ii += 16) {
      const int idx = base + ii;
      __m512 s = _mm512_add_ps(_mm512_loadu_ps(&sol[idx - 1]), _mm512_loadu_ps(&sol[idx + 1]));
      s = _mm512_add_ps(s, _mm512_loadu_ps(&sol[idx - d1]));
      s = _mm512_add_ps(s, _mm512_loadu_ps(&sol[idx + d1]));
      s = _mm512_add_ps(s, _mm512_loadu_ps(&sol[idx - plane]));
      s = _mm512_add_ps(s, _mm512_loadu_ps(&sol[idx + plane]));
      s = _mm512_fnmadd_ps(vh3, _mm512_loadu_ps(&rhs[idx]), s);
      _mm512_mask_storeu_ps(&sol[idx], kmask, _mm512_mul_ps(vcoef3, s));
    }
    // Masked scalar-tail vector update for trailing < 16 interior cells.
    const int rem = (d1 - 1) - ii;
    if (rem > 0) {
      const __mmask16 tmask = kmask & static_cast<__mmask16>((1u << rem) - 1u);
      if (tmask != 0) {
        const int idx = base + ii;
        __m512 s = _mm512_add_ps(_mm512_maskz_loadu_ps(tmask, &sol[idx - 1]),
                                 _mm512_maskz_loadu_ps(tmask, &sol[idx + 1]));
        s = _mm512_add_ps(s, _mm512_maskz_loadu_ps(tmask, &sol[idx - d1]));
        s = _mm512_add_ps(s, _mm512_maskz_loadu_ps(tmask, &sol[idx + d1]));
        s = _mm512_add_ps(s, _mm512_maskz_loadu_ps(tmask, &sol[idx - plane]));
        s = _mm512_add_ps(s, _mm512_maskz_loadu_ps(tmask, &sol[idx + plane]));
        s = _mm512_fnmadd_ps(vh3, _mm512_maskz_loadu_ps(tmask, &rhs[idx]), s);
        _mm512_mask_storeu_ps(&sol[idx], tmask, _mm512_mul_ps(vcoef3, s));
      }
    }
    return;
  }
#endif
#ifdef _OPENMP
#pragma omp simd
#endif
  for (int ii = istart; ii < d1 - 1; ii += 2) {
    mg_rbgs_cell_3d<false, int>(sol, rhs, base + ii, d1, plane, h3, coef3);
  }
}

// Unit-stride masked AVX-512 fused 2-plane RB-GS update (plane k red + plane k-1 black),
// forwarding the freshly updated plane-k vector directly in register to plane k-1.
inline void mg_rbgs_fused2_row_host(enzo::RestrictPtr<Real> sol, enzo::RestrictPtr<const Real> rhs,
                                    int base_k, int base_km1, int d1, int plane, int istart,
                                    Real h3, Real coef3) noexcept {
#if defined(__AVX512F__)
  if constexpr (sizeof(Real) == 4) {
    const __mmask16 kmask =
        (istart == 1) ? static_cast<__mmask16>(0x5555u) : static_cast<__mmask16>(0xAAAAu);
    const __m512 vh3 = _mm512_set1_ps(h3);
    const __m512 vcoef3 = _mm512_set1_ps(coef3);
    int ii = 1;
    for (; ii + 16 <= d1 - 1; ii += 16) {
      const int ik = base_k + ii;
      __m512 sk = _mm512_add_ps(_mm512_loadu_ps(&sol[ik - 1]), _mm512_loadu_ps(&sol[ik + 1]));
      sk = _mm512_add_ps(sk, _mm512_loadu_ps(&sol[ik - d1]));
      sk = _mm512_add_ps(sk, _mm512_loadu_ps(&sol[ik + d1]));
      sk = _mm512_add_ps(sk, _mm512_loadu_ps(&sol[ik - plane]));
      sk = _mm512_add_ps(sk, _mm512_loadu_ps(&sol[ik + plane]));
      sk = _mm512_fnmadd_ps(vh3, _mm512_loadu_ps(&rhs[ik]), sk);
      const __m512 vnew_k = _mm512_mul_ps(vcoef3, sk);
      _mm512_mask_storeu_ps(&sol[ik], kmask, vnew_k);

      // Forward freshly updated vnew_k directly in register to plane k - 1 black cells.
      const int ikm1 = base_km1 + ii;
      __m512 sm = _mm512_add_ps(_mm512_loadu_ps(&sol[ikm1 - 1]), _mm512_loadu_ps(&sol[ikm1 + 1]));
      sm = _mm512_add_ps(sm, _mm512_loadu_ps(&sol[ikm1 - d1]));
      sm = _mm512_add_ps(sm, _mm512_loadu_ps(&sol[ikm1 + d1]));
      sm = _mm512_add_ps(sm, _mm512_loadu_ps(&sol[ikm1 - plane]));
      sm = _mm512_add_ps(sm, vnew_k);
      sm = _mm512_fnmadd_ps(vh3, _mm512_loadu_ps(&rhs[ikm1]), sm);
      _mm512_mask_storeu_ps(&sol[ikm1], kmask, _mm512_mul_ps(vcoef3, sm));
    }
    // Masked scalar-tail vector update for trailing < 16 interior cells.
    const int rem = (d1 - 1) - ii;
    if (rem > 0) {
      const __mmask16 tmask = kmask & static_cast<__mmask16>((1u << rem) - 1u);
      if (tmask != 0) {
        const int ik = base_k + ii;
        __m512 sk = _mm512_add_ps(_mm512_maskz_loadu_ps(tmask, &sol[ik - 1]),
                                  _mm512_maskz_loadu_ps(tmask, &sol[ik + 1]));
        sk = _mm512_add_ps(sk, _mm512_maskz_loadu_ps(tmask, &sol[ik - d1]));
        sk = _mm512_add_ps(sk, _mm512_maskz_loadu_ps(tmask, &sol[ik + d1]));
        sk = _mm512_add_ps(sk, _mm512_maskz_loadu_ps(tmask, &sol[ik - plane]));
        sk = _mm512_add_ps(sk, _mm512_maskz_loadu_ps(tmask, &sol[ik + plane]));
        sk = _mm512_fnmadd_ps(vh3, _mm512_maskz_loadu_ps(tmask, &rhs[ik]), sk);
        const __m512 vnew_k = _mm512_mul_ps(vcoef3, sk);
        _mm512_mask_storeu_ps(&sol[ik], tmask, vnew_k);

        const int ikm1 = base_km1 + ii;
        __m512 sm = _mm512_add_ps(_mm512_maskz_loadu_ps(tmask, &sol[ikm1 - 1]),
                                  _mm512_maskz_loadu_ps(tmask, &sol[ikm1 + 1]));
        sm = _mm512_add_ps(sm, _mm512_maskz_loadu_ps(tmask, &sol[ikm1 - d1]));
        sm = _mm512_add_ps(sm, _mm512_maskz_loadu_ps(tmask, &sol[ikm1 + d1]));
        sm = _mm512_add_ps(sm, _mm512_maskz_loadu_ps(tmask, &sol[ikm1 - plane]));
        sm = _mm512_add_ps(sm, vnew_k);
        sm = _mm512_fnmadd_ps(vh3, _mm512_maskz_loadu_ps(tmask, &rhs[ikm1]), sm);
        _mm512_mask_storeu_ps(&sol[ikm1], tmask, _mm512_mul_ps(vcoef3, sm));
      }
    }
    return;
  }
#endif
#ifdef _OPENMP
#pragma omp simd
#endif
  for (int ii = istart; ii < d1 - 1; ii += 2) {
    mg_rbgs_cell_3d<false, int>(sol, rhs, base_k + ii, d1, plane, h3, coef3);
    mg_rbgs_cell_3d<false, int>(sol, rhs, base_km1 + ii, d1, plane, h3, coef3);
  }
}

// Executes one serial 3D 7-point RB-GS sweep in place on host solution sol using
// h3 = 1/((d1-1)*(d2-1)*(d3-1)) and coef3 = 1/6. Fuses plane k red with plane k-1
// black updates so interior planes stream through CPU cache only once per sweep.
inline void mg_relax_3d_serial_host(enzo::RestrictPtr<Real> sol, enzo::RestrictPtr<const Real> rhs,
                                    int d1, int d2, int d3) noexcept {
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
    mg_rbgs_row_host(sol, rhs, base, d1, plane, istart, h3, coef3);
  }
  for (int k = 2; k < d3 - 1; ++k) {
    for (int j = 1; j < d2 - 1; ++j) {
      const int base_k = (k * d2 + j) * d1;
      const int base_km1 = base_k - plane;
      const int istart = 1 + ((k + j) & 1);
      mg_rbgs_fused2_row_host(sol, rhs, base_k, base_km1, d1, plane, istart, h3, coef3);
    }
  }
  const int k_last = d3 - 2;
  for (int j = 1; j < d2 - 1; ++j) {
    const int base = (k_last * d2 + j) * d1;
    const int istart = 1 + ((k_last + j + 1) & 1);
    mg_rbgs_row_host(sol, rhs, base, d1, plane, istart, h3, coef3);
  }
}

// Writes interior 7-point Poisson defects rhs - denom * Laplacian(sol) into host
// buffer def across [1, d - 2]. Caller must pre-zero outer faces beforehand.
inline void mg_calc_defect_3d_serial_host(enzo::RestrictPtr<const Real> sol,
                                          enzo::RestrictPtr<const Real> rhs,
                                          enzo::RestrictPtr<Real> def, int d1, int d2,
                                          int d3) noexcept {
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

// Computes L2 interior defect norm and L1 all-cell |sol| mean (both divided by
// d1*d2*d3) on a host grid using double-precision accumulators to avoid FP32
// cancellation and summation drift on large patches.
inline void mg_calc_norm_mean_3d_serial_host(enzo::RestrictPtr<const Real> sol,
                                             enzo::RestrictPtr<const Real> rhs, int d1, int d2,
                                             int d3, Real &norm_out, Real &mean_out) noexcept {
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

// Restricts fine host defect src (sd1 x sd2 x sd3) to coarse RHS dst
// (dd1 x dd2 x dd3) using quadratic interior rows and nearest-neighbor y/z faces.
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

// Trilinearly prolongs coarse host correction src (sd1 x sd2 x sd3) and adds it
// into fine host solution dst (dd1 x dd2 x dd3) row by row.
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

// Executes one non-recursive serial 3D V-cycle from start_dep down to bottom and
// back on host arrays (PRE_SMOOTH down-sweeps, 3*PRE_SMOOTH bottom, POST_SMOOTH
// up-sweeps), zeroing each coarse correction guess. Requires pre-zeroed def faces.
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

// Returns the capped count (<= kMaxPersistentTeams) of persistent GPU teams
// eligible for cross-SM cooperative barriers on the active offload device, or 0
// when running on CPU, host-target-test mode, or unsupported backends. Probes and
// caches multiprocessor count once per device ID under probe_mtx.
int QueryPersistentMultigridTeams() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__clang__) && defined(__unix__) && \
    !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  if (!enzo::target::gpu_active() ||
      enzo::target::device_mode() == enzo::target::DeviceMode::kHostTargetTest ||
      enzo::target::num_devices() <= 0) {
    return 0;
  }
  const int dev = enzo::target::target_device();
  if (dev < 0 || dev == enzo::target::host_device()) {
    return 0;
  }
  static std::mutex probe_mtx;
  static int cached_dev = -999;
  static int cached_nt = 0;
  std::lock_guard<std::mutex> lock(probe_mtx);
  if (cached_dev == dev) {
    return cached_nt;
  }
  cached_dev = dev;

  /* Explicitly gate persistent cross-team cooperative launches to NVPTX or AMDGCN GPU
     offload backends executing on a non-host device (never host fallback or unknown
     target backends where cross-team wave-0 forward progress is unguaranteed). */
  int hw_sync = 0;
#pragma omp target device(dev) map(from : hw_sync)
  {
#if defined(__NVPTX__) || defined(__AMDGCN__)
    hw_sync = omp_is_initial_device() ? 0 : 1;
#else
    hw_sync = 0;
#endif
  }
  if (hw_sync == 0) {
    cached_nt = 0;
    return 0;
  }

  /* 1 block of 256 threads per SM/CU guarantees wave-0 co-residency across all SMs
     (256 * 255 max regs = 65,280 <= 65,536 regs/SM) in both FP32 and FP64. */
  const int count = enzo::device_pool::query_device_multiprocessor_count();
  cached_nt = (count > 0) ? std::min(count, kMaxPersistentTeams) : 0;
  return cached_nt;
#else
  return 0;
#endif
}

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__clang__) && !defined(GRAVITY_4S) && \
    !defined(GRAVITY_6S)
namespace {

constexpr int kPersistentMGLightTPB = 1024;

// Per-level persistent VRAM cache for single-launch cooperative Schwarz multigrid:
// reuses MGDevicePatchDesc pyramids, FastDiv32 multipliers, LPT team bins, PotDest/Overlap
// descriptors, and pyramid workspace across substeps within the same RebuildHierarchy epoch.
struct PersistentMGLevelCache {
  bool valid = false;
  bool in_use = false;
  int dev = -1;
  int num_patches = 0;
  int max_iter = 0;
  int num_pot_dests = 0;
  int num_pot_overlaps = 0;
  int max_pot_shell = 0;
  bool has_rhs_scales = false;
  bool allow_wavefront = true;
  int n_persist = 0;
  int cached_outer_launches = 1;
  bool cached_skip_last_shell = false;
  int calls_since_unconv_check = 0;
  std::uint64_t busy_epoch = 0;
  std::uint64_t cache_gen = 0;
  std::uint64_t lvl_epoch = 0;
  std::uint64_t pot_rebind_gen = 0;
  const void *pot_dests_ptr = nullptr;
  const void *pot_overlaps_ptr = nullptr;
  void *d_slab = nullptr;
  std::size_t slab_bytes = 0;
  void *d_meta = nullptr;
  std::size_t meta_bytes = 0;
  MGPersistentCtrl *d_ctrl = nullptr;
  std::size_t rhs_sc_off = 0;
  std::size_t unconv_off = 0;
  std::vector<Real *> d_rhs;
  std::vector<Real *> d_sol;
  std::vector<const Real *> d_gmf;
  std::vector<int> rhs_sz;
  std::vector<Real> base_c;
  std::vector<int> dims;
  std::vector<Real> tols;
  std::vector<PotDestDesc> pot_dests;
  std::vector<PotOverlapDesc> pot_overlaps;
};

struct MultiRankMGLevelCache {
  bool valid = false;
  bool in_use = false;
  int dev = -1;
  std::uint64_t cache_gen = 0;
  int num_patches = 0;
  int max_iter = 0;
  bool has_rhs_scales = false;
  void *d_slab = nullptr;
  std::size_t slab_bytes = 0;
  void *d_meta = nullptr;
  std::size_t meta_bytes = 0;
  MGPersistentCtrl *d_ctrl = nullptr;
  MGDevicePatchDesc *d_descs = nullptr;
  int *d_active = nullptr;
  const int *d_heavy_patches = nullptr;
  MGRhsScaleDesc *d_rhs_scales = nullptr;
  const MGWorkTile *d_heavy_rhs_tiles = nullptr;
  int num_heavy_rhs_tiles = 0;
  int max_heavy_fine_bottom = 0;
  const MGWorkTile *d_relax_tiles[kMaxGpuMGDepth] = {};
  int n_relax_tiles[kMaxGpuMGDepth] = {};
  const MGWorkTile *d_cell_tiles[kMaxGpuMGDepth] = {};
  int n_cell_tiles[kMaxGpuMGDepth] = {};
  const MGWorkTile *d_restrict_tiles[kMaxGpuMGDepth] = {};
  int n_restrict_tiles[kMaxGpuMGDepth] = {};
  int num_light = 0;
  int num_light_shell = 0;
  int num_coop = 0;
  int num_coop_shell = 0;
  int coop_k = 0;
  int coop_wave_cap = 0;
  int num_heavy = 0;
  int norm_tpp = 32;
  int light_tpb = 1024;
  int heavy_thresh = 524288;
  bool any_heavy_has_shell = false;
  bool allow_light_wf = true;
  std::vector<int> h_active_shell;
  std::vector<Real *> d_rhs;
  std::vector<Real *> d_sol;
  std::vector<int> dims;
  std::vector<Real> tols;
  std::vector<std::uint8_t> has_ov;
};

static PersistentMGLevelCache g_mg_level_cache[MAX_DEPTH_OF_HIERARCHY];
static MultiRankMGLevelCache g_mr_mg_cache[MAX_DEPTH_OF_HIERARCHY];
static enzo::device_pool::MappedDeviceErrorFlag g_mg_unconv_flag;
static bool g_mg_uncached_unconv_pending = false;
static bool g_mg_cache_hooks_registered = false;
static bool g_mg_persistent_in_use = false;

void flush_persistent_mg_error_slot(PersistentMGLevelCache &c) {
  if (!c.valid || c.calls_since_unconv_check <= 0) {
    c.calls_since_unconv_check = 0;
    return;
  }
  c.calls_since_unconv_check = 0;
  int light_unconv = 0;
  if (g_mg_unconv_flag.device_ptr() != nullptr) {
    light_unconv = static_cast<int>(g_mg_unconv_flag.read_and_clear());
  } else if (enzo::target::unified_memory_compiled()) {
    light_unconv = c.d_ctrl->unconverged;
    if (light_unconv != 0) {
      c.d_ctrl->unconverged = 0;
    }
  } else if (c.d_meta != nullptr) {
    enzo::device_pool::memcpy_d2h(&light_unconv, static_cast<const char *>(c.d_meta) + c.unconv_off,
                                  sizeof(int), 0, enzo::target::FieldGroupIndex::kCount);
  }
  if (light_unconv != 0) {
    ENZO_VFAIL(
        "MultigridSolverPersistentDevice: failed to converge after {} V-cycles + 200 repeats\n",
        c.max_iter);
  }
}

void flush_all_persistent_mg_errors() {
  enzo::device_pool::sync_async_stream_if_dirty();
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    flush_persistent_mg_error_slot(g_mg_level_cache[l]);
  }
  if (g_mg_uncached_unconv_pending) {
    g_mg_uncached_unconv_pending = false;
    if (g_mg_unconv_flag.device_ptr() != nullptr && g_mg_unconv_flag.read_and_clear() != 0) {
      ENZO_FAIL(
          "MultigridSolverPersistentDevice: failed to converge after V-cycles + 200 repeats\n");
    }
  }
}

void evict_persistent_mg_vram_cache_from_level(int min_level) noexcept {
  if (g_mg_persistent_in_use) {
    return;
  }
  const int start_l = std::max(0, min_level);
  bool any_cached = false;
  for (int l = start_l; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    if ((!g_mg_level_cache[l].in_use &&
         (g_mg_level_cache[l].d_slab != nullptr || g_mg_level_cache[l].d_meta != nullptr)) ||
        (!g_mr_mg_cache[l].in_use &&
         (g_mr_mg_cache[l].d_slab != nullptr || g_mr_mg_cache[l].d_meta != nullptr))) {
      any_cached = true;
      break;
    }
  }
  if (any_cached) {
    enzo::device_pool::sync_async_stream_if_dirty();
  }
  for (int l = start_l; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    PersistentMGLevelCache &c = g_mg_level_cache[l];
    if (!c.in_use) {
      if (c.d_slab != nullptr) {
        enzo::device_pool::free_device_slab(c.d_slab, c.slab_bytes);
        c.d_slab = nullptr;
        c.slab_bytes = 0;
      }
      if (c.d_meta != nullptr) {
        enzo::device_pool::free_device_slab(c.d_meta, c.meta_bytes);
        c.d_meta = nullptr;
        c.meta_bytes = 0;
      }
      c.valid = false;
      c.calls_since_unconv_check = 0;
      c.d_ctrl = nullptr;
    }
    MultiRankMGLevelCache &mc = g_mr_mg_cache[l];
    if (!mc.in_use) {
      if (mc.d_slab != nullptr) {
        enzo::device_pool::free_device_slab(mc.d_slab, mc.slab_bytes);
        mc.d_slab = nullptr;
        mc.slab_bytes = 0;
      }
      if (mc.d_meta != nullptr) {
        enzo::device_pool::free_device_slab(mc.d_meta, mc.meta_bytes);
        mc.d_meta = nullptr;
        mc.meta_bytes = 0;
      }
      mc.valid = false;
      mc.d_ctrl = nullptr;
    }
  }
}

void evict_persistent_mg_vram_cache() noexcept {
  if (g_mg_persistent_in_use) {
    return;
  }
  evict_persistent_mg_vram_cache_from_level(0);
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::sync_active_backend_if_dirty();
#endif
  g_mg_unconv_flag.release();
}

void ensure_persistent_mg_cache_hooks_registered() {
  if (!g_mg_cache_hooks_registered) {
    g_mg_cache_hooks_registered = true;
    enzo::device_pool::register_vram_cache_evictor(&evict_persistent_mg_vram_cache);
    enzo::device_pool::register_vram_cache_level_evictor(
        &evict_persistent_mg_vram_cache_from_level);
    enzo::device_pool::register_deferred_gpu_error_flusher(&flush_all_persistent_mg_errors);
  }
}

bool try_hit_persistent_mg_cache(int cache_level, int dev, std::uint64_t cur_cache_gen,
                                 std::uint64_t cur_lvl_epoch, std::uint64_t cur_rebind_gen,
                                 int num_patches, Real *const d_RHS_in[], Real *const d_Sol_in[],
                                 const int TopDims_in[][MAX_DIMENSION], const Real tol_in[],
                                 int max_iter, int num_pot_iters,
                                 const MGRhsScaleDesc *h_rhs_scales, const PotDestDesc *h_pot_dests,
                                 int num_pot_dests, const PotOverlapDesc *h_pot_overlaps,
                                 int num_pot_overlaps, int max_pot_shell,
                                 bool skip_final_shell_copy) {
  PersistentMGLevelCache &c = g_mg_level_cache[cache_level];
  bool hit = (c.valid && c.dev == dev && c.cache_gen == cur_cache_gen &&
              c.num_patches == num_patches && c.max_iter == max_iter &&
              c.num_pot_dests == num_pot_dests && c.num_pot_overlaps == num_pot_overlaps &&
              c.max_pot_shell == max_pot_shell && c.has_rhs_scales == (h_rhs_scales != nullptr));
  bool gmf_changed = false;
  if (hit) {
    for (int p = 0; p < num_patches; ++p) {
      const std::size_t pu = static_cast<std::size_t>(p);
      if (c.d_rhs[pu] != d_RHS_in[p] || c.d_sol[pu] != d_Sol_in[p] || c.tols[pu] != tol_in[p] ||
          c.dims[pu * 3u + 0u] != TopDims_in[p][0] || c.dims[pu * 3u + 1u] != TopDims_in[p][1] ||
          c.dims[pu * 3u + 2u] != TopDims_in[p][2]) {
        hit = false;
        break;
      }
      if (h_rhs_scales != nullptr) {
        if (c.rhs_sz[pu] != h_rhs_scales[p].sz) {
          hit = false;
          break;
        }
        if (c.d_gmf[pu] != h_rhs_scales[p].gmf) {
          gmf_changed = true;
        }
      }
    }
  }
  const bool fast_pot_plan_match =
      (cur_lvl_epoch != 0u && cur_lvl_epoch == c.lvl_epoch && cur_rebind_gen != 0u &&
       cur_rebind_gen == c.pot_rebind_gen && h_pot_dests == c.pot_dests_ptr &&
       h_pot_overlaps == c.pot_overlaps_ptr);
  if (hit && !fast_pot_plan_match && c.num_pot_dests > 0 &&
      std::memcmp(c.pot_dests.data(), h_pot_dests,
                  static_cast<std::size_t>(num_pot_dests) * sizeof(PotDestDesc)) != 0) {
    hit = false;
  }
  if (hit && !fast_pot_plan_match && c.num_pot_overlaps > 0 &&
      std::memcmp(c.pot_overlaps.data(), h_pot_overlaps,
                  static_cast<std::size_t>(num_pot_overlaps) * sizeof(PotOverlapDesc)) != 0) {
    hit = false;
  }
  if (!hit) {
    return false;
  }
  if (!fast_pot_plan_match) {
    c.lvl_epoch = cur_lvl_epoch;
    c.pot_rebind_gen = cur_rebind_gen;
    c.pot_dests_ptr = h_pot_dests;
    c.pot_overlaps_ptr = h_pot_overlaps;
  }
  enzo::device_pool::ScopedCacheSlotPin mg_slot_pin(c.in_use);
  enzo::device_pool::MappedDeviceErrorFlag::ScopedPin mg_err_pin(g_mg_unconv_flag);

  Real rhs_scale_mult = Real(1.0);
  if (h_rhs_scales != nullptr && num_patches > 0) {
    const Real ratio_tol = (sizeof(Real) >= 8) ? Real(1.0e-12) : Real(1.0e-6);
    bool uniform_ratio = (!gmf_changed && c.base_c[0] != Real(0.0));
    const Real ratio = uniform_ratio ? (h_rhs_scales[0].c / c.base_c[0]) : Real(1.0);
    if (uniform_ratio) {
      for (int p = 0; p < num_patches; ++p) {
        const Real pred = c.base_c[static_cast<std::size_t>(p)] * ratio;
        const Real act = h_rhs_scales[p].c;
        if (enzo::abs(pred - act) > ratio_tol * enzo::max(enzo::abs(act), Real(1.0e-30))) {
          uniform_ratio = false;
          break;
        }
      }
    }
    if (uniform_ratio) {
      rhs_scale_mult = ratio;
    } else {
      const std::size_t sc_bytes = static_cast<std::size_t>(num_patches) * sizeof(MGRhsScaleDesc);
      auto *d_sc = static_cast<char *>(c.d_meta) + c.rhs_sc_off;
#if defined(ENZO_GPU_GRAPHS)
      enzo::graph::wait_if_host_epoch_busy(c.busy_epoch);
#endif
      if (enzo::target::unified_memory_compiled()) {
        std::memcpy(d_sc, h_rhs_scales, sc_bytes);
      } else {
        enzo::device_pool::memcpy_h2d(d_sc, h_rhs_scales, sc_bytes, 0,
                                      enzo::target::FieldGroupIndex::kCount);
      }
      for (int p = 0; p < num_patches; ++p) {
        c.d_gmf[static_cast<std::size_t>(p)] = h_rhs_scales[p].gmf;
        c.base_c[static_cast<std::size_t>(p)] = h_rhs_scales[p].c;
      }
    }
  }
  const int eff_outer = (c.num_pot_overlaps > 0) ? num_pot_iters : 1;
  const int eff_skip = (c.num_pot_overlaps == 0 || skip_final_shell_copy) ? 1 : 0;
  launch_mg_persistent_schwarz<kPersistentMGLightTPB>(c.d_ctrl, c.n_persist, eff_outer, eff_skip,
                                                      kPersistentMGLightTPB, dev, rhs_scale_mult,
                                                      c.allow_wavefront, /*do_sync=*/false);
#if defined(ENZO_GPU_GRAPHS)
  c.busy_epoch = enzo::graph::has_dirty_stream() ? enzo::graph::current_sync_epoch() : 0u;
#endif
  c.calls_since_unconv_check += 1;
  if (g_mg_unconv_flag.is_zero_copy() || !enzo::device_pool::in_deferred_gpu_error_window() ||
      c.calls_since_unconv_check >= 16) {
    flush_persistent_mg_error_slot(c);
  }
  return true;
}

void store_persistent_mg_cache(
    int cache_level, int dev, std::uint64_t cur_cache_gen, std::uint64_t cur_lvl_epoch,
    std::uint64_t cur_rebind_gen, int num_patches, Real *const d_RHS_in[], Real *const d_Sol_in[],
    const int TopDims_in[][MAX_DIMENSION], const Real tol_in[], int max_iter,
    const MGRhsScaleDesc *h_rhs_scales, const PotDestDesc *h_pot_dests, int num_pot_dests,
    const PotOverlapDesc *h_pot_overlaps, int num_pot_overlaps, int max_pot_shell, int n_persist,
    int cached_outer_launches, bool cached_skip_last_shell, bool allow_wavefront,
    int initial_unconv_calls, void *d_slab, std::size_t total_slab_bytes, void *d_cached_meta,
    std::size_t cached_meta_bytes, MGPersistentCtrl *d_ctrl, std::size_t rhs_sc_off,
    std::size_t unconv_off) {
  ensure_persistent_mg_cache_hooks_registered();
  PersistentMGLevelCache &c = g_mg_level_cache[cache_level];
  flush_persistent_mg_error_slot(c);
  if (c.d_slab != nullptr) {
    enzo::device_pool::free_device_slab(c.d_slab, c.slab_bytes);
  }
  if (c.d_meta != nullptr) {
    enzo::device_pool::free_device_slab(c.d_meta, c.meta_bytes);
  }
  c.valid = true;
  c.dev = dev;
  c.num_patches = num_patches;
  c.max_iter = max_iter;
  c.num_pot_dests = num_pot_dests;
  c.num_pot_overlaps = num_pot_overlaps;
  c.max_pot_shell = max_pot_shell;
  c.has_rhs_scales = (h_rhs_scales != nullptr);
  c.allow_wavefront = allow_wavefront;
  c.n_persist = n_persist;
  c.cached_outer_launches = cached_outer_launches;
  c.cached_skip_last_shell = cached_skip_last_shell;
  c.calls_since_unconv_check = initial_unconv_calls;
#if defined(ENZO_GPU_GRAPHS)
  c.busy_epoch = enzo::graph::has_dirty_stream() ? enzo::graph::current_sync_epoch() : 0u;
#endif
  c.cache_gen = cur_cache_gen;
  c.lvl_epoch = cur_lvl_epoch;
  c.pot_rebind_gen = cur_rebind_gen;
  c.pot_dests_ptr = h_pot_dests;
  c.pot_overlaps_ptr = h_pot_overlaps;
  c.d_slab = d_slab;
  c.slab_bytes = total_slab_bytes;
  c.d_meta = d_cached_meta;
  c.meta_bytes = cached_meta_bytes;
  c.d_ctrl = d_ctrl;
  c.rhs_sc_off = rhs_sc_off;
  c.unconv_off = unconv_off;
  c.d_rhs.assign(d_RHS_in, d_RHS_in + num_patches);
  c.d_sol.assign(d_Sol_in, d_Sol_in + num_patches);
  c.tols.assign(tol_in, tol_in + num_patches);
  c.dims.resize(static_cast<std::size_t>(num_patches) * 3u);
  for (int p = 0; p < num_patches; ++p) {
    c.dims[static_cast<std::size_t>(p) * 3u + 0u] = TopDims_in[p][0];
    c.dims[static_cast<std::size_t>(p) * 3u + 1u] = TopDims_in[p][1];
    c.dims[static_cast<std::size_t>(p) * 3u + 2u] = TopDims_in[p][2];
  }
  if (h_rhs_scales != nullptr) {
    c.d_gmf.resize(static_cast<std::size_t>(num_patches));
    c.rhs_sz.resize(static_cast<std::size_t>(num_patches));
    c.base_c.resize(static_cast<std::size_t>(num_patches));
    for (int p = 0; p < num_patches; ++p) {
      c.d_gmf[static_cast<std::size_t>(p)] = h_rhs_scales[p].gmf;
      c.rhs_sz[static_cast<std::size_t>(p)] = h_rhs_scales[p].sz;
      c.base_c[static_cast<std::size_t>(p)] = h_rhs_scales[p].c;
    }
  } else {
    c.d_gmf.clear();
    c.rhs_sz.clear();
    c.base_c.clear();
  }
  if (num_pot_dests > 0 && h_pot_dests != nullptr) {
    c.pot_dests.assign(h_pot_dests, h_pot_dests + num_pot_dests);
  } else {
    c.pot_dests.clear();
  }
  if (num_pot_overlaps > 0 && h_pot_overlaps != nullptr) {
    c.pot_overlaps.assign(h_pot_overlaps, h_pot_overlaps + num_pot_overlaps);
  } else {
    c.pot_overlaps.clear();
  }
}

constexpr int kShellTile = 256;

// Marks patches whose potential boundary is modified by sibling CopyPotentialField,
// matches pot_dests to patch indices, and builds 256-cell shell copy tiles.
bool build_persistent_mg_shell_tiles(int num_patches, std::vector<MGDevicePatchDesc> &h_descs,
                                     const PotDestDesc *h_pot_dests, int num_pot_dests,
                                     const PotOverlapDesc *h_pot_overlaps, int num_pot_overlaps,
                                     int max_pot_shell, const std::uint8_t *h_patch_has_overlap,
                                     std::vector<enzo::grav::PotShellTile> &h_shell_tiles,
                                     std::vector<int> *h_dest_to_patch = nullptr) {
  h_shell_tiles.clear();
  if (h_dest_to_patch != nullptr) {
    h_dest_to_patch->clear();
  }
  bool all_pot_dests_matched = true;
  if (num_pot_dests > 0 && h_pot_dests != nullptr && num_pot_overlaps > 0 &&
      h_pot_overlaps != nullptr && max_pot_shell > 0) {
    if (h_dest_to_patch != nullptr) {
      h_dest_to_patch->assign(static_cast<std::size_t>(num_pot_dests), -1);
    }
    thread_local std::vector<std::pair<const Real *, int>> sol_to_patch;
    const bool use_linear_match = (num_patches <= 32);
    if (!use_linear_match) {
      sol_to_patch.resize(static_cast<std::size_t>(num_patches));
      for (int p = 0; p < num_patches; ++p) {
        sol_to_patch[static_cast<std::size_t>(p)] = {h_descs[static_cast<std::size_t>(p)].sol[0],
                                                     p};
      }
      std::sort(sol_to_patch.begin(), sol_to_patch.end(),
                [](const auto &a, const auto &b) noexcept { return a.first < b.first; });
    }
    h_shell_tiles.reserve(static_cast<std::size_t>(num_pot_dests) * 4u);
    for (int d = 0; d < num_pot_dests; ++d) {
      const int nsh = h_pot_dests[d].n_shell;
      if (nsh > 0 && h_pot_dests[d].ov_cnt > 0) {
        for (int sh0 = 0; sh0 < nsh; sh0 += kShellTile) {
          h_shell_tiles.push_back({d, sh0});
        }
        const Real *dst_ptr = h_pot_dests[d].d_dst;
        int matched_p = -1;
        if (use_linear_match) {
          for (int p = 0; p < num_patches; ++p) {
            if (h_descs[static_cast<std::size_t>(p)].sol[0] == dst_ptr) {
              matched_p = p;
              break;
            }
          }
        } else {
          auto it = std::lower_bound(sol_to_patch.begin(), sol_to_patch.end(), dst_ptr,
                                     [](const std::pair<const Real *, int> &entry,
                                        const Real *key) noexcept { return entry.first < key; });
          if (it != sol_to_patch.end() && it->first == dst_ptr) {
            matched_p = it->second;
          }
        }
        if (matched_p >= 0) {
          if (h_dest_to_patch != nullptr) {
            (*h_dest_to_patch)[static_cast<std::size_t>(d)] = matched_p;
          }
          MGDevicePatchDesc &pd = h_descs[static_cast<std::size_t>(matched_p)];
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
  return all_pot_dests_matched;
}

}  // namespace

bool query_cached_persistent_mg_level(int level, int num_grids, std::uint64_t level_epoch,
                                      enzo::graph::MgCacheSnap &out) noexcept {
#if defined(ENZO_GPU_GRAPHS)
  if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY || num_grids <= 0) {
    return false;
  }
  const int dev = enzo::target::target_device();
  const std::uint64_t cur_gen = enzo::device_pool::level_epoch_cache_generation(level);
  const std::uint64_t cur_rebind = GetCachedLevelPotentialRebindGeneration(level, /*use_gpu=*/true);
  const auto &c = g_mg_level_cache[level];
  if (!c.valid || c.dev != dev || c.cache_gen != cur_gen || c.lvl_epoch != level_epoch ||
      c.pot_rebind_gen != cur_rebind || c.num_patches != num_grids || c.d_ctrl == nullptr ||
      c.d_slab == nullptr || c.n_persist <= 0 || !c.has_rhs_scales || c.base_c.empty() ||
      c.base_c[0] == Real(0.0)) {
    return false;
  }
  out.valid = true;
  out.d_ctrl = c.d_ctrl;
  out.num_patches = c.num_patches;
  out.num_light = c.num_patches;
  out.num_light_shell = c.num_patches;
  out.outer_launches = c.cached_outer_launches;
  out.has_pot_shell = (c.num_pot_overlaps > 0);
  out.has_rhs_scales = c.has_rhs_scales;
  out.skip_final_shell_copy = c.cached_skip_last_shell;
  out.is_persistent = true;
  out.n_persist = c.n_persist;
  out.allow_wavefront = c.allow_wavefront;
  out.rhs_base_c0 = c.base_c[0];
  return true;
#else
  (void)level;
  (void)num_grids;
  (void)level_epoch;
  (void)out;
  return false;
#endif
}
namespace {

struct PersistentMgPlanScratch {
  int eff_heavy_threshold = 524288;
  int max_heavy_fine_bottom = 0;
  int num_light = 0;
  int num_light_shell = 0;
  int num_heavy = 0;
  bool has_pot_shell_pre = false;
  bool no_overlap_persist = false;
  bool use_persistent_schwarz = false;
  bool use_grid_stride_light = false;
  bool use_persist_bins = false;
  int n_persist = 0;
  int norm_tpp = 32;
  std::vector<int> h_light_patches;
  std::vector<int> h_light_shell_patches;
  std::vector<int> h_heavy_patches;
  std::vector<int> h_persist_patches;
  std::vector<MGWorkTile> h_heavy_rhs_tiles;
  std::vector<MGWorkTile> h_relax_tiles[kMaxGpuMGDepth];
  std::vector<MGWorkTile> h_cell_tiles[kMaxGpuMGDepth];
  std::vector<MGWorkTile> h_restrict_tiles[kMaxGpuMGDepth];
};

// Partitions multigrid patches into LPT-sorted light/heavy queues (promoting
// stragglers above `eff_heavy_threshold` whenever any giant patch exists),
// builds optional persistent Schwarz/grid-stride team bins, sets Q15 heavy
// norm slice boundaries, and generates compact 256-thread heavy work tiles.
void build_persistent_mg_heavy_light_plan(
    int num_patches, int nt, int num_pot_iters, const std::vector<MGDevicePatchDesc> &h_descs,
    const MGRhsScaleDesc *h_rhs_scales, const PotDestDesc *h_pot_dests, int num_pot_dests,
    const PotOverlapDesc *h_pot_overlaps, int num_pot_overlaps,
    const std::vector<enzo::grav::PotShellTile> &h_shell_tiles, bool all_pot_dests_matched,
    int (*between_iters_cb)(void *, int), MGPersistentCtrl &h_ctrl, PersistentMgPlanScratch &plan) {
  constexpr int kNormTeams = 32;
  constexpr int kWorkTile = 256;

  /* Hybrid Light + Heavy dispatch for L1-cached, zero-spin-barrier pure-SPMD GPU multigrid:
     - Light patches (size[0] <= eff_heavy_threshold || fine_bottom == 0): 1 team per patch,
       full SM L1 cache, zero cross-SM barriers, independent per-patch early convergence.
     - Heavy patches (size[0] > eff_heavy_threshold && fine_bottom > 0): compact 256-thread
       tiled all-SM fine depths + 1-team-per-patch coarse sub-V-cycle + GPU-side convergence
       check (4-byte pinned any_active D2H), preventing giant L4-L7 straggler patches from
       stalling 79 SMs on a single SM! When many patches already saturate all SMs, raise the
       heavy threshold so medium-large patches avoid per-depth host launch/sync overhead. */
  const int heavy_cell_threshold =
      (nt > 0 && num_patches >= nt) ? 8388608 : ((num_patches >= 80) ? 2097152 : 524288);
  bool any_giant_heavy = false;
  for (int p = 0; p < num_patches; ++p) {
    const MGDevicePatchDesc &pd = h_descs[static_cast<std::size_t>(p)];
    if (pd.size[0] > heavy_cell_threshold && pd.fine_bottom > 0) {
      any_giant_heavy = true;
      break;
    }
  }
  const int promote_cap = []() noexcept -> int {
    const char *env = std::getenv("ENZO_MG_HEAVY_PROMOTE_CELLS");
    if (env != nullptr && env[0] != '\0') {
      const long v = std::strtol(env, nullptr, 10);
      if (v >= 65536) {
        return static_cast<int>(v);
      }
    }
    return -1;
  }();
  constexpr int kDefaultPromote = 524288;
  plan.eff_heavy_threshold =
      any_giant_heavy
          ? std::min(heavy_cell_threshold, (promote_cap > 0) ? promote_cap : kDefaultPromote)
          : heavy_cell_threshold;

  plan.h_light_patches.clear();
  plan.h_light_shell_patches.clear();
  plan.h_heavy_patches.clear();
  plan.max_heavy_fine_bottom = 0;
  for (int p = 0; p < num_patches; ++p) {
    const MGDevicePatchDesc &pd = h_descs[static_cast<std::size_t>(p)];
    if (pd.size[0] > plan.eff_heavy_threshold && pd.fine_bottom > 0) {
      plan.h_heavy_patches.push_back(static_cast<int>(p));
      if (pd.fine_bottom > plan.max_heavy_fine_bottom) {
        plan.max_heavy_fine_bottom = pd.fine_bottom;
      }
    } else {
      plan.h_light_patches.push_back(static_cast<int>(p));
      if (pd.has_shell_overlap != 0) {
        plan.h_light_shell_patches.push_back(static_cast<int>(p));
      }
    }
  }
  // Longest-processing-time-first (LPT) ordering eliminates SM tail stragglers.
  auto cmp_desc_size = [&](int a, int b) noexcept {
    return h_descs[static_cast<std::size_t>(a)].size[0] >
           h_descs[static_cast<std::size_t>(b)].size[0];
  };
  if (plan.h_light_patches.size() > 1) {
    std::sort(plan.h_light_patches.begin(), plan.h_light_patches.end(), cmp_desc_size);
  }
  if (plan.h_light_shell_patches.size() > 1) {
    std::sort(plan.h_light_shell_patches.begin(), plan.h_light_shell_patches.end(), cmp_desc_size);
  }
  plan.num_light = static_cast<int>(plan.h_light_patches.size());
  plan.num_light_shell = static_cast<int>(plan.h_light_shell_patches.size());
  plan.num_heavy = static_cast<int>(plan.h_heavy_patches.size());

  plan.has_pot_shell_pre = (num_pot_dests > 0 && h_pot_dests != nullptr && num_pot_overlaps > 0 &&
                            h_pot_overlaps != nullptr && !h_shell_tiles.empty());
  plan.no_overlap_persist =
      (between_iters_cb == nullptr && plan.num_heavy == 0 && !plan.has_pot_shell_pre &&
       num_pot_overlaps == 0 && plan.num_light > 0 && nt > 0 && plan.num_light <= nt &&
       nt <= kMaxPersistentTeams);
  plan.use_persistent_schwarz =
      (between_iters_cb == nullptr && plan.num_heavy == 0 && plan.has_pot_shell_pre &&
       num_pot_iters > 1 && plan.num_light > 0 && all_pot_dests_matched && nt > 0 &&
       nt <= kMaxPersistentTeams) ||
      plan.no_overlap_persist;
  plan.use_grid_stride_light =
      (!plan.use_persistent_schwarz && between_iters_cb != nullptr && plan.num_heavy == 0 &&
       plan.num_light > nt && nt > 0 && nt <= kMaxPersistentTeams);
  plan.use_persist_bins = plan.use_persistent_schwarz || plan.use_grid_stride_light;
  plan.n_persist = plan.use_persist_bins ? std::min(nt, plan.num_light) : 0;

  plan.h_persist_patches.clear();
  if (plan.use_persist_bins) {
    thread_local std::vector<std::vector<int>> team_sh;
    thread_local std::vector<std::vector<int>> team_ns;
    team_sh.resize(static_cast<std::size_t>(plan.n_persist));
    team_ns.resize(static_cast<std::size_t>(plan.n_persist));
    std::int64_t team_load[kMaxPersistentTeams] = {};
    for (int t = 0; t < plan.n_persist; ++t) {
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
    for (int p : plan.h_light_shell_patches) {
      const int bt = pick_min_team(plan.n_persist);
      team_sh[static_cast<std::size_t>(bt)].push_back(p);
      team_load[bt] += static_cast<std::int64_t>(h_descs[static_cast<std::size_t>(p)].size[0]);
    }
    for (int p : plan.h_light_patches) {
      if (h_descs[static_cast<std::size_t>(p)].has_shell_overlap != 0) {
        continue;
      }
      const int bt = pick_min_team(plan.n_persist);
      team_ns[static_cast<std::size_t>(bt)].push_back(p);
      team_load[bt] += static_cast<std::int64_t>(h_descs[static_cast<std::size_t>(p)].size[0]);
    }
    plan.h_persist_patches.reserve(static_cast<std::size_t>(plan.num_light));
    for (int t = 0; t < plan.n_persist; ++t) {
      h_ctrl.persist_beg[t] = static_cast<int>(plan.h_persist_patches.size());
      for (int p : team_sh[static_cast<std::size_t>(t)]) {
        plan.h_persist_patches.push_back(p);
      }
      h_ctrl.persist_shell_end[t] = static_cast<int>(plan.h_persist_patches.size());
      for (int p : team_ns[static_cast<std::size_t>(t)]) {
        plan.h_persist_patches.push_back(p);
      }
      h_ctrl.persist_all_end[t] = static_cast<int>(plan.h_persist_patches.size());
    }
  }

  plan.norm_tpp = (plan.num_heavy <= 24) ? std::min(128, std::max(kNormTeams, nt))
                                         : ((plan.num_heavy <= 64) ? 16 : 8);
  h_ctrl.num_light = plan.num_light;
  h_ctrl.num_light_shell = plan.num_light_shell;
  h_ctrl.num_heavy = plan.num_heavy;
  h_ctrl.norm_teams_per_patch = plan.norm_tpp;
  if (plan.num_heavy > 0) {
    for (int t = 0; t < plan.norm_tpp; ++t) {
      h_ctrl.team_frac[t] = static_cast<std::uint16_t>((static_cast<std::uint32_t>(t) << 15) /
                                                       static_cast<std::uint32_t>(plan.norm_tpp));
    }
    h_ctrl.team_frac[plan.norm_tpp] = 32768u;
  }

  plan.h_heavy_rhs_tiles.clear();
  for (int dep = 0; dep < plan.max_heavy_fine_bottom; ++dep) {
    plan.h_relax_tiles[dep].clear();
    plan.h_cell_tiles[dep].clear();
    plan.h_restrict_tiles[dep].clear();
  }
  if (plan.num_heavy > 0) {
    for (int hp = 0; hp < plan.num_heavy; ++hp) {
      const int p = plan.h_heavy_patches[static_cast<std::size_t>(hp)];
      const MGDevicePatchDesc &pd = h_descs[static_cast<std::size_t>(p)];
      if (h_rhs_scales != nullptr && h_rhs_scales[p].sz > 0) {
        const int rsz = static_cast<int>(h_rhs_scales[p].sz);
        for (int s = 0; s < rsz; s += kWorkTile) {
          plan.h_heavy_rhs_tiles.push_back({p, s});
        }
      }
      for (int dep = 0; dep < pd.fine_bottom; ++dep) {
        const int nh = pd.nhalf[dep];
        for (int s = 0; s < nh; s += kWorkTile) {
          plan.h_relax_tiles[dep].push_back({p, s});
        }
        const int sz = static_cast<int>(pd.size[dep]);
        for (int s = 0; s < sz; s += kWorkTile) {
          plan.h_cell_tiles[dep].push_back({p, s});
        }
        if (dep < pd.bottom) {
          const int csz = static_cast<int>(pd.size[dep + 1]);
          for (int s = 0; s < csz; s += kWorkTile) {
            plan.h_restrict_tiles[dep].push_back({p, s});
          }
        }
      }
    }
  }
}

#if defined(ENZO_GPU_GRAPHS)
// Computes L15 cooperative multi-SM straggler parameters from GraphTuningConfig,
// stepping down from coop_k == 16 to 8 when giant patches span multiple waves.
void compute_l15_coop_config(int nt, int num_light, int num_light_shell,
                             const std::vector<int> &h_light_patches,
                             const std::vector<int> &h_light_shell_patches,
                             const std::vector<MGDevicePatchDesc> &h_descs,
                             enzo::graph::MgHybridHeavyLaunchDesc &hdesc) noexcept {
  if (num_light <= 0) {
    return;
  }
  const int default_l15_k = (nt >= 64) ? 16 : 8;
  const int raw_k = enzo::graph::GraphTuningConfig::mg_l15_coop_k();
  const int cfg_k =
      (raw_k == 0 || raw_k == 1 || raw_k == 2 || raw_k == 4 || raw_k == 8 || raw_k == 16)
          ? raw_k
          : default_l15_k;
  const int cfg_min = std::max(0, enzo::graph::GraphTuningConfig::mg_l15_coop_min_cells());
  const int cfg_max_waves = enzo::graph::GraphTuningConfig::mg_l15_coop_max_waves();
  const int cfg_extra_min =
      std::max(0, enzo::graph::GraphTuningConfig::mg_l15_coop_extra_min_cells());
  const bool k_overridden = enzo::graph::GraphTuningConfig::mg_l15_coop_k_overridden();

  auto count_coop = [&](int wave_cap, int max_c, int n_src, const std::vector<int> &idx) noexcept {
    int cnt = 0;
    for (int i = 0; i < n_src && cnt < max_c; ++i) {
      const int thresh = (cnt < wave_cap) ? cfg_min : cfg_extra_min;
      if (h_descs[static_cast<std::size_t>(idx[static_cast<std::size_t>(i)])].size[0] >= thresh) {
        ++cnt;
      } else {
        break;
      }
    }
    return cnt;
  };

  const int base_wave_cap = (cfg_k > 1 && cfg_min > 0 && nt > 0) ? std::min(16, nt / cfg_k) : 0;
  const int max_c_probe = base_wave_cap * cfg_max_waves;
  const int nc_probe = count_coop(base_wave_cap, max_c_probe, num_light, h_light_patches);
  const int nc_sh_probe =
      count_coop(base_wave_cap, max_c_probe, num_light_shell, h_light_shell_patches);
  const bool multi_wave_giant =
      (!k_overridden && cfg_k == 16 && (nc_probe > base_wave_cap || nc_sh_probe > base_wave_cap));
  const int eff_coop_k = multi_wave_giant ? 8 : cfg_k;
  const int wave_cap =
      (eff_coop_k > 1 && cfg_min > 0 && nt > 0) ? std::min(16, nt / eff_coop_k) : 0;
  const int max_c = wave_cap * cfg_max_waves;
  const int nc = count_coop(wave_cap, max_c, num_light, h_light_patches);
  const int nc_sh = count_coop(wave_cap, max_c, num_light_shell, h_light_shell_patches);
  hdesc.coop_k = (nc > 0 || nc_sh > 0) ? eff_coop_k : 0;
  hdesc.coop_wave_cap = wave_cap;
  hdesc.num_coop = nc;
  hdesc.num_coop_shell = nc_sh;
}

// Attempts a cached multi-rank hybrid heavy/light MG launch without rebuilding
// pyramids or re-uploading static metadata.
bool try_hit_mr_mg_cache(int cache_level, int dev, std::uint64_t cur_cache_gen, int num_patches,
                         Real *const d_RHS_in[], Real *const d_Sol_in[],
                         const int TopDims_in[][MAX_DIMENSION], const Real tol_in[], int max_iter,
                         int num_pot_iters, const MGRhsScaleDesc *h_rhs_scales,
                         const std::uint8_t *h_patch_has_overlap, bool skip_final_shell_copy,
                         int (*between_iters_cb)(void *, int), void *between_iters_ctx,
                         MgMultiRankTrackBind *mr_track, int &out_unconv, bool &out_cb_failed) {
  out_unconv = 0;
  out_cb_failed = false;
  if (!enzo::graph::graphs_enabled()) {
    return false;
  }
  MultiRankMGLevelCache &mc = g_mr_mg_cache[cache_level];
  bool mhit = (mc.valid && mc.dev == dev && mc.cache_gen == cur_cache_gen &&
               mc.num_patches == num_patches && mc.max_iter == max_iter &&
               mc.has_rhs_scales == (h_rhs_scales != nullptr));
  if (mhit) {
    for (int p = 0; p < num_patches; ++p) {
      const std::size_t pu = static_cast<std::size_t>(p);
      const std::uint8_t ov_cur = (h_patch_has_overlap != nullptr) ? h_patch_has_overlap[p] : 1u;
      if (mc.d_rhs[pu] != d_RHS_in[p] || mc.d_sol[pu] != d_Sol_in[p] || mc.tols[pu] != tol_in[p] ||
          mc.dims[pu * 3u + 0u] != TopDims_in[p][0] || mc.dims[pu * 3u + 1u] != TopDims_in[p][1] ||
          mc.dims[pu * 3u + 2u] != TopDims_in[p][2] || mc.has_ov[pu] != ov_cur) {
        mhit = false;
        break;
      }
    }
  }
  if (!mhit) {
    return false;
  }
  enzo::device_pool::ScopedCacheSlotPin mc_pin(mc.in_use);
  enzo::device_pool::MappedDeviceErrorFlag::ScopedPin err_pin(g_mg_unconv_flag);
  enzo::graph::MgHybridHeavyLaunchDesc hdesc{};
  hdesc.d_ctrl = mc.d_ctrl;
  hdesc.d_descs = mc.d_descs;
  hdesc.d_active = mc.d_active;
  hdesc.d_heavy_patches = mc.d_heavy_patches;
  hdesc.d_rhs_scales = mc.d_rhs_scales;
  hdesc.d_heavy_rhs_tiles = mc.d_heavy_rhs_tiles;
  hdesc.num_heavy_rhs_tiles = mc.num_heavy_rhs_tiles;
  hdesc.max_heavy_fine_bottom = mc.max_heavy_fine_bottom;
  hdesc.d_relax_tiles = mc.d_relax_tiles;
  hdesc.n_relax_tiles = mc.n_relax_tiles;
  hdesc.d_cell_tiles = mc.d_cell_tiles;
  hdesc.n_cell_tiles = mc.n_cell_tiles;
  hdesc.d_restrict_tiles = mc.d_restrict_tiles;
  hdesc.n_restrict_tiles = mc.n_restrict_tiles;
  hdesc.num_light = mc.num_light;
  hdesc.num_light_shell = mc.num_light_shell;
  hdesc.num_coop = mc.num_coop;
  hdesc.num_coop_shell = mc.num_coop_shell;
  hdesc.coop_k = mc.coop_k;
  hdesc.coop_wave_cap = mc.coop_wave_cap;
  hdesc.num_heavy = mc.num_heavy;
  hdesc.num_patches = mc.num_patches;
  hdesc.norm_tpp = mc.norm_tpp;
  hdesc.max_iter = mc.max_iter;
  hdesc.outer_launches = num_pot_iters;
  hdesc.light_tpb = mc.light_tpb;
  hdesc.heavy_thresh = mc.heavy_thresh;
  hdesc.has_pot_shell = false;
  hdesc.track_shell_active = false;
  hdesc.skip_final_shell_copy = skip_final_shell_copy;
  hdesc.any_heavy_has_shell = mc.any_heavy_has_shell;
  hdesc.h_active_shell = mc.h_active_shell.empty() ? nullptr : mc.h_active_shell.data();
  hdesc.between_iters_cb = between_iters_cb;
  hdesc.between_iters_ctx = between_iters_ctx;
  hdesc.mr_track = mr_track;
  hdesc.skip_meta_upload = true;
  hdesc.d_rhs_scales_patch = mc.d_rhs_scales;
  hdesc.h_rhs_scales_patch = h_rhs_scales;
  hdesc.reset_heavy_active = (mc.num_heavy > 0);
  hdesc.allow_light_wf = mc.allow_light_wf;
  if (!enzo::graph::try_launch_mg_hybrid_heavy_direct(hdesc, out_unconv, &out_cb_failed)) {
    return false;
  }
  if (g_mg_unconv_flag.is_zero_copy()) {
    if (g_mg_unconv_flag.read_and_clear() != 0) {
      out_unconv = 1;
    }
    g_mg_uncached_unconv_pending = true;
  }
  return true;
}

// Persists a converged multi-rank hybrid heavy/light MG slab and metadata into
// `g_mr_mg_cache[cache_level]`, transferring ownership of `d_slab`/`d_cached_meta`.
void store_mr_mg_cache(int cache_level, int dev, std::uint64_t cur_cache_gen, int num_patches,
                       int max_iter, Real *const d_RHS_in[], Real *const d_Sol_in[],
                       const int TopDims_in[][MAX_DIMENSION], const Real tol_in[],
                       const MGRhsScaleDesc *h_rhs_scales, const std::uint8_t *h_patch_has_overlap,
                       void *&d_slab, std::size_t total_slab_bytes, void *&d_cached_meta,
                       std::size_t cached_meta_bytes, MGPersistentCtrl *d_ctrl,
                       MGDevicePatchDesc *d_descs, int *d_active, const int *d_heavy_patches,
                       MGRhsScaleDesc *d_rhs_scales, const MGWorkTile *d_heavy_rhs_tiles,
                       MGWorkTile *const d_relax_tiles[kMaxGpuMGDepth],
                       MGWorkTile *const d_cell_tiles[kMaxGpuMGDepth],
                       MGWorkTile *const d_restrict_tiles[kMaxGpuMGDepth],
                       const enzo::graph::MgHybridHeavyLaunchDesc &hdesc,
                       const std::vector<int> &h_active_shell_vec) {
  ensure_persistent_mg_cache_hooks_registered();
  MultiRankMGLevelCache &mc = g_mr_mg_cache[cache_level];
  if (mc.d_slab != nullptr) {
    enzo::device_pool::free_device_slab(mc.d_slab, mc.slab_bytes);
  }
  if (mc.d_meta != nullptr) {
    enzo::device_pool::free_device_slab(mc.d_meta, mc.meta_bytes);
  }
  mc.valid = true;
  mc.dev = dev;
  mc.cache_gen = cur_cache_gen;
  mc.num_patches = num_patches;
  mc.max_iter = max_iter;
  mc.has_rhs_scales = (h_rhs_scales != nullptr);
  mc.d_slab = d_slab;
  mc.slab_bytes = total_slab_bytes;
  mc.d_meta = d_cached_meta;
  mc.meta_bytes = cached_meta_bytes;
  mc.d_ctrl = d_ctrl;
  mc.d_descs = d_descs;
  mc.d_active = d_active;
  mc.d_heavy_patches = d_heavy_patches;
  mc.d_rhs_scales = d_rhs_scales;
  mc.d_heavy_rhs_tiles = d_heavy_rhs_tiles;
  mc.num_heavy_rhs_tiles = hdesc.num_heavy_rhs_tiles;
  mc.max_heavy_fine_bottom = hdesc.max_heavy_fine_bottom;
  for (int dep = 0; dep < kMaxGpuMGDepth; ++dep) {
    const bool act_d = (dep < hdesc.max_heavy_fine_bottom);
    mc.d_relax_tiles[dep] = act_d ? d_relax_tiles[dep] : nullptr;
    mc.n_relax_tiles[dep] = act_d ? hdesc.n_relax_tiles[dep] : 0;
    mc.d_cell_tiles[dep] = act_d ? d_cell_tiles[dep] : nullptr;
    mc.n_cell_tiles[dep] = act_d ? hdesc.n_cell_tiles[dep] : 0;
    mc.d_restrict_tiles[dep] = act_d ? d_restrict_tiles[dep] : nullptr;
    mc.n_restrict_tiles[dep] = act_d ? hdesc.n_restrict_tiles[dep] : 0;
  }
  mc.num_light = hdesc.num_light;
  mc.num_light_shell = hdesc.num_light_shell;
  mc.num_coop = hdesc.num_coop;
  mc.num_coop_shell = hdesc.num_coop_shell;
  mc.coop_k = hdesc.coop_k;
  mc.coop_wave_cap = hdesc.coop_wave_cap;
  mc.num_heavy = hdesc.num_heavy;
  mc.norm_tpp = hdesc.norm_tpp;
  mc.light_tpb = hdesc.light_tpb;
  mc.heavy_thresh = hdesc.heavy_thresh;
  mc.any_heavy_has_shell = hdesc.any_heavy_has_shell;
  mc.allow_light_wf = hdesc.allow_light_wf;
  mc.h_active_shell = h_active_shell_vec;
  mc.d_rhs.assign(d_RHS_in, d_RHS_in + num_patches);
  mc.d_sol.assign(d_Sol_in, d_Sol_in + num_patches);
  mc.tols.assign(tol_in, tol_in + num_patches);
  mc.dims.resize(static_cast<std::size_t>(num_patches) * 3u);
  mc.has_ov.resize(static_cast<std::size_t>(num_patches));
  for (int p = 0; p < num_patches; ++p) {
    const std::size_t pu = static_cast<std::size_t>(p);
    mc.dims[pu * 3u + 0u] = TopDims_in[p][0];
    mc.dims[pu * 3u + 1u] = TopDims_in[p][1];
    mc.dims[pu * 3u + 2u] = TopDims_in[p][2];
    mc.has_ov[pu] = (h_patch_has_overlap != nullptr) ? h_patch_has_overlap[p] : 1u;
  }
  d_slab = nullptr;
  d_cached_meta = nullptr;
}

// Packs MgHybridHeavyLaunchDesc (using `plan.eff_heavy_threshold` so promoted
// heavy patches re-activate on Schwarz boundary updates) and dispatches the
// native direct-CUDA hybrid heavy/light multigrid solver.
bool try_dispatch_native_hybrid_heavy_mg(
    const PersistentMgPlanScratch &plan, int nt, const std::vector<MGDevicePatchDesc> &h_descs,
    void *d_meta_dst, const void *h_meta_src, std::size_t meta_bytes, MGPersistentCtrl *d_ctrl,
    MGDevicePatchDesc *d_descs, int *d_active, const int *d_heavy_patches,
    const MGRhsScaleDesc *d_rhs_scales, const MGWorkTile *d_heavy_rhs_tiles,
    const PotDestDesc *d_pot_dests, const PotOverlapDesc *d_pot_overlaps,
    const enzo::grav::PotShellTile *d_shell_tiles, const int *d_dest_to_patch, int num_shell_tiles,
    const MGWorkTile *const d_relax_tiles[kMaxGpuMGDepth],
    const MGWorkTile *const d_cell_tiles[kMaxGpuMGDepth],
    const MGWorkTile *const d_restrict_tiles[kMaxGpuMGDepth], int num_patches, int max_iter,
    int outer_launches, int light_tpb, bool has_pot_shell, bool track_shell_active,
    bool skip_final_shell_copy, bool any_heavy_has_shell, int (*between_iters_cb)(void *, int),
    void *between_iters_ctx, MgMultiRankTrackBind *mr_track, int &h_unconverged, bool &cb_failed,
    enzo::graph::MgHybridHeavyLaunchDesc *out_hdesc = nullptr,
    std::vector<int> *out_active_shell = nullptr) {
  int n_rel_arr[kMaxGpuMGDepth] = {};
  int n_cel_arr[kMaxGpuMGDepth] = {};
  int n_res_arr[kMaxGpuMGDepth] = {};
  for (int dep = 0; dep < plan.max_heavy_fine_bottom; ++dep) {
    n_rel_arr[dep] = static_cast<int>(plan.h_relax_tiles[dep].size());
    n_cel_arr[dep] = static_cast<int>(plan.h_cell_tiles[dep].size());
    n_res_arr[dep] = static_cast<int>(plan.h_restrict_tiles[dep].size());
  }
  thread_local std::vector<int> h_active_shell_vec;
  if (between_iters_cb != nullptr && plan.num_heavy > 0 && any_heavy_has_shell) {
    h_active_shell_vec.resize(static_cast<std::size_t>(num_patches));
    for (int p = 0; p < num_patches; ++p) {
      h_active_shell_vec[static_cast<std::size_t>(p)] =
          (h_descs[static_cast<std::size_t>(p)].has_shell_overlap != 0) ? 1 : 0;
    }
  } else {
    h_active_shell_vec.clear();
  }
  enzo::graph::MgHybridHeavyLaunchDesc hdesc{};
  hdesc.d_meta_dst = d_meta_dst;
  hdesc.h_meta_src = h_meta_src;
  hdesc.meta_bytes = meta_bytes;
  hdesc.d_ctrl = d_ctrl;
  hdesc.d_descs = d_descs;
  hdesc.d_active = d_active;
  hdesc.d_heavy_patches = d_heavy_patches;
  hdesc.d_rhs_scales = d_rhs_scales;
  hdesc.d_heavy_rhs_tiles = d_heavy_rhs_tiles;
  hdesc.num_heavy_rhs_tiles = static_cast<int>(plan.h_heavy_rhs_tiles.size());
  hdesc.d_pot_dests = d_pot_dests;
  hdesc.d_pot_overlaps = d_pot_overlaps;
  hdesc.d_shell_tiles = d_shell_tiles;
  hdesc.d_dest_to_patch = d_dest_to_patch;
  hdesc.num_shell_tiles = num_shell_tiles;
  hdesc.max_heavy_fine_bottom = plan.max_heavy_fine_bottom;
  hdesc.d_relax_tiles = d_relax_tiles;
  hdesc.n_relax_tiles = n_rel_arr;
  hdesc.d_cell_tiles = d_cell_tiles;
  hdesc.n_cell_tiles = n_cel_arr;
  hdesc.d_restrict_tiles = d_restrict_tiles;
  hdesc.n_restrict_tiles = n_res_arr;
  hdesc.num_light = plan.num_light;
  hdesc.num_light_shell = plan.num_light_shell;
  compute_l15_coop_config(nt, plan.num_light, plan.num_light_shell, plan.h_light_patches,
                          plan.h_light_shell_patches, h_descs, hdesc);
  hdesc.num_heavy = plan.num_heavy;
  hdesc.num_patches = num_patches;
  hdesc.norm_tpp = plan.norm_tpp;
  hdesc.max_iter = max_iter;
  hdesc.outer_launches = outer_launches;
  hdesc.light_tpb = light_tpb;
  hdesc.heavy_thresh = plan.eff_heavy_threshold;
  hdesc.has_pot_shell = has_pot_shell;
  hdesc.track_shell_active = track_shell_active;
  hdesc.skip_final_shell_copy = skip_final_shell_copy;
  hdesc.any_heavy_has_shell = any_heavy_has_shell;
  hdesc.h_active_shell = (between_iters_cb != nullptr && plan.num_heavy > 0 && any_heavy_has_shell)
                             ? h_active_shell_vec.data()
                             : nullptr;
  hdesc.between_iters_cb = between_iters_cb;
  hdesc.between_iters_ctx = between_iters_ctx;
  hdesc.mr_track = mr_track;
  bool any_light_wf = false;
  const int wf_start = (hdesc.coop_k > 1) ? hdesc.num_coop : 0;
  for (int li = wf_start; li < plan.num_light; ++li) {
    if (h_descs[static_cast<std::size_t>(plan.h_light_patches[static_cast<std::size_t>(li)])]
            .size[0] >= enzo::grav::kMgWavefrontMinCells) {
      any_light_wf = true;
      break;
    }
  }
  if (!any_light_wf) {
    const int wf_sh_start = (hdesc.coop_k > 1) ? hdesc.num_coop_shell : 0;
    for (int li = wf_sh_start; li < plan.num_light_shell; ++li) {
      if (h_descs[static_cast<std::size_t>(
                      plan.h_light_shell_patches[static_cast<std::size_t>(li)])]
              .size[0] >= enzo::grav::kMgWavefrontMinCells) {
        any_light_wf = true;
        break;
      }
    }
  }
  hdesc.allow_light_wf = any_light_wf;
  cb_failed = false;
  const bool ok = enzo::graph::try_launch_mg_hybrid_heavy_direct(hdesc, h_unconverged, &cb_failed);
  if (ok && out_hdesc != nullptr) {
    *out_hdesc = hdesc;
    if (out_active_shell != nullptr) {
      *out_active_shell = h_active_shell_vec;
    }
  }
  return ok;
}
#endif

}  // namespace

#endif  // defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__clang__) && ...

// Purpose:
//   Persistent GPU multigrid driver solving a batch of 3D Poisson patches in
//   device memory, optionally fusing RHS scaling (rhs = gmf * c) and multi-iteration
//   Schwarz potential boundary shell exchanges (either in-kernel via pot_dests or
//   via host callback between_iters_cb with h_patch_has_overlap masks) into one
//   cooperative kernel or concurrent light/heavy OpenMP target streams.
//
// Governing equations & solver schedule:
//   Solves denom * Laplacian_7pt(sol) = rhs with denom = (d1-1)*(d2-1)*(d3-1) via
//   V-cycles (PRE_SMOOTH=2 down, 3*PRE_SMOOTH=6 bottom, POST_SMOOTH=3 up,
//   NUM_CYCLES=1) using 0.52-scaled quadratic restriction and trilinear prolongation,
//   followed by up to 200 top-level RB-GS polish sweeps. Convergence requires
//   p_norm <= tol * p_mean when p_mean > real_epsilon, else p_norm <= tol.
//
// Algorithm steps:
//   Step 1: Build coarsening pyramids and FastDiv32 descriptors per patch.
//   Step 2: Match shell-overlap destinations (or h_patch_has_overlap) and build
//           compact shell copy tiles.
//   Step 3: Partition LPT-sorted light/heavy queues and optional Schwarz/grid-stride
//           persistent team bins.
//   Step 4: Build 256-thread heavy tiles, allocate coalesced slab, upload metadata.
//   Step 5: Define target launch lambdas for shell, light (including atomic
//           work-stealing grid-stride mode), heavy, and norm phases.
//   Step 6: Run persistent Schwarz loop or concurrent light/heavy outer loop
//           (invoking between_iters_cb between iterations when provided).
//   Step 7: Download convergence flags and norms, free slab, and check convergence.
//
// Residency & concurrency invariants:
//   Rank-local device pointers d_RHS_in/d_Sol_in (or unified memory); excluded under
//   GRAVITY_4S/6S. Team-private light patches stay L1-resident (CoherentL2=false),
//   while cross-team boundary shell updates after mg_grid_barrier use CoherentL2=true
//   (ld.cg/st.wt). IntelLLVM runs target launches synchronously to avoid LLVM IR
//   dominance bugs on nowait depend(...) inside capturing lambdas.
int MultigridSolverPersistentDevice(
    [[maybe_unused]] int num_patches, [[maybe_unused]] Real *const d_RHS_in[],
    [[maybe_unused]] Real *const d_Sol_in[], [[maybe_unused]] const int TopDims_in[][MAX_DIMENSION],
    [[maybe_unused]] const Real tol_in[], [[maybe_unused]] int max_iter,
    [[maybe_unused]] int num_pot_iters, [[maybe_unused]] const MGRhsScaleDesc *h_rhs_scales,
    [[maybe_unused]] const PotDestDesc *h_pot_dests, [[maybe_unused]] int num_pot_dests,
    [[maybe_unused]] const PotOverlapDesc *h_pot_overlaps, [[maybe_unused]] int num_pot_overlaps,
    [[maybe_unused]] int max_pot_shell, [[maybe_unused]] Real *out_norms,
    [[maybe_unused]] Real *out_means, [[maybe_unused]] int (*between_iters_cb)(void *, int),
    [[maybe_unused]] void *between_iters_ctx,
    [[maybe_unused]] const std::uint8_t *h_patch_has_overlap,
    [[maybe_unused]] bool skip_final_shell_copy, [[maybe_unused]] int cache_level,
    [[maybe_unused]] MgMultiRankTrackBind *mr_track) {
  if (num_patches <= 0 || num_pot_iters <= 0) {
    return SUCCESS;
  }
#if !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  if (between_iters_cb == nullptr && enzo::graph::graphs_enabled()) {
    enzo::graph::MgGraphBatchRequest greq{};
    greq.num_patches = num_patches;
    greq.d_rhs_in = d_RHS_in;
    greq.d_sol_in = d_Sol_in;
    greq.top_dims = TopDims_in;
    greq.tol_in = tol_in;
    greq.max_iter = max_iter;
    greq.num_pot_iters = num_pot_iters;
    greq.h_rhs_scales = h_rhs_scales;
    greq.h_pot_dests = h_pot_dests;
    greq.num_pot_dests = num_pot_dests;
    greq.h_pot_overlaps = h_pot_overlaps;
    greq.num_pot_overlaps = num_pot_overlaps;
    greq.max_pot_shell = max_pot_shell;
    greq.h_patch_has_overlap = h_patch_has_overlap;
    greq.skip_final_shell_copy = skip_final_shell_copy;
    greq.level = cache_level;
    greq.level_epoch = (cache_level >= 0 && cache_level < MAX_DEPTH_OF_HIERARCHY)
                           ? GetLevelSiblingEpoch(cache_level)
                           : 0u;
    greq.rebind_gen = (cache_level >= 0 && cache_level < MAX_DEPTH_OF_HIERARCHY)
                          ? GetCachedLevelPotentialRebindGeneration(cache_level, /*use_gpu=*/true)
                          : 0u;
    int g_unconverged = 0;
    if (enzo::graph::try_execute_mg_graph(greq, g_unconverged, out_norms, out_means)) {
      if (g_unconverged != 0) {
        ENZO_VFAIL(
            "MultigridSolverPersistentDevice (GPU Graph): failed to converge after {} V-cycles + "
            "200 repeats\n",
            max_iter);
      }
      return SUCCESS;
    }
  }
#endif
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__clang__) && !defined(GRAVITY_4S) && \
    !defined(GRAVITY_6S)
  const int nt = QueryPersistentMultigridTeams();
  if (nt <= 0) {
    return FAIL;
  }
  enzo::device_pool::ScopedCacheSlotPin mg_persistent_pin(g_mg_persistent_in_use);
  const int dev = enzo::target::target_device();
  constexpr int kTPB = 256;
  constexpr int kLightTPB = kPersistentMGLightTPB;

  const std::uint64_t cur_cache_gen = enzo::device_pool::level_epoch_cache_generation(cache_level);
  const std::uint64_t cur_lvl_epoch = (cache_level >= 0 && cache_level < MAX_DEPTH_OF_HIERARCHY)
                                          ? GetLevelSiblingEpoch(cache_level)
                                          : 0u;
  const std::uint64_t cur_rebind_gen =
      (cache_level >= 0 && cache_level < MAX_DEPTH_OF_HIERARCHY)
          ? GetCachedLevelPotentialRebindGeneration(cache_level, /*use_gpu=*/true)
          : 0u;
  const bool cache_eligible =
      (cache_level >= 0 && cache_level < MAX_DEPTH_OF_HIERARCHY && between_iters_cb == nullptr &&
       out_norms == nullptr && out_means == nullptr && h_patch_has_overlap == nullptr &&
       ((num_pot_iters > 1 && num_pot_dests > 0 && h_pot_dests != nullptr && num_pot_overlaps > 0 &&
         h_pot_overlaps != nullptr) ||
        (num_pot_overlaps == 0 && num_patches > 0)));

  if (cache_eligible &&
      try_hit_persistent_mg_cache(
          cache_level, dev, cur_cache_gen, cur_lvl_epoch, cur_rebind_gen, num_patches, d_RHS_in,
          d_Sol_in, TopDims_in, tol_in, max_iter, num_pot_iters, h_rhs_scales, h_pot_dests,
          num_pot_dests, h_pot_overlaps, num_pot_overlaps, max_pot_shell, skip_final_shell_copy)) {
    return SUCCESS;
  }

  const bool mr_cache_eligible =
      (cache_level >= 0 && cache_level < MAX_DEPTH_OF_HIERARCHY && between_iters_cb != nullptr &&
       out_norms == nullptr && out_means == nullptr && num_patches > 0);
#if defined(ENZO_GPU_GRAPHS)
  if (mr_cache_eligible) {
    int mc_unconv = 0;
    bool mc_cb_failed = false;
    if (try_hit_mr_mg_cache(cache_level, dev, cur_cache_gen, num_patches, d_RHS_in, d_Sol_in,
                            TopDims_in, tol_in, max_iter, num_pot_iters, h_rhs_scales,
                            h_patch_has_overlap, skip_final_shell_copy, between_iters_cb,
                            between_iters_ctx, mr_track, mc_unconv, mc_cb_failed)) {
      if (mc_unconv != 0) {
        ENZO_VFAIL(
            "MultigridSolverPersistentDevice: failed to converge after {} V-cycles + 200 repeats\n",
            max_iter);
      }
      return SUCCESS;
    }
    if (mc_cb_failed) {
      return FAIL;
    }
  }
#endif

  thread_local std::vector<MGDevicePatchDesc> h_descs;
  h_descs.assign(static_cast<std::size_t>(num_patches), MGDevicePatchDesc{});
  MGPersistentCtrl h_ctrl{};
  h_ctrl.barrier = enzo::device::CooperativeBarrierState{};
  h_ctrl.any_active = 1;
  h_ctrl.unconverged = 0;
  h_ctrl.num_patches = static_cast<int>(num_patches);
  h_ctrl.max_iter = static_cast<int>(max_iter);
  h_ctrl.num_pot_iters = static_cast<int>(num_pot_iters);
  h_ctrl.max_rhs_sz = 0;
  h_ctrl.num_pot_dests = static_cast<int>(num_pot_dests);
  h_ctrl.max_pot_shell = static_cast<int>(max_pot_shell);

  // Step 1: Build coarsening pyramids and precompute FastDiv32 multipliers so
  // device kernels unflatten 3D indices without hardware integer division.
  std::size_t total_ws_elems = 0;
  int max_fine_bottom = 0;
  for (int p = 0; p < num_patches; ++p) {
    MGDevicePatchDesc &pd = h_descs[static_cast<std::size_t>(p)];
    init_mg_device_patch_pyramid(pd, d_RHS_in[p], d_Sol_in[p], TopDims_in[p], tol_in[p],
                                 total_ws_elems, max_fine_bottom);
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
      // Magic-number divisors for level-d stride, plane, interior, and half-plane.
      pd.fd_d1[d] = make_mg_fdiv(dd1);
      pd.fd_pl[d] = make_mg_fdiv(dd1 * dd2);
      pd.fd_nx[d] = make_mg_fdiv(nx);
      pd.fd_nxy[d] = make_mg_fdiv(nx * ny);
      pd.fd_hx[d] = make_mg_fdiv(hx);
      pd.fd_hxy[d] = make_mg_fdiv(hx * ny);
      if (pd.size[d] > h_ctrl.max_cells[d])
        h_ctrl.max_cells[d] = static_cast<int>(pd.size[d]);
    }
    if (h_rhs_scales != nullptr && h_rhs_scales[p].sz > h_ctrl.max_rhs_sz) {
      h_ctrl.max_rhs_sz = static_cast<int>(h_rhs_scales[p].sz);
    }
  }

  /* Mark patches whose potential boundary is actually modified by sibling CopyPotentialField,
     and build compact tiled dispatch descriptors for launch_copy_pot_shell. */
  thread_local std::vector<enzo::grav::PotShellTile> h_shell_tiles;
  thread_local std::vector<int> h_dest_to_patch;
  const bool all_pot_dests_matched = build_persistent_mg_shell_tiles(
      num_patches, h_descs, h_pot_dests, num_pot_dests, h_pot_overlaps, num_pot_overlaps,
      max_pot_shell, h_patch_has_overlap, h_shell_tiles, &h_dest_to_patch);

  thread_local PersistentMgPlanScratch plan;
  build_persistent_mg_heavy_light_plan(num_patches, nt, num_pot_iters, h_descs, h_rhs_scales,
                                       h_pot_dests, num_pot_dests, h_pot_overlaps, num_pot_overlaps,
                                       h_shell_tiles, all_pot_dests_matched, between_iters_cb,
                                       h_ctrl, plan);
  constexpr int kWorkTile = 256;
  const int eff_heavy_threshold = plan.eff_heavy_threshold;
  const int max_heavy_fine_bottom = plan.max_heavy_fine_bottom;
  const int num_light = plan.num_light;
  const int num_light_shell = plan.num_light_shell;
  const int num_heavy = plan.num_heavy;
  const bool has_pot_shell_pre = plan.has_pot_shell_pre;
  const bool no_overlap_persist = plan.no_overlap_persist;
  const bool use_persistent_schwarz = plan.use_persistent_schwarz;
  const bool use_grid_stride_light = plan.use_grid_stride_light;
  const bool use_persist_bins = plan.use_persist_bins;
  const int n_persist = plan.n_persist;
  const int norm_tpp = plan.norm_tpp;
  auto &h_light_patches = plan.h_light_patches;
  auto &h_light_shell_patches = plan.h_light_shell_patches;
  auto &h_heavy_patches = plan.h_heavy_patches;
  auto &h_persist_patches = plan.h_persist_patches;
  auto &h_heavy_rhs_tiles = plan.h_heavy_rhs_tiles;
  auto &h_relax_tiles = plan.h_relax_tiles;
  auto &h_cell_tiles = plan.h_cell_tiles;
  auto &h_restrict_tiles = plan.h_restrict_tiles;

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
      (light_scr_teams > 0)
          ? enzo::target::align_up_bytes(static_cast<std::size_t>(2 * light_scr_teams * kLightTPB) *
                                         sizeof(Real))
          : 0;
  const std::size_t heavy_scr_bytes =
      (num_heavy > 0)
          ? enzo::target::align_up_bytes(static_cast<std::size_t>(2 * num_heavy * norm_tpp * kTPB) *
                                         sizeof(Real))
          : 0;
  const std::size_t team_scr_bytes = light_scr_bytes + heavy_scr_bytes;
  const std::size_t nm_part_bytes = enzo::target::align_up_bytes(
      std::max<std::size_t>(512u, static_cast<std::size_t>(2 * num_heavy * norm_tpp)) *
      sizeof(Real));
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
  const bool need_dest_to_patch =
      (num_heavy > 0 && has_pot_shell_pre && between_iters_cb == nullptr &&
       h_patch_has_overlap == nullptr && all_pot_dests_matched && !h_dest_to_patch.empty());
  const auto sl_d2p = meta_pack.reserve<int>(need_dest_to_patch ? h_dest_to_patch.size()
                                                                : static_cast<std::size_t>(0));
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
  // Single coalesced device slab layout: pyramid | light_scr | heavy_scr | nm_part | nm.
  const std::size_t total_slab_bytes = pyramid_bytes + team_scr_bytes + nm_part_bytes + nm_bytes;
  const std::size_t mg_cache_budget =
      enzo::device_pool::vram_cache_budget_bytes(0.08, std::size_t(2048) * 1024u * 1024u);
  const bool store_in_level_cache =
      (cache_eligible && use_persistent_schwarz && mg_cache_budget > 0u &&
       total_slab_bytes + meta_pack.total_bytes() <= mg_cache_budget);
  bool store_in_mr_cache = false;
#if defined(ENZO_GPU_GRAPHS)
  store_in_mr_cache =
      (mr_cache_eligible && !use_persistent_schwarz && enzo::graph::graphs_enabled() &&
       (num_light > 0 || num_heavy > 0) && mg_cache_budget > 0u &&
       total_slab_bytes + meta_pack.total_bytes() <= mg_cache_budget);
#endif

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

  void *d_cached_meta = nullptr;
  const std::size_t cached_meta_bytes = meta_pack.total_bytes();
  if (store_in_level_cache || store_in_mr_cache) {
    d_cached_meta = enzo::device_pool::alloc_device_slab(cached_meta_bytes);
  }
  auto meta_dev_ptr = [&](auto sl) noexcept {
    using ElemPtr = decltype(meta_pack.device_ptr(sl));
    if (sl.empty()) {
      return static_cast<ElemPtr>(nullptr);
    }
    if (d_cached_meta != nullptr) {
      return reinterpret_cast<ElemPtr>(static_cast<char *>(d_cached_meta) + sl.offset);
    }
    return meta_pack.device_ptr(sl);
  };

  std::size_t off = 0;
  for (int p = 0; p < num_patches; ++p) {
    bind_mg_device_pyramid_ptrs(h_descs[static_cast<std::size_t>(p)], d_pyr, off);
  }

  /* Stage contiguous pinned host metadata buffer (with embedded device pointers) and upload in 1 H2D. */
  auto *d_ctrl = meta_dev_ptr(sl_ctrl);
  auto *d_descs = meta_dev_ptr(sl_descs);
  int *d_light_patches = meta_dev_ptr(sl_light);
  int *d_light_shell_patches = meta_dev_ptr(sl_light_shell);
  int *d_heavy_patches = meta_dev_ptr(sl_heavy);
  int *d_persist_patches = meta_dev_ptr(sl_persist);
  int *d_active = meta_dev_ptr(sl_active);
  MGRhsScaleDesc *d_rhs_scales = meta_dev_ptr(sl_rhs_sc);
  PotDestDesc *d_pot_dests = meta_dev_ptr(sl_pdest);
  PotOverlapDesc *d_pot_overlaps = meta_dev_ptr(sl_pov);
  PotShellTile *d_shell_tiles = meta_dev_ptr(sl_psht);
  int *d_dest_to_patch = meta_dev_ptr(sl_d2p);
  MGWorkTile *d_heavy_rhs_tiles = meta_dev_ptr(sl_hrhs_tiles);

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
  if (need_dest_to_patch) {
    meta_pack.copy_in(sl_d2p, h_dest_to_patch);
  }
  meta_pack.copy_in(sl_hrhs_tiles, h_heavy_rhs_tiles);

  // Populate per-depth heavy tile pointers and patch device pointers into h_ctrl.
  MGWorkTile *d_relax_tiles[kMaxGpuMGDepth] = {};
  MGWorkTile *d_cell_tiles[kMaxGpuMGDepth] = {};
  MGWorkTile *d_restrict_tiles[kMaxGpuMGDepth] = {};
  for (int dep = 0; dep < max_heavy_fine_bottom; ++dep) {
    meta_pack.copy_in(sl_relax_tiles[dep], h_relax_tiles[dep]);
    d_relax_tiles[dep] = meta_dev_ptr(sl_relax_tiles[dep]);
    meta_pack.copy_in(sl_cell_tiles[dep], h_cell_tiles[dep]);
    d_cell_tiles[dep] = meta_dev_ptr(sl_cell_tiles[dep]);
    meta_pack.copy_in(sl_restrict_tiles[dep], h_restrict_tiles[dep]);
    d_restrict_tiles[dep] = meta_dev_ptr(sl_restrict_tiles[dep]);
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
  enzo::device_pool::MappedDeviceErrorFlag::ScopedPin mg_err_pin;
  if (d_cached_meta != nullptr || use_persistent_schwarz) {
    ensure_persistent_mg_cache_hooks_registered();
    g_mg_unconv_flag.ensure(dev);
    mg_err_pin.pin(g_mg_unconv_flag);
    if (g_mg_unconv_flag.is_zero_copy()) {
      if (g_mg_unconv_flag.read_and_clear() != 0) {
        ENZO_VFAIL(
            "MultigridSolverPersistentDevice: failed to converge after {} V-cycles + 200 repeats\n",
            max_iter);
      }
    } else {
      flush_all_persistent_mg_errors();
      g_mg_unconv_flag.clear();
    }
    h_ctrl.d_unconv_ext = reinterpret_cast<int *>(g_mg_unconv_flag.device_ptr());
  } else {
    h_ctrl.d_unconv_ext = nullptr;
  }
  meta_pack.copy_in_scalar(sl_ctrl, h_ctrl);
  meta_pack.copy_in(sl_descs, h_descs.data(), sl_descs.count);

  const bool track_shell_active =
      (need_dest_to_patch && d_dest_to_patch != nullptr && num_pot_iters > 1);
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

  int h_unconverged = 0;
  bool ran_native_hybrid_heavy = false;
#if defined(ENZO_GPU_GRAPHS)
  const bool try_native_direct_mg =
      (!use_persistent_schwarz && enzo::graph::graphs_enabled() &&
       ((num_heavy > 0 && between_iters_cb == nullptr &&
         (outer_launches == 1 || track_shell_active)) ||
        (between_iters_cb != nullptr && (num_light > 0 || num_heavy > 0))));
  if (try_native_direct_mg) {
    bool cb_failed = false;
    enzo::graph::MgHybridHeavyLaunchDesc launched_hdesc{};
    std::vector<int> launched_active_shell;
    if (try_dispatch_native_hybrid_heavy_mg(
            plan, nt, h_descs, (d_cached_meta != nullptr) ? d_cached_meta : meta_pack.device_base(),
            meta_pack.host_base(), meta_pack.total_bytes(), d_ctrl, d_descs, d_active,
            d_heavy_patches, d_rhs_scales, d_heavy_rhs_tiles, d_pot_dests, d_pot_overlaps,
            d_shell_tiles, d_dest_to_patch, static_cast<int>(h_shell_tiles.size()), d_relax_tiles,
            d_cell_tiles, d_restrict_tiles, num_patches, static_cast<int>(max_iter), outer_launches,
            kLightTPB, has_pot_shell, track_shell_active, skip_final_shell_copy,
            any_heavy_has_shell, between_iters_cb, between_iters_ctx, mr_track, h_unconverged,
            cb_failed, &launched_hdesc, &launched_active_shell)) {
      ran_native_hybrid_heavy = true;
      if (store_in_mr_cache && d_cached_meta != nullptr && h_unconverged == 0) {
        void *slab_owner = d_slab;
        store_mr_mg_cache(cache_level, dev, cur_cache_gen, num_patches, static_cast<int>(max_iter),
                          d_RHS_in, d_Sol_in, TopDims_in, tol_in, h_rhs_scales, h_patch_has_overlap,
                          slab_owner, total_slab_bytes, d_cached_meta, cached_meta_bytes, d_ctrl,
                          d_descs, d_active, d_heavy_patches, d_rhs_scales, d_heavy_rhs_tiles,
                          d_relax_tiles, d_cell_tiles, d_restrict_tiles, launched_hdesc,
                          launched_active_shell);
        d_slab = static_cast<std::uint8_t *>(slab_owner);
      }
    } else if (cb_failed) {
      if (d_cached_meta != nullptr) {
        enzo::device_pool::free_device_slab(d_cached_meta, cached_meta_bytes);
      }
      enzo::device_pool::free_device_slab(d_slab, total_slab_bytes);
      return FAIL;
    }
  }
#endif

  if (!ran_native_hybrid_heavy) {
    if (d_cached_meta != nullptr) {
      meta_pack.upload_to(d_cached_meta, 0, enzo::target::FieldGroupIndex::kCount);
    } else {
      meta_pack.upload(0, enzo::target::FieldGroupIndex::kCount);
    }
  }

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

  // Step 5: Define target kernel lambdas for shell exchange, light teams, heavy
  // tiled phases, and GPU-side norm reduction. When `track_shell_active` is true
  // (hybrid L1 heavy+light Schwarz), tracks per-patch boundary changes and returns
  // `(any_changed, any_heavy_changed)` via OpenMP target reduction for early exit.
  auto launch_copy_pot_shell = [&](int pot_it, bool sync_mode, int &out_any_ch,
                                   int &out_any_heavy_ch) {
    out_any_ch = 1;
    out_any_heavy_ch = 1;
    if (d_pot_dests == nullptr || d_pot_overlaps == nullptr || d_shell_tiles == nullptr ||
        h_shell_tiles.empty()) {
      return;
    }
    const int do_avg_i = (pot_it > 0) ? 1 : 0;
    const std::size_t total_shell = h_shell_tiles.size() * static_cast<std::size_t>(kShellTile);
    const int reset_heavy = (sync_mode && num_heavy > 0 && !track_shell_active) ? num_heavy : 0;
    if (sync_mode) {
      if (track_shell_active) {
        int any_ch = 0;
        int any_h_ch = 0;
#pragma omp target teams distribute parallel for thread_limit(256) device(dev)                   \
    is_device_ptr(d_pot_dests, d_pot_overlaps, d_shell_tiles, d_dest_to_patch, d_ctrl, d_active) \
    firstprivate(do_avg_i, total_shell, eff_heavy_threshold) reduction(| : any_ch, any_h_ch)
        for (std::size_t w = 0; w < total_shell; ++w) {
          const std::size_t bid = w >> 8;
          const int tid = static_cast<int>(w & 255u);
          const PotShellTile tile = d_shell_tiles[bid];
          const PotDestDesc &dd = d_pot_dests[tile.dest_idx];
          const int sh = tile.start_sh + tid;
          if (sh < dd.n_shell) {
            if (apply_pot_boundary_shell_cell<false>(dd, d_pot_overlaps, sh, true, do_avg_i != 0)) {
              any_ch = 1;
              const int p = d_dest_to_patch[tile.dest_idx];
              if (p >= 0) {
                d_ctrl->descs[p].active = 1;
                if (d_ctrl->descs[p].size[0] > eff_heavy_threshold &&
                    d_ctrl->descs[p].fine_bottom > 0) {
                  d_active[p] = 1;
                  any_h_ch = 1;
                }
              }
            }
          }
        }
        out_any_ch = any_ch;
        out_any_heavy_ch = any_h_ch;
      } else {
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
            for (std::size_t hp = w; hp < static_cast<std::size_t>(reset_heavy);
                 hp += total_shell) {
              const int p = d_ctrl->heavy_patches[hp];
              d_active[p] = (d_ctrl->descs[p].has_shell_overlap != 0) ? 1 : 0;
            }
          }
        }
      }
      // Light-only mode keeps shell exchanges pipelined on light_dep_tok.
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

  // Launch light patches via dynamic atomic work-stealing grid-stride teams when
  // num_light > nt with external exchange, or 1 team per active patch otherwise.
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
          // Dynamic atomic work-stealing across LPT-ordered patches eliminates SM tail imbalance.
          const int *plist = (pit_base == 0) ? d_ctrl->light_patches : d_ctrl->light_shell_patches;
#pragma clang loop unroll(disable)
          for (;;) {
            if (tid == 0) {
              d_ctrl->team_cur_k[team_id] =
                  enzo::device::atomic_fetch_add_i32(&d_ctrl->work_idx[pit_base], 1);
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
          // Fallback to static LPT-packed team bins when pit_base exceeds work_idx[32] capacity.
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
    // Standard 1-team-per-patch launch; raw_id guard prevents double execution.
    const int active_light = (outer_it == 0) ? num_light : num_light_shell;
    if (active_light <= 0) {
      return;
    }
    const int pit_base = outer_it;
    const int track_act_i = track_shell_active ? 1 : 0;
    const int total_threads = active_light * kLightTPB;
    ENZO_MG_TARGET_DEP(
        light_dep_tok,
        teams distribute parallel for num_teams(active_light) num_threads(kLightTPB)
            thread_limit(kLightTPB) dist_schedule(static, kLightTPB) schedule(static, 1)
                device(dev) is_device_ptr(d_ctrl)
                    firstprivate(total_threads, pit_base, active_light, track_act_i))
    for (int raw_id = 0; raw_id < total_threads; ++raw_id) {
      const int actual_nth = omp_get_num_threads();
      const int team_id = omp_get_team_num();
      const int tid = omp_get_thread_num();
      if (raw_id != team_id * kLightTPB + tid || team_id >= active_light) {
        continue;
      }
      const int p =
          (pit_base == 0) ? d_ctrl->light_patches[team_id] : d_ctrl->light_shell_patches[team_id];
      if (track_act_i != 0 && pit_base >= 1 && d_ctrl->descs[p].active == 0) {
        continue;
      }
      mg_light_patch_team_body(d_ctrl, p, team_id, tid, actual_nth, pit_base, kLightTPB);
      if (track_act_i != 0) {
        mg_team_sync();
        if (tid == 0) {
          d_ctrl->descs[p].active = 0;
        }
      }
    }
  };

  // Fused RHS scaling (sl.rhs = sl.gmf * sl.c) over 256-cell tiles on heavy_dep_tok.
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

  // Two-color RB-GS half-plane tiles; skips converged patches via d_active.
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

  // Computes 7-point Poisson defect across full 256-cell tiles (zeroing boundaries).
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

  // Restricts fine defects to coarse RHS and zeroes coarse solution guesses.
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

  // Trilinearly prolongs coarse corrections and accumulates onto fine tiles.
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

  // One 512-thread team per active heavy patch runs depths fine_bottom..bottom in L1.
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

  // Q15-sliced norm_tpp teams write partial (sq, mean) sums into d_ctrl->nm_part.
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
      // Reduce this team's Q15 slice in heavy_team_scr and store partial sums.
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
      // Sum norm_tpp slices per active heavy patch and flag any_active if unconverged.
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

    // Wait for heavy_dep_tok and fetch only the 4-byte any_active flag to gate iterations.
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
  std::vector<Real> h_nm;

  // Step 6: Run either one persistent cooperative-barrier Schwarz launch or the
  // concurrent multi-launch light + heavy outer Schwarz loop (skipped if already
  // executed natively on CudaGraphBackend::stream_ above).
  const bool defer_persist_miss_unconv =
      (use_persistent_schwarz && g_mg_unconv_flag.is_zero_copy() && out_norms == nullptr &&
       out_means == nullptr);
  bool any_wf_patch = false;
  if (!ran_native_hybrid_heavy) {
    if (!use_persistent_schwarz) {
      // Drain async direct CUDA stream (including meta_pack.upload and prior PDF kernels)
      // before launching raw `#pragma omp target ... nowait` heavy/light kernels on stream 0.
      enzo::device_pool::sync_async_stream_if_dirty();
    }
    if (num_heavy > 0) {
      launch_heavy_rhs_scale();
    }

    for (int p = 0; p < num_patches; ++p) {
      if (h_descs[static_cast<std::size_t>(p)].size[0] >= enzo::grav::kMgWavefrontMinCells) {
        any_wf_patch = true;
        break;
      }
    }

    if (use_persistent_schwarz) {
      const int persist_outer = no_overlap_persist ? 1 : outer_launches;
      const int skip_last_shell = (no_overlap_persist || skip_final_shell_copy) ? 1 : 0;
      launch_mg_persistent_schwarz<kLightTPB>(d_ctrl, n_persist, persist_outer, skip_last_shell,
                                              kLightTPB, dev, Real(1.0), any_wf_patch,
                                              /*do_sync=*/!defer_persist_miss_unconv);
    } else {
      bool run_heavy_this_iter = (num_heavy > 0);
      for (int outer_it = 0; outer_it < outer_launches; ++outer_it) {
        /* 1) Light patches: 1 team (1024 threads) per patch, runs CONCURRENTLY with heavy patches! */
        if (num_light > 0) {
          launch_light_patches(outer_it);
        }

        /* 2) Heavy patches: compact tiled all-SM fine + coarse sub-V-cycle. */
        if (run_heavy_this_iter && (outer_it == 0 || any_heavy_has_shell)) {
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
        if (!skip_final_shell_copy || outer_it + 1 < outer_launches) {
          if (between_iters_cb != nullptr) {
#if !defined(__INTEL_LLVM_COMPILER)
#pragma omp taskwait
#endif
            if (between_iters_cb(between_iters_ctx, outer_it) == FAIL) {
              enzo::device_pool::free_device_slab(d_slab, total_slab_bytes);
              return FAIL;
            }
          } else if (has_pot_shell) {
            int any_shell_ch = 1;
            int any_heavy_ch = 1;
            if (num_heavy > 0) {
              /* Join both Light and Heavy streams before updating shared boundary shells. */
#if !defined(__INTEL_LLVM_COMPILER)
#pragma omp taskwait
#endif
              launch_copy_pot_shell(outer_it, true, any_shell_ch, any_heavy_ch);
              if (track_shell_active) {
                run_heavy_this_iter = (any_heavy_ch != 0);
                if (outer_it >= 1 && any_shell_ch == 0) {
                  break;
                }
              }
            } else {
              /* Light-only: keep entire Schwarz loop pipelined on light_dep_tok! */
              launch_copy_pot_shell(outer_it, false, any_shell_ch, any_heavy_ch);
            }
          }
        }
      }
    }

  }  // end if (!ran_native_hybrid_heavy)

#if !defined(__INTEL_LLVM_COMPILER)
  if (!ran_native_hybrid_heavy) {
#pragma omp taskwait
  }
#endif

#undef ENZO_MG_TARGET_DEP
#undef ENZO_MG_PRAGMA_IMPL

  // Step 7: Download convergence flag and optional raw (sum_def_sq, sum_abs_sol) sums.
  if (num_light > 0 && !defer_persist_miss_unconv) {
    int light_unconv = 0;
    const std::size_t unconv_off = sl_ctrl.offset + offsetof(MGPersistentCtrl, unconverged);
    if (h_ctrl.d_unconv_ext != nullptr && g_mg_unconv_flag.is_zero_copy()) {
      light_unconv = static_cast<int>(g_mg_unconv_flag.read_and_clear());
    } else if (enzo::target::unified_memory_compiled()) {
      light_unconv = d_ctrl->unconverged;
    } else if (d_cached_meta != nullptr) {
      enzo::device_pool::memcpy_d2h(&light_unconv,
                                    static_cast<const char *>(d_cached_meta) + unconv_off,
                                    sizeof(int), 0, enzo::target::FieldGroupIndex::kCount);
    } else if (ran_native_hybrid_heavy && store_in_mr_cache &&
               g_mr_mg_cache[cache_level].d_meta != nullptr) {
      enzo::device_pool::memcpy_d2h(
          &light_unconv, static_cast<const char *>(g_mr_mg_cache[cache_level].d_meta) + unconv_off,
          sizeof(int), 0, enzo::target::FieldGroupIndex::kCount);
    } else {
      const enzo::staging::Slice<int> sl_unconv{unconv_off, sizeof(int), 1};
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

  // Persist or release device scratch before converting raw sums to norms/means.
  if (store_in_level_cache && d_cached_meta != nullptr && h_unconverged == 0) {
    store_persistent_mg_cache(
        cache_level, dev, cur_cache_gen, cur_lvl_epoch, cur_rebind_gen, num_patches, d_RHS_in,
        d_Sol_in, TopDims_in, tol_in, max_iter, h_rhs_scales, h_pot_dests, num_pot_dests,
        h_pot_overlaps, num_pot_overlaps, max_pot_shell, n_persist,
        no_overlap_persist ? 1 : outer_launches, (no_overlap_persist || skip_final_shell_copy),
        any_wf_patch, defer_persist_miss_unconv ? 1 : 0, d_slab, total_slab_bytes, d_cached_meta,
        cached_meta_bytes, d_ctrl, sl_rhs_sc.offset,
        sl_ctrl.offset + offsetof(MGPersistentCtrl, unconverged));
  } else {
    if (defer_persist_miss_unconv) {
      g_mg_uncached_unconv_pending = true;
    }
    if (d_cached_meta != nullptr) {
      enzo::device_pool::free_device_slab(d_cached_meta, cached_meta_bytes);
    }
    if (d_slab != nullptr) {
      enzo::device_pool::free_device_slab(d_slab, total_slab_bytes);
    }
  }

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
    g_mg_unconv_flag.clear();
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

namespace enzo::graph {

bool get_cached_persistent_mg_level([[maybe_unused]] int level, [[maybe_unused]] int num_grids,
                                    [[maybe_unused]] std::uint64_t level_epoch,
                                    MgCacheSnap &out) noexcept {
  out = MgCacheSnap{};
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__clang__) && \
    defined(ENZO_GPU_GRAPHS) && !defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  return enzo::grav::query_cached_persistent_mg_level(level, num_grids, level_epoch, out);
#else
  return false;
#endif
}

}  // namespace enzo::graph

int MultigridSolverBatchDevice(int num_patches, Real *const d_RHS_in[], Real *const d_Sol_in[],
                               const int TopDims_in[][MAX_DIMENSION], const Real tol_in[],
                               int max_iter, Real *out_norms = nullptr, Real *out_means = nullptr);

// Purpose:
//   GPU batch entry point for 3D multigrid solves invoked by MultigridSolver (1 patch)
//   and MultigridSolverBatch. Delegates to MultigridSolverPersistentDevice when
//   cooperative teams are available; otherwise runs the multi-launch SPMD fallback.
//
// Governing equations & solver schedule:
//   Solves denom * Laplacian_7pt(sol) = rhs with denom = (d1-1)*(d2-1)*(d3-1) via
//   V-cycles (PRE_SMOOTH=2 down, 3*PRE_SMOOTH=6 bottom, POST_SMOOTH=3 up,
//   NUM_CYCLES=1) and up to 200 top-level RB-GS polish sweeps, stopping when
//   p_norm <= tol * p_mean (or p_norm <= tol when p_mean <= real_epsilon).
//
// Algorithm steps:
//   Step 1: Try persistent driver; else initialize pyramids (all-SPMD on IntelLLVM).
//   Step 2: Allocate pyramid/norm device slab and mirror or H2D-copy descriptors.
//   Step 3: Compute per-depth extents and define fine, coarse, and norm lambdas.
//   Step 4: Run V-cycles and up to 200 top-level RB-GS polish sweeps until converged.
//   Step 5: Free device slabs and raise ENZO_VFAIL with first unconverged patch info.
//
// Residency & concurrency invariants:
//   Accepts rank-local device pointers d_RHS_in/d_Sol_in (or unified memory); excluded
//   under GRAVITY_4S/6S. Uses integer-division unflattening helpers (mg_*_cell_div_3d)
//   and avoids nested parallel regions inside teams on IntelLLVM Level Zero builds.
int MultigridSolverBatchDevice(int num_patches, [[maybe_unused]] Real *const d_RHS_in[],
                               [[maybe_unused]] Real *const d_Sol_in[],
                               [[maybe_unused]] const int TopDims_in[][MAX_DIMENSION],
                               [[maybe_unused]] const Real tol_in[], [[maybe_unused]] int max_iter,
                               [[maybe_unused]] Real *out_norms, [[maybe_unused]] Real *out_means) {
  if (num_patches <= 0) {
    return SUCCESS;
  }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__clang__) && !defined(GRAVITY_4S) && \
    !defined(GRAVITY_6S)
  // Step 1: Delegate to persistent cooperative-team driver when supported.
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

  // Step 2: Size coalesced device slab for pyramid buffers and norm scratch.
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

  // Keep descriptors host-mirrored in unified memory, else upload once to device.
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
  // Drain async direct CUDA stream before launching raw `#pragma omp target` MG kernels.
  enzo::device_pool::sync_async_stream_if_dirty();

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

  // Two-color RB-GS half-plane sweep across active patches on level dep.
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

  // Computes 7-point Poisson defect across active patches on level dep.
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

  // Restricts fine defects to coarse RHS and zeroes coarse solution guesses.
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

  // Trilinearly prolongs coarse corrections onto active fine patches at level dep.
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
// Non-IntelLLVM path runs depths fine_bottom..bottom inside one team per active patch.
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

  // Single-patch runs use direct OpenMP reduction(+); multi-patch reduces via nm_part.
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
      // Batched path writes 256 partial sums per patch, then sums each (sq, mean) slice.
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

    // Evaluate tolerances on host and re-upload d_descs only when active flags change.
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
      // Weak-field fallback: use absolute residual when p_mean <= real_epsilon (FP32/FP64).
      const Real ratio = (p_mean > enzo::real_epsilon) ? (p_norm / p_mean) : p_norm;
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
#if defined(ENZO_GPU_GRAPHS)
      enzo::graph::sync_active_backend_if_dirty();
#endif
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

  // Step 5: Release device slabs and report diagnostics for first unconverged patch.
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
        first_ratio = (first_mean > enzo::real_epsilon) ? (first_norm / first_mean) : first_norm;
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

// Purpose:
//   Single-patch multigrid Poisson solver supporting 1D/2D/3D CPU execution and 3D
//   GPU offload (when start_depth == 0). Called by Enzo gravity drivers to relax
//   potential TopSolution against density RHS TopRHS within relative tolerance.
//
// Governing equations & solver schedule:
//   Solves denom * Laplacian_7pt(sol) = rhs with denom = prod(TopDims - 1) via
//   V-cycles (PRE_SMOOTH=2 down, 3*PRE_SMOOTH=6 bottom, POST_SMOOTH=3 up,
//   NUM_CYCLES=1) and up to 200 top-level RB-GS polish sweeps. Relative residual
//   norm / mean <= tolerance switches to absolute norm <= tolerance when
//   mean <= real_epsilon. Non-zero start_depth pre-smooths TopRHS via mg_prolong2.
//
// Algorithm steps:
//   Step 1: Initialize level-0 dims and delegate 3D start_depth == 0 solves to GPU.
//   Step 2: Build coarsening pyramid, validate depth, smooth RHS, slice workspace.
//   Step 3: Run 3D C++ OpenMP or serial V-cycles (bypassed under GRAVITY_4S/6S).
//   Step 4: Fallback to Fortran mg_* V-cycles/polish and verify final convergence.
//
// Residency & concurrency invariants:
//   Rank-local host pointers TopRHS/TopSolution (staged to device slabs when GPU
//   offload is enabled without unified memory). Reuses thread_local mg_workspace
//   across solves; PaddedAccum pads per-thread sums to 64 B to avoid false sharing.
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

// Step 1: Delegate 3D start_depth == 0 solves to GPU offload when active.
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__clang__) && !defined(GRAVITY_4S) && \
    !defined(GRAVITY_6S)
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

    // Pad per-thread (sq, mean) accumulators to 64 B to eliminate false sharing.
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
      // Two-color RB-GS across collapsed (k, j) lines with SIMD x-stride.
      auto relax_3d = [&](int dep) {
        const int d1 = Dims[0][dep];
        const int d2 = Dims[1][dep];
        const int d3 = Dims[2][dep];
        enzo::RestrictPtr<Real> sol = Solution[dep];
        enzo::RestrictPtr<const Real> rhs = RHS[dep];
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
              mg_rbgs_row_host(sol, rhs, base, d1, plane, istart, h3, coef3);
            }
          }
        }
      };

      // Interior 7-point defect; outer boundary faces were pre-zeroed once.
      auto calc_defect_3d = [&](int dep) {
        const int d1 = Dims[0][dep];
        const int d2 = Dims[1][dep];
        const int d3 = Dims[2][dep];
        enzo::RestrictPtr<const Real> sol = Solution[dep];
        enzo::RestrictPtr<const Real> rhs = RHS[dep];
        enzo::RestrictPtr<Real> def = defect[dep];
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

      // Thread-local (sq, mean) accumulation into tacc[tid] with barrier reduction.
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
        // Barrier reduction updates shared norm/mean/tol_check/iter on thread 0.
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

      // When do_edges_and_zero is false, par_bottom faces and zeroing move to single block.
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
          // Populate coarse y/z boundary faces and zero Solution[dep + 1] inside team.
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

      // Parallel trilinear prolongation and accumulation across all destination rows.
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
    // Small-grid or single-thread 3D path uses serial C++ V-cycles with no barriers.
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

  // Step 4: Fortran V-cycle/polish fallback (1D/2D or GRAVITY_4S/6S) and convergence check.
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
    //   Dims[2][0], norm, mean, tol_check);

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
    //     Dims[2][0], norm, mean, tol_check);
    repeat++;
  }

  if (tol_check > tolerance) {
    ENZO_VFAIL("Too many iterations ({}): tol={:g}, check={:g}\n", iter, tolerance, tol_check)
  }

  return SUCCESS;
}

// Purpose:
//   Batched 3D Poisson multigrid solver handling up to kMaxBatch = 32 patches on CPU
//   via flattened OpenMP line lists, or any patch count on GPU via
//   MultigridSolverBatchDevice.
//
// Governing equations & solver schedule:
//   Solves denom * Laplacian_7pt(sol) = rhs with denom = prod(TopDims - 1) via
//   V-cycles (PRE_SMOOTH=2 down, 3*PRE_SMOOTH=6 bottom, POST_SMOOTH=3 up,
//   NUM_CYCLES=1) and up to 200 top-level RB-GS polish sweeps, stopping when
//   norm / mean <= tol (or norm <= tol when mean <= real_epsilon).
//
// Algorithm steps:
//   Step 1: Delegate to GPU when active; else fall back to serial for 1 or >32 patches.
//   Step 2: Build pyramids (min_dim >= 4) and slice static workspace with zeroed faces.
//   Step 3: Build flattened (b, k, j) line lists and size OpenMP thread count batch_t.
//   Step 4: Run OpenMP V-cycles with active-list compaction and polish sweeps.
//   Step 5: Verify per-patch convergence (and cover GRAVITY_4S/6S fallback).
//
// Residency & concurrency invariants:
//   Non-reentrant on CPU: mg_batch_ws, fine_int_lines, fine_all_lines,
//   coarse_int_lines, and tacc_buf are function-local static buffers, so callers must
//   not invoke MultigridSolverBatch concurrently from multiple host threads.
int MultigridSolverBatch(int num_patches, Real *const RHS_in[], Real *const Sol_in[],
                         const int TopDims_in[][MAX_DIMENSION], const Real tol_in[], int max_iter) {
// Step 1: Delegate batch solves to GPU offload (staging H2D/D2H without unified memory).
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(__clang__) && !defined(GRAVITY_4S) && \
    !defined(GRAVITY_6S)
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
// CPU batch requires 2 <= num_patches <= kMaxBatch and multi-threading; else serial.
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

  // Step 2: Build coarsening pyramids requiring min_dim >= 4 so level 1 has an interior.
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

  // Step 3: Flattened (b, k, j) line lists balance work across variable-size patches.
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

  // Initialize per-patch convergence state and budget 1 thread per 8192 fine cells.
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
  const int work_threads = static_cast<int>(total_fine_cells / static_cast<std::size_t>(8192));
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

// Step 4: Persistent OpenMP team executes V-cycles and polish using shared tacc sums.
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
    // Two-color RB-GS across flattened active interior (b, k, j) lines.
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
          enzo::RestrictPtr<Real> sol = Solution[b][0];
          enzo::RestrictPtr<const Real> rhs = RHS[b][0];
          const int base = (k * d2 + j) * d1;
          const int istart = 1 + ((k + j + ipass) & 1);
          mg_rbgs_row_host(sol, rhs, base, d1, plane, istart, h3, coef3);
        }
      }
    };

    // Computes per-patch (sq, mean) sums and compacts converged patches from line lists.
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
        // Accumulate |sol| on boundary rows and interior squared defects via SIMD.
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
      // Store thread-local patch sums into tacc before single-thread reduction.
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
        // Compact converged patches out of all three line lists to skip dead work.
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

  // Step 5: Verify convergence of every patch (and cover GRAVITY_4S/6S fallback).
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
