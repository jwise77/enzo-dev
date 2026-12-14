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
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoDevicePool.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"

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

struct MGDevicePatchDesc {
  Eint bottom = 0;
  Eint fine_bottom = 0;
  Eint active = 1;
  Real tol = Real(0.0);
  Eint dims[kMaxGpuMGDepth][3];
  Eint size[kMaxGpuMGDepth];
  Real h3[kMaxGpuMGDepth];
  Real h3_neg[kMaxGpuMGDepth];
  Real *sol[kMaxGpuMGDepth];
  Real *rhs[kMaxGpuMGDepth];
  Real *def[kMaxGpuMGDepth];
};

ENZO_BEGIN_DECLARE_TARGET

inline void mg_rbgs_cell_3d(Real *sol, const Real *rhs, Eint idx, Eint d1, Eint plane, Real h3,
                            Real coef3) noexcept {
  sol[idx] = coef3 * (sol[idx - 1] + sol[idx + 1] + sol[idx - d1] + sol[idx + d1] +
                      sol[idx - plane] + sol[idx + plane] - h3 * rhs[idx]);
}

inline Real mg_defect_cell_3d(const Real *sol, const Real *rhs, Eint idx, Eint d1, Eint plane,
                              Real h3_neg) noexcept {
  return h3_neg * (sol[idx - 1] + sol[idx + 1] + sol[idx - d1] + sol[idx + d1] + sol[idx - plane] +
                   sol[idx + plane] - Real(6.0) * sol[idx]) +
         rhs[idx];
}

inline Real mg_restrict_point_3d(const Real *src, Eint sd1, Eint sd2, Eint sd3, Eint dd1, Eint dd2,
                                 Eint dd3, Eint i, Eint j, Eint k) noexcept {
  const Real fact1 = static_cast<Real>(sd1 - 1) / static_cast<Real>(dd1 - 1);
  const Real fact2 = static_cast<Real>(sd2 - 1) / static_cast<Real>(dd2 - 1);
  const Real fact3 = static_cast<Real>(sd3 - 1) / static_cast<Real>(dd3 - 1);
  const Eint splane = sd1 * sd2;

  if (i == 0 || i == dd1 - 1 || j == 0 || j == dd2 - 1 || k == 0 || k == dd3 - 1) {
    Eint i1 = static_cast<Eint>(static_cast<Real>(i) * fact1 + Real(0.5));
    Eint j1 = static_cast<Eint>(static_cast<Real>(j) * fact2 + Real(0.5));
    Eint k1 = static_cast<Eint>(static_cast<Real>(k) * fact3 + Real(0.5));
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
    return src[k1 * splane + j1 * sd1 + i1];
  }

  const Real z = static_cast<Real>(k) * fact3 + Real(0.5);
  const Eint k1 = static_cast<Eint>(z);
  const Real tmz = static_cast<Real>(k1 + 1) - z;
  const Real tpz = z - static_cast<Real>(k1);
  const Real dzm = Real(0.5) * tmz * tmz;
  const Real dzp = Real(0.5) * tpz * tpz;
  const Real dz0 = Real(1.0) - dzp - dzm;

  const Real y = static_cast<Real>(j) * fact2 + Real(0.5);
  const Eint j1 = static_cast<Eint>(y);
  const Real tmy = static_cast<Real>(j1 + 1) - y;
  const Real tpy = y - static_cast<Real>(j1);
  const Real dym = Real(0.5) * tmy * tmy;
  const Real dyp = Real(0.5) * tpy * tpy;
  const Real dy0 = Real(1.0) - dyp - dym;

  const Real x = static_cast<Real>(i) * fact1 + Real(0.5);
  const Eint i1 = static_cast<Eint>(x);
  const Real tmx = static_cast<Real>(i1 + 1) - x;
  const Real tpx = x - static_cast<Real>(i1);
  const Real dxm = Real(0.5) * tmx * tmx;
  const Real dxp = Real(0.5) * tpx * tpx;
  const Real dx0 = Real(1.0) - dxp - dxm;

  const Eint skm = (k1 - 1) * splane;
  const Eint sk0 = k1 * splane;
  const Eint skp = (k1 + 1) * splane;
  const Eint sjm = (j1 - 1) * sd1;
  const Eint sj0 = j1 * sd1;
  const Eint sjp = (j1 + 1) * sd1;

  const Real p_km =
      (src[skm + sjm + i1 - 1] * dxm + src[skm + sjm + i1] * dx0 + src[skm + sjm + i1 + 1] * dxp) *
          dym +
      (src[skm + sj0 + i1 - 1] * dxm + src[skm + sj0 + i1] * dx0 + src[skm + sj0 + i1 + 1] * dxp) *
          dy0 +
      (src[skm + sjp + i1 - 1] * dxm + src[skm + sjp + i1] * dx0 + src[skm + sjp + i1 + 1] * dxp) *
          dyp;
  const Real p_k0 =
      (src[sk0 + sjm + i1 - 1] * dxm + src[sk0 + sjm + i1] * dx0 + src[sk0 + sjm + i1 + 1] * dxp) *
          dym +
      (src[sk0 + sj0 + i1 - 1] * dxm + src[sk0 + sj0 + i1] * dx0 + src[sk0 + sj0 + i1 + 1] * dxp) *
          dy0 +
      (src[sk0 + sjp + i1 - 1] * dxm + src[sk0 + sjp + i1] * dx0 + src[sk0 + sjp + i1 + 1] * dxp) *
          dyp;
  const Real p_kp =
      (src[skp + sjm + i1 - 1] * dxm + src[skp + sjm + i1] * dx0 + src[skp + sjm + i1 + 1] * dxp) *
          dym +
      (src[skp + sj0 + i1 - 1] * dxm + src[skp + sj0 + i1] * dx0 + src[skp + sj0 + i1 + 1] * dxp) *
          dy0 +
      (src[skp + sjp + i1 - 1] * dxm + src[skp + sjp + i1] * dx0 + src[skp + sjp + i1 + 1] * dxp) *
          dyp;

  return Real(0.52) * (p_km * dzm + p_k0 * dz0 + p_kp * dzp);
}

inline Real mg_prolong_point_3d(const Real *src, Eint sd1, Eint sd2, Eint sd3, Eint dd1, Eint dd2,
                                Eint dd3, Eint i, Eint j, Eint k) noexcept {
  const Real p_half = Real(0.5001);
  const Real fact1 = static_cast<Real>(sd1 - 1) / static_cast<Real>(dd1 - 1);
  const Real fact2 = static_cast<Real>(sd2 - 1) / static_cast<Real>(dd2 - 1);
  const Real fact3 = static_cast<Real>(sd3 - 1) / static_cast<Real>(dd3 - 1);
  const Real edge1 = static_cast<Real>(sd1) - p_half;
  const Real edge2 = static_cast<Real>(sd2) - p_half;
  const Real edge3 = static_cast<Real>(sd3) - p_half;

  const Real z = enzo::min(enzo::max(static_cast<Real>(k) * fact3 + Real(0.5), p_half), edge3);
  const Eint k1 = static_cast<Eint>(z + Real(0.5)) - 1;
  const Real dz = static_cast<Real>(k1 + 1) + Real(0.5) - z;
  const Real om_dz = Real(1.0) - dz;

  const Real y = enzo::min(enzo::max(static_cast<Real>(j) * fact2 + Real(0.5), p_half), edge2);
  const Eint j1 = static_cast<Eint>(y + Real(0.5)) - 1;
  const Real dy = static_cast<Real>(j1 + 1) + Real(0.5) - y;
  const Real om_dy = Real(1.0) - dy;

  const Real x = enzo::min(enzo::max(static_cast<Real>(i) * fact1 + Real(0.5), p_half), edge1);
  const Eint i1 = static_cast<Eint>(x + Real(0.5)) - 1;
  const Real dx = static_cast<Real>(i1 + 1) + Real(0.5) - x;
  const Real om_dx = Real(1.0) - dx;

  const Eint splane = sd1 * sd2;
  const Eint s00 = k1 * splane + j1 * sd1 + i1;
  const Eint s01 = s00 + sd1;
  const Eint s10 = s00 + splane;
  const Eint s11 = s01 + splane;

  const Real w00 =
      (src[s00] * dx + src[s00 + 1] * om_dx) * dy + (src[s01] * dx + src[s01 + 1] * om_dx) * om_dy;
  const Real w10 =
      (src[s10] * dx + src[s10 + 1] * om_dx) * dy + (src[s11] * dx + src[s11 + 1] * om_dx) * om_dy;
  return w00 * dz + w10 * om_dz;
}

ENZO_END_DECLARE_TARGET

}  // namespace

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

    /* Fine levels (max dim >= coarse_cutoff) run across all SMs in combined pure-SPMD launches;
       smaller AMR subgrid patches (<= 38 when >= 4 patches saturate SMs, else < 25) stay resident
       in L1/L2 inside one fused team-per-patch kernel. */
    const Eint coarse_cutoff = (num_patches >= 4) ? 38 : 25;
    Eint fb = 0;
    while (fb < pd.bottom) {
      const Eint md = enzo::max(pd.dims[fb][0], enzo::max(pd.dims[fb][1], pd.dims[fb][2]));
      if (md <= coarse_cutoff)
        break;
      fb++;
    }
    pd.fine_bottom = fb;
    if (fb > max_fine_bottom)
      max_fine_bottom = fb;

    for (Eint d = 0; d < pd.bottom; ++d) {
      total_ws_elems +=
          enzo::target::align_up_elements(static_cast<std::size_t>(pd.size[d]), sizeof(Real));
      total_ws_elems += 2 * enzo::target::align_up_elements(
                                static_cast<std::size_t>(pd.size[d + 1]), sizeof(Real));
    }
  }

  constexpr Eint kNormThreadsPerPatch = 256;
  const bool full_fused_l2 = (max_fine_bottom == 0);
  const std::size_t nm_part_elems =
      (num_patches > 1 || full_fused_l2)
          ? enzo::target::align_up_elements(
                static_cast<std::size_t>(2 * num_patches * kNormThreadsPerPatch), sizeof(Real))
          : 0;
  const std::size_t nm_elems =
      (!enzo::target::unified_memory_compiled() && (num_patches > 1 || full_fused_l2))
          ? enzo::target::align_up_elements(static_cast<std::size_t>(2 * num_patches), sizeof(Real))
          : 0;
  const std::size_t conv_elems =
      full_fused_l2
          ? enzo::target::align_up_elements(static_cast<std::size_t>(num_patches), sizeof(Real))
          : 0;
  const std::size_t ws_bytes =
      (total_ws_elems + nm_part_elems + nm_elems + conv_elems) * sizeof(Real);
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
  off += nm_elems;
  Real *d_conv = (conv_elems > 0) ? (d_ws + off) : nullptr;
  off += conv_elems;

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
          mg_rbgs_cell_3d(pd.sol[dep], pd.rhs[dep], k * plane + j * d1 + i, d1, plane, pd.h3[dep],
                          coef3);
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
            mg_defect_cell_3d(pd.sol[dep], pd.rhs[dep], idx, d1, plane, pd.h3_neg[dep]);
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
      pd.rhs[dep + 1][c] = mg_restrict_point_3d(pd.def[dep], pd.dims[dep][0], pd.dims[dep][1],
                                                pd.dims[dep][2], dd1, dd2, dd3, i, j, k);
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
      const Eint dd3 = pd.dims[dep][2];
      const Eint dplane = dd1 * dd2;
      const Eint k = c / dplane;
      const Eint rem = c - k * dplane;
      const Eint j = rem / dd1;
      const Eint i = rem - j * dd1;
      pd.sol[dep][c] +=
          mg_prolong_point_3d(pd.sol[dep + 1], pd.dims[dep + 1][0], pd.dims[dep + 1][1],
                              pd.dims[dep + 1][2], dd1, dd2, dd3, i, j, k);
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
          const Real *rhs = pd.rhs[dep];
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
                  mg_rbgs_cell_3d(sol, rhs, k * plane + j * d1 + i, d1, plane, h3, coef3);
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
              def[idx] = mg_defect_cell_3d(sol, rhs, idx, d1, plane, h3_neg);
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
            nrhs[c] = mg_restrict_point_3d(def, d1, d2, d3, dd1, dd2, dd3, i, j, k);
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
          const Real *rhs = pd.rhs[bot];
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
                  mg_rbgs_cell_3d(sol, rhs, k * plane + j * d1 + i, d1, plane, h3, coef3);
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
          const Real *csol = pd.sol[dep + 1];
          const Real *rhs = pd.rhs[dep];
#pragma omp for schedule(static)
          for (Eint c = 0; c < sz; ++c) {
            const Eint k = c / plane;
            const Eint rem = c - k * plane;
            const Eint j = rem / d1;
            const Eint i = rem - j * d1;
            sol[c] += mg_prolong_point_3d(csol, sd1, sd2, sd3, d1, d2, d3, i, j, k);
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
                  mg_rbgs_cell_3d(sol, rhs, k * plane + j * d1 + i, d1, plane, h3, coef3);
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
          const Real *sol = pd.sol[0];
          const Real *rhs = pd.rhs[0];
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
              const Real dv = mg_defect_cell_3d(sol, rhs, idx, d1, plane, h3_neg);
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
          const Real *sol = pd.sol[0];
          const Real *rhs = pd.rhs[0];
          const Real h3_neg = pd.h3_neg[0];
          for (Eint idx = tid; idx < sz; idx += kNormThreadsPerPatch) {
            lmn += enzo::abs(sol[idx]);
            const Eint k = idx / plane;
            const Eint rem = idx - k * plane;
            const Eint j = rem / d1;
            const Eint i = rem - j * d1;
            if (i > 0 && i < d1 - 1 && j > 0 && j < d2 - 1 && k > 0 && k < d3 - 1) {
              const Real dv = mg_defect_cell_3d(sol, rhs, idx, d1, plane, h3_neg);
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

  /* Fast path: when all patches fit in L1/L2 (max_fine_bottom == 0), solve every patch
     independently to convergence inside ONE single device kernel launch + ONE D2H check. */
  bool any_active = true;
  Eint iter = 0;
  Eint repeat = 0;
  if (full_fused_l2) {
    const Real coef3 = Real(1.0) / Real(6.0);
#pragma omp target teams distribute thread_limit(256) device(dev) \
    is_device_ptr(d_descs, d_nm_part, d_nm, d_conv) firstprivate(num_patches, max_iter, coef3)
    for (Eint p = 0; p < num_patches; ++p) {
      const MGDevicePatchDesc &pd = d_descs[p];
      const Eint bot = pd.bottom;
      const Eint d1_0 = pd.dims[0][0];
      const Eint d2_0 = pd.dims[0][1];
      const Eint d3_0 = pd.dims[0][2];
      const Eint plane_0 = d1_0 * d2_0;
      const Eint sz0 = pd.size[0];
      const Real inv_sz0 = Real(1.0) / static_cast<Real>(sz0);
      const Real h3_0 = pd.h3[0];
      const Real h3_neg_0 = pd.h3_neg[0];
      const Real tol_p = pd.tol;
      Real *sol0 = pd.sol[0];
      const Real *rhs0 = pd.rhs[0];
      Real *my_part = d_nm_part + static_cast<std::size_t>(2 * p) * kNormThreadsPerPatch;

#pragma omp parallel
      {
        const int tid = omp_get_thread_num();
        const int nth = omp_get_num_threads();
        if (tid == 0) {
          d_conv[p] = Real(0.0);
        }
#pragma omp barrier

        for (Eint loc_iter = 0; loc_iter < max_iter; ++loc_iter) {
          for (Eint cyc = 0; cyc < NUM_CYCLES; ++cyc) {
            /* Down-sweep: 0 .. bot - 1 */
            for (Eint dep = 0; dep < bot; ++dep) {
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
              const Real *rhs = pd.rhs[dep];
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
                      mg_rbgs_cell_3d(sol, rhs, k * plane + j * d1 + i, d1, plane, h3, coef3);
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
                  def[idx] = mg_defect_cell_3d(sol, rhs, idx, d1, plane, h3_neg);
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
                nrhs[c] = mg_restrict_point_3d(def, d1, d2, d3, dd1, dd2, dd3, i, j, k);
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
              const Real *rhs = pd.rhs[bot];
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
                      mg_rbgs_cell_3d(sol, rhs, k * plane + j * d1 + i, d1, plane, h3, coef3);
                    }
                  }
                }
              }
            }

            /* Up-sweep: bot - 1 .. 0 */
            for (Eint dep = bot - 1; dep >= 0; --dep) {
              const Eint d1 = pd.dims[dep][0];
              const Eint d2 = pd.dims[dep][1];
              const Eint d3 = pd.dims[dep][2];
              const Eint plane = d1 * d2;
              const Eint sz = pd.size[dep];
              const Eint sd1 = pd.dims[dep + 1][0];
              const Eint sd2 = pd.dims[dep + 1][1];
              const Eint sd3 = pd.dims[dep + 1][2];
              Real *sol = pd.sol[dep];
              const Real *csol = pd.sol[dep + 1];
              const Real *rhs = pd.rhs[dep];
#pragma omp for schedule(static)
              for (Eint c = 0; c < sz; ++c) {
                const Eint k = c / plane;
                const Eint rem = c - k * plane;
                const Eint j = rem / d1;
                const Eint i = rem - j * d1;
                sol[c] += mg_prolong_point_3d(csol, sd1, sd2, sd3, d1, d2, d3, i, j, k);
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
                      mg_rbgs_cell_3d(sol, rhs, k * plane + j * d1 + i, d1, plane, h3, coef3);
                    }
                  }
                }
              }
            }
          }

          /* Team-local norm & mean convergence check */
          Real loc_sq = Real(0.0);
          Real loc_mn = Real(0.0);
          for (Eint idx = tid; idx < sz0; idx += nth) {
            loc_mn += enzo::abs(sol0[idx]);
            const Eint k = idx / plane_0;
            const Eint rem = idx - k * plane_0;
            const Eint j = rem / d1_0;
            const Eint i = rem - j * d1_0;
            if (i > 0 && i < d1_0 - 1 && j > 0 && j < d2_0 - 1 && k > 0 && k < d3_0 - 1) {
              const Real dv = mg_defect_cell_3d(sol0, rhs0, idx, d1_0, plane_0, h3_neg_0);
              loc_sq += dv * dv;
            }
          }
          my_part[tid] = loc_sq;
          my_part[kNormThreadsPerPatch + tid] = loc_mn;
#pragma omp barrier
          if (tid == 0) {
            Real ssq = Real(0.0);
            Real smn = Real(0.0);
            for (int t = 0; t < nth; ++t) {
              ssq += my_part[t];
              smn += my_part[kNormThreadsPerPatch + t];
            }
            d_nm[2 * p] = ssq;
            d_nm[2 * p + 1] = smn;
            const Real p_norm = enzo::sqrt(ssq) * inv_sz0;
            const Real p_mean = smn * inv_sz0;
            const Real ratio = (p_mean > Real(0.0)) ? (p_norm / p_mean) : p_norm;
            if (ratio <= tol_p) {
              d_conv[p] = Real(1.0);
            }
          }
#pragma omp barrier
          if (d_conv[p] != Real(0.0)) {
            break;
          }
        }

        /* Post-V-cycle top-level RB-GS polish if needed */
        if (d_conv[p] == Real(0.0)) {
          const Eint nx0 = d1_0 - 2;
          const Eint ny0 = d2_0 - 2;
          const Eint nz0 = d3_0 - 2;
          const Eint hx0 = (nx0 + 1) / 2;
          const Eint nhalf0 = hx0 * ny0 * nz0;
          for (Eint loc_rep = 0; loc_rep < 200; ++loc_rep) {
            for (Eint ipass = 0; ipass < 2; ++ipass) {
#pragma omp for schedule(static)
              for (Eint c = 0; c < nhalf0; ++c) {
                const Eint row = c / hx0;
                const Eint ih = c - row * hx0;
                const Eint kk = row / ny0;
                const Eint jj = row - kk * ny0;
                const Eint k = kk + 1;
                const Eint j = jj + 1;
                const Eint i = 1 + (((1 + j + k) ^ ipass) & 1) + 2 * ih;
                if (i < d1_0 - 1) {
                  mg_rbgs_cell_3d(sol0, rhs0, k * plane_0 + j * d1_0 + i, d1_0, plane_0, h3_0,
                                  coef3);
                }
              }
            }
            Real loc_sq = Real(0.0);
            Real loc_mn = Real(0.0);
            for (Eint idx = tid; idx < sz0; idx += nth) {
              loc_mn += enzo::abs(sol0[idx]);
              const Eint k = idx / plane_0;
              const Eint rem = idx - k * plane_0;
              const Eint j = rem / d1_0;
              const Eint i = rem - j * d1_0;
              if (i > 0 && i < d1_0 - 1 && j > 0 && j < d2_0 - 1 && k > 0 && k < d3_0 - 1) {
                const Real dv = mg_defect_cell_3d(sol0, rhs0, idx, d1_0, plane_0, h3_neg_0);
                loc_sq += dv * dv;
              }
            }
            my_part[tid] = loc_sq;
            my_part[kNormThreadsPerPatch + tid] = loc_mn;
#pragma omp barrier
            if (tid == 0) {
              Real ssq = Real(0.0);
              Real smn = Real(0.0);
              for (int t = 0; t < nth; ++t) {
                ssq += my_part[t];
                smn += my_part[kNormThreadsPerPatch + t];
              }
              d_nm[2 * p] = ssq;
              d_nm[2 * p + 1] = smn;
              const Real p_norm = enzo::sqrt(ssq) * inv_sz0;
              const Real p_mean = smn * inv_sz0;
              const Real ratio = (p_mean > Real(0.0)) ? (p_norm / p_mean) : p_norm;
              if (ratio <= tol_p) {
                d_conv[p] = Real(1.0);
              }
            }
#pragma omp barrier
            if (d_conv[p] != Real(0.0)) {
              break;
            }
          }
        }
      }
    }

    if (!enzo::target::unified_memory_compiled()) {
      enzo::device_pool::memcpy_d2h(h_nm.data(), d_nm, nm_bytes, 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }
    any_active = false;
    iter = max_iter;
    for (Eint p = 0; p < num_patches; ++p) {
      const Real inv_sz =
          Real(1.0) / static_cast<Real>(h_descs[static_cast<std::size_t>(p)].size[0]);
      const Real p_norm = enzo::sqrt(h_nm[2 * p]) * inv_sz;
      const Real p_mean = h_nm[2 * p + 1] * inv_sz;
      if (out_norms != nullptr)
        out_norms[p] = p_norm;
      if (out_means != nullptr)
        out_means[p] = p_mean;
      const Real ratio = (p_mean > Real(0.0)) ? (p_norm / p_mean) : p_norm;
      if (ratio > tol_in[p]) {
        any_active = true;
      }
    }
  } else {
    /* Main V-cycle iteration loop (multi-SM fine levels + coarse sub-V-cycle) */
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
      /* Force top-level relax even for small patches with fine_bottom == 0 */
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
            mg_rbgs_cell_3d(pd.sol[0], pd.rhs[0], k * plane + j * d1 + i, d1, plane, pd.h3[0],
                            coef3);
          }
        }
      }
      repeat++;
      any_active = launch_norm_and_mean();
    }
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
