/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU 3D PPM_DE HYDRODYNAMICS DRIVER
/
/  PURPOSE:
/    Implements grid::SolvePPM_DE_SingleSource and grid::SolvePPM_DE_Batch
/    using the pure-value kernels in src/enzo/ppm/PpmKernels.h:
/      - GPU Target Path (OpenMP 5.x pure-SPMD): persistent pooled 3D
/        workspace, stride-1 coalesced x/y/z sweeps, device-resident
/        SubgridFluxes recording, and 0 B steady-state baryon/flux PCIe
/        traffic across multi-grid batches.
/      - CPU OpenMP + SIMD Path: reusable thread-local 1D pencil buffers
/        with unit-stride SIMD loops across all (grid, slice) tasks.
/
************************************************************************/

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoBatchExec.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoEOS.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "mctp/RankMCTracerStore.h"
#include "ppm/PpmKernels.h"

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);

namespace enzo::ppm {

namespace {

bool &legacy_fortran_flag() noexcept {
  static bool flag = []() {
    const char *env = std::getenv("ENZO_PPM_LEGACY_FORTRAN");
    return (env != nullptr && env[0] != '\0' && env[0] != '0');
  }();
  return flag;
}

ENZO_BEGIN_DECLARE_TARGET

/* 26 scalar 3D workspace slots per cell (reused cleanly across sweep stages). */
constexpr std::size_t kWsPres = 0;
constexpr std::size_t kWsFlat = 1;
constexpr std::size_t kWsDiff = 2;
constexpr std::size_t kWsP0 = 3;   /* dl  / flattemp / col_l / de_prod */
constexpr std::size_t kWsP1 = 4;   /* dr  / sigma    / col_r */
constexpr std::size_t kWsP2 = 5;   /* pl  / kappa    / colf */
constexpr std::size_t kWsP3 = 6;   /* pr */
constexpr std::size_t kWsP4 = 7;   /* ul */
constexpr std::size_t kWsP5 = 8;   /* ur */
constexpr std::size_t kWsP6 = 9;   /* vl */
constexpr std::size_t kWsP7 = 10;  /* vr */
constexpr std::size_t kWsP8 = 11;  /* wl */
constexpr std::size_t kWsP9 = 12;  /* wr */
constexpr std::size_t kWsP10 = 13; /* gel */
constexpr std::size_t kWsP11 = 14; /* ger */
constexpr std::size_t kWsDf = 15;  /* df  / char_dd / difftemp */
constexpr std::size_t kWsEf = 16;  /* ef  / char_du */
constexpr std::size_t kWsUf = 17;  /* uf  / char_dv */
constexpr std::size_t kWsVf = 18;  /* vf  / char_dw */
constexpr std::size_t kWsWf = 19;  /* wf  / char_dp */
constexpr std::size_t kWsGef = 20;
constexpr std::size_t kWsUadv = 21;
constexpr std::size_t kWsColSl = 22;
constexpr std::size_t kWsColSr = 23;
constexpr std::size_t kWsColWl = 24;
constexpr std::size_t kWsColWr = 25;
constexpr std::size_t kWsDfOrig = 26;
constexpr std::size_t kWsTotalFields = 27;

inline void unpack_cell_coords_32(std::size_t cell, int nx, int ny, int &ix, int &iy,
                                  int &iz) noexcept {
  const std::uint32_t c32 = static_cast<std::uint32_t>(cell);
  const std::uint32_t unx = static_cast<std::uint32_t>(nx);
  const std::uint32_t uny = static_cast<std::uint32_t>(ny);
  const std::uint32_t q = c32 / unx;
  ix = static_cast<int>(c32 - q * unx);
  const std::uint32_t z = q / uny;
  iy = static_cast<int>(q - z * uny);
  iz = static_cast<int>(z);
}

inline int gd_dim(const PpmGridDesc &gd, int axis) noexcept {
  return (axis == 0) ? gd.dims[0] : ((axis == 1) ? gd.dims[1] : gd.dims[2]);
}
inline int gd_start(const PpmGridDesc &gd, int axis) noexcept {
  return (axis == 0) ? gd.start[0] : ((axis == 1) ? gd.start[1] : gd.start[2]);
}
inline int gd_end(const PpmGridDesc &gd, int axis) noexcept {
  return (axis == 0) ? gd.end[0] : ((axis == 1) ? gd.end[1] : gd.end[2]);
}
inline int gd_active(const PpmGridDesc &gd, int axis) noexcept {
  return (axis == 0) ? gd.active[0] : ((axis == 1) ? gd.active[1] : gd.active[2]);
}
inline std::size_t gd_cw_offset(const PpmGridDesc &gd, int axis) noexcept {
  return (axis == 0) ? gd.cw_offset[0] : ((axis == 1) ? gd.cw_offset[1] : gd.cw_offset[2]);
}

inline int find_grid_index(const std::size_t *offsets, int ngrids, std::size_t idx) noexcept {
  return static_cast<int>(
      enzo::batch::upper_bound_segment(offsets, static_cast<std::size_t>(ngrids), idx));
}

inline int dir_vel_field(const enzo::eos::FieldIndexBundle &fb, int dir, int comp) noexcept {
  /* comp 0 = normal u, 1 = transverse v, 2 = transverse w */
  const int axis = (dir + comp) % 3;
  if (axis == 0) {
    return fb.vel1;
  }
  if (axis == 1) {
    return fb.vel2;
  }
  return fb.vel3;
}

inline bool dir_vel_active(int rank, int dir, int comp) noexcept {
  const int axis = (dir + comp) % 3;
  return (axis < rank);
}

inline Real load_field_safe(const Real *bslab, std::size_t stride, int field_idx,
                            std::size_t cell) noexcept {
  return (field_idx >= 0) ? bslab[static_cast<std::size_t>(field_idx) * stride + cell] : Real(0.0);
}

inline std::size_t axis_stride(int axis, int nx, int ny) noexcept {
  return (axis == 0) ? std::size_t(1)
                     : ((axis == 1) ? static_cast<std::size_t>(nx)
                                    : static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
}

inline int coord_along(int axis, int ix, int iy, int iz) noexcept {
  return (axis == 0) ? ix : ((axis == 1) ? iy : iz);
}

inline std::size_t cell_index_3d(int ix, int iy, int iz, int nx, int ny) noexcept {
  return (static_cast<std::size_t>(iz) * static_cast<std::size_t>(ny) +
          static_cast<std::size_t>(iy)) *
             static_cast<std::size_t>(nx) +
         static_cast<std::size_t>(ix);
}

inline PpmSweepParams make_grid_sweep_params(const PpmSweepParams &base, Real dt, int rank,
                                             int gravity_on) noexcept {
  PpmSweepParams out = base;
  out.dt = dt;
  out.rank = rank;
  out.gravity_on = gravity_on;
  return out;
}

inline PpmHydroParabolas load_parabolas(const Real *ws, std::size_t total_cells,
                                        std::size_t gcell) noexcept {
  PpmHydroParabolas p{};
  p.dl = ws[kWsP0 * total_cells + gcell];
  p.dr = ws[kWsP1 * total_cells + gcell];
  p.pl = ws[kWsP2 * total_cells + gcell];
  p.pr = ws[kWsP3 * total_cells + gcell];
  p.ul = ws[kWsP4 * total_cells + gcell];
  p.ur = ws[kWsP5 * total_cells + gcell];
  p.vl = ws[kWsP6 * total_cells + gcell];
  p.vr = ws[kWsP7 * total_cells + gcell];
  p.wl = ws[kWsP8 * total_cells + gcell];
  p.wr = ws[kWsP9 * total_cells + gcell];
  p.gel = ws[kWsP10 * total_cells + gcell];
  p.ger = ws[kWsP11 * total_cells + gcell];
  return p;
}

inline void store_parabolas(Real *ws, std::size_t total_cells, std::size_t gcell,
                            const PpmHydroParabolas &p) noexcept {
  ws[kWsP0 * total_cells + gcell] = p.dl;
  ws[kWsP1 * total_cells + gcell] = p.dr;
  ws[kWsP2 * total_cells + gcell] = p.pl;
  ws[kWsP3 * total_cells + gcell] = p.pr;
  ws[kWsP4 * total_cells + gcell] = p.ul;
  ws[kWsP5 * total_cells + gcell] = p.ur;
  ws[kWsP6 * total_cells + gcell] = p.vl;
  ws[kWsP7 * total_cells + gcell] = p.vr;
  ws[kWsP8 * total_cells + gcell] = p.wl;
  ws[kWsP9 * total_cells + gcell] = p.wr;
  ws[kWsP10 * total_cells + gcell] = p.gel;
  ws[kWsP11 * total_cells + gcell] = p.ger;
}

inline Real transverse_vel_diff(const Real *bslab, std::size_t fstride, int vel_f, std::size_t cell,
                                std::size_t s_dir, std::size_t s_t, std::size_t t_off) noexcept {
  const std::size_t cm = cell - t_off * s_t;
  const std::size_t cp = cell + t_off * s_t;
  const Real vm0 = load_field_safe(bslab, fstride, vel_f, cm);
  const Real vmm = load_field_safe(bslab, fstride, vel_f, cm - s_dir);
  const Real vp0 = load_field_safe(bslab, fstride, vel_f, cp);
  const Real vpm = load_field_safe(bslab, fstride, vel_f, cp - s_dir);
  return (vm0 + vmm) - (vp0 + vpm);
}

inline Real compute_calcdiss_diff1(const PpmGridDesc &gd, const Real *cw_all, int dir, int ix,
                                   int iy, int iz, std::size_t cell, std::size_t cell_m1, int u_f,
                                   int v_f, int w_f, bool v_on, bool w_on) noexcept {
  constexpr Real kKparam = Real(0.1);
  const int nx = gd.dims[0];
  const int ny = gd.dims[1];
  const Real *bslab = gd.baryon_slab;
  const std::size_t fstride = gd.baryon_stride;

  const Real u_m1 = load_field_safe(bslab, fstride, u_f, cell_m1);
  const Real u_0 = load_field_safe(bslab, fstride, u_f, cell);
  Real diff = u_m1 - u_0;

  const int t1_axis = (dir + 1) % 3;
  const int t2_axis = (dir + 2) % 3;
  const int i_s = coord_along(dir, ix, iy, iz);
  const int t1 = coord_along(t1_axis, ix, iy, iz);
  const int t2 = coord_along(t2_axis, ix, iy, iz);
  const std::size_t s_dir = axis_stride(dir, nx, ny);
  const std::size_t s_t1 = axis_stride(t1_axis, nx, ny);
  const std::size_t s_t2 = axis_stride(t2_axis, nx, ny);
  const Real *dx_s = cw_all + gd_cw_offset(gd, dir);
  const Real *dy_s = cw_all + gd_cw_offset(gd, t1_axis);
  const Real *dz_s = cw_all + gd_cw_offset(gd, t2_axis);

  /* Transverse v term (nyz = dims[t1_axis]) */
  const int dim_t1 = gd_dim(gd, t1_axis);
  if (dim_t1 > 1 && t1 > 0 && t1 < dim_t1 - 1 && v_on) {
    const Real vdiff1 = transverse_vel_diff(bslab, fstride, v_f, cell, s_dir, s_t1, 1);
    const Real qv = Real(0.25) * (dx_s[i_s] + dx_s[i_s - 1]) /
                    (Real(0.5) * (dy_s[t1 + 1] + dy_s[t1 - 1]) + dy_s[t1]);
    diff += qv * vdiff1;
  }

  /* Transverse w term (nzz = active[t2_axis], dim[t2_axis] > 1) */
  const int dim_t2 = gd_dim(gd, t2_axis);
  if (gd_active(gd, t2_axis) > 1 && dim_t2 > 1 && t2 > 0 && t2 < dim_t2 - 1 && w_on) {
    const Real wdiff1 = transverse_vel_diff(bslab, fstride, w_f, cell, s_dir, s_t2, 1);
    const Real qw = Real(0.25) * (dx_s[i_s] + dx_s[i_s - 1]) /
                    (Real(0.5) * (dz_s[t2 + 1] + dz_s[t2 - 1]) + dz_s[t2]);
    diff += qw * wdiff1;
  }

  return kKparam * enzo::max(Real(0.0), diff);
}

inline Real compute_calcdiss_difftemp2(const PpmGridDesc &gd, const Real *cw_all, int dir, int ix,
                                       int iy, int iz, std::size_t cell, std::size_t cell_m2,
                                       std::size_t cell_p1, int u_f, int v_f, int w_f, bool v_on,
                                       bool w_on) noexcept {
  constexpr Real kNu1 = Real(2.0);
  const int nx = gd.dims[0];
  const int ny = gd.dims[1];
  const Real *bslab = gd.baryon_slab;
  const std::size_t fstride = gd.baryon_stride;

  const Real u_m2 = load_field_safe(bslab, fstride, u_f, cell_m2);
  const Real u_p1 = load_field_safe(bslab, fstride, u_f, cell_p1);
  Real dt_val = u_m2 - u_p1;

  const int t1_axis = (dir + 1) % 3;
  const int t2_axis = (dir + 2) % 3;
  const int i_s = coord_along(dir, ix, iy, iz);
  const int t1 = coord_along(t1_axis, ix, iy, iz);
  const int t2 = coord_along(t2_axis, ix, iy, iz);
  const std::size_t s_dir = axis_stride(dir, nx, ny);
  const std::size_t s_t1 = axis_stride(t1_axis, nx, ny);
  const std::size_t s_t2 = axis_stride(t2_axis, nx, ny);
  const Real *dx_s = cw_all + gd_cw_offset(gd, dir);
  const Real *dy_s = cw_all + gd_cw_offset(gd, t1_axis);
  const Real *dz_s = cw_all + gd_cw_offset(gd, t2_axis);

  const int dim_t1 = gd_dim(gd, t1_axis);
  if (dim_t1 > 1 && t1 > 1 && t1 < dim_t1 - 2 && v_on) {
    const Real vdiff2 = transverse_vel_diff(bslab, fstride, v_f, cell, s_dir, s_t1, 2);
    const Real qa =
        Real(0.5) * (Real(0.5) * (dx_s[i_s + 1] + dx_s[i_s - 2]) + dx_s[i_s] + dx_s[i_s - 1]) /
        (Real(0.5) * (dy_s[t1 + 2] + dy_s[t1 - 2]) + dy_s[t1 + 1] + dy_s[t1] + dy_s[t1 - 1]);
    dt_val += qa * vdiff2;
  }

  const int dim_t2 = gd_dim(gd, t2_axis);
  if (gd_active(gd, t2_axis) > 1 && dim_t2 > 1 && t2 > 1 && t2 < dim_t2 - 2 && w_on) {
    const Real wdiff2 = transverse_vel_diff(bslab, fstride, w_f, cell, s_dir, s_t2, 2);
    const Real qb =
        Real(0.5) * (Real(0.5) * (dx_s[i_s + 1] + dx_s[i_s - 2]) + dx_s[i_s] + dx_s[i_s - 1]) /
        (Real(0.5) * (dz_s[t2 + 2] + dz_s[t2 - 2]) + dz_s[t2 + 1] + dz_s[t2] + dz_s[t2 - 1]);
    dt_val += qb * wdiff2;
  }

  return enzo::max(Real(0.0), kNu1 * dt_val);
}

inline PpmParabolaLR reconstruct_cons_parabola(Real q_m1, Real q_0, Real q_p1, Real dq_m1,
                                               Real dq_0, Real dq_p1, const PpmInterpCoeff &ic0,
                                               const PpmInterpCoeff &icp, int ppm_flattening,
                                               Real fv) noexcept {
  return ppm_mono_flat_check(
      q_m1, q_0, q_p1, ic0.c3 * q_m1 + ic0.c4 * q_0 + ic0.c5 * dq_m1 + ic0.c6 * dq_0,
      icp.c3 * q_0 + icp.c4 * q_p1 + icp.c5 * dq_0 + icp.c6 * dq_p1, ppm_flattening, fv);
}

inline PpmParabolaLR reconstruct_prim_parabola(Real q_m2, Real q_m1, Real q_0, Real q_p1, Real q_p2,
                                               const PpmInterpCoeff &icm, const PpmInterpCoeff &ic0,
                                               const PpmInterpCoeff &icp, int ppm_steepening,
                                               Real stv, int ppm_flattening, Real fv) noexcept {
  return ppm_reconstruct_scalar_cell(q_m2, q_m1, q_0, q_p1, q_p2, icm.c1, icm.c2, ic0.c1, ic0.c2,
                                     icp.c1, icp.c2, ic0.c3, ic0.c4, ic0.c5, ic0.c6, icp.c3, icp.c4,
                                     icp.c5, icp.c6, ppm_steepening, stv, ppm_flattening, fv);
}

inline void store_riemann_ws(Real *ws, std::size_t total_cells, std::size_t idx,
                             const PpmInterfaceHydro &st, const PpmRiemannOut &r,
                             bool save_df_orig) noexcept {
  ws[kWsDf * total_cells + idx] = r.df;
  if (save_df_orig) {
    ws[kWsDfOrig * total_cells + idx] = r.df;
  }
  ws[kWsEf * total_cells + idx] = r.ef;
  ws[kWsUf * total_cells + idx] = r.uf;
  ws[kWsVf * total_cells + idx] = r.vf;
  ws[kWsWf * total_cells + idx] = r.wf;
  ws[kWsGef * total_cells + idx] = r.gef;
  ws[kWsUadv * total_cells + idx] = r.u_adv;
  ws[kWsColSl * total_cells + idx] = st.col_scale_l;
  ws[kWsColSr * total_cells + idx] = st.col_scale_r;
  ws[kWsColWl * total_cells + idx] = r.col_wl;
  ws[kWsColWr * total_cells + idx] = r.col_wr;
}

struct PpmSubBox {
  int lo[3];
  int sz[3];
};

inline PpmSubBox ppm_sweep_subbox(const PpmGridDesc &gd, int dir, int prune0, int prune1,
                                  int lo_off, int hi_off) noexcept {
  PpmSubBox b{};
  if (dir >= gd.rank || gd_active(gd, dir) <= 1) {
    return b;
  }
  for (int a = 0; a < 3; ++a) {
    if (a == dir) {
      const int a_lo = enzo::max(int(0), gd.start[a] + lo_off);
      const int a_hi = enzo::min(gd.dims[a] - 1, gd.end[a] + hi_off);
      b.lo[a] = a_lo;
      b.sz[a] = (a_hi >= a_lo) ? (a_hi - a_lo + 1) : 0;
    } else if ((a == prune0 || a == prune1) && a < gd.rank && gd.active[a] > 1) {
      b.lo[a] = gd.start[a];
      b.sz[a] = gd.active[a];
    } else {
      b.lo[a] = 0;
      b.sz[a] = gd.dims[a];
    }
  }
  return b;
}

inline bool ppm_unpack_subbox(const PpmSubBox &b, std::int32_t elem, int &ix, int &iy,
                              int &iz) noexcept {
  const std::int32_t bxy = b.sz[0] * b.sz[1];
  const std::int32_t tot = bxy * b.sz[2];
  if (elem < 0 || elem >= tot) {
    return false;
  }
  const std::uint32_t e = static_cast<std::uint32_t>(elem);
  const std::uint32_t ubxy = static_cast<std::uint32_t>(bxy);
  const std::uint32_t ubx = static_cast<std::uint32_t>(b.sz[0]);
  const std::uint32_t lz = e / ubxy;
  const std::uint32_t rem = e - lz * ubxy;
  const std::uint32_t ly = rem / ubx;
  const std::uint32_t lx = rem - ly * ubx;
  ix = b.lo[0] + static_cast<int>(lx);
  iy = b.lo[1] + static_cast<int>(ly);
  iz = b.lo[2] + static_cast<int>(lz);
  return true;
}

template <int kRiemann = -1>
[[gnu::always_inline]] inline void eval_interface_riemann_device(
    const PpmGridDesc &gd, const PpmSweepParams &bsp, const Real *d_cw, Real *d_ws,
    std::size_t total_cells, std::size_t idx, std::size_t cell, int dir, int i_s, int is,
    std::size_t s_dir, bool force_hll, bool save_df_orig,
    std::int32_t *d_fb_flag = nullptr) noexcept {
  const std::size_t cm1 = cell - s_dir;
  const std::size_t idx_m1 = idx - s_dir;
  const Real *bslab = gd.baryon_slab;
  const std::size_t fstride = gd.baryon_stride;
  const Real *aslab = gd.accel_slab;
  const std::size_t astride = gd.accel_stride;
  const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
  const Real *dx_s = d_cw + gd_cw_offset(gd, dir);

  const int u_f = dir_vel_field(gd.fb, dir, 0);
  const int v_f = dir_vel_field(gd.fb, dir, 1);
  const int w_f = dir_vel_field(gd.fb, dir, 2);
  const bool v_on = dir_vel_active(gd.rank, dir, 1) && (v_f >= 0);
  const bool w_on = dir_vel_active(gd.rank, dir, 2) && (w_f >= 0);

  const Real d_m = load_field_safe(bslab, fstride, gd.fb.dens, cm1);
  const Real d_p = load_field_safe(bslab, fstride, gd.fb.dens, cell);
  const Real e_m = load_field_safe(bslab, fstride, gd.fb.te, cm1);
  const Real e_p = load_field_safe(bslab, fstride, gd.fb.te, cell);
  const Real u_m = load_field_safe(bslab, fstride, u_f, cm1);
  const Real u_p = load_field_safe(bslab, fstride, u_f, cell);
  const Real v_m = v_on ? load_field_safe(bslab, fstride, v_f, cm1) : Real(0.0);
  const Real v_p = v_on ? load_field_safe(bslab, fstride, v_f, cell) : Real(0.0);
  const Real w_m = w_on ? load_field_safe(bslab, fstride, w_f, cm1) : Real(0.0);
  const Real w_p = w_on ? load_field_safe(bslab, fstride, w_f, cell) : Real(0.0);
  const Real ge_m = (bsp.dual_energy == 1 && gd.fb.ge >= 0)
                        ? load_field_safe(bslab, fstride, gd.fb.ge, cm1)
                        : Real(0.0);
  const Real ge_p = (bsp.dual_energy == 1 && gd.fb.ge >= 0)
                        ? load_field_safe(bslab, fstride, gd.fb.ge, cell)
                        : Real(0.0);
  const Real gr_m = (gd.gravity_on == 1 && aslab != nullptr)
                        ? aslab[static_cast<std::size_t>(dir) * astride + cm1]
                        : Real(0.0);
  const Real gr_p = (gd.gravity_on == 1 && aslab != nullptr)
                        ? aslab[static_cast<std::size_t>(dir) * astride + cell]
                        : Real(0.0);

  const PpmHydroParabolas pm = load_parabolas(d_ws, total_cells, idx_m1);
  const PpmHydroParabolas pp = load_parabolas(d_ws, total_cells, idx);
  const PpmSweepParams sp = make_grid_sweep_params(bsp, gd.dt, gd.rank, gd.gravity_on);
  const PpmInterfaceHydro st = ppm_compute_interface_states(
      d_m, pres_g[cm1], u_m, v_m, w_m, ge_m, gr_m, Real(0.5) / dx_s[i_s - 1], pm, d_p, pres_g[cell],
      u_p, v_p, w_p, ge_p, gr_p, Real(0.5) / dx_s[i_s], Real(0.5) * gd.dt / dx_s[i_s], pp, i_s, is,
      sp);
  const Real diffc = (bsp.ppm_diffusion != 0) ? d_ws[kWsDiff * total_cells + idx] : Real(0.0);
  PpmRiemannOut r{};
  if constexpr (kRiemann == kPpmRiemannTwoShock) {
    r = ppm_riemann_twoshock(st, d_m, d_p, e_m, e_p, u_m, u_p, v_m, v_p, w_m, w_p, ge_m, ge_p,
                             diffc, dx_s[i_s], sp);
  } else if constexpr (kRiemann == kPpmRiemannHLL) {
    r = ppm_riemann_hll(st, d_m, d_p, e_m, e_p, u_m, u_p, v_m, v_p, w_m, w_p, ge_m, ge_p, diffc,
                        dx_s[i_s], sp);
  } else if constexpr (kRiemann == kPpmRiemannHLLC) {
    r = ppm_riemann_hllc(st, d_m, d_p, e_m, e_p, u_m, u_p, v_m, v_p, w_m, w_p, ge_m, ge_p, diffc,
                         dx_s[i_s], sp);
  } else {
    r = force_hll ? ppm_riemann_hll(st, d_m, d_p, e_m, e_p, u_m, u_p, v_m, v_p, w_m, w_p, ge_m,
                                    ge_p, diffc, dx_s[i_s], sp)
                  : ppm_solve_riemann(st, d_m, d_p, e_m, e_p, u_m, u_p, v_m, v_p, w_m, w_p, ge_m,
                                      ge_p, diffc, dx_s[i_s], sp);
  }
  store_riemann_ws(d_ws, total_cells, idx, st, r, save_df_orig);
  if (d_fb_flag != nullptr) {
    if (r.df >= Real(0.5) * d_m || -r.df >= Real(0.5) * d_p || e_m < Real(0.0) || e_p < Real(0.0)) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
      *d_fb_flag = 1;
    }
  }
}

inline void subface_lr_cells(const PpmSubgridFaceDesc &sf, const PpmGridDesc &gd, int dir,
                             std::size_t foff, std::size_t &l_idx, std::size_t &r_idx) noexcept {
  const int nfi = sf.fiend - sf.fistart + 1;
  const std::uint32_t f32 = static_cast<std::uint32_t>(foff);
  const std::uint32_t unfi = static_cast<std::uint32_t>(nfi);
  const std::uint32_t qf = f32 / unfi;
  const int ci = sf.fistart + static_cast<int>(f32 - qf * unfi);
  const int cj = sf.fjstart + static_cast<int>(qf);
  const int nx = gd.dims[0];
  const int ny = gd.dims[1];
  const int lx = (dir == 0) ? sf.lface : ci;
  const int ly = (dir == 0) ? ci : ((dir == 1) ? sf.lface : cj);
  const int lz = (dir == 2) ? sf.lface : cj;
  const int rx = (dir == 0) ? sf.rface : ci;
  const int ry = (dir == 0) ? ci : ((dir == 1) ? sf.rface : cj);
  const int rz = (dir == 2) ? sf.rface : cj;
  l_idx = gd.cell_offset + cell_index_3d(lx, ly, lz, nx, ny);
  r_idx = gd.cell_offset + cell_index_3d(rx, ry, rz, nx, ny);
}

inline void write_device_subface_flux(const PpmSubgridFaceDesc &sf, std::size_t foff,
                                      std::size_t r_off, int field_idx, Real lf_val,
                                      Real rf_val) noexcept {
  const std::size_t b = sf.dim_offset + static_cast<std::size_t>(field_idx) * sf.face_size + foff;
  sf.d_flux_slab[b] = lf_val;
  sf.d_flux_slab[b + r_off] = rf_val;
}

[[gnu::noinline]] void eval_interface_riemann_fallback_noinline(
    const PpmGridDesc &gd, const PpmSweepParams &bsp, const Real *d_cw, Real *d_ws,
    std::size_t total_cells, std::size_t idx, std::size_t cell, int dir, int i_s, int is,
    std::size_t s_dir) noexcept {
  eval_interface_riemann_device(gd, bsp, d_cw, d_ws, total_cells, idx, cell, dir, i_s, is, s_dir,
                                true, false, nullptr);
}

/* Reconstruct a single scalar parabola on a uniform grid (c1=c2=c3=c4=0.5, c5=1/6, c6=-1/6)
   without keeping PpmInterpCoeff structs live in GPU registers. */
[[gnu::always_inline]] inline PpmParabolaLR reconstruct_prim_parabola_uniform(
    Real q_m2, Real q_m1, Real q_0, Real q_p1, Real q_p2, int steepen, Real steep_val, int flatten,
    Real flat_val) noexcept {
  constexpr Real kHalf = Real(0.5);
  constexpr Real kSixth = Real(1.0) / Real(6.0);
  return ppm_reconstruct_scalar_cell(q_m2, q_m1, q_0, q_p1, q_p2, kHalf, kHalf, kHalf, kHalf, kHalf,
                                     kHalf, kHalf, kHalf, kSixth, -kSixth, kHalf, kHalf, kSixth,
                                     -kSixth, steepen, steep_val, flatten, flat_val);
}

ENZO_END_DECLARE_TARGET

PpmSweepParams build_base_sweep_params(int ppm_diff, int ppm_flat, int ppm_steep) noexcept {
  PpmSweepParams sp{};
  sp.gamma = Gamma;
  sp.dt = Real(0.0);
  sp.eta1 = DualEnergyFormalismEta1;
  sp.eta2 = DualEnergyFormalismEta2;
  sp.small_rho = DensityFloor;
  sp.tiny_val = tiny_number;
  sp.min_pressure = tiny_number;
  sp.color_floor_val = Real(1.0e-35);
  sp.min_color_val = Real(1.0e-5) * tiny_number;
  sp.twoshock_tol = (sizeof(Real) == 4) ? Real(1.0e-6) : Real(1.0e-14);
  sp.rank = 3;
  sp.dual_energy = DualEnergyFormalism;
  sp.gravity_on = 0;
  sp.pressure_free = PressureFree;
  sp.ppm_diffusion = ppm_diff;
  sp.ppm_flattening = ppm_flat;
  sp.ppm_steepening = ppm_steep;
  sp.cons_rec = ConservativeReconstruction;
  sp.pos_rec = 0;
  if (RiemannSolver == TwoShock) {
    sp.riemann_solver = kPpmRiemannTwoShock;
  } else if (RiemannSolver == HLL) {
    sp.riemann_solver = kPpmRiemannHLL;
  } else if (RiemannSolver == HLLC) {
    sp.riemann_solver = kPpmRiemannHLLC;
  } else {
    sp.riemann_solver = RiemannSolver;
  }
  sp.riemann_fallback = RiemannSolverFallback;
  sp.reconstruction_method = ReconstructionMethod;
  sp.problem_type = ProblemType;
  sp.self_gravity = SelfGravity;
  return sp;
}

/* ---------- CPU Thread-Local 1D Pencil Solver (Same PpmKernels.h) ---------- */

struct alignas(64) CpuPpmLineScratch {
  static constexpr std::size_t kNumFields = 59;
  std::vector<Real> storage;
  Real *d = nullptr, *e = nullptr, *p = nullptr, *u = nullptr, *v = nullptr, *w = nullptr;
  Real *ge = nullptr, *gr = nullptr;
  Real *flat = nullptr, *diff = nullptr, *flattemp = nullptr, *sigma = nullptr;
  Real *kappa = nullptr, *difftemp = nullptr;
  Real *c1 = nullptr, *c2 = nullptr, *c3 = nullptr, *c4 = nullptr, *c5 = nullptr, *c6 = nullptr;
  Real *dx2i = nullptr, *dxdt2 = nullptr;
  Real *dd = nullptr, *du = nullptr, *dv = nullptr, *dw = nullptr, *dp = nullptr;
  Real *dl = nullptr, *dr = nullptr, *pl = nullptr, *pr = nullptr, *ul = nullptr, *ur = nullptr;
  Real *vl = nullptr, *vr = nullptr, *wl = nullptr, *wr = nullptr, *gel = nullptr, *ger = nullptr;
  Real *df = nullptr, *ef = nullptr, *uf = nullptr, *vf = nullptr, *wf = nullptr, *gef = nullptr;
  Real *u_adv = nullptr;
  Real *col_sl = nullptr, *col_sr = nullptr, *col_wl = nullptr, *col_wr = nullptr;
  Real *col = nullptr, *coll = nullptr, *colr = nullptr, *colf = nullptr;
  Real *col_cfl_l = nullptr, *col_cfl_r = nullptr, *col_cs = nullptr;
  Real *de_prod = nullptr, *col_dq = nullptr;
  std::size_t cap = 0;

  void ensure(std::size_t n) {
    if (cap >= n) {
      return;
    }
    cap = n;
    storage.resize(kNumFields * n);
    Real *base = storage.data();
    Real **ptrs[kNumFields] = {
        &d,         &e,         &p,      &u,       &v,        &w,   &ge,   &gr,   &flat,
        &diff,      &flattemp,  &sigma,  &kappa,   &difftemp, &c1,  &c2,   &c3,   &c4,
        &c5,        &c6,        &dx2i,   &dxdt2,   &dd,       &du,  &dv,   &dw,   &dp,
        &dl,        &dr,        &pl,     &pr,      &ul,       &ur,  &vl,   &vr,   &wl,
        &wr,        &gel,       &ger,    &df,      &ef,       &uf,  &vf,   &wf,   &gef,
        &u_adv,     &col_sl,    &col_sr, &col_wl,  &col_wr,   &col, &coll, &colr, &colf,
        &col_cfl_l, &col_cfl_r, &col_cs, &de_prod, &col_dq};
    for (std::size_t k = 0; k < kNumFields; ++k) {
      *ptrs[k] = base + k * n;
    }
  }
};

// Reconstructs parabolic left/right states for a 1D scalar pencil while computing each cell's
// monotonized slope ONCE (3x fewer divisions than calling ppm_reconstruct_scalar_cell per cell).
inline void cpu_reconstruct_scalar_line_uniform(const Real *__restrict__ q, Real *__restrict__ dq,
                                                Real *__restrict__ ql, Real *__restrict__ qr,
                                                const Real *__restrict__ flat, int is, int ie,
                                                int ppm_flattening) noexcept {
  constexpr Real kHalf = Real(0.5);
  constexpr Real kSixth = Real(1.0) / Real(6.0);
#ifdef _OPENMP
#pragma omp simd
#endif
  for (int i = is - 2; i <= ie + 2; ++i) {
    dq[i] = ppm_monotonized_slope(q[i - 1], q[i], q[i + 1], kHalf, kHalf);
  }
#ifdef _OPENMP
#pragma omp simd
#endif
  for (int i = is - 1; i <= ie + 1; ++i) {
    const Real qm1 = q[i - 1];
    const Real q0 = q[i];
    const Real qp1 = q[i + 1];
    const Real qli = kHalf * (qm1 + q0) + kSixth * (dq[i - 1] - dq[i]);
    const Real qri = kHalf * (q0 + qp1) + kSixth * (dq[i] - dq[i + 1]);
    const PpmParabolaLR lr = ppm_mono_flat_check(qm1, q0, qp1, qli, qri, ppm_flattening, flat[i]);
    ql[i] = lr.ql;
    qr[i] = lr.qr;
  }
}

inline void cpu_reconstruct_scalar_line_general(
    const Real *__restrict__ q, Real *__restrict__ dq, Real *__restrict__ ql, Real *__restrict__ qr,
    const Real *__restrict__ c1, const Real *__restrict__ c2, const Real *__restrict__ c3,
    const Real *__restrict__ c4, const Real *__restrict__ c5, const Real *__restrict__ c6,
    const Real *__restrict__ flat, int is, int ie, int ppm_flattening) noexcept {
#ifdef _OPENMP
#pragma omp simd
#endif
  for (int i = is - 2; i <= ie + 2; ++i) {
    dq[i] = ppm_monotonized_slope(q[i - 1], q[i], q[i + 1], c1[i], c2[i]);
  }
#ifdef _OPENMP
#pragma omp simd
#endif
  for (int i = is - 1; i <= ie + 1; ++i) {
    const Real qm1 = q[i - 1];
    const Real q0 = q[i];
    const Real qp1 = q[i + 1];
    const Real qli = c3[i] * qm1 + c4[i] * q0 + c5[i] * dq[i - 1] + c6[i] * dq[i];
    const Real qri = c3[i + 1] * q0 + c4[i + 1] * qp1 + c5[i + 1] * dq[i] + c6[i + 1] * dq[i + 1];
    const PpmParabolaLR lr = ppm_mono_flat_check(qm1, q0, qp1, qli, qri, ppm_flattening, flat[i]);
    ql[i] = lr.ql;
    qr[i] = lr.qr;
  }
}

inline void cpu_eval_interface_riemann(CpuPpmLineScratch &sc, const Real *dx, int i, int is,
                                       const PpmSweepParams &sp, bool force_hll) noexcept {
  const PpmHydroParabolas pm{sc.dl[i - 1], sc.dr[i - 1], sc.pl[i - 1],  sc.pr[i - 1],
                             sc.ul[i - 1], sc.ur[i - 1], sc.vl[i - 1],  sc.vr[i - 1],
                             sc.wl[i - 1], sc.wr[i - 1], sc.gel[i - 1], sc.ger[i - 1]};
  const PpmHydroParabolas pp{sc.dl[i], sc.dr[i], sc.pl[i], sc.pr[i], sc.ul[i],  sc.ur[i],
                             sc.vl[i], sc.vr[i], sc.wl[i], sc.wr[i], sc.gel[i], sc.ger[i]};
  const PpmInterfaceHydro st = ppm_compute_interface_states(
      sc.d[i - 1], sc.p[i - 1], sc.u[i - 1], sc.v[i - 1], sc.w[i - 1], sc.ge[i - 1], sc.gr[i - 1],
      sc.dx2i[i - 1], pm, sc.d[i], sc.p[i], sc.u[i], sc.v[i], sc.w[i], sc.ge[i], sc.gr[i],
      sc.dx2i[i], sc.dxdt2[i], pp, i, is, sp);
  const PpmRiemannOut r =
      force_hll ? ppm_riemann_hll(st, sc.d[i - 1], sc.d[i], sc.e[i - 1], sc.e[i], sc.u[i - 1],
                                  sc.u[i], sc.v[i - 1], sc.v[i], sc.w[i - 1], sc.w[i], sc.ge[i - 1],
                                  sc.ge[i], sc.diff[i], dx[i], sp)
                : ppm_solve_riemann(st, sc.d[i - 1], sc.d[i], sc.e[i - 1], sc.e[i], sc.u[i - 1],
                                    sc.u[i], sc.v[i - 1], sc.v[i], sc.w[i - 1], sc.w[i],
                                    sc.ge[i - 1], sc.ge[i], sc.diff[i], dx[i], sp);
  sc.df[i] = r.df;
  sc.ef[i] = r.ef;
  sc.uf[i] = r.uf;
  sc.vf[i] = r.vf;
  sc.wf[i] = r.wf;
  sc.gef[i] = r.gef;
  sc.u_adv[i] = r.u_adv;
  sc.col_sl[i] = st.col_scale_l;
  sc.col_sr[i] = st.col_scale_r;
  sc.col_wl[i] = r.col_wl;
  sc.col_wr[i] = r.col_wr;
}

int cpu_run_ppm_line(const PpmGridDesc &gd, const Real *cw_all, const int *colnum_all,
                     const Real *pres_grid, const Real *diff_grid,
                     const PpmSubgridFaceDesc *subfaces, int n_subfaces, int dir, int t1_coord,
                     int t2_coord, PpmSweepParams sp, CpuPpmLineScratch &sc) {
  const int nx = gd.dims[0];
  const int ny = gd.dims[1];
  const int nline = gd.dims[dir];
  const int is = gd.start[dir];
  const int ie = gd.end[dir];
  const Real *dx = cw_all + gd.cw_offset[dir];

  const int t1_axis = (dir + 1) % 3;
  const int t2_axis = (dir + 2) % 3;
  const int u_f = dir_vel_field(gd.fb, dir, 0);
  const int v_f = dir_vel_field(gd.fb, dir, 1);
  const int w_f = dir_vel_field(gd.fb, dir, 2);
  const bool v_on = dir_vel_active(gd.rank, dir, 1) && (v_f >= 0);
  const bool w_on = dir_vel_active(gd.rank, dir, 2) && (w_f >= 0);

  Real *bslab = gd.baryon_slab;
  const std::size_t fstride = gd.baryon_stride;
  const Real *aslab = gd.accel_slab;
  const std::size_t astride = gd.accel_stride;

  const std::size_t stride_dir = axis_stride(dir, nx, ny);
  int base_c[3] = {0, 0, 0};
  base_c[t1_axis] = t1_coord;
  base_c[t2_axis] = t2_coord;
  const std::size_t base_cell = cell_index_3d(base_c[0], base_c[1], base_c[2], nx, ny);

  sc.ensure(static_cast<std::size_t>(nline) + 4);

  const Real *d_src = bslab + static_cast<std::size_t>(gd.fb.dens) * fstride + base_cell;
  const Real *e_src = bslab + static_cast<std::size_t>(gd.fb.te) * fstride + base_cell;
  const Real *u_src = bslab + static_cast<std::size_t>(u_f) * fstride + base_cell;
  const Real *v_src =
      v_on ? (bslab + static_cast<std::size_t>(v_f) * fstride + base_cell) : nullptr;
  const Real *w_src =
      w_on ? (bslab + static_cast<std::size_t>(w_f) * fstride + base_cell) : nullptr;
  const Real *ge_src = (sp.dual_energy == 1 && gd.fb.ge >= 0)
                           ? (bslab + static_cast<std::size_t>(gd.fb.ge) * fstride + base_cell)
                           : nullptr;
  const Real *gr_src = (sp.gravity_on == 1 && aslab != nullptr)
                           ? (aslab + static_cast<std::size_t>(dir) * astride + base_cell)
                           : nullptr;
  const Real *p_src = pres_grid + base_cell;
  const Real *diff_src = (diff_grid != nullptr) ? (diff_grid + base_cell) : nullptr;

  if (stride_dir == 1) {
    const std::size_t nbytes = static_cast<std::size_t>(nline) * sizeof(Real);
    std::memcpy(sc.d, d_src, nbytes);
    std::memcpy(sc.e, e_src, nbytes);
    std::memcpy(sc.p, p_src, nbytes);
    std::memcpy(sc.u, u_src, nbytes);
    if (v_on) {
      std::memcpy(sc.v, v_src, nbytes);
    } else {
      std::fill_n(sc.v, nline, Real(0.0));
    }
    if (w_on) {
      std::memcpy(sc.w, w_src, nbytes);
    } else {
      std::fill_n(sc.w, nline, Real(0.0));
    }
    if (ge_src != nullptr) {
      std::memcpy(sc.ge, ge_src, nbytes);
    } else {
      std::fill_n(sc.ge, nline, Real(0.0));
    }
    if (gr_src != nullptr) {
      std::memcpy(sc.gr, gr_src, nbytes);
    } else {
      std::fill_n(sc.gr, nline, Real(0.0));
    }
    if (diff_src != nullptr) {
      std::memcpy(sc.diff, diff_src, nbytes);
    } else {
      std::fill_n(sc.diff, nline, Real(0.0));
    }
    std::fill_n(sc.flat, nline, Real(0.0));
  } else {
    for (int i = 0; i < nline; ++i) {
      const std::size_t off = static_cast<std::size_t>(i) * stride_dir;
      sc.d[i] = d_src[off];
      sc.e[i] = e_src[off];
      sc.p[i] = p_src[off];
      sc.u[i] = u_src[off];
      sc.v[i] = v_on ? v_src[off] : Real(0.0);
      sc.w[i] = w_on ? w_src[off] : Real(0.0);
      sc.ge[i] = (ge_src != nullptr) ? ge_src[off] : Real(0.0);
      sc.gr[i] = (gr_src != nullptr) ? gr_src[off] : Real(0.0);
      sc.flat[i] = Real(0.0);
      sc.diff[i] = (diff_src != nullptr) ? diff_src[off] : Real(0.0);
    }
  }

  /* 1. calcdiss flattening (diffcoef was precomputed read-only across all pencils) */
  if (sp.ppm_flattening != 0) {
    for (int i = is - 1; i <= ie + 1; ++i) {
      int ism = i, isp = i;
      if (sp.ppm_flattening == 2) {
        const Real dp1 = sc.p[i + 1] - sc.p[i - 1];
        ism = i + ((dp1 >= Real(0.0)) ? 2 : -2);
        isp = i;
      }
      if (sp.ppm_flattening == 3) {
        const Real dp1 = sc.p[i + 1] - sc.p[i - 1];
        ism = i + ((dp1 >= Real(0.0)) ? 2 : -2);
        isp = i - ((dp1 >= Real(0.0)) ? 2 : -2);
      }
      const Real p_is_v = sc.p[ism];
      const PpmFlatTempOut ft = ppm_calcdiss_flattemp_cell(
          sc.d[i - 2], sc.d[i + 2], sc.d[ism], sc.d[isp], sc.p[i - 2], sc.p[i - 1], sc.p[i + 1],
          sc.p[i + 2], p_is_v, sc.p[isp], sc.e[i - 2], sc.e[i - 1], sc.e[i + 1], sc.e[i + 2],
          sc.u[i - 1], sc.u[i + 1], sc.u[ism], sc.u[isp], sp.gamma, sp.tiny_val, sp.ppm_flattening,
          0);
      sc.flattemp[i] = ft.flattemp;
    }
    sc.flattemp[is - 2] = sc.flattemp[is - 1];
    sc.flattemp[ie + 2] = sc.flattemp[ie + 1];
    for (int i = is - 1; i <= ie + 1; ++i) {
      if (sc.p[i + 1] - sc.p[i - 1] < Real(0.0)) {
        sc.flat[i] = enzo::max(sc.flattemp[i], sc.flattemp[i + 1]);
      } else {
        sc.flat[i] = enzo::max(sc.flattemp[i], sc.flattemp[i - 1]);
      }
    }
  }

  /* 2. Interpolation coefficients (fast uniform-dx path avoids ~15 divs/cell on AMR grids) */
  bool uniform_dx = true;
  const Real dx0 = dx[0];
  for (int i = 1; i < nline; ++i) {
    if (dx[i] != dx0) {
      uniform_dx = false;
      break;
    }
  }
  if (uniform_dx) {
    const Real dx2i_u = Real(0.5) / dx0;
    const Real dxdt2_u = Real(0.5) * sp.dt / dx0;
    const int n_coef = ie - is + 5;
    std::fill_n(sc.dx2i + (is - 2), n_coef, dx2i_u);
    std::fill_n(sc.dxdt2 + (is - 2), n_coef, dxdt2_u);
    if (sp.cons_rec == 1) {
      constexpr Real kHalf = Real(0.5);
      constexpr Real kSixth = Real(1.0) / Real(6.0);
      std::fill_n(sc.c1 + (is - 2), n_coef, kHalf);
      std::fill_n(sc.c2 + (is - 2), n_coef, kHalf);
      std::fill_n(sc.c3 + (is - 2), n_coef, kHalf);
      std::fill_n(sc.c4 + (is - 2), n_coef, kHalf);
      std::fill_n(sc.c5 + (is - 2), n_coef, kSixth);
      std::fill_n(sc.c6 + (is - 2), n_coef, -kSixth);
    }
  } else {
    for (int i = is - 2; i <= ie + 2; ++i) {
      const int i_m2 = (i >= 2) ? (i - 2) : 0;
      const int i_p1 = (i + 1 < nline) ? (i + 1) : (nline - 1);
      const PpmInterpCoeff ic =
          ppm_compute_interp_coeff(dx[i_m2], dx[i - 1], dx[i], dx[i_p1], sp.dt);
      sc.c1[i] = ic.c1;
      sc.c2[i] = ic.c2;
      sc.c3[i] = ic.c3;
      sc.c4[i] = ic.c4;
      sc.c5[i] = ic.c5;
      sc.c6[i] = ic.c6;
      sc.dx2i[i] = ic.dx2i;
      sc.dxdt2[i] = ic.dxdt2;
    }
  }

  /* 3. Parabolic reconstruction */
  if (sp.cons_rec == 1) {
    for (int i = is - 2; i <= ie + 2; ++i) {
      const PpmPrimSlope5 sl =
          ppm_char_slope_cell(sc.d[i - 1], sc.d[i], sc.d[i + 1], sc.u[i - 1], sc.u[i], sc.u[i + 1],
                              sc.v[i - 1], sc.v[i], sc.v[i + 1], sc.w[i - 1], sc.w[i], sc.w[i + 1],
                              sc.p[i - 1], sc.p[i], sc.p[i + 1], sc.c1[i], sc.c2[i], sc.dxdt2[i],
                              sp.gamma, sp.tiny_val, sp.pressure_free, sp.pos_rec);
      sc.dd[i] = sl.dd;
      sc.du[i] = sl.du;
      sc.dv[i] = sl.dv;
      sc.dw[i] = sl.dw;
      sc.dp[i] = sl.dp;
    }
    for (int i = is - 1; i <= ie + 1; ++i) {
      const Real fv = sc.flat[i];
      Real dl_v = sc.c3[i] * sc.d[i - 1] + sc.c4[i] * sc.d[i] + sc.c5[i] * sc.dd[i - 1] +
                  sc.c6[i] * sc.dd[i];
      Real dr_v = sc.c3[i + 1] * sc.d[i] + sc.c4[i + 1] * sc.d[i + 1] + sc.c5[i + 1] * sc.dd[i] +
                  sc.c6[i + 1] * sc.dd[i + 1];
      if (sp.ppm_steepening != 0) {
        const Real stv = ppm_steepen_coeff(
            sc.d[i - 2], sc.d[i - 1], sc.d[i], sc.d[i + 1], sc.d[i + 2], sc.p[i - 1], sc.p[i + 1],
            dx[i - 2], dx[i - 1], dx[i], dx[i + 1], dx[i + 2], sp.gamma, sp.tiny_val);
        dl_v = (Real(1.0) - stv) * dl_v + stv * (sc.d[i - 1] + Real(0.5) * sc.dd[i - 1]);
        dr_v = (Real(1.0) - stv) * dr_v + stv * (sc.d[i + 1] - Real(0.5) * sc.dd[i + 1]);
      }
      const PpmParabolaLR dp_lr =
          ppm_mono_flat_check(sc.d[i - 1], sc.d[i], sc.d[i + 1], dl_v, dr_v, sp.ppm_flattening, fv);
      sc.dl[i] = dp_lr.ql;
      sc.dr[i] = dp_lr.qr;

      const PpmInterpCoeff ic0{sc.c1[i], sc.c2[i], sc.c3[i],   sc.c4[i],
                               sc.c5[i], sc.c6[i], sc.dx2i[i], sc.dxdt2[i]};
      const PpmInterpCoeff icp{sc.c1[i + 1], sc.c2[i + 1], sc.c3[i + 1],   sc.c4[i + 1],
                               sc.c5[i + 1], sc.c6[i + 1], sc.dx2i[i + 1], sc.dxdt2[i + 1]};
      const PpmParabolaLR pp_lr =
          reconstruct_cons_parabola(sc.p[i - 1], sc.p[i], sc.p[i + 1], sc.dp[i - 1], sc.dp[i],
                                    sc.dp[i + 1], ic0, icp, sp.ppm_flattening, fv);
      sc.pl[i] = pp_lr.ql;
      sc.pr[i] = pp_lr.qr;

      const PpmParabolaLR up_lr =
          reconstruct_cons_parabola(sc.u[i - 1], sc.u[i], sc.u[i + 1], sc.du[i - 1], sc.du[i],
                                    sc.du[i + 1], ic0, icp, sp.ppm_flattening, fv);
      sc.ul[i] = up_lr.ql;
      sc.ur[i] = up_lr.qr;

      const PpmParabolaLR vp_lr =
          reconstruct_cons_parabola(sc.v[i - 1], sc.v[i], sc.v[i + 1], sc.dv[i - 1], sc.dv[i],
                                    sc.dv[i + 1], ic0, icp, sp.ppm_flattening, fv);
      sc.vl[i] = vp_lr.ql;
      sc.vr[i] = vp_lr.qr;

      const PpmParabolaLR wp_lr =
          reconstruct_cons_parabola(sc.w[i - 1], sc.w[i], sc.w[i + 1], sc.dw[i - 1], sc.dw[i],
                                    sc.dw[i + 1], ic0, icp, sp.ppm_flattening, fv);
      sc.wl[i] = wp_lr.ql;
      sc.wr[i] = wp_lr.qr;
    }
    if (sp.dual_energy == 1) {
      if (uniform_dx) {
        cpu_reconstruct_scalar_line_uniform(sc.ge, sc.col_dq, sc.gel, sc.ger, sc.flat, is, ie,
                                            sp.ppm_flattening);
      } else {
        cpu_reconstruct_scalar_line_general(sc.ge, sc.col_dq, sc.gel, sc.ger, sc.c1, sc.c2, sc.c3,
                                            sc.c4, sc.c5, sc.c6, sc.flat, is, ie,
                                            sp.ppm_flattening);
      }
    } else {
      std::fill_n(sc.gel + (is - 1), ie - is + 3, Real(0.0));
      std::fill_n(sc.ger + (is - 1), ie - is + 3, Real(0.0));
    }
  } else {
    if (uniform_dx) {
      constexpr Real kHalf = Real(0.5);
      constexpr Real kSixth = Real(1.0) / Real(6.0);
      const Real *__restrict__ d_a = sc.d;
      const Real *__restrict__ p_a = sc.p;
      const Real *__restrict__ flat_a = sc.flat;
      Real *__restrict__ dd_a = sc.dd;
      Real *__restrict__ dl_a = sc.dl;
      Real *__restrict__ dr_a = sc.dr;
#ifdef _OPENMP
#pragma omp simd
#endif
      for (int i = is - 2; i <= ie + 2; ++i) {
        dd_a[i] = ppm_monotonized_slope(d_a[i - 1], d_a[i], d_a[i + 1], kHalf, kHalf);
      }
      for (int i = is - 1; i <= ie + 1; ++i) {
        const Real dm1 = d_a[i - 1];
        const Real d0 = d_a[i];
        const Real dp1 = d_a[i + 1];
        Real dl_v = kHalf * (dm1 + d0) + kSixth * (dd_a[i - 1] - dd_a[i]);
        Real dr_v = kHalf * (d0 + dp1) + kSixth * (dd_a[i] - dd_a[i + 1]);
        if (sp.ppm_steepening != 0) {
          const Real stv =
              ppm_steepen_coeff(d_a[i - 2], dm1, d0, dp1, d_a[i + 2], p_a[i - 1], p_a[i + 1], dx0,
                                dx0, dx0, dx0, dx0, sp.gamma, sp.tiny_val);
          dl_v = (Real(1.0) - stv) * dl_v + stv * (dm1 + kHalf * dd_a[i - 1]);
          dr_v = (Real(1.0) - stv) * dr_v + stv * (dp1 - kHalf * dd_a[i + 1]);
        }
        const PpmParabolaLR dp_lr =
            ppm_mono_flat_check(dm1, d0, dp1, dl_v, dr_v, sp.ppm_flattening, flat_a[i]);
        dl_a[i] = dp_lr.ql;
        dr_a[i] = dp_lr.qr;
      }
      cpu_reconstruct_scalar_line_uniform(sc.p, sc.dp, sc.pl, sc.pr, sc.flat, is, ie,
                                          sp.ppm_flattening);
      cpu_reconstruct_scalar_line_uniform(sc.u, sc.du, sc.ul, sc.ur, sc.flat, is, ie,
                                          sp.ppm_flattening);
      cpu_reconstruct_scalar_line_uniform(sc.v, sc.dv, sc.vl, sc.vr, sc.flat, is, ie,
                                          sp.ppm_flattening);
      cpu_reconstruct_scalar_line_uniform(sc.w, sc.dw, sc.wl, sc.wr, sc.flat, is, ie,
                                          sp.ppm_flattening);
      if (sp.dual_energy == 1) {
        cpu_reconstruct_scalar_line_uniform(sc.ge, sc.col_dq, sc.gel, sc.ger, sc.flat, is, ie,
                                            sp.ppm_flattening);
      } else {
        std::fill_n(sc.gel + (is - 1), ie - is + 3, Real(0.0));
        std::fill_n(sc.ger + (is - 1), ie - is + 3, Real(0.0));
      }
    } else {
      const Real *__restrict__ d_a = sc.d;
      const Real *__restrict__ p_a = sc.p;
      const Real *__restrict__ flat_a = sc.flat;
      Real *__restrict__ dd_a = sc.dd;
      Real *__restrict__ dl_a = sc.dl;
      Real *__restrict__ dr_a = sc.dr;
#ifdef _OPENMP
#pragma omp simd
#endif
      for (int i = is - 2; i <= ie + 2; ++i) {
        dd_a[i] = ppm_monotonized_slope(d_a[i - 1], d_a[i], d_a[i + 1], sc.c1[i], sc.c2[i]);
      }
      for (int i = is - 1; i <= ie + 1; ++i) {
        const Real dm1 = d_a[i - 1];
        const Real d0 = d_a[i];
        const Real dp1 = d_a[i + 1];
        Real dl_v = sc.c3[i] * dm1 + sc.c4[i] * d0 + sc.c5[i] * dd_a[i - 1] + sc.c6[i] * dd_a[i];
        Real dr_v = sc.c3[i + 1] * d0 + sc.c4[i + 1] * dp1 + sc.c5[i + 1] * dd_a[i] +
                    sc.c6[i + 1] * dd_a[i + 1];
        if (sp.ppm_steepening != 0) {
          const Real stv = ppm_steepen_coeff(d_a[i - 2], dm1, d0, dp1, d_a[i + 2], p_a[i - 1],
                                             p_a[i + 1], dx[i - 2], dx[i - 1], dx[i], dx[i + 1],
                                             dx[i + 2], sp.gamma, sp.tiny_val);
          dl_v = (Real(1.0) - stv) * dl_v + stv * (dm1 + Real(0.5) * dd_a[i - 1]);
          dr_v = (Real(1.0) - stv) * dr_v + stv * (dp1 - Real(0.5) * dd_a[i + 1]);
        }
        const PpmParabolaLR dp_lr =
            ppm_mono_flat_check(dm1, d0, dp1, dl_v, dr_v, sp.ppm_flattening, flat_a[i]);
        dl_a[i] = dp_lr.ql;
        dr_a[i] = dp_lr.qr;
      }
      cpu_reconstruct_scalar_line_general(sc.p, sc.dp, sc.pl, sc.pr, sc.c1, sc.c2, sc.c3, sc.c4,
                                          sc.c5, sc.c6, sc.flat, is, ie, sp.ppm_flattening);
      cpu_reconstruct_scalar_line_general(sc.u, sc.du, sc.ul, sc.ur, sc.c1, sc.c2, sc.c3, sc.c4,
                                          sc.c5, sc.c6, sc.flat, is, ie, sp.ppm_flattening);
      cpu_reconstruct_scalar_line_general(sc.v, sc.dv, sc.vl, sc.vr, sc.c1, sc.c2, sc.c3, sc.c4,
                                          sc.c5, sc.c6, sc.flat, is, ie, sp.ppm_flattening);
      cpu_reconstruct_scalar_line_general(sc.w, sc.dw, sc.wl, sc.wr, sc.c1, sc.c2, sc.c3, sc.c4,
                                          sc.c5, sc.c6, sc.flat, is, ie, sp.ppm_flattening);
      if (sp.dual_energy == 1) {
        cpu_reconstruct_scalar_line_general(sc.ge, sc.col_dq, sc.gel, sc.ger, sc.c1, sc.c2, sc.c3,
                                            sc.c4, sc.c5, sc.c6, sc.flat, is, ie,
                                            sp.ppm_flattening);
      } else {
        std::fill_n(sc.gel + (is - 1), ie - is + 3, Real(0.0));
        std::fill_n(sc.ger + (is - 1), ie - is + 3, Real(0.0));
      }
    }
  }

  /* 4. Interface states + Riemann solver */
  for (int i = is; i <= ie + 1; ++i) {
    cpu_eval_interface_riemann(sc, dx, i, is, sp, false);
  }

  /* 4b. RiemannSolverFallback to HLL if any active cell yields dnu <= 0 */
  if (sp.riemann_fallback != 0 && sp.riemann_solver != kPpmRiemannHLL) {
    for (int i = is; i <= ie; ++i) {
      if (sc.d[i] + sc.df[i] - sc.df[i + 1] <= Real(0.0) || sc.e[i] < Real(0.0)) {
        for (int fi = i; fi <= i + 1; ++fi) {
          cpu_eval_interface_riemann(sc, dx, fi, is, sp, true);
        }
      }
    }
  }

  /* Precompute subgrid faces intersecting this (t1, t2) pencil ONCE across all colours + hydro! */
  const int c_idim = (dir == 1) ? t2_coord : t1_coord;
  const int c_jdim = (dir == 1) ? t1_coord : t2_coord;
  int hit_sf_idx[32];
  std::size_t hit_sf_foff[32];
  int n_hit_sf = 0;
  bool hit_sf_overflow = false;
  for (int s = 0; s < n_subfaces; ++s) {
    const PpmSubgridFaceDesc &sf = subfaces[s];
    if (c_idim >= sf.fistart && c_idim <= sf.fiend && c_jdim >= sf.fjstart && c_jdim <= sf.fjend) {
      if (n_hit_sf < 32) {
        const std::size_t nfi = static_cast<std::size_t>(sf.fiend - sf.fistart + 1);
        hit_sf_idx[n_hit_sf] = s;
        hit_sf_foff[n_hit_sf] = static_cast<std::size_t>(c_idim - sf.fistart) +
                                static_cast<std::size_t>(c_jdim - sf.fjstart) * nfi;
        ++n_hit_sf;
      } else {
        hit_sf_overflow = true;
        break;
      }
    }
  }

  /* 5. Passive colour advection + SubgridFluxes colour save (before u/d/p are overwritten).
     Hoist sound speed and characteristic CFL fractions out of the per-colour loop so
     sqrt/div run once per cell instead of once per colour field (10-15x fewer sqrt/div!). */
  if (gd.ncolors > 0) {
    const Real *__restrict__ p_a = sc.p;
    const Real *__restrict__ d_a = sc.d;
    const Real *__restrict__ u_a = sc.u;
    const Real *__restrict__ dx2i_a = sc.dx2i;
    Real *__restrict__ cs_a = sc.col_cs;
    Real *__restrict__ cfl_l_a = sc.col_cfl_l;
    Real *__restrict__ cfl_r_a = sc.col_cfl_r;
    if (sp.pressure_free == 1) {
      std::fill_n(cs_a + (is - 1), ie - is + 3, sp.tiny_val);
    } else {
#ifdef _OPENMP
#pragma omp simd
#endif
      for (int i = is - 1; i <= ie + 1; ++i) {
        cs_a[i] = enzo::sqrt(sp.gamma * p_a[i] / d_a[i]);
      }
    }
#ifdef _OPENMP
#pragma omp simd
#endif
    for (int i = is; i <= ie + 1; ++i) {
      const Real cs_m = cs_a[i - 1];
      const Real cs_p = cs_a[i];
      cfl_l_a[i] = (u_a[i - 1] <= Real(0.0))
                       ? (enzo::max(Real(0.0), sp.dt * (u_a[i - 1] + cs_m)) * dx2i_a[i - 1])
                       : (sp.dt * u_a[i - 1] * dx2i_a[i - 1]);
      cfl_r_a[i] = (u_a[i] >= Real(0.0))
                       ? (enzo::max(Real(0.0), -sp.dt * (u_a[i] - cs_p)) * dx2i_a[i])
                       : (sp.dt * u_a[i] * dx2i_a[i]);
    }
  }
  const Real *__restrict__ u_c_a = sc.u;
  const Real *__restrict__ cfl_l_c = sc.col_cfl_l;
  const Real *__restrict__ cfl_r_c = sc.col_cfl_r;
  const Real *__restrict__ col_sl_c = sc.col_sl;
  const Real *__restrict__ col_sr_c = sc.col_sr;
  const Real *__restrict__ col_wl_c = sc.col_wl;
  const Real *__restrict__ col_wr_c = sc.col_wr;
  Real *__restrict__ coll_c = sc.coll;
  Real *__restrict__ colr_c = sc.colr;
  Real *__restrict__ colf_c = sc.colf;
  Real *__restrict__ coldq_c = sc.col_dq;
  for (int c = 0; c < gd.ncolors; ++c) {
    const int cf = colnum_all[gd.color_offset + c];
    Real *c_ptr = bslab + static_cast<std::size_t>(cf) * fstride + base_cell;
    const Real *__restrict__ col_in = nullptr;
    if (stride_dir == 1) {
      col_in = c_ptr;
    } else {
      for (int i = 0; i < nline; ++i) {
        sc.col[i] = c_ptr[static_cast<std::size_t>(i) * stride_dir];
      }
      col_in = sc.col;
    }
    if (uniform_dx) {
      cpu_reconstruct_scalar_line_uniform(col_in, coldq_c, coll_c, colr_c, sc.flat, is, ie,
                                          sp.ppm_flattening);
    } else {
      cpu_reconstruct_scalar_line_general(col_in, coldq_c, coll_c, colr_c, sc.c1, sc.c2, sc.c3,
                                          sc.c4, sc.c5, sc.c6, sc.flat, is, ie, sp.ppm_flattening);
    }
#ifdef _OPENMP
#pragma omp simd
#endif
    for (int i = is; i <= ie + 1; ++i) {
      const Real col_l_avg =
          ppm_char_avg_left(col_in[i - 1], coll_c[i - 1], colr_c[i - 1], cfl_l_c[i]);
      const Real col_r_avg =
          (u_c_a[i] >= Real(0.0))
              ? ppm_char_avg_right_pos(col_in[i], coll_c[i], colr_c[i], cfl_r_c[i])
              : ppm_char_avg_right(col_in[i], coll_c[i], colr_c[i], cfl_r_c[i]);
      const Real colls_v = enzo::max(col_l_avg * col_sl_c[i], sp.color_floor_val);
      const Real colrs_v = enzo::max(col_r_avg * col_sr_c[i], sp.color_floor_val);
      colf_c[i] = col_wl_c[i] * colls_v + col_wr_c[i] * colrs_v;
    }
    if (stride_dir == 1) {
      Real *__restrict__ c_dst = c_ptr;
#ifdef _OPENMP
#pragma omp simd
#endif
      for (int i = is; i <= ie; ++i) {
        c_dst[i] = enzo::max(c_dst[i] + (colf_c[i] - colf_c[i + 1]), sp.min_color_val);
      }
    } else {
      for (int i = is; i <= ie; ++i) {
        const Real cn = enzo::max(col_in[i] + (colf_c[i] - colf_c[i + 1]), sp.min_color_val);
        c_ptr[static_cast<std::size_t>(i) * stride_dir] = cn;
      }
    }
    /* SubgridFluxes colour save on host */
    if (!hit_sf_overflow) {
      for (int hi = 0; hi < n_hit_sf; ++hi) {
        const PpmSubgridFaceDesc &sf = subfaces[hit_sf_idx[hi]];
        const std::size_t foff = hit_sf_foff[hi];
        const std::size_t base_l = sf.dim_offset + static_cast<std::size_t>(cf) * sf.face_size;
        const std::size_t base_r = base_l + static_cast<std::size_t>(sf.nfields) * sf.face_size;
        sf.h_flux_slab[base_l + foff] = colf_c[sf.lface];
        sf.h_flux_slab[base_r + foff] = colf_c[sf.rface];
      }
    } else {
      for (int s = 0; s < n_subfaces; ++s) {
        const PpmSubgridFaceDesc &sf = subfaces[s];
        if (c_idim >= sf.fistart && c_idim <= sf.fiend && c_jdim >= sf.fjstart &&
            c_jdim <= sf.fjend) {
          const std::size_t nfi = static_cast<std::size_t>(sf.fiend - sf.fistart + 1);
          const std::size_t foff = static_cast<std::size_t>(c_idim - sf.fistart) +
                                   static_cast<std::size_t>(c_jdim - sf.fjstart) * nfi;
          const std::size_t base_l = sf.dim_offset + static_cast<std::size_t>(cf) * sf.face_size;
          const std::size_t base_r = base_l + static_cast<std::size_t>(sf.nfields) * sf.face_size;
          sf.h_flux_slab[base_l + foff] = colf_c[sf.lface];
          sf.h_flux_slab[base_r + foff] = colf_c[sf.rface];
        }
      }
    }
  }

  /* 6. Conservative Eulerian update */
  std::int32_t line_err = 0;
  for (int i = is; i <= ie; ++i) {
    const PpmCellUpdateOut upd = ppm_euler_update_cell(
        sc.d[i], sc.e[i], sc.u[i], sc.v[i], sc.w[i], sc.ge[i], sc.gr[i], dx[i], sc.df[i],
        sc.df[i + 1], sc.ef[i], sc.ef[i + 1], sc.uf[i], sc.uf[i + 1], sc.vf[i], sc.vf[i + 1],
        sc.wf[i], sc.wf[i + 1], sc.gef[i], sc.gef[i + 1], sc.u_adv[i], sc.u_adv[i + 1], sp);
    if (upd.err != 0) {
      line_err = upd.err;
    }
    sc.d[i] = upd.d;
    sc.e[i] = upd.e;
    sc.u[i] = upd.u;
    sc.v[i] = upd.v;
    sc.w[i] = upd.w;
    sc.ge[i] = upd.ge;
  }

  /* 7. Dual-energy sync (pgas2d_dual over [is - 3, ie + 3]) */
  if (sp.dual_energy == 1) {
    const int i_lo = enzo::max(int(0), is - 3);
    const int i_hi = enzo::min(nline - 1, ie + 3);
    for (int i = i_lo; i <= i_hi; ++i) {
      sc.de_prod[i] = sc.d[i] * sc.e[i];
    }
    for (int i = i_lo; i <= i_hi; ++i) {
      const int im1 = (i > i_lo) ? (i - 1) : i_lo;
      const int ip1 = (i < i_hi) ? (i + 1) : i_hi;
      const PpmDualSyncOut ds =
          ppm_dual_energy_sync_cell(sc.d[i], sc.e[i], sc.ge[i], sc.u[i], sc.v[i], sc.w[i],
                                    sc.de_prod[im1], sc.de_prod[ip1], sp);
      sc.e[i] = ds.e;
      sc.ge[i] = ds.ge;
    }
  }

  /* 8. Scatter updated fields back to BaryonSlab (including [is-3..ie+3] for e, ge) */
  Real *d_dst = bslab + static_cast<std::size_t>(gd.fb.dens) * fstride + base_cell;
  Real *e_dst = bslab + static_cast<std::size_t>(gd.fb.te) * fstride + base_cell;
  Real *u_dst = bslab + static_cast<std::size_t>(u_f) * fstride + base_cell;
  Real *v_dst = v_on ? (bslab + static_cast<std::size_t>(v_f) * fstride + base_cell) : nullptr;
  Real *w_dst = w_on ? (bslab + static_cast<std::size_t>(w_f) * fstride + base_cell) : nullptr;
  Real *ge_dst = (sp.dual_energy == 1 && gd.fb.ge >= 0)
                     ? (bslab + static_cast<std::size_t>(gd.fb.ge) * fstride + base_cell)
                     : nullptr;

  const int w_lo = (sp.dual_energy == 1) ? enzo::max(int(0), is - 3) : is;
  const int w_hi = (sp.dual_energy == 1) ? enzo::min(nline - 1, ie + 3) : ie;
  for (int i = w_lo; i <= w_hi; ++i) {
    const std::size_t off = static_cast<std::size_t>(i) * stride_dir;
    e_dst[off] = sc.e[i];
    if (ge_dst != nullptr) {
      ge_dst[off] = sc.ge[i];
    }
    if (i >= is && i <= ie) {
      d_dst[off] = sc.d[i];
      u_dst[off] = sc.u[i];
      if (v_dst != nullptr) {
        v_dst[off] = sc.v[i];
      }
      if (w_dst != nullptr) {
        w_dst[off] = sc.w[i];
      }
    }
  }

  /* 8b. Save active-bounding interface density fluxes for Monte Carlo tracers. */
  if (gd.mctp_mass_flux[dir] != nullptr) {
    const int t1_ax = (dir == 0) ? 1 : ((dir == 1) ? 2 : 0);
    const int t2_ax = (dir == 0) ? 2 : ((dir == 1) ? 0 : 1);
    const bool t1_ok =
        (t1_ax >= gd.rank) || (t1_coord >= gd.start[t1_ax] && t1_coord <= gd.end[t1_ax]);
    const bool t2_ok =
        (t2_ax >= gd.rank) || (t2_coord >= gd.start[t2_ax] && t2_coord <= gd.end[t2_ax]);
    if (t1_ok && t2_ok) {
      Real *mf_dst = gd.mctp_mass_flux[dir] + base_cell;
      for (int i = is; i <= ie + 1; ++i) {
        mf_dst[static_cast<std::size_t>(i) * stride_dir] = sc.df[i];
      }
    }
  }

  /* 9. SubgridFluxes hydro save on host */
  if (n_subfaces > 0) {
    const int c_idim = (dir == 0) ? t1_coord : ((dir == 1) ? t2_coord : t1_coord);
    const int c_jdim = (dir == 0) ? t2_coord : ((dir == 1) ? t1_coord : t2_coord);
    for (int s = 0; s < n_subfaces; ++s) {
      const PpmSubgridFaceDesc &sf = subfaces[s];
      if (c_idim >= sf.fistart && c_idim <= sf.fiend && c_jdim >= sf.fjstart &&
          c_jdim <= sf.fjend) {
        const std::size_t nfi = static_cast<std::size_t>(sf.fiend - sf.fistart + 1);
        const std::size_t foff = static_cast<std::size_t>(c_idim - sf.fistart) +
                                 static_cast<std::size_t>(c_jdim - sf.fjstart) * nfi;
        const std::size_t l_stride = sf.face_size;
        const std::size_t r_off = static_cast<std::size_t>(sf.nfields) * sf.face_size;
        auto write_f = [&](int field_idx, Real lf_v, Real rf_v) {
          const std::size_t b =
              sf.dim_offset + static_cast<std::size_t>(field_idx) * l_stride + foff;
          sf.h_flux_slab[b] = lf_v;
          sf.h_flux_slab[b + r_off] = rf_v;
        };
        write_f(gd.fb.dens, sc.df[sf.lface], sc.df[sf.rface]);
        write_f(gd.fb.te, sc.ef[sf.lface], sc.ef[sf.rface]);
        for (int axis = 0; axis < 3; ++axis) {
          const int comp = (axis - dir + 3) % 3;
          if (comp == 0 || gd.active[axis] > 1) {
            const Real *f_arr = (comp == 0) ? sc.uf : ((comp == 1) ? sc.vf : sc.wf);
            const int v_f = dir_vel_field(gd.fb, dir, comp);
            write_f(v_f, f_arr[sf.lface], f_arr[sf.rface]);
          }
        }
        if (sp.dual_energy == 1) {
          write_f(gd.fb.ge, sc.gef[sf.lface], sc.gef[sf.rface]);
        }
      }
    }
  }

  return (line_err != 0) ? FAIL : SUCCESS;
}

}  // namespace

bool ForceLegacyFortranPPM() noexcept {
  return legacy_fortran_flag();
}

void SetForceLegacyFortranPPM(bool force) noexcept {
  legacy_fortran_flag() = force;
}

}  // namespace enzo::ppm

int grid::SolvePPM_DE_SingleSource(int CycleNumber, int NumberOfSubgrids, fluxes *SubgridFluxes[],
                                   Real *CellWidthTemp[], std::int64_t GridGlobalStart[],
                                   int GravityOn, int NumberOfColours, int colnum[],
                                   Real MinimumSupportEnergyCoefficient) {
  grid *g_ptr = this;
  const std::int64_t *ggs_ptr = GridGlobalStart;
  const Real *const *cw_ptr = CellWidthTemp;
  const int *col_ptr = colnum;
  fluxes *const *sf_ptr = SubgridFluxes;
  return grid::SolvePPM_DE_Batch(&g_ptr, 1, CycleNumber, &NumberOfSubgrids, &sf_ptr, &ggs_ptr,
                                 &cw_ptr, &GravityOn, &NumberOfColours, &col_ptr,
                                 &MinimumSupportEnergyCoefficient);
}

namespace {

int solve_ppm_de_batch_chunk(grid *const *Grids, int NumberOfGrids, int CycleNumber,
                             const int *NumberOfSubgridsPerGrid,
                             fluxes *const *const *SubgridFluxesPerGrid,
                             const std::int64_t *const *GridGlobalStartPerGrid,
                             const Real *const *const *CellWidthTempPerGrid,
                             const int *GravityOnPerGrid, const int *NumberOfColoursPerGrid,
                             const int *const *ColnumPerGrid, const Real *MinSupportCoeffPerGrid) {
  return grid::SolvePPM_DE_Batch(Grids, NumberOfGrids, CycleNumber, NumberOfSubgridsPerGrid,
                                 SubgridFluxesPerGrid, GridGlobalStartPerGrid, CellWidthTempPerGrid,
                                 GravityOnPerGrid, NumberOfColoursPerGrid, ColnumPerGrid,
                                 MinSupportCoeffPerGrid);
}

}  // namespace

int grid::SolvePPM_DE_Batch(grid *const *Grids, int NumberOfGrids, int CycleNumber,
                            const int *NumberOfSubgridsPerGrid,
                            fluxes *const *const *SubgridFluxesPerGrid,
                            const std::int64_t *const *GridGlobalStartPerGrid,
                            const Real *const *const *CellWidthTempPerGrid,
                            const int *GravityOnPerGrid, const int *NumberOfColoursPerGrid,
                            const int *const *ColnumPerGrid, const Real *MinSupportCoeffPerGrid) {
  using namespace enzo::ppm;
  if (NumberOfGrids <= 0 || Grids == nullptr) {
    return SUCCESS;
  }

  const bool use_gpu = enzo::target::gpu_active();
  if (use_gpu && NumberOfGrids > 1) {
    // Bound transient GPU PPM workspace (d_ws + d_col_ws) so large AMR levels never spill
    // into CUDA managed-memory fallback or trigger VRAM pressure evictions, while keeping
    // color_chunk == max_ncolors so fused color post-update kernels stay active.
    constexpr std::size_t kMaxWsBytes = std::size_t(768) * 1024u * 1024u;
    constexpr std::size_t kMaxColBytes = std::size_t(512) * 1024u * 1024u;
    std::size_t ws_budget = kMaxWsBytes;
    std::size_t col_budget = kMaxColBytes;
    std::size_t free_vram = 0;
    std::size_t total_vram = 0;
    if (enzo::device_pool::query_vram_info(&free_vram, &total_vram) && free_vram > 0) {
      const std::size_t avail_ws = free_vram / 3u;
      if (avail_ws < ws_budget) {
        ws_budget = enzo::max<std::size_t>(std::size_t(128) * 1024u * 1024u, avail_ws);
      }
      const std::size_t avail_col = free_vram / 4u;
      if (avail_col < col_budget) {
        col_budget = enzo::max<std::size_t>(std::size_t(128) * 1024u * 1024u, avail_col);
      }
    }
    const std::size_t ws_cell_cap =
        enzo::max<std::size_t>(1, ws_budget / (kWsTotalFields * sizeof(Real)));

    int max_cols_all = 0;
    std::size_t all_cells = 0;
    for (int gidx = 0; gidx < NumberOfGrids; ++gidx) {
      grid *g = Grids[gidx];
      if (g == nullptr || g->ProcessorNumber != MyProcessorNumber || g->NumberOfBaryonFields <= 0) {
        continue;
      }
      std::size_t gc = 1;
      for (int d = 0; d < g->GridRank; ++d) {
        gc *= static_cast<std::size_t>(g->GridDimension[d]);
      }
      all_cells += gc;
      const int nc = (NumberOfColoursPerGrid != nullptr) ? NumberOfColoursPerGrid[gidx] : 0;
      if (nc > max_cols_all) {
        max_cols_all = nc;
      }
    }
    std::size_t chunk_cell_cap = ws_cell_cap;
    if (max_cols_all > 4) {
      const std::size_t col_cell_cap = enzo::max<std::size_t>(
          1, col_budget / (static_cast<std::size_t>(max_cols_all) * sizeof(Real)));
      chunk_cell_cap = enzo::min<std::size_t>(chunk_cell_cap, col_cell_cap);
    }

    if (all_cells > chunk_cell_cap) {
      int start = 0;
      while (start < NumberOfGrids) {
        std::size_t chunk_cells = 0;
        int end = start;
        while (end < NumberOfGrids) {
          grid *g = Grids[end];
          std::size_t gc = 0;
          if (g != nullptr && g->ProcessorNumber == MyProcessorNumber &&
              g->NumberOfBaryonFields > 0) {
            gc = 1;
            for (int d = 0; d < g->GridRank; ++d) {
              gc *= static_cast<std::size_t>(g->GridDimension[d]);
            }
          }
          if (end > start && chunk_cells + gc > chunk_cell_cap) {
            break;
          }
          chunk_cells += gc;
          ++end;
        }
        const int n_chunk = end - start;
        if (start == 0 && n_chunk == NumberOfGrids) {
          break;
        }
        if (solve_ppm_de_batch_chunk(
                Grids + start, n_chunk, CycleNumber,
                (NumberOfSubgridsPerGrid != nullptr) ? (NumberOfSubgridsPerGrid + start) : nullptr,
                (SubgridFluxesPerGrid != nullptr) ? (SubgridFluxesPerGrid + start) : nullptr,
                (GridGlobalStartPerGrid != nullptr) ? (GridGlobalStartPerGrid + start) : nullptr,
                (CellWidthTempPerGrid != nullptr) ? (CellWidthTempPerGrid + start) : nullptr,
                (GravityOnPerGrid != nullptr) ? (GravityOnPerGrid + start) : nullptr,
                (NumberOfColoursPerGrid != nullptr) ? (NumberOfColoursPerGrid + start) : nullptr,
                (ColnumPerGrid != nullptr) ? (ColnumPerGrid + start) : nullptr,
                (MinSupportCoeffPerGrid != nullptr) ? (MinSupportCoeffPerGrid + start) : nullptr) ==
            FAIL) {
          return FAIL;
        }
        start = end;
      }
      if (start >= NumberOfGrids) {
        return SUCCESS;
      }
    }
  }
  int batch_ppm_diff = 0;
  int batch_ppm_flat = 0;
  int batch_ppm_steep = 0;
  for (int gidx = 0; gidx < NumberOfGrids; ++gidx) {
    if (Grids[gidx] != nullptr) {
      batch_ppm_diff = Grids[gidx]->PPMDiffusionParameter;
      batch_ppm_flat = Grids[gidx]->PPMFlatteningParameter;
      batch_ppm_steep = Grids[gidx]->PPMSteepeningParameter;
      break;
    }
  }
  const PpmSweepParams base_sp =
      build_base_sweep_params(batch_ppm_diff, batch_ppm_flat, batch_ppm_steep);

  /* 1. Build per-grid descriptors, flattened CellWidth/colnum/subgrid face lists */
  thread_local std::vector<PpmGridDesc> h_descs;
  thread_local std::vector<grid *> active_grids;
  thread_local std::vector<std::size_t> h_cell_offsets;
  thread_local std::vector<Real> h_cw_all;
  thread_local std::vector<int> h_colnum_all;
  thread_local std::vector<PpmSubgridFaceDesc> h_subfaces[MAX_DIMENSION];
  thread_local std::vector<std::size_t> h_subface_elem_offsets[MAX_DIMENSION];
  h_descs.clear();
  active_grids.clear();
  h_cell_offsets.clear();
  h_cw_all.clear();
  h_colnum_all.clear();
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    h_subfaces[d].clear();
    h_subface_elem_offsets[d].clear();
  }

  h_descs.reserve(static_cast<std::size_t>(NumberOfGrids));
  active_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
  h_cell_offsets.reserve(static_cast<std::size_t>(NumberOfGrids) + 1);
  h_cell_offsets.push_back(0);
  h_cw_all.reserve(static_cast<std::size_t>(NumberOfGrids) * 64u);
  h_colnum_all.reserve(static_cast<std::size_t>(NumberOfGrids) * 24u);

  std::size_t total_cells = 0;
  int max_rank = 1;
  int max_ncolors = 0;
  bool any_active_dir[MAX_DIMENSION] = {false, false, false};

  // Cache field indices and CGS units across uniform-field/same-time grids in the batch
  // (avoids 4,673x redundant linear FieldType scans and GetUnits calls per L1 step).
  bool have_cached_fields = false;
  int cached_nbf = -1;
  int cached_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  int c_DensNum = -1, c_GENum = -1, c_Vel1Num = -1, c_Vel2Num = -1, c_Vel3Num = -1, c_TENum = -1;
  int c_B1Num = -1, c_B2Num = -1, c_B3Num = -1, c_PhiNum = -1, c_CRNum = -1;
  int c_DeNum = -1, c_HINum = -1, c_HIINum = -1, c_HeINum = -1, c_HeIINum = -1, c_HeIIINum = -1;
  int c_HMNum = -1, c_H2INum = -1, c_H2IINum = -1, c_DINum = -1, c_DIINum = -1, c_HDINum = -1;

  bool have_cached_units = false;
  FLOAT cached_units_time = FLOAT(0.0);
  Real c_DensityUnits = 1, c_LengthUnits = 1, c_TemperatureUnits = 1, c_TimeUnits = 1,
       c_VelocityUnits = 1;

  for (int gidx = 0; gidx < NumberOfGrids; ++gidx) {
    grid *g = Grids[gidx];
    if (g == nullptr || g->ProcessorNumber != MyProcessorNumber || g->NumberOfBaryonFields <= 0) {
      continue;
    }

    const bool fields_match = have_cached_fields && g->NumberOfBaryonFields == cached_nbf &&
                              std::memcmp(g->FieldType, cached_ft,
                                          static_cast<std::size_t>(cached_nbf) * sizeof(int)) == 0;
    if (!fields_match) {
      c_DensNum = c_GENum = c_Vel1Num = c_Vel2Num = c_Vel3Num = c_TENum = -1;
      c_B1Num = c_B2Num = c_B3Num = c_PhiNum = c_CRNum = -1;
      if (g->IdentifyPhysicalQuantities(c_DensNum, c_GENum, c_Vel1Num, c_Vel2Num, c_Vel3Num,
                                        c_TENum, c_B1Num, c_B2Num, c_B3Num, c_PhiNum,
                                        c_CRNum) == FAIL) {
        ENZO_FAIL("SolvePPM_DE_Batch: IdentifyPhysicalQuantities failed.\n");
      }
      c_DeNum = c_HINum = c_HIINum = c_HeINum = c_HeIINum = c_HeIIINum = -1;
      c_HMNum = c_H2INum = c_H2IINum = c_DINum = c_DIINum = c_HDINum = -1;
      if (MultiSpecies > 1) {
        if (g->IdentifySpeciesFields(c_DeNum, c_HINum, c_HIINum, c_HeINum, c_HeIINum, c_HeIIINum,
                                     c_HMNum, c_H2INum, c_H2IINum, c_DINum, c_DIINum,
                                     c_HDINum) == FAIL) {
          ENZO_FAIL("SolvePPM_DE_Batch: IdentifySpeciesFields failed.\n");
        }
      }
      cached_nbf = g->NumberOfBaryonFields;
      std::memcpy(cached_ft, g->FieldType, static_cast<std::size_t>(cached_nbf) * sizeof(int));
      have_cached_fields = true;
    }
    const int DensNum = c_DensNum, GENum = c_GENum, Vel1Num = c_Vel1Num, Vel2Num = c_Vel2Num,
              Vel3Num = c_Vel3Num, TENum = c_TENum;
    const int B1Num = c_B1Num, B2Num = c_B2Num, B3Num = c_B3Num, CRNum = c_CRNum;
    const int DeNum = c_DeNum, HINum = c_HINum, HIINum = c_HIINum, HeINum = c_HeINum,
              HeIINum = c_HeIINum, HeIIINum = c_HeIIINum, H2INum = c_H2INum, H2IINum = c_H2IINum;

    if (MultiSpecies > 1 || EOSType > 0) {
      if (!have_cached_units || g->Time != cached_units_time) {
        if (GetUnits(&c_DensityUnits, &c_LengthUnits, &c_TemperatureUnits, &c_TimeUnits,
                     &c_VelocityUnits, g->Time) == FAIL) {
          ENZO_FAIL("SolvePPM_DE_Batch: GetUnits failed.\n");
        }
        cached_units_time = g->Time;
        have_cached_units = true;
      }
    }
    const Real DensityUnits = c_DensityUnits, TemperatureUnits = c_TemperatureUnits,
               VelocityUnits = c_VelocityUnits;

    const int grav_on = (GravityOnPerGrid != nullptr) ? GravityOnPerGrid[gidx] : 0;
    const bool has_accel = (grav_on != 0 && g->AccelerationField[0] != nullptr);
    if (use_gpu) {
      g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      if (has_accel) {
        g->RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
      }
    } else {
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      if (has_accel) {
        g->RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
      }
    }

    PpmGridDesc gd{};
    gd.baryon_slab = use_gpu ? g->GetDeviceBaryonSlab() : g->BaryonSlab_;
    gd.baryon_stride = static_cast<std::size_t>(g->GetBaryonFieldStride());
    gd.accel_slab = has_accel ? (use_gpu ? g->GetDeviceAccelSlab() : g->AccelSlab_) : nullptr;
    gd.accel_stride = has_accel ? static_cast<std::size_t>(g->GetAccelFieldStride()) : 0;
    gd.rank = g->GridRank;
    gd.gravity_on = has_accel ? 1 : 0;
    gd.dt = g->dtFixed;
    if (gd.rank > max_rank) {
      max_rank = gd.rank;
    }

    std::size_t gcells = 1;
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      gd.dims[d] = (d < g->GridRank) ? g->GridDimension[d] : 1;
      gd.start[d] = (d < g->GridRank) ? g->GridStartIndex[d] : 0;
      gd.end[d] = (d < g->GridRank) ? g->GridEndIndex[d] : 0;
      gd.active[d] = gd.end[d] - gd.start[d] + 1;
      if (gd.active[d] > 1 && d < g->GridRank) {
        any_active_dir[d] = true;
      }
      gcells *= static_cast<std::size_t>(gd.dims[d]);
      gd.cw_offset[d] = h_cw_all.size();
      const Real cw0 = CellWidthTempPerGrid[gidx][d][0];
      bool is_unif = true;
      for (int k = 0; k < gd.dims[d]; ++k) {
        const Real cwk = CellWidthTempPerGrid[gidx][d][k];
        if (cwk != cw0) {
          is_unif = false;
        }
        h_cw_all.push_back(cwk);
      }
      gd.uniform_dx[d] = is_unif ? 1 : 0;
    }
    gd.cell_offset = total_cells;
    gd.total_cells = gcells;
    total_cells += gcells;

    if (MCTracerParams.Enabled) {
      auto &mctp_store = enzo::mctp::RankMCTracerStore::instance();
      for (int d = 0; d < gd.rank && d < MAX_DIMENSION; ++d) {
        if (gd.active[d] > 1) {
          gd.mctp_mass_flux[d] =
              use_gpu ? mctp_store.prepare_grid_mass_flux_device(g, d, /*zero_init=*/false)
                      : mctp_store.prepare_grid_mass_flux_host(g, d, /*zero_init=*/false);
        }
      }
    }

    gd.fb.dens = DensNum;
    gd.fb.ge = GENum;
    gd.fb.te = TENum;
    gd.fb.vel1 = Vel1Num;
    gd.fb.vel2 = Vel2Num;
    gd.fb.vel3 = Vel3Num;
    gd.fb.b1 = B1Num;
    gd.fb.b2 = B2Num;
    gd.fb.b3 = B3Num;
    gd.fb.cr = CRNum;
    gd.fb.de = DeNum;
    gd.fb.hi = HINum;
    gd.fb.hii = HIINum;
    gd.fb.hei = HeINum;
    gd.fb.heii = HeIINum;
    gd.fb.heiii = HeIIINum;
    gd.fb.h2i = H2INum;
    gd.fb.h2ii = H2IINum;

    const Real min_sup =
        (MinSupportCoeffPerGrid != nullptr) ? MinSupportCoeffPerGrid[gidx] : Real(0.0);
    gd.eos_p = enzo::eos::make_cell_eos_params_with_units(
        g->GridRank, static_cast<double>(DensityUnits), static_cast<double>(VelocityUnits),
        TemperatureUnits, min_sup, CRModel);

    const int nc = (NumberOfColoursPerGrid != nullptr) ? NumberOfColoursPerGrid[gidx] : 0;
    gd.ncolors = nc;
    gd.color_offset = static_cast<int>(h_colnum_all.size());
    for (int c = 0; c < nc; ++c) {
      h_colnum_all.push_back(ColnumPerGrid[gidx][c]);
    }
    if (nc > max_ncolors) {
      max_ncolors = nc;
    }

    const int local_g_idx = static_cast<int>(h_descs.size());
    const int nsub = (NumberOfSubgridsPerGrid != nullptr) ? NumberOfSubgridsPerGrid[gidx] : 0;
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      gd.subgrid_offset[d] = static_cast<int>(h_subfaces[d].size());
      gd.subgrid_count[d] = 0;
    }
    for (int s = 0; s < nsub; ++s) {
      fluxes *sf = SubgridFluxesPerGrid[gidx][s];
      if (sf == nullptr) {
        continue;
      }
      if (sf->FluxHostSlab == nullptr && sf->FluxDeviceSlab == nullptr) {
        AllocateFluxesSlab(sf, g->GridRank, g->NumberOfBaryonFields, true, use_gpu);
      }
      if (use_gpu) {
        RequireFluxesOnDevice(sf, g->GridRank, g->NumberOfBaryonFields,
                              enzo::target::AccessMode::kWriteOverwrite);
      } else {
        if (sf->FluxHostSlab == nullptr) {
          AllocateFluxesSlab(sf, g->GridRank, g->NumberOfBaryonFields, true, false);
        }
        sf->FluxHostValid = true;
        sf->FluxDeviceValid = false;
      }
      for (int d = 0; d < g->GridRank; ++d) {
        const int idim = (d == 0) ? 1 : 0;
        const int jdim = (d == 2) ? 1 : 2;
        PpmSubgridFaceDesc fd{};
        fd.d_flux_slab = sf->FluxDeviceSlab;
        fd.h_flux_slab = sf->FluxHostSlab;
        fd.dim_offset = sf->FluxDimOffset[d];
        fd.face_size = sf->FluxFaceSize[d];
        fd.nfields = sf->FluxNumFields;
        fd.fistart = static_cast<int>(sf->RightFluxStartGlobalIndex[d][idim] -
                                      GridGlobalStartPerGrid[gidx][idim]);
        fd.fiend = static_cast<int>(sf->RightFluxEndGlobalIndex[d][idim] -
                                    GridGlobalStartPerGrid[gidx][idim]);
        fd.fjstart = static_cast<int>(sf->RightFluxStartGlobalIndex[d][jdim] -
                                      GridGlobalStartPerGrid[gidx][jdim]);
        fd.fjend = static_cast<int>(sf->RightFluxEndGlobalIndex[d][jdim] -
                                    GridGlobalStartPerGrid[gidx][jdim]);
        fd.lface =
            static_cast<int>(sf->LeftFluxStartGlobalIndex[d][d] - GridGlobalStartPerGrid[gidx][d]);
        fd.rface = static_cast<int>(sf->RightFluxStartGlobalIndex[d][d] -
                                    GridGlobalStartPerGrid[gidx][d] + 1);
        fd.grid_idx = local_g_idx;
        fd.dim = d;
        h_subfaces[d].push_back(fd);
        gd.subgrid_count[d] += 1;
      }
    }

    h_descs.push_back(gd);
    active_grids.push_back(g);
    h_cell_offsets.push_back(total_cells);
  }

  const int ng = static_cast<int>(h_descs.size());
  if (ng == 0 || total_cells == 0) {
    return SUCCESS;
  }

  const int ixyz = CycleNumber % max_rank;

  /* ======================= CPU OpenMP + SIMD Path ======================= */
  if (!use_gpu) {
    thread_local std::vector<Real> cpu_pres_buf;
    if (cpu_pres_buf.size() < total_cells) {
      cpu_pres_buf.resize(total_cells);
    }
    Real *pres_all = cpu_pres_buf.data();

#ifdef _OPENMP
    const int nt_max = enzo_omp::in_parallel() ? 1 : enzo_omp::max_threads();
    const int pres_work_t = static_cast<int>(total_cells / static_cast<std::size_t>(32768));
    const int pres_nt = enzo::max(1, enzo::min(nt_max, pres_work_t));
#endif

    /* Compute initial pressure once (read-only across all sweeps) without per-cell bsearch */
    const PpmGridDesc *const pres_descs_ptr = h_descs.data();
    const std::size_t *const pres_offs_ptr = h_cell_offsets.data();
    if (ng == 1) {
      const PpmGridDesc &gd = pres_descs_ptr[0];
      const std::size_t gcells = pres_offs_ptr[1] - pres_offs_ptr[0];
#ifdef _OPENMP
#pragma omp parallel for if (pres_nt > 1 && gcells >= 32768) num_threads(pres_nt) schedule(static)
#endif
      for (std::size_t cell = 0; cell < gcells; ++cell) {
        pres_all[cell] =
            ppm_compute_pressure_cell(gd.baryon_slab, gd.baryon_stride, cell, gd.fb, gd.eos_p,
                                      base_sp.problem_type, base_sp.self_gravity);
      }
    } else {
#ifdef _OPENMP
#pragma omp parallel for if (pres_nt > 1 && ng >= 2) num_threads(pres_nt) schedule(dynamic, 1)
#endif
      for (int g = 0; g < ng; ++g) {
        const PpmGridDesc &gd = pres_descs_ptr[g];
        Real *const dst = pres_all + gd.cell_offset;
        const std::size_t gcells = pres_offs_ptr[g + 1] - pres_offs_ptr[g];
        for (std::size_t cell = 0; cell < gcells; ++cell) {
          dst[cell] =
              ppm_compute_pressure_cell(gd.baryon_slab, gd.baryon_stride, cell, gd.fb, gd.eos_p,
                                        base_sp.problem_type, base_sp.self_gravity);
        }
      }
    }

    struct CpuSliceTask {
      int g;
      int t1;
      int t2;
    };
    thread_local std::vector<CpuSliceTask> tasks;
    int any_fail = 0;

    thread_local std::vector<Real> cpu_diff_buf;
    Real *diff_all = nullptr;
    if (base_sp.ppm_diffusion != 0) {
      if (cpu_diff_buf.size() < total_cells) {
        cpu_diff_buf.resize(total_cells);
      }
      diff_all = cpu_diff_buf.data();
    }

    struct alignas(64) CpuDiffLineScratch {
      std::vector<Real> dt_tmp, sig_tmp, kap_tmp;
    };
    thread_local std::vector<CpuDiffLineScratch> cpu_diff_tls;
    thread_local std::vector<CpuPpmLineScratch> cpu_line_tls;
#ifdef _OPENMP
    const std::size_t nt_alloc = static_cast<std::size_t>(nt_max > 0 ? nt_max : 1);
#else
    const std::size_t nt_alloc = 1;
#endif
    if (cpu_line_tls.size() < nt_alloc) {
      cpu_line_tls.resize(nt_alloc);
    }
    if (base_sp.ppm_diffusion != 0 && cpu_diff_tls.size() < nt_alloc) {
      cpu_diff_tls.resize(nt_alloc);
    }
    CpuPpmLineScratch *const cpu_line_ptr = cpu_line_tls.data();
    CpuDiffLineScratch *const cpu_diff_ptr =
        (base_sp.ppm_diffusion != 0) ? cpu_diff_tls.data() : nullptr;

    const PpmGridDesc *const descs_ptr = h_descs.data();
    const Real *const cw_ptr = h_cw_all.data();
    const int *const colnum_ptr = h_colnum_all.data();

    for (int step = 0; step < max_rank; ++step) {
      const int dir = (ixyz + step) % max_rank;
      if (!any_active_dir[dir]) {
        continue;
      }
      tasks.clear();
      const int t1_axis = (dir + 1) % 3;
      const int t2_axis = (dir + 2) % 3;
      for (int g = 0; g < ng; ++g) {
        if (dir >= h_descs[g].rank || h_descs[g].active[dir] <= 1) {
          continue;
        }
        if (dir == 1) {
          // For y-sweep (t1=z, t2=x), iterate x inner so adjacent tasks hit contiguous cache lines.
          for (int t1 = 0; t1 < h_descs[g].dims[t1_axis]; ++t1) {
            for (int t2 = 0; t2 < h_descs[g].dims[t2_axis]; ++t2) {
              tasks.push_back(CpuSliceTask{g, t1, t2});
            }
          }
        } else {
          for (int t2 = 0; t2 < h_descs[g].dims[t2_axis]; ++t2) {
            for (int t1 = 0; t1 < h_descs[g].dims[t1_axis]; ++t1) {
              tasks.push_back(CpuSliceTask{g, t1, t2});
            }
          }
        }
      }
      const std::size_t ntasks = tasks.size();
      const CpuSliceTask *const tasks_ptr = tasks.data();
      const PpmSubgridFaceDesc *const sf_dir_ptr = h_subfaces[dir].data();

      /* Precompute race-free 3D diffcoef snapshot before any pencil writes v/w (GPU Pass 1) */
      if (base_sp.ppm_diffusion != 0) {
#ifdef _OPENMP
        const int sweep_work_t = static_cast<int>(ntasks / static_cast<std::size_t>(4));
        const int sweep_nt = enzo::max(1, enzo::min(nt_max, sweep_work_t));
#pragma omp parallel if (sweep_nt > 1 && ntasks >= 8) num_threads(sweep_nt)
#endif
        {
#ifdef _OPENMP
          const std::size_t tid = static_cast<std::size_t>(omp_get_thread_num());
#else
          const std::size_t tid = 0;
#endif
          std::vector<Real> &dt_tmp = cpu_diff_ptr[tid].dt_tmp;
          std::vector<Real> &sig_tmp = cpu_diff_ptr[tid].sig_tmp;
          std::vector<Real> &kap_tmp = cpu_diff_ptr[tid].kap_tmp;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
          for (std::size_t ti = 0; ti < ntasks; ++ti) {
            const CpuSliceTask tk = tasks_ptr[ti];
            const PpmGridDesc &gd = descs_ptr[tk.g];
            const int nx = gd.dims[0];
            const int ny = gd.dims[1];
            const int nline = gd.dims[dir];
            const int is = gd.start[dir];
            const int ie = gd.end[dir];
            const std::size_t stride_dir = axis_stride(dir, nx, ny);
            int base_c[3] = {0, 0, 0};
            base_c[t1_axis] = tk.t1;
            base_c[t2_axis] = tk.t2;
            const std::size_t base_cell = cell_index_3d(base_c[0], base_c[1], base_c[2], nx, ny);
            Real *diff_dst = diff_all + gd.cell_offset + base_cell;
            const int u_f = dir_vel_field(gd.fb, dir, 0);
            const int v_f = dir_vel_field(gd.fb, dir, 1);
            const int w_f = dir_vel_field(gd.fb, dir, 2);
            const bool v_on = dir_vel_active(gd.rank, dir, 1) && (v_f >= 0);
            const bool w_on = dir_vel_active(gd.rank, dir, 2) && (w_f >= 0);
            for (int i = 0; i < nline; ++i) {
              diff_dst[static_cast<std::size_t>(i) * stride_dir] = Real(0.0);
            }
            if (base_sp.ppm_diffusion == 1) {
              for (int i = is; i <= ie + 1; ++i) {
                int c[3] = {base_c[0], base_c[1], base_c[2]};
                c[dir] = i;
                const std::size_t cell = base_cell + static_cast<std::size_t>(i) * stride_dir;
                const std::size_t cell_m1 =
                    base_cell + static_cast<std::size_t>(i - 1) * stride_dir;
                diff_dst[static_cast<std::size_t>(i) * stride_dir] = compute_calcdiss_diff1(
                    gd, cw_ptr, dir, c[0], c[1], c[2], cell, cell_m1, u_f, v_f, w_f, v_on, w_on);
              }
            } else if (base_sp.ppm_diffusion == 2) {
              constexpr Real kNu2 = Real(0.1);
              constexpr Real kNu3 = Real(0.2333);
              const std::size_t nsz = static_cast<std::size_t>(nline) + 4;
              if (dt_tmp.size() < nsz) {
                dt_tmp.resize(nsz);
                sig_tmp.resize(nsz);
                kap_tmp.resize(nsz);
              }
              const Real *bslab = gd.baryon_slab;
              const std::size_t fstride = gd.baryon_stride;
              const Real *p_src = pres_all + gd.cell_offset + base_cell;
              const Real *dx = cw_ptr + gd.cw_offset[dir];
              for (int i = is - 1; i <= ie + 1; ++i) {
                int c[3] = {base_c[0], base_c[1], base_c[2]};
                c[dir] = i;
                const std::size_t cm2 = base_cell + static_cast<std::size_t>(i - 2) * stride_dir;
                const std::size_t cm1 = base_cell + static_cast<std::size_t>(i - 1) * stride_dir;
                const std::size_t cp1 = base_cell + static_cast<std::size_t>(i + 1) * stride_dir;
                const std::size_t cp2 = base_cell + static_cast<std::size_t>(i + 2) * stride_dir;
                const Real pm1 = p_src[static_cast<std::size_t>(i - 1) * stride_dir];
                const Real pp1 = p_src[static_cast<std::size_t>(i + 1) * stride_dir];
                const bool dp_pos = (pp1 - pm1 >= Real(0.0));
                const std::size_t c_ism = dp_pos ? cp2 : cm2;
                const std::size_t c_isp = dp_pos ? cm2 : cp2;
                const Real p_ism =
                    p_src[static_cast<std::size_t>(dp_pos ? (i + 2) : (i - 2)) * stride_dir];
                const Real p_isp =
                    p_src[static_cast<std::size_t>(dp_pos ? (i - 2) : (i + 2)) * stride_dir];
                const PpmFlatTempOut ft = ppm_calcdiss_flattemp_cell(
                    load_field_safe(bslab, fstride, gd.fb.dens, cm2),
                    load_field_safe(bslab, fstride, gd.fb.dens, cp2),
                    load_field_safe(bslab, fstride, gd.fb.dens, c_ism),
                    load_field_safe(bslab, fstride, gd.fb.dens, c_isp),
                    p_src[static_cast<std::size_t>(i - 2) * stride_dir], pm1, pp1,
                    p_src[static_cast<std::size_t>(i + 2) * stride_dir], p_ism, p_isp,
                    load_field_safe(bslab, fstride, gd.fb.te, cm2),
                    load_field_safe(bslab, fstride, gd.fb.te, cm1),
                    load_field_safe(bslab, fstride, gd.fb.te, cp1),
                    load_field_safe(bslab, fstride, gd.fb.te, cp2),
                    load_field_safe(bslab, fstride, u_f, cm1),
                    load_field_safe(bslab, fstride, u_f, cp1),
                    load_field_safe(bslab, fstride, u_f, c_ism),
                    load_field_safe(bslab, fstride, u_f, c_isp), base_sp.gamma, base_sp.tiny_val,
                    base_sp.ppm_flattening, 2);
                sig_tmp[i] = ft.sigma;
                kap_tmp[i] = ft.kappa;
                const std::size_t c0 = base_cell + static_cast<std::size_t>(i) * stride_dir;
                dt_tmp[i] = compute_calcdiss_difftemp2(gd, cw_ptr, dir, c[0], c[1], c[2], c0, cm2,
                                                       cp1, u_f, v_f, w_f, v_on, w_on);
              }
              dt_tmp[is - 2] = dt_tmp[is - 1];
              dt_tmp[ie + 2] = dt_tmp[ie + 1];
              for (int i = is; i <= ie + 1; ++i) {
                const Real pm1 = p_src[static_cast<std::size_t>(i - 1) * stride_dir];
                const Real p0 = p_src[static_cast<std::size_t>(i) * stride_dir];
                const Real s = -fortran_sign(Real(1.0), pm1 - p0);
                const Real dtmax = enzo::max(dt_tmp[i - 1], enzo::max(dt_tmp[i], dt_tmp[i + 1]));
                const Real sk = enzo::max(sig_tmp[i - 1] * kap_tmp[i - 1] * kap_tmp[i - 1],
                                          sig_tmp[i] * kap_tmp[i] * kap_tmp[i]);
                diff_dst[static_cast<std::size_t>(i) * stride_dir] =
                    s * enzo::min(dtmax, (kNu2 + kNu3 * sk) * dx[i + 1] / gd.dt);
              }
            }
          }
        }
      }

#ifdef _OPENMP
      const int sweep_work_t = static_cast<int>(ntasks / static_cast<std::size_t>(4));
      const int sweep_nt = enzo::max(1, enzo::min(nt_max, sweep_work_t));
#pragma omp parallel if (sweep_nt > 1 && ntasks >= 8) num_threads(sweep_nt)
#endif
      {
#ifdef _OPENMP
        const std::size_t tid = static_cast<std::size_t>(omp_get_thread_num());
#else
        const std::size_t tid = 0;
#endif
        CpuPpmLineScratch &sc = cpu_line_ptr[tid];
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (std::size_t ti = 0; ti < ntasks; ++ti) {
          const CpuSliceTask tk = tasks_ptr[ti];
          const PpmGridDesc &gd = descs_ptr[tk.g];
          const PpmSweepParams sp = make_grid_sweep_params(base_sp, gd.dt, gd.rank, gd.gravity_on);
          const PpmSubgridFaceDesc *sf_ptr =
              (gd.subgrid_count[dir] > 0) ? (sf_dir_ptr + gd.subgrid_offset[dir]) : nullptr;
          const Real *diff_ptr = (diff_all != nullptr) ? (diff_all + gd.cell_offset) : nullptr;
          if (cpu_run_ppm_line(gd, cw_ptr, colnum_ptr, pres_all + gd.cell_offset, diff_ptr, sf_ptr,
                               gd.subgrid_count[dir], dir, tk.t1, tk.t2, sp, sc) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            any_fail = 1;
          }
        }
      }
      if (any_fail != 0) {
        ENZO_VFAIL("SolvePPM_DE_Batch (CPU): negative density/energy in sweep dir={}.\n", dir);
      }
    }

    if (EOSType > 0) {
      for (int g = 0; g < ng; ++g) {
        active_grids[g]->ComputePressure(active_grids[g]->ReturnTime(),
                                         pres_all + h_descs[g].cell_offset);
      }
    }
    return SUCCESS;
  }

  /* ======================= GPU OpenMP Target Pure-SPMD Path ======================= */
  /* Precompute subgrid face element prefix sums per direction */
  std::size_t total_face_elems[MAX_DIMENSION] = {0, 0, 0};
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    h_subface_elem_offsets[d].reserve(h_subfaces[d].size() + 1);
    h_subface_elem_offsets[d].push_back(0);
    for (const PpmSubgridFaceDesc &fd : h_subfaces[d]) {
      const std::size_t nfi = static_cast<std::size_t>(fd.fiend - fd.fistart + 1);
      const std::size_t nfj = static_cast<std::size_t>(fd.fjend - fd.fjstart + 1);
      total_face_elems[d] += nfi * nfj;
      h_subface_elem_offsets[d].push_back(total_face_elems[d]);
    }
  }

  /* Precompute exact active-subbox tile offsets for every sweep step so GPU kernels
     never launch wasted threads on ghost cells and prune dead transverse ghost planes
     along already-completed sweep axes (bit-exact on all active cells and subgrid fluxes;
     disabled for single-grid SolvePPM_DE_SingleSource calls where callers may invoke
     consecutive cycles without refreshing ghost boundaries). */
  const bool can_prune_transverse = (base_sp.ppm_diffusion == 0 && ng > 1);
  bool all_unif_dir_arr[MAX_DIMENSION] = {true, true, true};
  for (int d = 0; d < max_rank; ++d) {
    for (int g = 0; g < ng; ++g) {
      if (h_descs[static_cast<std::size_t>(g)].uniform_dx[d] == 0) {
        all_unif_dir_arr[d] = false;
        break;
      }
    }
  }
  std::vector<std::int32_t> h_toffs_pad1_256[MAX_DIMENSION];
  std::vector<std::int32_t> h_toffs_iface_128[MAX_DIMENSION];
  std::vector<std::int32_t> h_toffs_iface_256[MAX_DIMENSION];
  std::vector<std::int32_t> h_toffs_s5_128[MAX_DIMENSION];
  std::vector<std::int32_t> h_toffs_s6_256[MAX_DIMENSION];
  auto build_box_toffs = [&](int dir, int prune0, int prune1, int lo_off, int hi_off,
                             std::int32_t kTile) -> std::vector<std::int32_t> {
    return enzo::batch::build_tile_offsets(
        static_cast<std::size_t>(ng),
        [&](std::size_t g) -> std::int32_t {
          const PpmSubBox b = ppm_sweep_subbox(h_descs[g], dir, prune0, prune1, lo_off, hi_off);
          return b.sz[0] * b.sz[1] * b.sz[2];
        },
        kTile);
  };
  for (int step = 0; step < max_rank; ++step) {
    const int dir = (ixyz + step) % max_rank;
    if (!any_active_dir[dir]) {
      continue;
    }
    const int prune0 = (can_prune_transverse && step >= 1) ? ixyz : -1;
    const int prune1 = (can_prune_transverse && step >= 2) ? ((ixyz + 1) % max_rank) : -1;
    const bool is_last_pruned = (can_prune_transverse && step == max_rank - 1);
    if (base_sp.cons_rec == 0 && all_unif_dir_arr[dir]) {
      h_toffs_pad1_256[step] = build_box_toffs(dir, prune0, prune1, -1, 1, 256);
    }
    h_toffs_iface_128[step] = build_box_toffs(dir, prune0, prune1, 0, 1, 128);
    if (max_ncolors > 0 && all_unif_dir_arr[dir]) {
      h_toffs_iface_256[step] = build_box_toffs(dir, prune0, prune1, 0, 1, 256);
    }
    h_toffs_s5_128[step] =
        build_box_toffs(dir, prune0, prune1, is_last_pruned ? 0 : -3, is_last_pruned ? 0 : 3, 128);
    if (base_sp.dual_energy == 1) {
      h_toffs_s6_256[step] = build_box_toffs(dir, prune0, prune1, is_last_pruned ? 0 : -3,
                                             is_last_pruned ? 0 : 3, 256);
    }
  }

  /* Acquire single packed pooled device metadata buffer (1 alloc + 1 H2D instead of up to 12) */
  enzo::staging::StagingPack meta_pack;
  const auto sl_descs = meta_pack.reserve(h_descs);
  const auto sl_offs = meta_pack.reserve(h_cell_offsets);
  const auto sl_cw = meta_pack.reserve(h_cw_all);
  const auto sl_col = meta_pack.reserve<int>(enzo::max<std::size_t>(h_colnum_all.size(), 1));
  /* sl_flags: [0] = fatal err, [1] = HLL fallback */
  const auto sl_flags = meta_pack.reserve<std::int32_t>(2);
  const auto sl_sp = meta_pack.reserve<PpmSweepParams>(1);
  enzo::staging::Slice<PpmSubgridFaceDesc> sl_sf[MAX_DIMENSION];
  enzo::staging::Slice<std::size_t> sl_sfo[MAX_DIMENSION];
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    if (!h_subfaces[d].empty()) {
      sl_sf[d] = meta_pack.reserve(h_subfaces[d]);
      sl_sfo[d] = meta_pack.reserve(h_subface_elem_offsets[d]);
    }
  }
  enzo::staging::Slice<std::int32_t> sl_toffs_pad1_256[MAX_DIMENSION];
  enzo::staging::Slice<std::int32_t> sl_toffs_iface_128[MAX_DIMENSION];
  enzo::staging::Slice<std::int32_t> sl_toffs_iface_256[MAX_DIMENSION];
  enzo::staging::Slice<std::int32_t> sl_toffs_s5_128[MAX_DIMENSION];
  enzo::staging::Slice<std::int32_t> sl_toffs_s6_256[MAX_DIMENSION];
  for (int step = 0; step < max_rank; ++step) {
    if (!h_toffs_pad1_256[step].empty()) {
      sl_toffs_pad1_256[step] = meta_pack.reserve(h_toffs_pad1_256[step]);
    }
    if (!h_toffs_iface_128[step].empty()) {
      sl_toffs_iface_128[step] = meta_pack.reserve(h_toffs_iface_128[step]);
    }
    if (!h_toffs_iface_256[step].empty()) {
      sl_toffs_iface_256[step] = meta_pack.reserve(h_toffs_iface_256[step]);
    }
    if (!h_toffs_s5_128[step].empty()) {
      sl_toffs_s5_128[step] = meta_pack.reserve(h_toffs_s5_128[step]);
    }
    if (!h_toffs_s6_256[step].empty()) {
      sl_toffs_s6_256[step] = meta_pack.reserve(h_toffs_s6_256[step]);
    }
  }
  meta_pack.allocate();
  meta_pack.copy_in(sl_descs, h_descs);
  meta_pack.copy_in(sl_offs, h_cell_offsets);
  meta_pack.copy_in(sl_cw, h_cw_all);
  if (!h_colnum_all.empty()) {
    meta_pack.copy_in(sl_col, h_colnum_all);
  } else {
    meta_pack.zero_in(sl_col);
  }
  meta_pack.zero_in(sl_flags);
  meta_pack.copy_in_scalar(sl_sp, base_sp);
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    if (!sl_sf[d].empty()) {
      meta_pack.copy_in(sl_sf[d], h_subfaces[d]);
      meta_pack.copy_in(sl_sfo[d], h_subface_elem_offsets[d]);
    }
  }
  for (int step = 0; step < max_rank; ++step) {
    if (!sl_toffs_pad1_256[step].empty()) {
      meta_pack.copy_in(sl_toffs_pad1_256[step], h_toffs_pad1_256[step]);
    }
    if (!sl_toffs_iface_128[step].empty()) {
      meta_pack.copy_in(sl_toffs_iface_128[step], h_toffs_iface_128[step]);
    }
    if (!sl_toffs_iface_256[step].empty()) {
      meta_pack.copy_in(sl_toffs_iface_256[step], h_toffs_iface_256[step]);
    }
    if (!sl_toffs_s5_128[step].empty()) {
      meta_pack.copy_in(sl_toffs_s5_128[step], h_toffs_s5_128[step]);
    }
    if (!sl_toffs_s6_256[step].empty()) {
      meta_pack.copy_in(sl_toffs_s6_256[step], h_toffs_s6_256[step]);
    }
  }
  meta_pack.upload(0, enzo::target::FieldGroupIndex::kCount);

  PpmGridDesc *d_descs = meta_pack.device_ptr(sl_descs);
  std::size_t *d_offs = meta_pack.device_ptr(sl_offs);
  Real *d_cw = meta_pack.device_ptr(sl_cw);
  int *d_colnum = meta_pack.device_ptr(sl_col);
  std::int32_t *d_err_flag = meta_pack.device_ptr(sl_flags);
  PpmSweepParams *d_base_sp = meta_pack.device_ptr(sl_sp);
  PpmSubgridFaceDesc *d_subfaces[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  std::size_t *d_subface_offs[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    if (!sl_sf[d].empty()) {
      d_subfaces[d] = meta_pack.device_ptr(sl_sf[d]);
      d_subface_offs[d] = meta_pack.device_ptr(sl_sfo[d]);
    }
  }
  const std::int32_t *d_toffs_pad1_256[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  const std::int32_t *d_toffs_iface_128[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  const std::int32_t *d_toffs_iface_256[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  const std::int32_t *d_toffs_s5_128[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  const std::int32_t *d_toffs_s6_256[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  for (int step = 0; step < max_rank; ++step) {
    if (!sl_toffs_pad1_256[step].empty()) {
      d_toffs_pad1_256[step] = meta_pack.device_ptr(sl_toffs_pad1_256[step]);
    }
    if (!sl_toffs_iface_128[step].empty()) {
      d_toffs_iface_128[step] = meta_pack.device_ptr(sl_toffs_iface_128[step]);
    }
    if (!sl_toffs_iface_256[step].empty()) {
      d_toffs_iface_256[step] = meta_pack.device_ptr(sl_toffs_iface_256[step]);
    }
    if (!sl_toffs_s5_128[step].empty()) {
      d_toffs_s5_128[step] = meta_pack.device_ptr(sl_toffs_s5_128[step]);
    }
    if (!sl_toffs_s6_256[step].empty()) {
      d_toffs_s6_256[step] = meta_pack.device_ptr(sl_toffs_s6_256[step]);
    }
  }

  /* Single pooled 3D workspace slab + optional batched colour workspace */
  const std::size_t ws_bytes = kWsTotalFields * total_cells * sizeof(Real);
  Real *d_ws = static_cast<Real *>(enzo::device_pool::alloc_device_slab(ws_bytes));

  int color_chunk = 0;
  Real *d_col_ws = nullptr;
  std::size_t col_ws_bytes = 0;
  bool fuse_col_post = false;
  if (max_ncolors > 0) {
    constexpr std::size_t kMaxColWsBytes = std::size_t(512) * 1024u * 1024u;
    const std::size_t bytes_per_color = enzo::max<std::size_t>(total_cells, 1) * sizeof(Real);
    const int mem_chunk = enzo::max<int>(4, static_cast<int>(kMaxColWsBytes / bytes_per_color));
    color_chunk = enzo::min<int>(max_ncolors, mem_chunk);
    if (max_ncolors > 4) {
      col_ws_bytes = static_cast<std::size_t>(color_chunk) * bytes_per_color;
      d_col_ws = static_cast<Real *>(enzo::device_pool::alloc_device_slab(col_ws_bytes));
    }
    fuse_col_post = (color_chunk == max_ncolors);
  }

  /* Kernel 0: Compute initial 3D Pressure once (read-only across all sweeps) */
  const int prob_type = base_sp.problem_type;
  const int self_grav = base_sp.self_gravity;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_descs, d_offs, d_ws)
#endif
  for (std::size_t idx = 0; idx < total_cells; ++idx) {
    const int g = find_grid_index(d_offs, ng, idx);
    const PpmGridDesc &gd = d_descs[g];
    const std::size_t cell = idx - gd.cell_offset;
    d_ws[kWsPres * total_cells + idx] = ppm_compute_pressure_cell(
        gd.baryon_slab, gd.baryon_stride, cell, gd.fb, gd.eos_p, prob_type, self_grav);
  }

  /* Sweep loop over active spatial dimensions */
  for (int step = 0; step < max_rank; ++step) {
    const int dir = (ixyz + step) % max_rank;
    if (!any_active_dir[dir]) {
      continue;
    }

    /* Stage 1: calcdiss (flattening + artificial diffusion) */
    if (base_sp.ppm_flattening != 0 || base_sp.ppm_diffusion != 0) {
      if (base_sp.ppm_flattening != 0 || base_sp.ppm_diffusion == 2) {
        /* Pass 1a: flattemp, sigma, kappa, difftemp2 */
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_descs, d_offs, d_cw, d_ws, d_base_sp)
#endif
        for (std::size_t idx = 0; idx < total_cells; ++idx) {
          const int g = find_grid_index(d_offs, ng, idx);
          const PpmGridDesc &gd = d_descs[g];
          const PpmSweepParams &bsp = *d_base_sp;
          if (dir >= gd.rank || gd_active(gd, dir) <= 1) {
            continue;
          }
          const std::size_t cell = idx - gd.cell_offset;
          const int nx = gd.dims[0];
          const int ny = gd.dims[1];
          int ix, iy, iz;
          unpack_cell_coords_32(cell, nx, ny, ix, iy, iz);
          const int i_s = coord_along(dir, ix, iy, iz);
          const int is = gd_start(gd, dir);
          const int ie = gd_end(gd, dir);
          if (i_s < is - 1 || i_s > ie + 1) {
            continue;
          }
          const std::size_t s_dir = axis_stride(dir, nx, ny);
          const Real *bslab = gd.baryon_slab;
          const std::size_t fstride = gd.baryon_stride;
          const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
          const int u_f = dir_vel_field(gd.fb, dir, 0);
          const int v_f = dir_vel_field(gd.fb, dir, 1);
          const int w_f = dir_vel_field(gd.fb, dir, 2);
          const bool v_on = dir_vel_active(gd.rank, dir, 1) && (v_f >= 0);
          const bool w_on = dir_vel_active(gd.rank, dir, 2) && (w_f >= 0);

          const std::size_t cm2 = cell - 2 * s_dir;
          const std::size_t cm1 = cell - s_dir;
          const std::size_t cp1 = cell + s_dir;
          const std::size_t cp2 = cell + 2 * s_dir;

          const Real pm2 = pres_g[cm2];
          const Real pm1 = pres_g[cm1];
          const Real pp1 = pres_g[cp1];
          const Real pp2 = pres_g[cp2];
          const Real dp1 = pp1 - pm1;
          const int sgn1 = (dp1 >= Real(0.0)) ? 1 : -1;
          std::size_t c_ism = cell;
          std::size_t c_isp = cell;
          if (bsp.ppm_flattening == 2) {
            c_ism = (sgn1 > 0) ? cp2 : cm2;
          }
          if (bsp.ppm_flattening == 3 || bsp.ppm_diffusion == 2) {
            c_ism = (sgn1 > 0) ? cp2 : cm2;
            c_isp = (sgn1 > 0) ? cm2 : cp2;
          }
          const Real p_is_v = (sgn1 > 0) ? pp2 : pm2;

          const PpmFlatTempOut ft = ppm_calcdiss_flattemp_cell(
              load_field_safe(bslab, fstride, gd.fb.dens, cm2),
              load_field_safe(bslab, fstride, gd.fb.dens, cp2),
              load_field_safe(bslab, fstride, gd.fb.dens, c_ism),
              load_field_safe(bslab, fstride, gd.fb.dens, c_isp), pm2, pm1, pp1, pp2, p_is_v,
              pres_g[c_isp], load_field_safe(bslab, fstride, gd.fb.te, cm2),
              load_field_safe(bslab, fstride, gd.fb.te, cm1),
              load_field_safe(bslab, fstride, gd.fb.te, cp1),
              load_field_safe(bslab, fstride, gd.fb.te, cp2),
              load_field_safe(bslab, fstride, u_f, cm1), load_field_safe(bslab, fstride, u_f, cp1),
              load_field_safe(bslab, fstride, u_f, c_ism),
              load_field_safe(bslab, fstride, u_f, c_isp), bsp.gamma, bsp.tiny_val,
              bsp.ppm_flattening, bsp.ppm_diffusion);

          d_ws[kWsP0 * total_cells + idx] = ft.flattemp;
          d_ws[kWsP1 * total_cells + idx] = ft.sigma;
          d_ws[kWsP2 * total_cells + idx] = ft.kappa;

          if (bsp.ppm_diffusion == 2) {
            d_ws[kWsDf * total_cells + idx] = compute_calcdiss_difftemp2(
                gd, d_cw, dir, ix, iy, iz, cell, cm2, cp1, u_f, v_f, w_f, v_on, w_on);
          }
        }
      }

      /* Pass 1b: finalize flat and diffcoef */
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_descs, d_offs, d_cw, d_ws, d_base_sp)
#endif
      for (std::size_t idx = 0; idx < total_cells; ++idx) {
        const int g = find_grid_index(d_offs, ng, idx);
        const PpmGridDesc &gd = d_descs[g];
        const PpmSweepParams &bsp = *d_base_sp;
        if (dir >= gd.rank || gd_active(gd, dir) <= 1) {
          continue;
        }
        const std::size_t cell = idx - gd.cell_offset;
        const int nx = gd.dims[0];
        const int ny = gd.dims[1];
        int ix, iy, iz;
        unpack_cell_coords_32(cell, nx, ny, ix, iy, iz);
        const int i_s = coord_along(dir, ix, iy, iz);
        const int is = gd_start(gd, dir);
        const int ie = gd_end(gd, dir);
        const std::size_t s_dir = axis_stride(dir, nx, ny);

        Real flat_v = Real(0.0);
        if (bsp.ppm_flattening != 0 && i_s >= is - 1 && i_s <= ie + 1) {
          const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
          const Real *ft_g = d_ws + kWsP0 * total_cells + gd.cell_offset;
          const Real ft0 = ft_g[cell];
          if (pres_g[cell + s_dir] - pres_g[cell - s_dir] < Real(0.0)) {
            const std::size_t cn = (i_s < ie + 1) ? (cell + s_dir) : cell;
            flat_v = enzo::max(ft0, ft_g[cn]);
          } else {
            const std::size_t cn = (i_s > is - 1) ? (cell - s_dir) : cell;
            flat_v = enzo::max(ft0, ft_g[cn]);
          }
        }
        d_ws[kWsFlat * total_cells + idx] = flat_v;

        Real diff_v = Real(0.0);
        if (bsp.ppm_diffusion == 1 && i_s >= is && i_s <= ie + 1) {
          const int u_f = dir_vel_field(gd.fb, dir, 0);
          const int v_f = dir_vel_field(gd.fb, dir, 1);
          const int w_f = dir_vel_field(gd.fb, dir, 2);
          const bool v_on = dir_vel_active(gd.rank, dir, 1) && (v_f >= 0);
          const bool w_on = dir_vel_active(gd.rank, dir, 2) && (w_f >= 0);
          diff_v = compute_calcdiss_diff1(gd, d_cw, dir, ix, iy, iz, cell, cell - s_dir, u_f, v_f,
                                          w_f, v_on, w_on);
        } else if (bsp.ppm_diffusion == 2 && i_s >= is && i_s <= ie + 1) {
          constexpr Real kNu2 = Real(0.1);
          constexpr Real kNu3 = Real(0.2333);
          const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
          const Real *sig_g = d_ws + kWsP1 * total_cells + gd.cell_offset;
          const Real *kap_g = d_ws + kWsP2 * total_cells + gd.cell_offset;
          const Real *dt_g = d_ws + kWsDf * total_cells + gd.cell_offset;
          const Real *dx_s = d_cw + gd_cw_offset(gd, dir);
          const std::size_t cm = (i_s > is - 1) ? (cell - s_dir) : cell;
          const std::size_t cp = (i_s < ie + 1) ? (cell + s_dir) : cell;
          const Real s = -fortran_sign(Real(1.0), pres_g[cell - s_dir] - pres_g[cell]);
          const Real dtmax = enzo::max(dt_g[cm], enzo::max(dt_g[cell], dt_g[cp]));
          const Real sk = enzo::max(sig_g[cell - s_dir] * kap_g[cell - s_dir] * kap_g[cell - s_dir],
                                    sig_g[cell] * kap_g[cell] * kap_g[cell]);
          diff_v = s * enzo::min(dtmax, (kNu2 + kNu3 * sk) * dx_s[i_s + 1] / gd.dt);
        }
        d_ws[kWsDiff * total_cells + idx] = diff_v;
      }
    }

    /* Stage 2: Parabolic reconstruction (12 parabola fields into kWsP0..kWsP11) */
    const bool all_unif_dir = all_unif_dir_arr[dir];
    const int prune0 = (can_prune_transverse && step >= 1) ? ixyz : -1;
    const int prune1 = (can_prune_transverse && step >= 2) ? ((ixyz + 1) % max_rank) : -1;
    const bool is_last_pruned = (can_prune_transverse && step == max_rank - 1);

    if (base_sp.cons_rec == 1) {
      /* Pass 2a: characteristic slopes over [is - 2, ie + 2] into kWsDf..kWsWf */
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_descs, d_offs, d_cw, d_ws, d_base_sp)
#endif
      for (std::size_t idx = 0; idx < total_cells; ++idx) {
        const int g = find_grid_index(d_offs, ng, idx);
        const PpmGridDesc &gd = d_descs[g];
        const PpmSweepParams &bsp = *d_base_sp;
        if (dir >= gd.rank || gd_active(gd, dir) <= 1) {
          continue;
        }
        const std::size_t cell = idx - gd.cell_offset;
        const int nx = gd.dims[0];
        const int ny = gd.dims[1];
        int ix, iy, iz;
        unpack_cell_coords_32(cell, nx, ny, ix, iy, iz);
        const int i_s = coord_along(dir, ix, iy, iz);
        const int is = gd_start(gd, dir);
        const int ie = gd_end(gd, dir);
        if (i_s < is - 2 || i_s > ie + 2) {
          continue;
        }
        const std::size_t s_dir = axis_stride(dir, nx, ny);
        const Real *bslab = gd.baryon_slab;
        const std::size_t fstride = gd.baryon_stride;
        const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
        const Real *dx_s = d_cw + gd_cw_offset(gd, dir);
        const int u_f = dir_vel_field(gd.fb, dir, 0);
        const int v_f = dir_vel_field(gd.fb, dir, 1);
        const int w_f = dir_vel_field(gd.fb, dir, 2);
        const bool v_on = dir_vel_active(gd.rank, dir, 1) && (v_f >= 0);
        const bool w_on = dir_vel_active(gd.rank, dir, 2) && (w_f >= 0);
        const std::size_t cm1 = cell - s_dir;
        const std::size_t cp1 = cell + s_dir;
        const int dx_m2_i = (i_s >= 2) ? (i_s - 2) : 0;
        const int dim_dir = gd_dim(gd, dir);
        const int dx_p1_i = (i_s + 1 < dim_dir) ? (i_s + 1) : (dim_dir - 1);
        const PpmInterpCoeff ic = (gd.uniform_dx[dir] != 0)
                                      ? ppm_uniform_interp_coeff(dx_s[0], gd.dt)
                                      : ppm_compute_interp_coeff(dx_s[dx_m2_i], dx_s[i_s - 1],
                                                                 dx_s[i_s], dx_s[dx_p1_i], gd.dt);
        const PpmPrimSlope5 sl = ppm_char_slope_cell(
            load_field_safe(bslab, fstride, gd.fb.dens, cm1),
            load_field_safe(bslab, fstride, gd.fb.dens, cell),
            load_field_safe(bslab, fstride, gd.fb.dens, cp1),
            load_field_safe(bslab, fstride, u_f, cm1), load_field_safe(bslab, fstride, u_f, cell),
            load_field_safe(bslab, fstride, u_f, cp1),
            v_on ? load_field_safe(bslab, fstride, v_f, cm1) : Real(0.0),
            v_on ? load_field_safe(bslab, fstride, v_f, cell) : Real(0.0),
            v_on ? load_field_safe(bslab, fstride, v_f, cp1) : Real(0.0),
            w_on ? load_field_safe(bslab, fstride, w_f, cm1) : Real(0.0),
            w_on ? load_field_safe(bslab, fstride, w_f, cell) : Real(0.0),
            w_on ? load_field_safe(bslab, fstride, w_f, cp1) : Real(0.0), pres_g[cm1], pres_g[cell],
            pres_g[cp1], ic.c1, ic.c2, ic.dxdt2, bsp.gamma, bsp.tiny_val, bsp.pressure_free,
            bsp.pos_rec);
        d_ws[kWsDf * total_cells + idx] = sl.dd;
        d_ws[kWsEf * total_cells + idx] = sl.du;
        d_ws[kWsUf * total_cells + idx] = sl.dv;
        d_ws[kWsVf * total_cells + idx] = sl.dw;
        d_ws[kWsWf * total_cells + idx] = sl.dp;
      }

      /* Pass 2b: assemble 12 parabolas from char slopes over [is - 1, ie + 1] */
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_descs, d_offs, d_cw, d_ws, d_base_sp)
#endif
      for (std::size_t idx = 0; idx < total_cells; ++idx) {
        const int g = find_grid_index(d_offs, ng, idx);
        const PpmGridDesc &gd = d_descs[g];
        const PpmSweepParams &bsp = *d_base_sp;
        if (dir >= gd.rank || gd_active(gd, dir) <= 1) {
          continue;
        }
        const std::size_t cell = idx - gd.cell_offset;
        const int nx = gd.dims[0];
        const int ny = gd.dims[1];
        int ix, iy, iz;
        unpack_cell_coords_32(cell, nx, ny, ix, iy, iz);
        const int i_s = coord_along(dir, ix, iy, iz);
        const int is = gd_start(gd, dir);
        const int ie = gd_end(gd, dir);
        if (i_s < is - 1 || i_s > ie + 1) {
          continue;
        }
        const std::size_t s_dir = axis_stride(dir, nx, ny);
        const Real *bslab = gd.baryon_slab;
        const std::size_t fstride = gd.baryon_stride;
        const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
        const Real *dx_s = d_cw + gd_cw_offset(gd, dir);
        const int u_f = dir_vel_field(gd.fb, dir, 0);
        const int v_f = dir_vel_field(gd.fb, dir, 1);
        const int w_f = dir_vel_field(gd.fb, dir, 2);
        const bool v_on = dir_vel_active(gd.rank, dir, 1) && (v_f >= 0);
        const bool w_on = dir_vel_active(gd.rank, dir, 2) && (w_f >= 0);

        const std::size_t cm2 = cell - 2 * s_dir;
        const std::size_t cm1 = cell - s_dir;
        const std::size_t cp1 = cell + s_dir;
        const std::size_t cp2 = cell + 2 * s_dir;
        const PpmInterpCoeff ic0 = (gd.uniform_dx[dir] != 0)
                                       ? ppm_uniform_interp_coeff(dx_s[0], gd.dt)
                                       : ppm_compute_interp_coeff(dx_s[i_s - 2], dx_s[i_s - 1],
                                                                  dx_s[i_s], dx_s[i_s + 1], gd.dt);
        const PpmInterpCoeff icp =
            (gd.uniform_dx[dir] != 0)
                ? ic0
                : ppm_compute_interp_coeff(dx_s[i_s - 1], dx_s[i_s], dx_s[i_s + 1], dx_s[i_s + 2],
                                           gd.dt);
        const Real fv = (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + idx] : Real(0.0);

        const Real *dd_g = d_ws + kWsDf * total_cells + gd.cell_offset;
        const Real *du_g = d_ws + kWsEf * total_cells + gd.cell_offset;
        const Real *dv_g = d_ws + kWsUf * total_cells + gd.cell_offset;
        const Real *dw_g = d_ws + kWsVf * total_cells + gd.cell_offset;
        const Real *dp_g = d_ws + kWsWf * total_cells + gd.cell_offset;

        const Real d_m1 = load_field_safe(bslab, fstride, gd.fb.dens, cm1);
        const Real d_0 = load_field_safe(bslab, fstride, gd.fb.dens, cell);
        const Real d_p1 = load_field_safe(bslab, fstride, gd.fb.dens, cp1);
        Real dl_v = ic0.c3 * d_m1 + ic0.c4 * d_0 + ic0.c5 * dd_g[cm1] + ic0.c6 * dd_g[cell];
        Real dr_v = icp.c3 * d_0 + icp.c4 * d_p1 + icp.c5 * dd_g[cell] + icp.c6 * dd_g[cp1];
        if (bsp.ppm_steepening != 0) {
          const Real stv =
              ppm_steepen_coeff(load_field_safe(bslab, fstride, gd.fb.dens, cm2), d_m1, d_0, d_p1,
                                load_field_safe(bslab, fstride, gd.fb.dens, cp2), pres_g[cm1],
                                pres_g[cp1], dx_s[i_s - 2], dx_s[i_s - 1], dx_s[i_s], dx_s[i_s + 1],
                                dx_s[i_s + 2], bsp.gamma, bsp.tiny_val);
          dl_v = (Real(1.0) - stv) * dl_v + stv * (d_m1 + Real(0.5) * dd_g[cm1]);
          dr_v = (Real(1.0) - stv) * dr_v + stv * (d_p1 - Real(0.5) * dd_g[cp1]);
        }
        PpmHydroParabolas out{};
        const PpmParabolaLR dp_lr =
            ppm_mono_flat_check(d_m1, d_0, d_p1, dl_v, dr_v, bsp.ppm_flattening, fv);
        out.dl = dp_lr.ql;
        out.dr = dp_lr.qr;

        const PpmParabolaLR pp_lr =
            reconstruct_cons_parabola(pres_g[cm1], pres_g[cell], pres_g[cp1], dp_g[cm1], dp_g[cell],
                                      dp_g[cp1], ic0, icp, bsp.ppm_flattening, fv);
        out.pl = pp_lr.ql;
        out.pr = pp_lr.qr;

        const PpmParabolaLR up_lr = reconstruct_cons_parabola(
            load_field_safe(bslab, fstride, u_f, cm1), load_field_safe(bslab, fstride, u_f, cell),
            load_field_safe(bslab, fstride, u_f, cp1), du_g[cm1], du_g[cell], du_g[cp1], ic0, icp,
            bsp.ppm_flattening, fv);
        out.ul = up_lr.ql;
        out.ur = up_lr.qr;

        const PpmParabolaLR vp_lr = reconstruct_cons_parabola(
            v_on ? load_field_safe(bslab, fstride, v_f, cm1) : Real(0.0),
            v_on ? load_field_safe(bslab, fstride, v_f, cell) : Real(0.0),
            v_on ? load_field_safe(bslab, fstride, v_f, cp1) : Real(0.0), dv_g[cm1], dv_g[cell],
            dv_g[cp1], ic0, icp, bsp.ppm_flattening, fv);
        out.vl = vp_lr.ql;
        out.vr = vp_lr.qr;

        const PpmParabolaLR wp_lr = reconstruct_cons_parabola(
            w_on ? load_field_safe(bslab, fstride, w_f, cm1) : Real(0.0),
            w_on ? load_field_safe(bslab, fstride, w_f, cell) : Real(0.0),
            w_on ? load_field_safe(bslab, fstride, w_f, cp1) : Real(0.0), dw_g[cm1], dw_g[cell],
            dw_g[cp1], ic0, icp, bsp.ppm_flattening, fv);
        out.wl = wp_lr.ql;
        out.wr = wp_lr.qr;

        if (bsp.dual_energy == 1 && gd.fb.ge >= 0) {
          const int dx_m3_i = (i_s >= 3) ? (i_s - 3) : 0;
          const PpmInterpCoeff icm =
              (gd.uniform_dx[dir] != 0) ? ic0
                                        : ppm_compute_interp_coeff(dx_s[dx_m3_i], dx_s[i_s - 2],
                                                                   dx_s[i_s - 1], dx_s[i_s], gd.dt);
          const PpmParabolaLR gep =
              reconstruct_prim_parabola(load_field_safe(bslab, fstride, gd.fb.ge, cm2),
                                        load_field_safe(bslab, fstride, gd.fb.ge, cm1),
                                        load_field_safe(bslab, fstride, gd.fb.ge, cell),
                                        load_field_safe(bslab, fstride, gd.fb.ge, cp1),
                                        load_field_safe(bslab, fstride, gd.fb.ge, cp2), icm, ic0,
                                        icp, 0, Real(0.0), bsp.ppm_flattening, fv);
          out.gel = gep.ql;
          out.ger = gep.qr;
        }
        store_parabolas(d_ws, total_cells, idx, out);
      }
    } else if (all_unif_dir && base_sp.ppm_steepening == 0 && base_sp.ppm_flattening == 0) {
      /* Fast clean uniform-grid primitive reconstruction (no steepening/flattening code). */
      const std::int32_t ntiles_s2 = h_toffs_pad1_256[step].back();
      enzo::batch::for_each_tile_offsets_batch<256>(
          d_toffs_pad1_256[step], static_cast<std::size_t>(ng), ntiles_s2,
          [=](std::int32_t g, std::int32_t elem) noexcept {
            const PpmGridDesc &gd = d_descs[g];
            const PpmSubBox b = ppm_sweep_subbox(gd, dir, prune0, prune1, -1, 1);
            int ix, iy, iz;
            if (!ppm_unpack_subbox(b, elem, ix, iy, iz)) {
              return;
            }
            const PpmSweepParams &bsp = *d_base_sp;
            const int nx = gd.dims[0];
            const int ny = gd.dims[1];
            const std::size_t cell = cell_index_3d(ix, iy, iz, nx, ny);
            const std::size_t idx = gd.cell_offset + cell;
            const std::size_t s_dir = axis_stride(dir, nx, ny);
            const Real *bslab = gd.baryon_slab;
            const std::size_t fstride = gd.baryon_stride;
            const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
            const int u_f = dir_vel_field(gd.fb, dir, 0);
            const int v_f = dir_vel_field(gd.fb, dir, 1);
            const int w_f = dir_vel_field(gd.fb, dir, 2);
            const bool v_on = dir_vel_active(gd.rank, dir, 1) && (v_f >= 0);
            const bool w_on = dir_vel_active(gd.rank, dir, 2) && (w_f >= 0);

            const std::size_t cm2 = cell - 2 * s_dir;
            const std::size_t cm1 = cell - s_dir;
            const std::size_t cp1 = cell + s_dir;
            const std::size_t cp2 = cell + 2 * s_dir;

            PpmHydroParabolas out{};
            const PpmParabolaLR dp_lr = reconstruct_prim_parabola_uniform(
                load_field_safe(bslab, fstride, gd.fb.dens, cm2),
                load_field_safe(bslab, fstride, gd.fb.dens, cm1),
                load_field_safe(bslab, fstride, gd.fb.dens, cell),
                load_field_safe(bslab, fstride, gd.fb.dens, cp1),
                load_field_safe(bslab, fstride, gd.fb.dens, cp2), 0, Real(0.0), 0, Real(0.0));
            out.dl = dp_lr.ql;
            out.dr = dp_lr.qr;

            const PpmParabolaLR pp_lr = reconstruct_prim_parabola_uniform(
                pres_g[cm2], pres_g[cm1], pres_g[cell], pres_g[cp1], pres_g[cp2], 0, Real(0.0), 0,
                Real(0.0));
            out.pl = pp_lr.ql;
            out.pr = pp_lr.qr;

            const PpmParabolaLR up_lr = reconstruct_prim_parabola_uniform(
                load_field_safe(bslab, fstride, u_f, cm2),
                load_field_safe(bslab, fstride, u_f, cm1),
                load_field_safe(bslab, fstride, u_f, cell),
                load_field_safe(bslab, fstride, u_f, cp1),
                load_field_safe(bslab, fstride, u_f, cp2), 0, Real(0.0), 0, Real(0.0));
            out.ul = up_lr.ql;
            out.ur = up_lr.qr;

            if (v_on) {
              const PpmParabolaLR vp_lr = reconstruct_prim_parabola_uniform(
                  load_field_safe(bslab, fstride, v_f, cm2),
                  load_field_safe(bslab, fstride, v_f, cm1),
                  load_field_safe(bslab, fstride, v_f, cell),
                  load_field_safe(bslab, fstride, v_f, cp1),
                  load_field_safe(bslab, fstride, v_f, cp2), 0, Real(0.0), 0, Real(0.0));
              out.vl = vp_lr.ql;
              out.vr = vp_lr.qr;
            }
            if (w_on) {
              const PpmParabolaLR wp_lr = reconstruct_prim_parabola_uniform(
                  load_field_safe(bslab, fstride, w_f, cm2),
                  load_field_safe(bslab, fstride, w_f, cm1),
                  load_field_safe(bslab, fstride, w_f, cell),
                  load_field_safe(bslab, fstride, w_f, cp1),
                  load_field_safe(bslab, fstride, w_f, cp2), 0, Real(0.0), 0, Real(0.0));
              out.wl = wp_lr.ql;
              out.wr = wp_lr.qr;
            }
            if (bsp.dual_energy == 1 && gd.fb.ge >= 0) {
              const PpmParabolaLR gep = reconstruct_prim_parabola_uniform(
                  load_field_safe(bslab, fstride, gd.fb.ge, cm2),
                  load_field_safe(bslab, fstride, gd.fb.ge, cm1),
                  load_field_safe(bslab, fstride, gd.fb.ge, cell),
                  load_field_safe(bslab, fstride, gd.fb.ge, cp1),
                  load_field_safe(bslab, fstride, gd.fb.ge, cp2), 0, Real(0.0), 0, Real(0.0));
              out.gel = gep.ql;
              out.ger = gep.qr;
            }
            store_parabolas(d_ws, total_cells, idx, out);
          });
    } else if (all_unif_dir) {
      /* Dedicated uniform-grid primitive reconstruction over exact active subbox. */
      const std::int32_t ntiles_s2 = h_toffs_pad1_256[step].back();
      enzo::batch::for_each_tile_offsets_batch<256>(
          d_toffs_pad1_256[step], static_cast<std::size_t>(ng), ntiles_s2,
          [=](std::int32_t g, std::int32_t elem) noexcept {
            const PpmGridDesc &gd = d_descs[g];
            const PpmSubBox b = ppm_sweep_subbox(gd, dir, prune0, prune1, -1, 1);
            int ix, iy, iz;
            if (!ppm_unpack_subbox(b, elem, ix, iy, iz)) {
              return;
            }
            const PpmSweepParams &bsp = *d_base_sp;
            const int nx = gd.dims[0];
            const int ny = gd.dims[1];
            const std::size_t cell = cell_index_3d(ix, iy, iz, nx, ny);
            const std::size_t idx = gd.cell_offset + cell;
            const std::size_t s_dir = axis_stride(dir, nx, ny);
            const Real *bslab = gd.baryon_slab;
            const std::size_t fstride = gd.baryon_stride;
            const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
            const Real dx0 = d_cw[gd_cw_offset(gd, dir)];
            const int u_f = dir_vel_field(gd.fb, dir, 0);
            const int v_f = dir_vel_field(gd.fb, dir, 1);
            const int w_f = dir_vel_field(gd.fb, dir, 2);
            const bool v_on = dir_vel_active(gd.rank, dir, 1) && (v_f >= 0);
            const bool w_on = dir_vel_active(gd.rank, dir, 2) && (w_f >= 0);

            const std::size_t cm2 = cell - 2 * s_dir;
            const std::size_t cm1 = cell - s_dir;
            const std::size_t cp1 = cell + s_dir;
            const std::size_t cp2 = cell + 2 * s_dir;
            const Real fv =
                (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + idx] : Real(0.0);

            const Real d_m2 = load_field_safe(bslab, fstride, gd.fb.dens, cm2);
            const Real d_m1 = load_field_safe(bslab, fstride, gd.fb.dens, cm1);
            const Real d_0 = load_field_safe(bslab, fstride, gd.fb.dens, cell);
            const Real d_p1 = load_field_safe(bslab, fstride, gd.fb.dens, cp1);
            const Real d_p2 = load_field_safe(bslab, fstride, gd.fb.dens, cp2);

            const Real stv =
                (bsp.ppm_steepening != 0)
                    ? ppm_steepen_coeff(d_m2, d_m1, d_0, d_p1, d_p2, pres_g[cm1], pres_g[cp1], dx0,
                                        dx0, dx0, dx0, dx0, bsp.gamma, bsp.tiny_val)
                    : Real(0.0);

            PpmHydroParabolas out{};
            const PpmParabolaLR dp_lr = reconstruct_prim_parabola_uniform(
                d_m2, d_m1, d_0, d_p1, d_p2, bsp.ppm_steepening, stv, bsp.ppm_flattening, fv);
            out.dl = dp_lr.ql;
            out.dr = dp_lr.qr;

            const PpmParabolaLR pp_lr = reconstruct_prim_parabola_uniform(
                pres_g[cm2], pres_g[cm1], pres_g[cell], pres_g[cp1], pres_g[cp2], 0, Real(0.0),
                bsp.ppm_flattening, fv);
            out.pl = pp_lr.ql;
            out.pr = pp_lr.qr;

            const PpmParabolaLR up_lr = reconstruct_prim_parabola_uniform(
                load_field_safe(bslab, fstride, u_f, cm2),
                load_field_safe(bslab, fstride, u_f, cm1),
                load_field_safe(bslab, fstride, u_f, cell),
                load_field_safe(bslab, fstride, u_f, cp1),
                load_field_safe(bslab, fstride, u_f, cp2), 0, Real(0.0), bsp.ppm_flattening, fv);
            out.ul = up_lr.ql;
            out.ur = up_lr.qr;

            if (v_on) {
              const PpmParabolaLR vp_lr = reconstruct_prim_parabola_uniform(
                  load_field_safe(bslab, fstride, v_f, cm2),
                  load_field_safe(bslab, fstride, v_f, cm1),
                  load_field_safe(bslab, fstride, v_f, cell),
                  load_field_safe(bslab, fstride, v_f, cp1),
                  load_field_safe(bslab, fstride, v_f, cp2), 0, Real(0.0), bsp.ppm_flattening, fv);
              out.vl = vp_lr.ql;
              out.vr = vp_lr.qr;
            }
            if (w_on) {
              const PpmParabolaLR wp_lr = reconstruct_prim_parabola_uniform(
                  load_field_safe(bslab, fstride, w_f, cm2),
                  load_field_safe(bslab, fstride, w_f, cm1),
                  load_field_safe(bslab, fstride, w_f, cell),
                  load_field_safe(bslab, fstride, w_f, cp1),
                  load_field_safe(bslab, fstride, w_f, cp2), 0, Real(0.0), bsp.ppm_flattening, fv);
              out.wl = wp_lr.ql;
              out.wr = wp_lr.qr;
            }
            if (bsp.dual_energy == 1 && gd.fb.ge >= 0) {
              const PpmParabolaLR gep =
                  reconstruct_prim_parabola_uniform(load_field_safe(bslab, fstride, gd.fb.ge, cm2),
                                                    load_field_safe(bslab, fstride, gd.fb.ge, cm1),
                                                    load_field_safe(bslab, fstride, gd.fb.ge, cell),
                                                    load_field_safe(bslab, fstride, gd.fb.ge, cp1),
                                                    load_field_safe(bslab, fstride, gd.fb.ge, cp2),
                                                    0, Real(0.0), bsp.ppm_flattening, fv);
              out.gel = gep.ql;
              out.ger = gep.qr;
            }
            store_parabolas(d_ws, total_cells, idx, out);
          });
    } else {
      /* Standard primitive reconstruction (ConservativeReconstruction == 0) in 1 pure-SPMD pass */
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_descs, d_offs, d_cw, d_ws, d_base_sp)
#endif
      for (std::size_t idx = 0; idx < total_cells; ++idx) {
        const int g = find_grid_index(d_offs, ng, idx);
        const PpmGridDesc &gd = d_descs[g];
        const PpmSweepParams &bsp = *d_base_sp;
        if (dir >= gd.rank || gd_active(gd, dir) <= 1) {
          continue;
        }
        const std::size_t cell = idx - gd.cell_offset;
        const int nx = gd.dims[0];
        const int ny = gd.dims[1];
        int ix, iy, iz;
        unpack_cell_coords_32(cell, nx, ny, ix, iy, iz);
        const int i_s = coord_along(dir, ix, iy, iz);
        const int is = gd_start(gd, dir);
        const int ie = gd_end(gd, dir);
        if (i_s < is - 1 || i_s > ie + 1) {
          continue;
        }
        const std::size_t s_dir = axis_stride(dir, nx, ny);
        const Real *bslab = gd.baryon_slab;
        const std::size_t fstride = gd.baryon_stride;
        const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
        const Real *dx_s = d_cw + gd_cw_offset(gd, dir);
        const int u_f = dir_vel_field(gd.fb, dir, 0);
        const int v_f = dir_vel_field(gd.fb, dir, 1);
        const int w_f = dir_vel_field(gd.fb, dir, 2);
        const bool v_on = dir_vel_active(gd.rank, dir, 1) && (v_f >= 0);
        const bool w_on = dir_vel_active(gd.rank, dir, 2) && (w_f >= 0);

        const std::size_t cm2 = cell - 2 * s_dir;
        const std::size_t cm1 = cell - s_dir;
        const std::size_t cp1 = cell + s_dir;
        const std::size_t cp2 = cell + 2 * s_dir;

        const int dx_m3_i = (i_s >= 3) ? (i_s - 3) : 0;
        const bool is_unif = (gd.uniform_dx[dir] != 0);
        const PpmInterpCoeff ic0 = is_unif
                                       ? ppm_uniform_interp_coeff(dx_s[0], gd.dt)
                                       : ppm_compute_interp_coeff(dx_s[i_s - 2], dx_s[i_s - 1],
                                                                  dx_s[i_s], dx_s[i_s + 1], gd.dt);
        const PpmInterpCoeff icm = is_unif
                                       ? ic0
                                       : ppm_compute_interp_coeff(dx_s[dx_m3_i], dx_s[i_s - 2],
                                                                  dx_s[i_s - 1], dx_s[i_s], gd.dt);
        const PpmInterpCoeff icp =
            is_unif ? ic0
                    : ppm_compute_interp_coeff(dx_s[i_s - 1], dx_s[i_s], dx_s[i_s + 1],
                                               dx_s[i_s + 2], gd.dt);

        const Real fv = (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + idx] : Real(0.0);

        const Real d_m2 = load_field_safe(bslab, fstride, gd.fb.dens, cm2);
        const Real d_m1 = load_field_safe(bslab, fstride, gd.fb.dens, cm1);
        const Real d_0 = load_field_safe(bslab, fstride, gd.fb.dens, cell);
        const Real d_p1 = load_field_safe(bslab, fstride, gd.fb.dens, cp1);
        const Real d_p2 = load_field_safe(bslab, fstride, gd.fb.dens, cp2);

        const Real stv =
            (bsp.ppm_steepening != 0)
                ? ppm_steepen_coeff(d_m2, d_m1, d_0, d_p1, d_p2, pres_g[cm1], pres_g[cp1],
                                    dx_s[i_s - 2], dx_s[i_s - 1], dx_s[i_s], dx_s[i_s + 1],
                                    dx_s[i_s + 2], bsp.gamma, bsp.tiny_val)
                : Real(0.0);

        PpmHydroParabolas out{};
        const PpmParabolaLR dp_lr =
            reconstruct_prim_parabola(d_m2, d_m1, d_0, d_p1, d_p2, icm, ic0, icp,
                                      bsp.ppm_steepening, stv, bsp.ppm_flattening, fv);
        out.dl = dp_lr.ql;
        out.dr = dp_lr.qr;

        const PpmParabolaLR pp_lr = reconstruct_prim_parabola(
            pres_g[cm2], pres_g[cm1], pres_g[cell], pres_g[cp1], pres_g[cp2], icm, ic0, icp, 0,
            Real(0.0), bsp.ppm_flattening, fv);
        out.pl = pp_lr.ql;
        out.pr = pp_lr.qr;

        const PpmParabolaLR up_lr = reconstruct_prim_parabola(
            load_field_safe(bslab, fstride, u_f, cm2), load_field_safe(bslab, fstride, u_f, cm1),
            load_field_safe(bslab, fstride, u_f, cell), load_field_safe(bslab, fstride, u_f, cp1),
            load_field_safe(bslab, fstride, u_f, cp2), icm, ic0, icp, 0, Real(0.0),
            bsp.ppm_flattening, fv);
        out.ul = up_lr.ql;
        out.ur = up_lr.qr;

        if (v_on) {
          const PpmParabolaLR vp_lr = reconstruct_prim_parabola(
              load_field_safe(bslab, fstride, v_f, cm2), load_field_safe(bslab, fstride, v_f, cm1),
              load_field_safe(bslab, fstride, v_f, cell), load_field_safe(bslab, fstride, v_f, cp1),
              load_field_safe(bslab, fstride, v_f, cp2), icm, ic0, icp, 0, Real(0.0),
              bsp.ppm_flattening, fv);
          out.vl = vp_lr.ql;
          out.vr = vp_lr.qr;
        }
        if (w_on) {
          const PpmParabolaLR wp_lr = reconstruct_prim_parabola(
              load_field_safe(bslab, fstride, w_f, cm2), load_field_safe(bslab, fstride, w_f, cm1),
              load_field_safe(bslab, fstride, w_f, cell), load_field_safe(bslab, fstride, w_f, cp1),
              load_field_safe(bslab, fstride, w_f, cp2), icm, ic0, icp, 0, Real(0.0),
              bsp.ppm_flattening, fv);
          out.wl = wp_lr.ql;
          out.wr = wp_lr.qr;
        }
        if (bsp.dual_energy == 1 && gd.fb.ge >= 0) {
          const PpmParabolaLR gep =
              reconstruct_prim_parabola(load_field_safe(bslab, fstride, gd.fb.ge, cm2),
                                        load_field_safe(bslab, fstride, gd.fb.ge, cm1),
                                        load_field_safe(bslab, fstride, gd.fb.ge, cell),
                                        load_field_safe(bslab, fstride, gd.fb.ge, cp1),
                                        load_field_safe(bslab, fstride, gd.fb.ge, cp2), icm, ic0,
                                        icp, 0, Real(0.0), bsp.ppm_flattening, fv);
          out.gel = gep.ql;
          out.ger = gep.qr;
        }
        store_parabolas(d_ws, total_cells, idx, out);
      }
    }

    /* Stage 3: Interface states + specialized Riemann solver over exact active-interface subbox */
    const bool do_fb_stage =
        (base_sp.riemann_fallback != 0 && base_sp.riemann_solver != kPpmRiemannHLL);
    std::int32_t *d_fb_flag = do_fb_stage ? (d_err_flag + 1) : nullptr;
    const std::int32_t ntiles_s3 = h_toffs_iface_128[step].back();
    if (base_sp.riemann_solver == kPpmRiemannTwoShock) {
      enzo::batch::for_each_tile_offsets_batch<128>(
          d_toffs_iface_128[step], static_cast<std::size_t>(ng), ntiles_s3,
          [=](std::int32_t g, std::int32_t elem) noexcept {
            const PpmGridDesc &gd = d_descs[g];
            const PpmSubBox b = ppm_sweep_subbox(gd, dir, prune0, prune1, 0, 1);
            int ix, iy, iz;
            if (!ppm_unpack_subbox(b, elem, ix, iy, iz)) {
              return;
            }
            const int nx = gd.dims[0];
            const int ny = gd.dims[1];
            const std::size_t cell = cell_index_3d(ix, iy, iz, nx, ny);
            const std::size_t idx = gd.cell_offset + cell;
            const int i_s = coord_along(dir, ix, iy, iz);
            const int is = gd_start(gd, dir);
            const std::size_t s_dir = axis_stride(dir, nx, ny);
            eval_interface_riemann_device<kPpmRiemannTwoShock>(
                gd, *d_base_sp, d_cw, d_ws, total_cells, idx, cell, dir, i_s, is, s_dir, false,
                do_fb_stage, d_fb_flag);
          });
    } else if (base_sp.riemann_solver == kPpmRiemannHLLC) {
      enzo::batch::for_each_tile_offsets_batch<128>(
          d_toffs_iface_128[step], static_cast<std::size_t>(ng), ntiles_s3,
          [=](std::int32_t g, std::int32_t elem) noexcept {
            const PpmGridDesc &gd = d_descs[g];
            const PpmSubBox b = ppm_sweep_subbox(gd, dir, prune0, prune1, 0, 1);
            int ix, iy, iz;
            if (!ppm_unpack_subbox(b, elem, ix, iy, iz)) {
              return;
            }
            const int nx = gd.dims[0];
            const int ny = gd.dims[1];
            const std::size_t cell = cell_index_3d(ix, iy, iz, nx, ny);
            const std::size_t idx = gd.cell_offset + cell;
            const int i_s = coord_along(dir, ix, iy, iz);
            const int is = gd_start(gd, dir);
            const std::size_t s_dir = axis_stride(dir, nx, ny);
            eval_interface_riemann_device<kPpmRiemannHLLC>(gd, *d_base_sp, d_cw, d_ws, total_cells,
                                                           idx, cell, dir, i_s, is, s_dir, false,
                                                           do_fb_stage, d_fb_flag);
          });
    } else {
      enzo::batch::for_each_tile_offsets_batch<128>(
          d_toffs_iface_128[step], static_cast<std::size_t>(ng), ntiles_s3,
          [=](std::int32_t g, std::int32_t elem) noexcept {
            const PpmGridDesc &gd = d_descs[g];
            const PpmSubBox b = ppm_sweep_subbox(gd, dir, prune0, prune1, 0, 1);
            int ix, iy, iz;
            if (!ppm_unpack_subbox(b, elem, ix, iy, iz)) {
              return;
            }
            const int nx = gd.dims[0];
            const int ny = gd.dims[1];
            const std::size_t cell = cell_index_3d(ix, iy, iz, nx, ny);
            const std::size_t idx = gd.cell_offset + cell;
            const int i_s = coord_along(dir, ix, iy, iz);
            const int is = gd_start(gd, dir);
            const std::size_t s_dir = axis_stride(dir, nx, ny);
            eval_interface_riemann_device<-1>(gd, *d_base_sp, d_cw, d_ws, total_cells, idx, cell,
                                              dir, i_s, is, s_dir, false, do_fb_stage, d_fb_flag);
          });
    }

    /* Stage 3b: Race-free single-pass in-place HLL fallback.
       Skipped cleanly whenever conservative flux-positivity check (d_err_flag[1]) is 0;
       otherwise calls noinline fallback helper so normal cells run at minimal register pressure. */
    bool run_fb_stage = false;
    if (do_fb_stage) {
      const enzo::staging::Slice<std::int32_t> sl_fb{sl_flags.offset + sizeof(std::int32_t),
                                                     sizeof(std::int32_t), 1};
      run_fb_stage =
          (meta_pack.download_scalar(sl_fb, 0, enzo::target::FieldGroupIndex::kCount) != 0);
    }
    if (run_fb_stage) {
      enzo::batch::for_each_tile_offsets_batch<128>(
          d_toffs_iface_128[step], static_cast<std::size_t>(ng), ntiles_s3,
          [=](std::int32_t g, std::int32_t elem) noexcept {
            if (g == 0 && elem == 0) {
              d_err_flag[1] = 0;
            }
            const PpmGridDesc &gd = d_descs[g];
            const PpmSubBox b = ppm_sweep_subbox(gd, dir, prune0, prune1, 0, 1);
            int ix, iy, iz;
            if (!ppm_unpack_subbox(b, elem, ix, iy, iz)) {
              return;
            }
            const int nx = gd.dims[0];
            const int ny = gd.dims[1];
            const std::size_t cell = cell_index_3d(ix, iy, iz, nx, ny);
            const std::size_t idx = gd.cell_offset + cell;
            const int i_s = coord_along(dir, ix, iy, iz);
            const int is = gd_start(gd, dir);
            const int ie = gd_end(gd, dir);
            const std::size_t s_dir = axis_stride(dir, nx, ny);
            const std::size_t cm1 = cell - s_dir;
            const std::size_t idx_m1 = idx - s_dir;
            const Real *bslab = gd.baryon_slab;
            const std::size_t fstride = gd.baryon_stride;
            const Real *df_orig = d_ws + kWsDfOrig * total_cells;
            const Real df_c = df_orig[idx];

            bool trigger = false;
            if (i_s > is) {
              const Real d_m = load_field_safe(bslab, fstride, gd.fb.dens, cm1);
              const Real e_m = load_field_safe(bslab, fstride, gd.fb.te, cm1);
              if (d_m + df_orig[idx_m1] - df_c <= Real(0.0) || e_m < Real(0.0)) {
                trigger = true;
              }
            }
            if (!trigger && i_s <= ie) {
              const Real d_p = load_field_safe(bslab, fstride, gd.fb.dens, cell);
              const Real e_p = load_field_safe(bslab, fstride, gd.fb.te, cell);
              if (d_p + df_c - df_orig[idx + s_dir] <= Real(0.0) || e_p < Real(0.0)) {
                trigger = true;
              }
            }
            if (!trigger) {
              return;
            }

            eval_interface_riemann_fallback_noinline(gd, *d_base_sp, d_cw, d_ws, total_cells, idx,
                                                     cell, dir, i_s, is, s_dir);
          });
    }

    /* Stage 4: Fused upwind passive-colour reconstruction + flux kernel (Pass 4ab).
       Eliminates d_col_ql / d_col_qr HBM2 round-trips (3x smaller d_col_ws), skips the
       zero-weight side for upwind TwoShock Riemann solves, and parallelizes across (lc, idx)
       so every warp streams through one contiguous colour array with full L1/L2 coalescing. */
    Real *d_col_f_base = nullptr;
    for (int c0 = 0; c0 < max_ncolors; c0 += color_chunk) {
      const int nchunk = enzo::min<int>(color_chunk, max_ncolors - c0);
      Real *d_col_f = (d_col_ws != nullptr) ? d_col_ws : (d_ws + kWsP0 * total_cells);
      d_col_f_base = d_col_f;

      if (all_unif_dir && base_sp.riemann_solver == kPpmRiemannTwoShock && !run_fb_stage) {
        /* Upwind-only uniform-grid Pass 4ab kernel for TwoShock Riemann (col_wl and col_wr
           are mutually exclusive): omits the dead two-sided HLL/HLLC branch to slash
           register count and maximize SM occupancy. */
        const std::int32_t ntiles_4ab = h_toffs_iface_256[step].back();
        enzo::batch::for_each_tile_offsets_batch<256>(
            d_toffs_iface_256[step], static_cast<std::size_t>(ng), ntiles_4ab,
            [=](std::int32_t g, std::int32_t elem) noexcept {
              const PpmGridDesc &gd = d_descs[g];
              if (c0 >= gd.ncolors) {
                return;
              }
              const PpmSubBox b = ppm_sweep_subbox(gd, dir, prune0, prune1, 0, 1);
              int ix, iy, iz;
              if (!ppm_unpack_subbox(b, elem, ix, iy, iz)) {
                return;
              }
              const PpmSweepParams &bsp = *d_base_sp;
              const int nx = gd.dims[0];
              const int ny = gd.dims[1];
              const std::size_t cell = cell_index_3d(ix, iy, iz, nx, ny);
              const std::size_t idx = gd.cell_offset + cell;
              const int lc_end = enzo::min<int>(nchunk, gd.ncolors - c0);
              const Real col_wl = d_ws[kWsColWl * total_cells + idx];
              const Real col_wr = d_ws[kWsColWr * total_cells + idx];
              const bool need_l = (col_wl != Real(0.0));
              const bool need_r = (col_wr != Real(0.0));
              if (!need_l && !need_r) {
                for (int lc = 0; lc < lc_end; ++lc) {
                  d_col_f[static_cast<std::size_t>(lc) * total_cells + idx] = Real(0.0);
                }
                return;
              }
              const std::size_t s_dir = axis_stride(dir, nx, ny);
              const Real dx2i = Real(0.5) / d_cw[gd_cw_offset(gd, dir)];
              const int u_f = dir_vel_field(gd.fb, dir, 0);
              const std::size_t q_cell = need_l ? (cell - s_dir) : cell;
              const std::size_t q_idx = need_l ? (idx - s_dir) : idx;
              const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
              const Real u_q = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, q_cell);
              const bool use_cs = need_l ? (u_q <= Real(0.0)) : (u_q >= Real(0.0));
              Real w_arg;
              if (use_cs) {
                Real cs_q;
                if (bsp.pressure_free == 1) {
                  cs_q = bsp.tiny_val;
                } else {
                  const Real d_q =
                      load_field_safe(gd.baryon_slab, gd.baryon_stride, gd.fb.dens, q_cell);
                  cs_q = enzo::sqrt(bsp.gamma * pres_g[q_cell] / d_q);
                }
                const Real wave = need_l ? (u_q + cs_q) : -(u_q - cs_q);
                w_arg = enzo::max(Real(0.0), gd.dt * wave) * dx2i;
              } else {
                w_arg = gd.dt * u_q * dx2i;
              }
              const Real col_s = d_ws[(need_l ? kWsColSl : kWsColSr) * total_cells + idx];
              const Real col_w = need_l ? col_wl : col_wr;
              constexpr Real kFt = Real(4.0) / Real(3.0);
              Real a_q, a_l, a_r;
              if (need_l) {
                const Real c6 = w_arg * (Real(1.0) - kFt * w_arg);
                a_q = Real(6.0) * c6;
                a_l = w_arg - Real(3.0) * c6;
                a_r = Real(1.0) - w_arg - Real(3.0) * c6;
              } else if (use_cs) {
                const Real c6 = w_arg * (Real(1.0) - kFt * w_arg);
                a_q = Real(6.0) * c6;
                a_l = Real(1.0) - w_arg - Real(3.0) * c6;
                a_r = w_arg - Real(3.0) * c6;
              } else {
                const Real c6 = -w_arg * (Real(1.0) + kFt * w_arg);
                a_q = Real(6.0) * c6;
                a_l = Real(1.0) + w_arg - Real(3.0) * c6;
                a_r = -w_arg - Real(3.0) * c6;
              }
              const Real b_q = a_q * col_s;
              const Real b_l = a_l * col_s;
              const Real b_r = a_r * col_s;
              const Real fv_q =
                  (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + q_idx] : Real(0.0);
              const std::size_t qm2 = q_cell - 2 * s_dir;
              const std::size_t qm1 = q_cell - s_dir;
              const std::size_t qp1 = q_cell + s_dir;
              const std::size_t qp2 = q_cell + 2 * s_dir;

              for (int lc = 0; lc < lc_end; ++lc) {
                const int cf = d_colnum[gd.color_offset + c0 + lc];
                const Real *c_arr =
                    gd.baryon_slab + static_cast<std::size_t>(cf) * gd.baryon_stride;
                const Real cq = c_arr[q_cell];
                const PpmParabolaLR cp = reconstruct_prim_parabola_uniform(
                    c_arr[qm2], c_arr[qm1], cq, c_arr[qp1], c_arr[qp2], 0, Real(0.0),
                    bsp.ppm_flattening, fv_q);
                const Real col_v =
                    enzo::max(b_q * cq + b_l * cp.ql + b_r * cp.qr, bsp.color_floor_val);
                d_col_f[static_cast<std::size_t>(lc) * total_cells + idx] = col_w * col_v;
              }
            });
      } else if (all_unif_dir) {
        /* Dedicated uniform-grid Pass 4ab kernel over exact active-interface subbox. */
        const std::int32_t ntiles_4ab = h_toffs_iface_256[step].back();
        enzo::batch::for_each_tile_offsets_batch<256>(
            d_toffs_iface_256[step], static_cast<std::size_t>(ng), ntiles_4ab,
            [=](std::int32_t g, std::int32_t elem) noexcept {
              const PpmGridDesc &gd = d_descs[g];
              if (c0 >= gd.ncolors) {
                return;
              }
              const PpmSubBox b = ppm_sweep_subbox(gd, dir, prune0, prune1, 0, 1);
              int ix, iy, iz;
              if (!ppm_unpack_subbox(b, elem, ix, iy, iz)) {
                return;
              }
              const PpmSweepParams &bsp = *d_base_sp;
              const int nx = gd.dims[0];
              const int ny = gd.dims[1];
              const std::size_t cell = cell_index_3d(ix, iy, iz, nx, ny);
              const std::size_t idx = gd.cell_offset + cell;
              const int lc_end = enzo::min<int>(nchunk, gd.ncolors - c0);
              const Real col_wl = d_ws[kWsColWl * total_cells + idx];
              const Real col_wr = d_ws[kWsColWr * total_cells + idx];
              const bool need_l = (col_wl != Real(0.0));
              const bool need_r = (col_wr != Real(0.0));
              if (!need_l && !need_r) {
                for (int lc = 0; lc < lc_end; ++lc) {
                  d_col_f[static_cast<std::size_t>(lc) * total_cells + idx] = Real(0.0);
                }
                return;
              }
              const std::size_t s_dir = axis_stride(dir, nx, ny);
              const Real dx2i = Real(0.5) / d_cw[gd_cw_offset(gd, dir)];
              const int u_f = dir_vel_field(gd.fb, dir, 0);

              if (need_l != need_r) {
                const std::size_t q_cell = need_l ? (cell - s_dir) : cell;
                const std::size_t q_idx = need_l ? (idx - s_dir) : idx;
                const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
                const Real u_q = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, q_cell);
                const bool use_cs = need_l ? (u_q <= Real(0.0)) : (u_q >= Real(0.0));
                Real w_arg;
                if (use_cs) {
                  Real cs_q;
                  if (bsp.pressure_free == 1) {
                    cs_q = bsp.tiny_val;
                  } else {
                    const Real d_q =
                        load_field_safe(gd.baryon_slab, gd.baryon_stride, gd.fb.dens, q_cell);
                    cs_q = enzo::sqrt(bsp.gamma * pres_g[q_cell] / d_q);
                  }
                  const Real wave = need_l ? (u_q + cs_q) : -(u_q - cs_q);
                  w_arg = enzo::max(Real(0.0), gd.dt * wave) * dx2i;
                } else {
                  w_arg = gd.dt * u_q * dx2i;
                }
                const Real col_s = d_ws[(need_l ? kWsColSl : kWsColSr) * total_cells + idx];
                const Real col_w = need_l ? col_wl : col_wr;
                constexpr Real kFt = Real(4.0) / Real(3.0);
                Real a_q, a_l, a_r;
                if (need_l) {
                  const Real c6 = w_arg * (Real(1.0) - kFt * w_arg);
                  a_q = Real(6.0) * c6;
                  a_l = w_arg - Real(3.0) * c6;
                  a_r = Real(1.0) - w_arg - Real(3.0) * c6;
                } else if (use_cs) {
                  const Real c6 = w_arg * (Real(1.0) - kFt * w_arg);
                  a_q = Real(6.0) * c6;
                  a_l = Real(1.0) - w_arg - Real(3.0) * c6;
                  a_r = w_arg - Real(3.0) * c6;
                } else {
                  const Real c6 = -w_arg * (Real(1.0) + kFt * w_arg);
                  a_q = Real(6.0) * c6;
                  a_l = Real(1.0) + w_arg - Real(3.0) * c6;
                  a_r = -w_arg - Real(3.0) * c6;
                }
                const Real b_q = a_q * col_s;
                const Real b_l = a_l * col_s;
                const Real b_r = a_r * col_s;
                const Real fv_q =
                    (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + q_idx] : Real(0.0);
                const std::size_t qm2 = q_cell - 2 * s_dir;
                const std::size_t qm1 = q_cell - s_dir;
                const std::size_t qp1 = q_cell + s_dir;
                const std::size_t qp2 = q_cell + 2 * s_dir;

                for (int lc = 0; lc < lc_end; ++lc) {
                  const int cf = d_colnum[gd.color_offset + c0 + lc];
                  const Real *c_arr =
                      gd.baryon_slab + static_cast<std::size_t>(cf) * gd.baryon_stride;
                  const Real cq = c_arr[q_cell];
                  const PpmParabolaLR cp = reconstruct_prim_parabola_uniform(
                      c_arr[qm2], c_arr[qm1], cq, c_arr[qp1], c_arr[qp2], 0, Real(0.0),
                      bsp.ppm_flattening, fv_q);
                  const Real col_v =
                      enzo::max(b_q * cq + b_l * cp.ql + b_r * cp.qr, bsp.color_floor_val);
                  d_col_f[static_cast<std::size_t>(lc) * total_cells + idx] = col_w * col_v;
                }
              } else {
                const std::size_t cm1 = cell - s_dir;
                const std::size_t idx_m1 = idx - s_dir;
                const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
                const Real u_m = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, cm1);
                Real wl_arg;
                if (u_m <= Real(0.0)) {
                  const Real cs_m =
                      (bsp.pressure_free == 1)
                          ? bsp.tiny_val
                          : enzo::sqrt(
                                bsp.gamma * pres_g[cm1] /
                                load_field_safe(gd.baryon_slab, gd.baryon_stride, gd.fb.dens, cm1));
                  wl_arg = enzo::max(Real(0.0), gd.dt * (u_m + cs_m)) * dx2i;
                } else {
                  wl_arg = gd.dt * u_m * dx2i;
                }
                const Real u_p = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, cell);
                const bool right_pos = (u_p >= Real(0.0));
                Real wr_arg;
                if (right_pos) {
                  const Real cs_p =
                      (bsp.pressure_free == 1)
                          ? bsp.tiny_val
                          : enzo::sqrt(bsp.gamma * pres_g[cell] /
                                       load_field_safe(gd.baryon_slab, gd.baryon_stride, gd.fb.dens,
                                                       cell));
                  wr_arg = enzo::max(Real(0.0), -gd.dt * (u_p - cs_p)) * dx2i;
                } else {
                  wr_arg = gd.dt * u_p * dx2i;
                }
                const Real col_sl = d_ws[kWsColSl * total_cells + idx];
                const Real col_sr = d_ws[kWsColSr * total_cells + idx];
                const Real fv_m =
                    (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + idx_m1] : Real(0.0);
                const Real fv_p =
                    (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + idx] : Real(0.0);
                const std::size_t cm3 = cell - 3 * s_dir;
                const std::size_t cm2 = cell - 2 * s_dir;
                const std::size_t cp1 = cell + s_dir;
                const std::size_t cp2 = cell + 2 * s_dir;
                for (int lc = 0; lc < lc_end; ++lc) {
                  const int cf = d_colnum[gd.color_offset + c0 + lc];
                  const Real *c_arr =
                      gd.baryon_slab + static_cast<std::size_t>(cf) * gd.baryon_stride;
                  const Real c_m2 = c_arr[cm2];
                  const Real c_m1 = c_arr[cm1];
                  const Real c_0 = c_arr[cell];
                  const Real c_p1 = c_arr[cp1];
                  const PpmParabolaLR cp_m = reconstruct_prim_parabola_uniform(
                      c_arr[cm3], c_m2, c_m1, c_0, c_p1, 0, Real(0.0), bsp.ppm_flattening, fv_m);
                  const PpmParabolaLR cp_p = reconstruct_prim_parabola_uniform(
                      c_m2, c_m1, c_0, c_p1, c_arr[cp2], 0, Real(0.0), bsp.ppm_flattening, fv_p);
                  const Real colls_v =
                      enzo::max(ppm_char_avg_left(c_m1, cp_m.ql, cp_m.qr, wl_arg) * col_sl,
                                bsp.color_floor_val);
                  const Real col_r_avg = right_pos
                                             ? ppm_char_avg_right_pos(c_0, cp_p.ql, cp_p.qr, wr_arg)
                                             : ppm_char_avg_right(c_0, cp_p.ql, cp_p.qr, wr_arg);
                  const Real colrs_v = enzo::max(col_r_avg * col_sr, bsp.color_floor_val);
                  d_col_f[static_cast<std::size_t>(lc) * total_cells + idx] =
                      col_wl * colls_v + col_wr * colrs_v;
                }
              }
            });
      } else {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_descs, d_offs, d_cw, d_colnum, d_ws, d_col_f, d_base_sp)
#endif
        for (std::size_t idx = 0; idx < total_cells; ++idx) {
          const int g = find_grid_index(d_offs, ng, idx);
          const PpmGridDesc &gd = d_descs[g];
          const PpmSweepParams &bsp = *d_base_sp;
          if (dir >= gd.rank || gd_active(gd, dir) <= 1 || c0 >= gd.ncolors) {
            continue;
          }
          const std::size_t cell = idx - gd.cell_offset;
          const int nx = gd.dims[0];
          const int ny = gd.dims[1];
          int ix, iy, iz;
          unpack_cell_coords_32(cell, nx, ny, ix, iy, iz);
          const int i_s = coord_along(dir, ix, iy, iz);
          if (i_s < gd_start(gd, dir) || i_s > gd_end(gd, dir) + 1) {
            continue;
          }
          const int lc_end = enzo::min<int>(nchunk, gd.ncolors - c0);
          const Real col_wl = d_ws[kWsColWl * total_cells + idx];
          const Real col_wr = d_ws[kWsColWr * total_cells + idx];
          const bool need_l = (col_wl != Real(0.0));
          const bool need_r = (col_wr != Real(0.0));
          if (!need_l && !need_r) {
            for (int lc = 0; lc < lc_end; ++lc) {
              d_col_f[static_cast<std::size_t>(lc) * total_cells + idx] = Real(0.0);
            }
            continue;
          }
          const std::size_t s_dir = axis_stride(dir, nx, ny);
          const std::size_t cm1 = cell - s_dir;
          const std::size_t idx_m1 = idx - s_dir;
          const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
          const Real *dx_s = d_cw + gd_cw_offset(gd, dir);
          const int u_f = dir_vel_field(gd.fb, dir, 0);
          const bool is_unif = (gd.uniform_dx[dir] != 0);
          constexpr Real kHalf = Real(0.5);
          constexpr Real kSixth = Real(1.0) / Real(6.0);

          /* Fast branchless single-side upwind path (100% of TwoShock Riemann interfaces on
           uniform AMR grids): zero warp divergence across the 20-colour loop and minimal
           register pressure (no non-uniform PpmInterpCoeff structs live in registers). */
          if (is_unif && (need_l != need_r)) {
            const std::size_t q_cell = need_l ? cm1 : cell;
            const std::size_t q_idx = need_l ? idx_m1 : idx;
            const Real u_q = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, q_cell);
            const Real dx2i = kHalf / dx_s[0];
            const bool use_cs = need_l ? (u_q <= Real(0.0)) : (u_q >= Real(0.0));
            Real w_arg;
            if (use_cs) {
              Real cs_q;
              if (bsp.pressure_free == 1) {
                cs_q = bsp.tiny_val;
              } else {
                const Real d_q =
                    load_field_safe(gd.baryon_slab, gd.baryon_stride, gd.fb.dens, q_cell);
                cs_q = enzo::sqrt(bsp.gamma * pres_g[q_cell] / d_q);
              }
              const Real wave = need_l ? (u_q + cs_q) : -(u_q - cs_q);
              w_arg = enzo::max(Real(0.0), gd.dt * wave) * dx2i;
            } else {
              w_arg = gd.dt * u_q * dx2i;
            }
            const Real col_s = d_ws[(need_l ? kWsColSl : kWsColSr) * total_cells + idx];
            const Real col_w = need_l ? col_wl : col_wr;
            const Real fv_q =
                (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + q_idx] : Real(0.0);
            const std::size_t qm2 = q_cell - 2 * s_dir;
            const std::size_t qm1 = q_cell - s_dir;
            const std::size_t qp1 = q_cell + s_dir;
            const std::size_t qp2 = q_cell + 2 * s_dir;

            for (int lc = 0; lc < lc_end; ++lc) {
              const int cf = d_colnum[gd.color_offset + c0 + lc];
              const Real *c_arr = gd.baryon_slab + static_cast<std::size_t>(cf) * gd.baryon_stride;
              const Real cq = c_arr[q_cell];
              const PpmParabolaLR cp = ppm_reconstruct_scalar_cell(
                  c_arr[qm2], c_arr[qm1], cq, c_arr[qp1], c_arr[qp2], kHalf, kHalf, kHalf, kHalf,
                  kHalf, kHalf, kHalf, kHalf, kSixth, -kSixth, kHalf, kHalf, kSixth, -kSixth, 0,
                  Real(0.0), bsp.ppm_flattening, fv_q);
              const Real col_avg = need_l
                                       ? ppm_char_avg_left(cq, cp.ql, cp.qr, w_arg)
                                       : (use_cs ? ppm_char_avg_right_pos(cq, cp.ql, cp.qr, w_arg)
                                                 : ppm_char_avg_right(cq, cp.ql, cp.qr, w_arg));
              const Real col_v = enzo::max(col_avg * col_s, bsp.color_floor_val);
              d_col_f[static_cast<std::size_t>(lc) * total_cells + idx] = col_w * col_v;
            }
            continue;
          }

          /* General path: two-sided HLL/HLLC weights or non-uniform cell widths. */
          Real wl_arg = Real(0.0);
          Real col_sl = Real(0.0);
          Real fv_m = Real(0.0);
          PpmInterpCoeff icm_l{}, ic0_l{}, icp_l{};
          if (need_l) {
            const Real u_m = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, cm1);
            const Real dx2i_m = kHalf / (is_unif ? dx_s[0] : dx_s[i_s - 1]);
            if (u_m <= Real(0.0)) {
              Real cs_m;
              if (bsp.pressure_free == 1) {
                cs_m = bsp.tiny_val;
              } else {
                const Real d_m = load_field_safe(gd.baryon_slab, gd.baryon_stride, gd.fb.dens, cm1);
                cs_m = enzo::sqrt(bsp.gamma * pres_g[cm1] / d_m);
              }
              wl_arg = enzo::max(Real(0.0), gd.dt * (u_m + cs_m)) * dx2i_m;
            } else {
              wl_arg = gd.dt * u_m * dx2i_m;
            }
            col_sl = d_ws[kWsColSl * total_cells + idx];
            fv_m = (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + idx_m1] : Real(0.0);
            if (!is_unif) {
              const int im1 = i_s - 1;
              const int dx_m3_i = (im1 >= 3) ? (im1 - 3) : 0;
              icm_l = ppm_compute_interp_coeff(dx_s[dx_m3_i], dx_s[im1 - 2], dx_s[im1 - 1],
                                               dx_s[im1], gd.dt);
              ic0_l = ppm_compute_interp_coeff(dx_s[im1 - 2], dx_s[im1 - 1], dx_s[im1],
                                               dx_s[im1 + 1], gd.dt);
              icp_l = ppm_compute_interp_coeff(dx_s[im1 - 1], dx_s[im1], dx_s[im1 + 1],
                                               dx_s[im1 + 2], gd.dt);
            }
          }

          Real wr_arg = Real(0.0);
          Real col_sr = Real(0.0);
          Real fv_p = Real(0.0);
          bool right_pos = false;
          PpmInterpCoeff icm_r{}, ic0_r{}, icp_r{};
          if (need_r) {
            const Real u_p = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, cell);
            const Real dx2i_p = kHalf / (is_unif ? dx_s[0] : dx_s[i_s]);
            right_pos = (u_p >= Real(0.0));
            if (right_pos) {
              Real cs_p;
              if (bsp.pressure_free == 1) {
                cs_p = bsp.tiny_val;
              } else {
                const Real d_p =
                    load_field_safe(gd.baryon_slab, gd.baryon_stride, gd.fb.dens, cell);
                cs_p = enzo::sqrt(bsp.gamma * pres_g[cell] / d_p);
              }
              wr_arg = enzo::max(Real(0.0), -gd.dt * (u_p - cs_p)) * dx2i_p;
            } else {
              wr_arg = gd.dt * u_p * dx2i_p;
            }
            col_sr = d_ws[kWsColSr * total_cells + idx];
            fv_p = (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + idx] : Real(0.0);
            if (!is_unif) {
              const int dx_m3_i = (i_s >= 3) ? (i_s - 3) : 0;
              icm_r = ppm_compute_interp_coeff(dx_s[dx_m3_i], dx_s[i_s - 2], dx_s[i_s - 1],
                                               dx_s[i_s], gd.dt);
              ic0_r = ppm_compute_interp_coeff(dx_s[i_s - 2], dx_s[i_s - 1], dx_s[i_s],
                                               dx_s[i_s + 1], gd.dt);
              icp_r = ppm_compute_interp_coeff(dx_s[i_s - 1], dx_s[i_s], dx_s[i_s + 1],
                                               dx_s[i_s + 2], gd.dt);
            }
          }

          const std::size_t cm3 = cell - 3 * s_dir;
          const std::size_t cm2 = cell - 2 * s_dir;
          const std::size_t cp1 = cell + s_dir;
          const std::size_t cp2 = cell + 2 * s_dir;

          for (int lc = 0; lc < lc_end; ++lc) {
            const int cf = d_colnum[gd.color_offset + c0 + lc];
            const Real *c_arr = gd.baryon_slab + static_cast<std::size_t>(cf) * gd.baryon_stride;
            const Real c_m2 = c_arr[cm2];
            const Real c_m1 = c_arr[cm1];
            const Real c_0 = c_arr[cell];
            const Real c_p1 = c_arr[cp1];

            Real flux_v = Real(0.0);
            if (need_l) {
              const Real c_m3 = c_arr[cm3];
              const PpmParabolaLR cp_m =
                  is_unif
                      ? ppm_reconstruct_scalar_cell(c_m3, c_m2, c_m1, c_0, c_p1, kHalf, kHalf,
                                                    kHalf, kHalf, kHalf, kHalf, kHalf, kHalf,
                                                    kSixth, -kSixth, kHalf, kHalf, kSixth, -kSixth,
                                                    0, Real(0.0), bsp.ppm_flattening, fv_m)
                      : ppm_reconstruct_scalar_cell(
                            c_m3, c_m2, c_m1, c_0, c_p1, icm_l.c1, icm_l.c2, ic0_l.c1, ic0_l.c2,
                            icp_l.c1, icp_l.c2, ic0_l.c3, ic0_l.c4, ic0_l.c5, ic0_l.c6, icp_l.c3,
                            icp_l.c4, icp_l.c5, icp_l.c6, 0, Real(0.0), bsp.ppm_flattening, fv_m);
              const Real col_l_avg = ppm_char_avg_left(c_m1, cp_m.ql, cp_m.qr, wl_arg);
              const Real colls_v = enzo::max(col_l_avg * col_sl, bsp.color_floor_val);
              flux_v += col_wl * colls_v;
            }
            if (need_r) {
              const Real c_p2 = c_arr[cp2];
              const PpmParabolaLR cp_p =
                  is_unif
                      ? ppm_reconstruct_scalar_cell(c_m2, c_m1, c_0, c_p1, c_p2, kHalf, kHalf,
                                                    kHalf, kHalf, kHalf, kHalf, kHalf, kHalf,
                                                    kSixth, -kSixth, kHalf, kHalf, kSixth, -kSixth,
                                                    0, Real(0.0), bsp.ppm_flattening, fv_p)
                      : ppm_reconstruct_scalar_cell(
                            c_m2, c_m1, c_0, c_p1, c_p2, icm_r.c1, icm_r.c2, ic0_r.c1, ic0_r.c2,
                            icp_r.c1, icp_r.c2, ic0_r.c3, ic0_r.c4, ic0_r.c5, ic0_r.c6, icp_r.c3,
                            icp_r.c4, icp_r.c5, icp_r.c6, 0, Real(0.0), bsp.ppm_flattening, fv_p);
              const Real col_r_avg = right_pos
                                         ? ppm_char_avg_right_pos(c_0, cp_p.ql, cp_p.qr, wr_arg)
                                         : ppm_char_avg_right(c_0, cp_p.ql, cp_p.qr, wr_arg);
              const Real colrs_v = enzo::max(col_r_avg * col_sr, bsp.color_floor_val);
              flux_v += col_wr * colrs_v;
            }
            d_col_f[static_cast<std::size_t>(lc) * total_cells + idx] = flux_v;
          }
        }
      }

      /* Multi-chunk fallback only when color_chunk < max_ncolors */
      if (!fuse_col_post) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_descs, d_offs, d_colnum, d_col_f, d_base_sp) firstprivate(prune0, prune1)
#endif
        for (std::size_t idx = 0; idx < total_cells; ++idx) {
          const int g = find_grid_index(d_offs, ng, idx);
          const PpmGridDesc &gd = d_descs[g];
          const PpmSweepParams &bsp = *d_base_sp;
          if (dir >= gd.rank || gd_active(gd, dir) <= 1 || c0 >= gd.ncolors) {
            continue;
          }
          const std::size_t cell = idx - gd.cell_offset;
          const int nx = gd.dims[0];
          const int ny = gd.dims[1];
          int ix, iy, iz;
          unpack_cell_coords_32(cell, nx, ny, ix, iy, iz);
          if (prune0 >= 0 && prune0 < gd.rank && gd.active[prune0] > 1) {
            const int c_p0 = coord_along(prune0, ix, iy, iz);
            if (c_p0 < gd.start[prune0] || c_p0 > gd.end[prune0]) {
              continue;
            }
          }
          if (prune1 >= 0 && prune1 < gd.rank && gd.active[prune1] > 1) {
            const int c_p1 = coord_along(prune1, ix, iy, iz);
            if (c_p1 < gd.start[prune1] || c_p1 > gd.end[prune1]) {
              continue;
            }
          }
          const int i_s = coord_along(dir, ix, iy, iz);
          if (i_s < gd_start(gd, dir) || i_s > gd_end(gd, dir)) {
            continue;
          }
          const std::size_t s_dir = axis_stride(dir, nx, ny);
          const int lc_end = enzo::min<int>(nchunk, gd.ncolors - c0);
          for (int lc = 0; lc < lc_end; ++lc) {
            const int cf = d_colnum[gd.color_offset + c0 + lc];
            Real *c_arr = gd.baryon_slab + static_cast<std::size_t>(cf) * gd.baryon_stride;
            const std::size_t base_c = static_cast<std::size_t>(lc) * total_cells;
            const Real cn = c_arr[cell] + (d_col_f[base_c + idx] - d_col_f[base_c + idx + s_dir]);
            c_arr[cell] = enzo::max(cn, bsp.min_color_val);
          }
        }

        const std::size_t n_fe = total_face_elems[dir];
        const int n_sf = static_cast<int>(h_subfaces[dir].size());
        if (n_fe > 0 && n_sf > 0) {
          PpmSubgridFaceDesc *d_sfd = d_subfaces[dir];
          std::size_t *d_sfo = d_subface_offs[dir];
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_descs, d_colnum, d_col_f, d_sfd, d_sfo)
#endif
          for (std::size_t eidx = 0; eidx < n_fe; ++eidx) {
            const int s = find_grid_index(d_sfo, n_sf, eidx);
            const PpmSubgridFaceDesc &sf = d_sfd[s];
            const PpmGridDesc &gd = d_descs[sf.grid_idx];
            if (c0 >= gd.ncolors) {
              continue;
            }
            const std::size_t foff = eidx - d_sfo[s];
            std::size_t l_idx = 0, r_idx = 0;
            subface_lr_cells(sf, gd, dir, foff, l_idx, r_idx);
            const std::size_t r_off = static_cast<std::size_t>(sf.nfields) * sf.face_size;
            const int lc_end = enzo::min<int>(nchunk, gd.ncolors - c0);
            for (int lc = 0; lc < lc_end; ++lc) {
              const int cf = d_colnum[gd.color_offset + c0 + lc];
              const std::size_t base_c = static_cast<std::size_t>(lc) * total_cells;
              write_device_subface_flux(sf, foff, r_off, cf, d_col_f[base_c + l_idx],
                                        d_col_f[base_c + r_idx]);
            }
          }
        }
      }
    }

    /* Stage 5a (+ fused Pass 4c): Conservative Eulerian Hydro + Colour Update + d*e in kWsDfOrig
       over exact pruned subbox (on the final pruned sweep, only active [is, ie] cells run
       since Stage 6 reads unmodified ghost d*e directly from bslab without racing). */
    const Real *d_fused_col_f = fuse_col_post ? d_col_f_base : nullptr;
    const int s5_lo_off = is_last_pruned ? 0 : -3;
    const int s5_hi_off = is_last_pruned ? 0 : 3;
    const std::int32_t ntiles_s5 = h_toffs_s5_128[step].back();
    enzo::batch::for_each_tile_offsets_batch<128>(
        d_toffs_s5_128[step], static_cast<std::size_t>(ng), ntiles_s5,
        [=](std::int32_t g, std::int32_t elem) noexcept {
          const PpmGridDesc &gd = d_descs[g];
          const PpmSubBox b = ppm_sweep_subbox(gd, dir, prune0, prune1, s5_lo_off, s5_hi_off);
          int ix, iy, iz;
          if (!ppm_unpack_subbox(b, elem, ix, iy, iz)) {
            return;
          }
          const PpmSweepParams &bsp = *d_base_sp;
          const int nx = gd.dims[0];
          const int ny = gd.dims[1];
          const std::size_t cell = cell_index_3d(ix, iy, iz, nx, ny);
          const std::size_t idx = gd.cell_offset + cell;
          const int i_s = coord_along(dir, ix, iy, iz);
          Real *bslab = gd.baryon_slab;
          const std::size_t fstride = gd.baryon_stride;

          Real d_cur = load_field_safe(bslab, fstride, gd.fb.dens, cell);
          Real e_cur = load_field_safe(bslab, fstride, gd.fb.te, cell);

          if (i_s >= gd_start(gd, dir) && i_s <= gd_end(gd, dir)) {
            const std::size_t s_dir = axis_stride(dir, nx, ny);
            const std::size_t idx_p1 = idx + s_dir;
            const int u_f = dir_vel_field(gd.fb, dir, 0);
            const int v_f = dir_vel_field(gd.fb, dir, 1);
            const int w_f = dir_vel_field(gd.fb, dir, 2);
            const bool v_on = dir_vel_active(gd.rank, dir, 1) && (v_f >= 0);
            const bool w_on = dir_vel_active(gd.rank, dir, 2) && (w_f >= 0);
            const Real u_old = load_field_safe(bslab, fstride, u_f, cell);
            const Real v_old = v_on ? load_field_safe(bslab, fstride, v_f, cell) : Real(0.0);
            const Real w_old = w_on ? load_field_safe(bslab, fstride, w_f, cell) : Real(0.0);
            const Real ge_old = (bsp.dual_energy == 1 && gd.fb.ge >= 0)
                                    ? load_field_safe(bslab, fstride, gd.fb.ge, cell)
                                    : Real(0.0);
            const Real gr_v =
                (gd.gravity_on == 1 && gd.accel_slab != nullptr)
                    ? gd.accel_slab[static_cast<std::size_t>(dir) * gd.accel_stride + cell]
                    : Real(0.0);
            const Real dx_i = d_cw[gd_cw_offset(gd, dir) + i_s];
            const PpmSweepParams sp = make_grid_sweep_params(bsp, gd.dt, gd.rank, gd.gravity_on);
            const PpmCellUpdateOut upd = ppm_euler_update_cell(
                d_cur, e_cur, u_old, v_old, w_old, ge_old, gr_v, dx_i,
                d_ws[kWsDf * total_cells + idx], d_ws[kWsDf * total_cells + idx_p1],
                d_ws[kWsEf * total_cells + idx], d_ws[kWsEf * total_cells + idx_p1],
                d_ws[kWsUf * total_cells + idx], d_ws[kWsUf * total_cells + idx_p1],
                d_ws[kWsVf * total_cells + idx], d_ws[kWsVf * total_cells + idx_p1],
                d_ws[kWsWf * total_cells + idx], d_ws[kWsWf * total_cells + idx_p1],
                d_ws[kWsGef * total_cells + idx], d_ws[kWsGef * total_cells + idx_p1],
                d_ws[kWsUadv * total_cells + idx], d_ws[kWsUadv * total_cells + idx_p1], sp);
            if (upd.err != 0) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
              d_err_flag[0] = upd.err;
            }
            d_cur = upd.d;
            e_cur = upd.e;
            bslab[static_cast<std::size_t>(gd.fb.dens) * fstride + cell] = upd.d;
            bslab[static_cast<std::size_t>(gd.fb.te) * fstride + cell] = upd.e;
            bslab[static_cast<std::size_t>(u_f) * fstride + cell] = upd.u;
            if (v_on) {
              bslab[static_cast<std::size_t>(v_f) * fstride + cell] = upd.v;
            }
            if (w_on) {
              bslab[static_cast<std::size_t>(w_f) * fstride + cell] = upd.w;
            }
            if (bsp.dual_energy == 1 && gd.fb.ge >= 0) {
              bslab[static_cast<std::size_t>(gd.fb.ge) * fstride + cell] = upd.ge;
            }

            if (gd.mctp_mass_flux[dir] != nullptr) {
              const bool x_ok = (dir == 0) || (ix >= gd.start[0] && ix <= gd.end[0]);
              const bool y_ok =
                  (dir == 1) || (gd.rank < 2) || (iy >= gd.start[1] && iy <= gd.end[1]);
              const bool z_ok =
                  (dir == 2) || (gd.rank < 3) || (iz >= gd.start[2] && iz <= gd.end[2]);
              if (x_ok && y_ok && z_ok) {
                gd.mctp_mass_flux[dir][cell] = d_ws[kWsDf * total_cells + idx];
                if (i_s == gd_end(gd, dir)) {
                  gd.mctp_mass_flux[dir][cell + s_dir] = d_ws[kWsDf * total_cells + idx_p1];
                }
              }
            }

            if (d_fused_col_f != nullptr) {
              for (int lc = 0; lc < gd.ncolors; ++lc) {
                const int cf = d_colnum[gd.color_offset + lc];
                Real *c_arr = bslab + static_cast<std::size_t>(cf) * fstride;
                const std::size_t base_c = static_cast<std::size_t>(lc) * total_cells;
                const Real cn =
                    c_arr[cell] + (d_fused_col_f[base_c + idx] - d_fused_col_f[base_c + idx_p1]);
                c_arr[cell] = enzo::max(cn, bsp.min_color_val);
              }
            }
          }

          if (bsp.dual_energy == 1) {
            /* Store d*e in kWsDfOrig (never aliases d_col_f_base!) for Stage 6 pgas2d_dual. */
            d_ws[kWsDfOrig * total_cells + idx] = d_cur * e_cur;
          }
        });

    /* Stage 6 (Dual-energy sync) over exact pruned subbox. */
    if (base_sp.dual_energy == 1) {
      const int s6_lo_off = is_last_pruned ? 0 : -3;
      const int s6_hi_off = is_last_pruned ? 0 : 3;
      const std::int32_t ntiles_s6 = h_toffs_s6_256[step].back();
      enzo::batch::for_each_tile_offsets_batch<256>(
          d_toffs_s6_256[step], static_cast<std::size_t>(ng), ntiles_s6,
          [=](std::int32_t g, std::int32_t elem) noexcept {
            const PpmGridDesc &gd = d_descs[g];
            if (gd.fb.ge < 0) {
              return;
            }
            const PpmSubBox b = ppm_sweep_subbox(gd, dir, prune0, prune1, s6_lo_off, s6_hi_off);
            int ix, iy, iz;
            if (!ppm_unpack_subbox(b, elem, ix, iy, iz)) {
              return;
            }
            const PpmSweepParams &bsp = *d_base_sp;
            const int nx = gd.dims[0];
            const int ny = gd.dims[1];
            const std::size_t cell = cell_index_3d(ix, iy, iz, nx, ny);
            const std::size_t idx = gd.cell_offset + cell;
            const int i_s = coord_along(dir, ix, iy, iz);
            const int is_dir = gd_start(gd, dir);
            const int ie_dir = gd_end(gd, dir);
            const int i_lo = enzo::max(int(0), is_dir - 3);
            const int i_hi = enzo::min(gd_dim(gd, dir) - 1, ie_dir + 3);
            const std::size_t s_dir = axis_stride(dir, nx, ny);
            const std::size_t idx_m1 = (i_s > i_lo) ? (idx - s_dir) : idx;
            const std::size_t idx_p1 = (i_s < i_hi) ? (idx + s_dir) : idx;
            Real *bslab = gd.baryon_slab;
            const std::size_t fstride = gd.baryon_stride;
            const int u_f = dir_vel_field(gd.fb, dir, 0);
            const int v_f = dir_vel_field(gd.fb, dir, 1);
            const int w_f = dir_vel_field(gd.fb, dir, 2);
            const bool v_on = dir_vel_active(gd.rank, dir, 1) && (v_f >= 0);
            const bool w_on = dir_vel_active(gd.rank, dir, 2) && (w_f >= 0);

            const Real d_c = load_field_safe(bslab, fstride, gd.fb.dens, cell);
            const Real e_c = load_field_safe(bslab, fstride, gd.fb.te, cell);
            const Real ge_c = load_field_safe(bslab, fstride, gd.fb.ge, cell);
            const Real u_c = load_field_safe(bslab, fstride, u_f, cell);
            const Real v_c = v_on ? load_field_safe(bslab, fstride, v_f, cell) : Real(0.0);
            const Real w_c = w_on ? load_field_safe(bslab, fstride, w_f, cell) : Real(0.0);
            Real de_m1 = d_ws[kWsDfOrig * total_cells + idx_m1];
            Real de_p1 = d_ws[kWsDfOrig * total_cells + idx_p1];
            if (is_last_pruned) {
              if (i_s == is_dir && i_s > i_lo) {
                const std::size_t cm1 = cell - s_dir;
                de_m1 = load_field_safe(bslab, fstride, gd.fb.dens, cm1) *
                        load_field_safe(bslab, fstride, gd.fb.te, cm1);
              }
              if (i_s == ie_dir && i_s < i_hi) {
                const std::size_t cp1 = cell + s_dir;
                de_p1 = load_field_safe(bslab, fstride, gd.fb.dens, cp1) *
                        load_field_safe(bslab, fstride, gd.fb.te, cp1);
              }
            }
            const PpmDualSyncOut ds =
                ppm_dual_energy_sync_cell(d_c, e_c, ge_c, u_c, v_c, w_c, de_m1, de_p1, bsp);
            bslab[static_cast<std::size_t>(gd.fb.te) * fstride + cell] = ds.e;
            bslab[static_cast<std::size_t>(gd.fb.ge) * fstride + cell] = ds.ge;
          });
    }

    {
      const std::size_t n_fe = total_face_elems[dir];
      const int n_sf = static_cast<int>(h_subfaces[dir].size());
      if (n_fe > 0 && n_sf > 0) {
        PpmSubgridFaceDesc *d_sfd = d_subfaces[dir];
        std::size_t *d_sfo = d_subface_offs[dir];
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr( \
        d_descs, d_colnum, d_ws, d_fused_col_f, d_sfd, d_sfo, d_base_sp) firstprivate(n_sf, n_fe)
#endif
        for (std::size_t eidx = 0; eidx < n_fe; ++eidx) {
          const int s = find_grid_index(d_sfo, n_sf, eidx);
          const PpmSubgridFaceDesc &sf = d_sfd[s];
          const PpmGridDesc &gd = d_descs[sf.grid_idx];
          const PpmSweepParams &bsp = *d_base_sp;
          const std::size_t foff = eidx - d_sfo[s];
          std::size_t l_idx = 0, r_idx = 0;
          subface_lr_cells(sf, gd, dir, foff, l_idx, r_idx);
          const std::size_t r_off = static_cast<std::size_t>(sf.nfields) * sf.face_size;

          write_device_subface_flux(sf, foff, r_off, gd.fb.dens, d_ws[kWsDf * total_cells + l_idx],
                                    d_ws[kWsDf * total_cells + r_idx]);
          write_device_subface_flux(sf, foff, r_off, gd.fb.te, d_ws[kWsEf * total_cells + l_idx],
                                    d_ws[kWsEf * total_cells + r_idx]);

          for (int axis = 0; axis < 3; ++axis) {
            const int comp = (axis - dir + 3) % 3;
            if (comp == 0 || gd.active[axis] > 1) {
              const std::size_t ws_f = (comp == 0) ? kWsUf : ((comp == 1) ? kWsVf : kWsWf);
              const int v_f = dir_vel_field(gd.fb, dir, comp);
              write_device_subface_flux(sf, foff, r_off, v_f, d_ws[ws_f * total_cells + l_idx],
                                        d_ws[ws_f * total_cells + r_idx]);
            }
          }

          if (bsp.dual_energy == 1 && gd.fb.ge >= 0) {
            write_device_subface_flux(sf, foff, r_off, gd.fb.ge, d_ws[kWsGef * total_cells + l_idx],
                                      d_ws[kWsGef * total_cells + r_idx]);
          }

          if (d_fused_col_f != nullptr) {
            for (int c = 0; c < gd.ncolors; ++c) {
              const int cf = d_colnum[gd.color_offset + c];
              const std::size_t base_c = static_cast<std::size_t>(c) * total_cells;
              write_device_subface_flux(sf, foff, r_off, cf, d_fused_col_f[base_c + l_idx],
                                        d_fused_col_f[base_c + r_idx]);
            }
          }
        }
      }
    }
  }

  /* Check error flag once per batch (4 B D2H, tagged kCount) */
  const std::int32_t gpu_err =
      meta_pack.download_scalar(sl_flags, 0, enzo::target::FieldGroupIndex::kCount);

  /* Release pooled device buffers */
  if (d_col_ws != nullptr) {
    enzo::device_pool::free_device_slab(d_col_ws, col_ws_bytes);
  }
  enzo::device_pool::free_device_slab(d_ws, ws_bytes);

  if (gpu_err != 0) {
    ENZO_VFAIL("SolvePPM_DE_Batch (GPU): negative density/energy error code {}.\n", gpu_err);
  }

  return SUCCESS;
}
