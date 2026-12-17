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
#include "EnzoDevicePool.h"
#include "EnzoEOSPrimitives.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "ppm/PpmKernels.h"

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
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
constexpr std::size_t kWsTotalFields = 26;

inline Eint gd_dim(const PpmGridDesc &gd, Eint axis) noexcept {
  return (axis == 0) ? gd.dims[0] : ((axis == 1) ? gd.dims[1] : gd.dims[2]);
}
inline Eint gd_start(const PpmGridDesc &gd, Eint axis) noexcept {
  return (axis == 0) ? gd.start[0] : ((axis == 1) ? gd.start[1] : gd.start[2]);
}
inline Eint gd_end(const PpmGridDesc &gd, Eint axis) noexcept {
  return (axis == 0) ? gd.end[0] : ((axis == 1) ? gd.end[1] : gd.end[2]);
}
inline Eint gd_active(const PpmGridDesc &gd, Eint axis) noexcept {
  return (axis == 0) ? gd.active[0] : ((axis == 1) ? gd.active[1] : gd.active[2]);
}
inline std::size_t gd_cw_offset(const PpmGridDesc &gd, Eint axis) noexcept {
  return (axis == 0) ? gd.cw_offset[0] : ((axis == 1) ? gd.cw_offset[1] : gd.cw_offset[2]);
}

inline Eint find_grid_index(const std::size_t *offsets, Eint ngrids, std::size_t idx) noexcept {
  Eint lo = 0;
  Eint hi = ngrids - 1;
  while (lo < hi) {
    const Eint mid = lo + (hi - lo + 1) / 2;
    if (offsets[mid] <= idx) {
      lo = mid;
    } else {
      hi = mid - 1;
    }
  }
  return lo;
}

inline Eint dir_vel_field(const enzo::eos::FieldIndexBundle &fb, Eint dir, Eint comp) noexcept {
  /* comp 0 = normal u, 1 = transverse v, 2 = transverse w */
  const Eint axis = (dir + comp) % 3;
  if (axis == 0) {
    return fb.vel1;
  }
  if (axis == 1) {
    return fb.vel2;
  }
  return fb.vel3;
}

inline bool dir_vel_active(Eint rank, Eint dir, Eint comp) noexcept {
  const Eint axis = (dir + comp) % 3;
  return (axis < rank);
}

inline Real load_field_safe(const Real *bslab, std::size_t stride, Eint field_idx,
                            std::size_t cell) noexcept {
  return (field_idx >= 0) ? bslab[static_cast<std::size_t>(field_idx) * stride + cell] : Real(0.0);
}

inline std::size_t cell_index_3d(Eint ix, Eint iy, Eint iz, Eint nx, Eint ny) noexcept {
  return (static_cast<std::size_t>(iz) * static_cast<std::size_t>(ny) +
          static_cast<std::size_t>(iy)) *
             static_cast<std::size_t>(nx) +
         static_cast<std::size_t>(ix);
}

inline PpmSweepParams make_grid_sweep_params(const PpmSweepParams &base, Real dt, Eint rank,
                                             Eint gravity_on) noexcept {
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

inline Real compute_calcdiss_diff1(const PpmGridDesc &gd, const Real *cw_all, Eint dir, Eint ix,
                                   Eint iy, Eint iz, std::size_t cell, std::size_t cell_m1,
                                   Eint u_f, Eint v_f, Eint w_f, bool v_on, bool w_on) noexcept {
  constexpr Real kKparam = Real(0.1);
  const std::size_t nx_u = static_cast<std::size_t>(gd.dims[0]);
  const std::size_t ny_u = static_cast<std::size_t>(gd.dims[1]);
  const Real *bslab = gd.baryon_slab;
  const std::size_t fstride = gd.baryon_stride;

  const Real u_m1 = load_field_safe(bslab, fstride, u_f, cell_m1);
  const Real u_0 = load_field_safe(bslab, fstride, u_f, cell);
  Real diff = u_m1 - u_0;

  const Eint t1_axis = (dir + 1) % 3;
  const Eint t2_axis = (dir + 2) % 3;
  const Eint i_s = (dir == 0) ? ix : ((dir == 1) ? iy : iz);
  const Eint t1 = (t1_axis == 0) ? ix : ((t1_axis == 1) ? iy : iz);
  const Eint t2 = (t2_axis == 0) ? ix : ((t2_axis == 1) ? iy : iz);
  const std::size_t s_dir = (dir == 0) ? 1 : ((dir == 1) ? nx_u : nx_u * ny_u);
  const std::size_t s_t1 = (t1_axis == 0) ? 1 : ((t1_axis == 1) ? nx_u : nx_u * ny_u);
  const std::size_t s_t2 = (t2_axis == 0) ? 1 : ((t2_axis == 1) ? nx_u : nx_u * ny_u);
  const Real *dx_s = cw_all + gd_cw_offset(gd, dir);
  const Real *dy_s = cw_all + gd_cw_offset(gd, t1_axis);
  const Real *dz_s = cw_all + gd_cw_offset(gd, t2_axis);

  /* Transverse v term (nyz = dims[t1_axis]) */
  const Eint dim_t1 = gd_dim(gd, t1_axis);
  if (dim_t1 > 1 && t1 > 0 && t1 < dim_t1 - 1 && v_on) {
    const std::size_t cm = cell - s_t1;
    const std::size_t cp = cell + s_t1;
    const Real vm0 = load_field_safe(bslab, fstride, v_f, cm);
    const Real vmm = load_field_safe(bslab, fstride, v_f, cm - s_dir);
    const Real vp0 = load_field_safe(bslab, fstride, v_f, cp);
    const Real vpm = load_field_safe(bslab, fstride, v_f, cp - s_dir);
    const Real vdiff1 = (vm0 + vmm) - (vp0 + vpm);
    const Real qv = Real(0.25) * (dx_s[i_s] + dx_s[i_s - 1]) /
                    (Real(0.5) * (dy_s[t1 + 1] + dy_s[t1 - 1]) + dy_s[t1]);
    diff += qv * vdiff1;
  }

  /* Transverse w term (nzz = active[t2_axis], dim[t2_axis] > 1) */
  const Eint dim_t2 = gd_dim(gd, t2_axis);
  if (gd_active(gd, t2_axis) > 1 && dim_t2 > 1 && t2 > 0 && t2 < dim_t2 - 1 && w_on) {
    const std::size_t cm = cell - s_t2;
    const std::size_t cp = cell + s_t2;
    const Real wm0 = load_field_safe(bslab, fstride, w_f, cm);
    const Real wmm = load_field_safe(bslab, fstride, w_f, cm - s_dir);
    const Real wp0 = load_field_safe(bslab, fstride, w_f, cp);
    const Real wpm = load_field_safe(bslab, fstride, w_f, cp - s_dir);
    const Real wdiff1 = (wm0 + wmm) - (wp0 + wpm);
    const Real qw = Real(0.25) * (dx_s[i_s] + dx_s[i_s - 1]) /
                    (Real(0.5) * (dz_s[t2 + 1] + dz_s[t2 - 1]) + dz_s[t2]);
    diff += qw * wdiff1;
  }

  return kKparam * enzo::max(Real(0.0), diff);
}

inline Real compute_calcdiss_difftemp2(const PpmGridDesc &gd, const Real *cw_all, Eint dir, Eint ix,
                                       Eint iy, Eint iz, std::size_t cell, std::size_t cell_m2,
                                       std::size_t cell_p1, Eint u_f, Eint v_f, Eint w_f, bool v_on,
                                       bool w_on) noexcept {
  constexpr Real kNu1 = Real(2.0);
  const std::size_t nx_u = static_cast<std::size_t>(gd.dims[0]);
  const std::size_t ny_u = static_cast<std::size_t>(gd.dims[1]);
  const Real *bslab = gd.baryon_slab;
  const std::size_t fstride = gd.baryon_stride;

  const Real u_m2 = load_field_safe(bslab, fstride, u_f, cell_m2);
  const Real u_p1 = load_field_safe(bslab, fstride, u_f, cell_p1);
  Real dt_val = u_m2 - u_p1;

  const Eint t1_axis = (dir + 1) % 3;
  const Eint t2_axis = (dir + 2) % 3;
  const Eint i_s = (dir == 0) ? ix : ((dir == 1) ? iy : iz);
  const Eint t1 = (t1_axis == 0) ? ix : ((t1_axis == 1) ? iy : iz);
  const Eint t2 = (t2_axis == 0) ? ix : ((t2_axis == 1) ? iy : iz);
  const std::size_t s_dir = (dir == 0) ? 1 : ((dir == 1) ? nx_u : nx_u * ny_u);
  const std::size_t s_t1 = (t1_axis == 0) ? 1 : ((t1_axis == 1) ? nx_u : nx_u * ny_u);
  const std::size_t s_t2 = (t2_axis == 0) ? 1 : ((t2_axis == 1) ? nx_u : nx_u * ny_u);
  const Real *dx_s = cw_all + gd_cw_offset(gd, dir);
  const Real *dy_s = cw_all + gd_cw_offset(gd, t1_axis);
  const Real *dz_s = cw_all + gd_cw_offset(gd, t2_axis);

  const Eint dim_t1 = gd_dim(gd, t1_axis);
  if (dim_t1 > 1 && t1 > 1 && t1 < dim_t1 - 2 && v_on) {
    const std::size_t cm = cell - 2 * s_t1;
    const std::size_t cp = cell + 2 * s_t1;
    const Real vm0 = load_field_safe(bslab, fstride, v_f, cm);
    const Real vmm = load_field_safe(bslab, fstride, v_f, cm - s_dir);
    const Real vp0 = load_field_safe(bslab, fstride, v_f, cp);
    const Real vpm = load_field_safe(bslab, fstride, v_f, cp - s_dir);
    const Real vdiff2 = (vm0 + vmm) - (vp0 + vpm);
    const Real qa =
        Real(0.5) * (Real(0.5) * (dx_s[i_s + 1] + dx_s[i_s - 2]) + dx_s[i_s] + dx_s[i_s - 1]) /
        (Real(0.5) * (dy_s[t1 + 2] + dy_s[t1 - 2]) + dy_s[t1 + 1] + dy_s[t1] + dy_s[t1 - 1]);
    dt_val += qa * vdiff2;
  }

  const Eint dim_t2 = gd_dim(gd, t2_axis);
  if (gd_active(gd, t2_axis) > 1 && dim_t2 > 1 && t2 > 1 && t2 < dim_t2 - 2 && w_on) {
    const std::size_t cm = cell - 2 * s_t2;
    const std::size_t cp = cell + 2 * s_t2;
    const Real wm0 = load_field_safe(bslab, fstride, w_f, cm);
    const Real wmm = load_field_safe(bslab, fstride, w_f, cm - s_dir);
    const Real wp0 = load_field_safe(bslab, fstride, w_f, cp);
    const Real wpm = load_field_safe(bslab, fstride, w_f, cp - s_dir);
    const Real wdiff2 = (wm0 + wmm) - (wp0 + wpm);
    const Real qb =
        Real(0.5) * (Real(0.5) * (dx_s[i_s + 1] + dx_s[i_s - 2]) + dx_s[i_s] + dx_s[i_s - 1]) /
        (Real(0.5) * (dz_s[t2 + 2] + dz_s[t2 - 2]) + dz_s[t2 + 1] + dz_s[t2] + dz_s[t2 - 1]);
    dt_val += qb * wdiff2;
  }

  return enzo::max(Real(0.0), kNu1 * dt_val);
}

ENZO_END_DECLARE_TARGET

PpmSweepParams build_base_sweep_params(Eint ppm_diff, Eint ppm_flat, Eint ppm_steep) noexcept {
  PpmSweepParams sp{};
  sp.gamma = Gamma;
  sp.dt = Real(0.0);
  sp.eta1 = DualEnergyFormalismEta1;
  sp.eta2 = DualEnergyFormalismEta2;
  sp.small_rho = SmallRho;
  sp.tiny_val = tiny_number;
  sp.min_pressure = tiny_number;
  sp.color_floor_val = Real(1.0e-35);
  sp.min_color_val = Real(1.0e-5) * tiny_number;
  sp.twoshock_tol = (sizeof(Real) == 4) ? Real(1.0e-7) : Real(1.0e-14);
  sp.rank = 3;
  sp.dual_energy = DualEnergyFormalism;
  sp.gravity_on = 0;
  sp.pressure_free = PressureFree;
  sp.ppm_diffusion = ppm_diff;
  sp.ppm_flattening = ppm_flat;
  sp.ppm_steepening = ppm_steep;
  sp.cons_rec = ConservativeReconstruction;
  sp.pos_rec = PositiveReconstruction;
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

struct CpuPpmLineScratch {
  std::vector<Real> d, e, p, u, v, w, ge, gr;
  std::vector<Real> flat, diff, flattemp, sigma, kappa, difftemp;
  std::vector<Real> c1, c2, c3, c4, c5, c6, dx2i, dxdt2;
  std::vector<Real> dd, du, dv, dw, dp;
  std::vector<Real> dl, dr, pl, pr, ul, ur, vl, vr, wl, wr, gel, ger;
  std::vector<Real> df, ef, uf, vf, wf, gef, u_adv;
  std::vector<Real> col_sl, col_sr, col_wl, col_wr;
  std::vector<Real> col, coll, colr, colf;
  std::vector<Real> de_prod;

  void ensure(std::size_t n) {
    if (d.size() >= n) {
      return;
    }
    d.resize(n);
    e.resize(n);
    p.resize(n);
    u.resize(n);
    v.resize(n);
    w.resize(n);
    ge.resize(n);
    gr.resize(n);
    flat.resize(n);
    diff.resize(n);
    flattemp.resize(n);
    sigma.resize(n);
    kappa.resize(n);
    difftemp.resize(n);
    c1.resize(n);
    c2.resize(n);
    c3.resize(n);
    c4.resize(n);
    c5.resize(n);
    c6.resize(n);
    dx2i.resize(n);
    dxdt2.resize(n);
    dd.resize(n);
    du.resize(n);
    dv.resize(n);
    dw.resize(n);
    dp.resize(n);
    dl.resize(n);
    dr.resize(n);
    pl.resize(n);
    pr.resize(n);
    ul.resize(n);
    ur.resize(n);
    vl.resize(n);
    vr.resize(n);
    wl.resize(n);
    wr.resize(n);
    gel.resize(n);
    ger.resize(n);
    df.resize(n);
    ef.resize(n);
    uf.resize(n);
    vf.resize(n);
    wf.resize(n);
    gef.resize(n);
    u_adv.resize(n);
    col_sl.resize(n);
    col_sr.resize(n);
    col_wl.resize(n);
    col_wr.resize(n);
    col.resize(n);
    coll.resize(n);
    colr.resize(n);
    colf.resize(n);
    de_prod.resize(n);
  }
};

Eint cpu_run_ppm_line(const PpmGridDesc &gd, const Real *cw_all, const Eint *colnum_all,
                      const Real *pres_grid, const Real *diff_grid,
                      const PpmSubgridFaceDesc *subfaces, Eint n_subfaces, Eint dir, Eint t1_coord,
                      Eint t2_coord, PpmSweepParams sp, CpuPpmLineScratch &sc) {
  const Eint nx = gd.dims[0];
  const Eint ny = gd.dims[1];
  const Eint nline = gd.dims[dir];
  const Eint is = gd.start[dir];
  const Eint ie = gd.end[dir];
  const Real *dx = cw_all + gd.cw_offset[dir];

  const Eint t1_axis = (dir + 1) % 3;
  const Eint t2_axis = (dir + 2) % 3;
  const Eint u_f = dir_vel_field(gd.fb, dir, 0);
  const Eint v_f = dir_vel_field(gd.fb, dir, 1);
  const Eint w_f = dir_vel_field(gd.fb, dir, 2);
  const bool v_on = dir_vel_active(gd.rank, dir, 1) && (v_f >= 0);
  const bool w_on = dir_vel_active(gd.rank, dir, 2) && (w_f >= 0);

  Real *bslab = gd.baryon_slab;
  const std::size_t fstride = gd.baryon_stride;
  const Real *aslab = gd.accel_slab;
  const std::size_t astride = gd.accel_stride;

  const std::size_t stride_dir =
      (dir == 0) ? 1
                 : ((dir == 1) ? static_cast<std::size_t>(nx)
                               : static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
  Eint base_c[3] = {0, 0, 0};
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

  for (Eint i = 0; i < nline; ++i) {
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

  /* 1. calcdiss flattening (diffcoef was precomputed read-only across all pencils) */
  if (sp.ppm_flattening != 0) {
    for (Eint i = is - 1; i <= ie + 1; ++i) {
      Eint ism = i, isp = i;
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
    for (Eint i = is - 1; i <= ie + 1; ++i) {
      if (sc.p[i + 1] - sc.p[i - 1] < Real(0.0)) {
        sc.flat[i] = enzo::max(sc.flattemp[i], sc.flattemp[i + 1]);
      } else {
        sc.flat[i] = enzo::max(sc.flattemp[i], sc.flattemp[i - 1]);
      }
    }
  }

  /* 2. Interpolation coefficients */
  for (Eint i = is - 2; i <= ie + 2; ++i) {
    const Eint i_m2 = (i >= 2) ? (i - 2) : 0;
    const Eint i_p1 = (i + 1 < nline) ? (i + 1) : (nline - 1);
    const PpmInterpCoeff ic = ppm_compute_interp_coeff(dx[i_m2], dx[i - 1], dx[i], dx[i_p1], sp.dt);
    sc.c1[i] = ic.c1;
    sc.c2[i] = ic.c2;
    sc.c3[i] = ic.c3;
    sc.c4[i] = ic.c4;
    sc.c5[i] = ic.c5;
    sc.c6[i] = ic.c6;
    sc.dx2i[i] = ic.dx2i;
    sc.dxdt2[i] = ic.dxdt2;
  }

  /* 3. Parabolic reconstruction */
  if (sp.cons_rec == 1) {
    for (Eint i = is - 2; i <= ie + 2; ++i) {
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
    for (Eint i = is - 1; i <= ie + 1; ++i) {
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

      const PpmParabolaLR pp_lr =
          ppm_mono_flat_check(sc.p[i - 1], sc.p[i], sc.p[i + 1],
                              sc.c3[i] * sc.p[i - 1] + sc.c4[i] * sc.p[i] +
                                  sc.c5[i] * sc.dp[i - 1] + sc.c6[i] * sc.dp[i],
                              sc.c3[i + 1] * sc.p[i] + sc.c4[i + 1] * sc.p[i + 1] +
                                  sc.c5[i + 1] * sc.dp[i] + sc.c6[i + 1] * sc.dp[i + 1],
                              sp.ppm_flattening, fv);
      sc.pl[i] = pp_lr.ql;
      sc.pr[i] = pp_lr.qr;

      const PpmParabolaLR up_lr =
          ppm_mono_flat_check(sc.u[i - 1], sc.u[i], sc.u[i + 1],
                              sc.c3[i] * sc.u[i - 1] + sc.c4[i] * sc.u[i] +
                                  sc.c5[i] * sc.du[i - 1] + sc.c6[i] * sc.du[i],
                              sc.c3[i + 1] * sc.u[i] + sc.c4[i + 1] * sc.u[i + 1] +
                                  sc.c5[i + 1] * sc.du[i] + sc.c6[i + 1] * sc.du[i + 1],
                              sp.ppm_flattening, fv);
      sc.ul[i] = up_lr.ql;
      sc.ur[i] = up_lr.qr;

      const PpmParabolaLR vp_lr =
          ppm_mono_flat_check(sc.v[i - 1], sc.v[i], sc.v[i + 1],
                              sc.c3[i] * sc.v[i - 1] + sc.c4[i] * sc.v[i] +
                                  sc.c5[i] * sc.dv[i - 1] + sc.c6[i] * sc.dv[i],
                              sc.c3[i + 1] * sc.v[i] + sc.c4[i + 1] * sc.v[i + 1] +
                                  sc.c5[i + 1] * sc.dv[i] + sc.c6[i + 1] * sc.dv[i + 1],
                              sp.ppm_flattening, fv);
      sc.vl[i] = vp_lr.ql;
      sc.vr[i] = vp_lr.qr;

      const PpmParabolaLR wp_lr =
          ppm_mono_flat_check(sc.w[i - 1], sc.w[i], sc.w[i + 1],
                              sc.c3[i] * sc.w[i - 1] + sc.c4[i] * sc.w[i] +
                                  sc.c5[i] * sc.dw[i - 1] + sc.c6[i] * sc.dw[i],
                              sc.c3[i + 1] * sc.w[i] + sc.c4[i + 1] * sc.w[i + 1] +
                                  sc.c5[i + 1] * sc.dw[i] + sc.c6[i + 1] * sc.dw[i + 1],
                              sp.ppm_flattening, fv);
      sc.wl[i] = wp_lr.ql;
      sc.wr[i] = wp_lr.qr;

      if (sp.dual_energy == 1) {
        const PpmParabolaLR gep = ppm_reconstruct_scalar_cell(
            sc.ge[i - 2], sc.ge[i - 1], sc.ge[i], sc.ge[i + 1], sc.ge[i + 2], sc.c1[i - 1],
            sc.c2[i - 1], sc.c1[i], sc.c2[i], sc.c1[i + 1], sc.c2[i + 1], sc.c3[i], sc.c4[i],
            sc.c5[i], sc.c6[i], sc.c3[i + 1], sc.c4[i + 1], sc.c5[i + 1], sc.c6[i + 1], 0,
            Real(0.0), sp.ppm_flattening, fv);
        sc.gel[i] = gep.ql;
        sc.ger[i] = gep.qr;
      } else {
        sc.gel[i] = Real(0.0);
        sc.ger[i] = Real(0.0);
      }
    }
  } else {
#ifdef _OPENMP
#pragma omp simd
#endif
    for (Eint i = is - 1; i <= ie + 1; ++i) {
      const Real fv = sc.flat[i];
      const Real stv =
          (sp.ppm_steepening != 0)
              ? ppm_steepen_coeff(sc.d[i - 2], sc.d[i - 1], sc.d[i], sc.d[i + 1], sc.d[i + 2],
                                  sc.p[i - 1], sc.p[i + 1], dx[i - 2], dx[i - 1], dx[i], dx[i + 1],
                                  dx[i + 2], sp.gamma, sp.tiny_val)
              : Real(0.0);
      const PpmParabolaLR dp_lr = ppm_reconstruct_scalar_cell(
          sc.d[i - 2], sc.d[i - 1], sc.d[i], sc.d[i + 1], sc.d[i + 2], sc.c1[i - 1], sc.c2[i - 1],
          sc.c1[i], sc.c2[i], sc.c1[i + 1], sc.c2[i + 1], sc.c3[i], sc.c4[i], sc.c5[i], sc.c6[i],
          sc.c3[i + 1], sc.c4[i + 1], sc.c5[i + 1], sc.c6[i + 1], sp.ppm_steepening, stv,
          sp.ppm_flattening, fv);
      sc.dl[i] = dp_lr.ql;
      sc.dr[i] = dp_lr.qr;

      const PpmParabolaLR pp_lr = ppm_reconstruct_scalar_cell(
          sc.p[i - 2], sc.p[i - 1], sc.p[i], sc.p[i + 1], sc.p[i + 2], sc.c1[i - 1], sc.c2[i - 1],
          sc.c1[i], sc.c2[i], sc.c1[i + 1], sc.c2[i + 1], sc.c3[i], sc.c4[i], sc.c5[i], sc.c6[i],
          sc.c3[i + 1], sc.c4[i + 1], sc.c5[i + 1], sc.c6[i + 1], 0, Real(0.0), sp.ppm_flattening,
          fv);
      sc.pl[i] = pp_lr.ql;
      sc.pr[i] = pp_lr.qr;

      const PpmParabolaLR up_lr = ppm_reconstruct_scalar_cell(
          sc.u[i - 2], sc.u[i - 1], sc.u[i], sc.u[i + 1], sc.u[i + 2], sc.c1[i - 1], sc.c2[i - 1],
          sc.c1[i], sc.c2[i], sc.c1[i + 1], sc.c2[i + 1], sc.c3[i], sc.c4[i], sc.c5[i], sc.c6[i],
          sc.c3[i + 1], sc.c4[i + 1], sc.c5[i + 1], sc.c6[i + 1], 0, Real(0.0), sp.ppm_flattening,
          fv);
      sc.ul[i] = up_lr.ql;
      sc.ur[i] = up_lr.qr;

      const PpmParabolaLR vp_lr = ppm_reconstruct_scalar_cell(
          sc.v[i - 2], sc.v[i - 1], sc.v[i], sc.v[i + 1], sc.v[i + 2], sc.c1[i - 1], sc.c2[i - 1],
          sc.c1[i], sc.c2[i], sc.c1[i + 1], sc.c2[i + 1], sc.c3[i], sc.c4[i], sc.c5[i], sc.c6[i],
          sc.c3[i + 1], sc.c4[i + 1], sc.c5[i + 1], sc.c6[i + 1], 0, Real(0.0), sp.ppm_flattening,
          fv);
      sc.vl[i] = vp_lr.ql;
      sc.vr[i] = vp_lr.qr;

      const PpmParabolaLR wp_lr = ppm_reconstruct_scalar_cell(
          sc.w[i - 2], sc.w[i - 1], sc.w[i], sc.w[i + 1], sc.w[i + 2], sc.c1[i - 1], sc.c2[i - 1],
          sc.c1[i], sc.c2[i], sc.c1[i + 1], sc.c2[i + 1], sc.c3[i], sc.c4[i], sc.c5[i], sc.c6[i],
          sc.c3[i + 1], sc.c4[i + 1], sc.c5[i + 1], sc.c6[i + 1], 0, Real(0.0), sp.ppm_flattening,
          fv);
      sc.wl[i] = wp_lr.ql;
      sc.wr[i] = wp_lr.qr;

      if (sp.dual_energy == 1) {
        const PpmParabolaLR gep = ppm_reconstruct_scalar_cell(
            sc.ge[i - 2], sc.ge[i - 1], sc.ge[i], sc.ge[i + 1], sc.ge[i + 2], sc.c1[i - 1],
            sc.c2[i - 1], sc.c1[i], sc.c2[i], sc.c1[i + 1], sc.c2[i + 1], sc.c3[i], sc.c4[i],
            sc.c5[i], sc.c6[i], sc.c3[i + 1], sc.c4[i + 1], sc.c5[i + 1], sc.c6[i + 1], 0,
            Real(0.0), sp.ppm_flattening, fv);
        sc.gel[i] = gep.ql;
        sc.ger[i] = gep.qr;
      } else {
        sc.gel[i] = Real(0.0);
        sc.ger[i] = Real(0.0);
      }
    }
  }

  /* 4. Interface states + Riemann solver */
#ifdef _OPENMP
#pragma omp simd
#endif
  for (Eint i = is; i <= ie + 1; ++i) {
    const PpmHydroParabolas pm{sc.dl[i - 1], sc.dr[i - 1], sc.pl[i - 1],  sc.pr[i - 1],
                               sc.ul[i - 1], sc.ur[i - 1], sc.vl[i - 1],  sc.vr[i - 1],
                               sc.wl[i - 1], sc.wr[i - 1], sc.gel[i - 1], sc.ger[i - 1]};
    const PpmHydroParabolas pp{sc.dl[i], sc.dr[i], sc.pl[i], sc.pr[i], sc.ul[i],  sc.ur[i],
                               sc.vl[i], sc.vr[i], sc.wl[i], sc.wr[i], sc.gel[i], sc.ger[i]};
    const PpmInterfaceHydro st = ppm_compute_interface_states(
        sc.d[i - 1], sc.p[i - 1], sc.u[i - 1], sc.v[i - 1], sc.w[i - 1], sc.ge[i - 1], sc.gr[i - 1],
        sc.dx2i[i - 1], pm, sc.d[i], sc.p[i], sc.u[i], sc.v[i], sc.w[i], sc.ge[i], sc.gr[i],
        sc.dx2i[i], sc.dxdt2[i], pp, i, is, sp);
    const PpmRiemannOut r = ppm_solve_riemann(
        st, sc.d[i - 1], sc.d[i], sc.e[i - 1], sc.e[i], sc.u[i - 1], sc.u[i], sc.v[i - 1], sc.v[i],
        sc.w[i - 1], sc.w[i], sc.ge[i - 1], sc.ge[i], sc.diff[i], dx[i], sp);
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

  /* 4b. RiemannSolverFallback to HLL if any active cell yields dnu <= 0 */
  if (sp.riemann_fallback != 0 && sp.riemann_solver != HLL) {
    for (Eint i = is; i <= ie; ++i) {
      if (sc.d[i] + sc.df[i] - sc.df[i + 1] <= Real(0.0) || sc.e[i] < Real(0.0)) {
        for (Eint fi = i; fi <= i + 1; ++fi) {
          const PpmHydroParabolas pm{sc.dl[fi - 1], sc.dr[fi - 1], sc.pl[fi - 1],  sc.pr[fi - 1],
                                     sc.ul[fi - 1], sc.ur[fi - 1], sc.vl[fi - 1],  sc.vr[fi - 1],
                                     sc.wl[fi - 1], sc.wr[fi - 1], sc.gel[fi - 1], sc.ger[fi - 1]};
          const PpmHydroParabolas pp{sc.dl[fi], sc.dr[fi], sc.pl[fi],  sc.pr[fi],
                                     sc.ul[fi], sc.ur[fi], sc.vl[fi],  sc.vr[fi],
                                     sc.wl[fi], sc.wr[fi], sc.gel[fi], sc.ger[fi]};
          const PpmInterfaceHydro st = ppm_compute_interface_states(
              sc.d[fi - 1], sc.p[fi - 1], sc.u[fi - 1], sc.v[fi - 1], sc.w[fi - 1], sc.ge[fi - 1],
              sc.gr[fi - 1], sc.dx2i[fi - 1], pm, sc.d[fi], sc.p[fi], sc.u[fi], sc.v[fi], sc.w[fi],
              sc.ge[fi], sc.gr[fi], sc.dx2i[fi], sc.dxdt2[fi], pp, fi, is, sp);
          const PpmRiemannOut r =
              ppm_riemann_hll(st, sc.d[fi - 1], sc.d[fi], sc.e[fi - 1], sc.e[fi], sc.u[fi - 1],
                              sc.u[fi], sc.v[fi - 1], sc.v[fi], sc.w[fi - 1], sc.w[fi],
                              sc.ge[fi - 1], sc.ge[fi], sc.diff[fi], dx[fi], sp);
          sc.df[fi] = r.df;
          sc.ef[fi] = r.ef;
          sc.uf[fi] = r.uf;
          sc.vf[fi] = r.vf;
          sc.wf[fi] = r.wf;
          sc.gef[fi] = r.gef;
          sc.u_adv[fi] = r.u_adv;
          sc.col_sl[fi] = st.col_scale_l;
          sc.col_sr[fi] = st.col_scale_r;
          sc.col_wl[fi] = r.col_wl;
          sc.col_wr[fi] = r.col_wr;
        }
      }
    }
  }

  /* 5. Passive colour advection + SubgridFluxes colour save (before u/d/p are overwritten) */
  for (Eint c = 0; c < gd.ncolors; ++c) {
    const Eint cf = colnum_all[gd.color_offset + c];
    Real *c_ptr = bslab + static_cast<std::size_t>(cf) * fstride + base_cell;
    for (Eint i = 0; i < nline; ++i) {
      sc.col[i] = c_ptr[static_cast<std::size_t>(i) * stride_dir];
    }
#ifdef _OPENMP
#pragma omp simd
#endif
    for (Eint i = is - 1; i <= ie + 1; ++i) {
      const PpmParabolaLR cp = ppm_reconstruct_scalar_cell(
          sc.col[i - 2], sc.col[i - 1], sc.col[i], sc.col[i + 1], sc.col[i + 2], sc.c1[i - 1],
          sc.c2[i - 1], sc.c1[i], sc.c2[i], sc.c1[i + 1], sc.c2[i + 1], sc.c3[i], sc.c4[i],
          sc.c5[i], sc.c6[i], sc.c3[i + 1], sc.c4[i + 1], sc.c5[i + 1], sc.c6[i + 1], 0, Real(0.0),
          sp.ppm_flattening, sc.flat[i]);
      sc.coll[i] = cp.ql;
      sc.colr[i] = cp.qr;
    }
#ifdef _OPENMP
#pragma omp simd
#endif
    for (Eint i = is; i <= ie + 1; ++i) {
      Real cs_m = enzo::sqrt(sp.gamma * sc.p[i - 1] / sc.d[i - 1]);
      Real cs_p = enzo::sqrt(sp.gamma * sc.p[i] / sc.d[i]);
      if (sp.pressure_free == 1) {
        cs_m = sp.tiny_val;
        cs_p = sp.tiny_val;
      }
      const Real col_l_avg =
          (sc.u[i - 1] <= Real(0.0))
              ? ppm_char_avg_left(
                    sc.col[i - 1], sc.coll[i - 1], sc.colr[i - 1],
                    enzo::max(Real(0.0), sp.dt * (sc.u[i - 1] + cs_m)) * sc.dx2i[i - 1])
              : ppm_char_avg_left(sc.col[i - 1], sc.coll[i - 1], sc.colr[i - 1],
                                  sp.dt * sc.u[i - 1] * sc.dx2i[i - 1]);
      const Real col_r_avg =
          (sc.u[i] >= Real(0.0))
              ? ppm_char_avg_right_pos(sc.col[i], sc.coll[i], sc.colr[i],
                                       enzo::max(Real(0.0), -sp.dt * (sc.u[i] - cs_p)) * sc.dx2i[i])
              : ppm_char_avg_right(sc.col[i], sc.coll[i], sc.colr[i], sp.dt * sc.u[i] * sc.dx2i[i]);
      const Real colls_v = enzo::max(col_l_avg * sc.col_sl[i], sp.color_floor_val);
      const Real colrs_v = enzo::max(col_r_avg * sc.col_sr[i], sp.color_floor_val);
      sc.colf[i] = sc.col_wl[i] * colls_v + sc.col_wr[i] * colrs_v;
    }
    for (Eint i = is; i <= ie; ++i) {
      const Real cn = enzo::max(sc.col[i] + (sc.colf[i] - sc.colf[i + 1]), sp.min_color_val);
      c_ptr[static_cast<std::size_t>(i) * stride_dir] = cn;
    }
    /* SubgridFluxes colour save on host */
    const Eint c_idim = (dir == 1) ? t2_coord : t1_coord;
    const Eint c_jdim = (dir == 1) ? t1_coord : t2_coord;
    for (Eint s = 0; s < n_subfaces; ++s) {
      const PpmSubgridFaceDesc &sf = subfaces[s];
      if (c_idim >= sf.fistart && c_idim <= sf.fiend && c_jdim >= sf.fjstart &&
          c_jdim <= sf.fjend) {
        const std::size_t nfi = static_cast<std::size_t>(sf.fiend - sf.fistart + 1);
        const std::size_t foff = static_cast<std::size_t>(c_idim - sf.fistart) +
                                 static_cast<std::size_t>(c_jdim - sf.fjstart) * nfi;
        const std::size_t base_l = sf.dim_offset + static_cast<std::size_t>(cf) * sf.face_size;
        const std::size_t base_r = base_l + static_cast<std::size_t>(sf.nfields) * sf.face_size;
        sf.h_flux_slab[base_l + foff] = sc.colf[sf.lface];
        sf.h_flux_slab[base_r + foff] = sc.colf[sf.rface];
      }
    }
  }

  /* 6. Conservative Eulerian update */
  std::int32_t line_err = 0;
  for (Eint i = is; i <= ie; ++i) {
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
    const Eint i_lo = enzo::max(Eint(0), is - 3);
    const Eint i_hi = enzo::min(nline - 1, ie + 3);
    for (Eint i = i_lo; i <= i_hi; ++i) {
      sc.de_prod[i] = sc.d[i] * sc.e[i];
    }
    for (Eint i = i_lo; i <= i_hi; ++i) {
      const Eint im1 = (i > i_lo) ? (i - 1) : i_lo;
      const Eint ip1 = (i < i_hi) ? (i + 1) : i_hi;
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

  const Eint w_lo = (sp.dual_energy == 1) ? enzo::max(Eint(0), is - 3) : is;
  const Eint w_hi = (sp.dual_energy == 1) ? enzo::min(nline - 1, ie + 3) : ie;
  for (Eint i = w_lo; i <= w_hi; ++i) {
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

  /* 9. SubgridFluxes hydro save on host */
  if (n_subfaces > 0) {
    const Eint c_idim = (dir == 0) ? t1_coord : ((dir == 1) ? t2_coord : t1_coord);
    const Eint c_jdim = (dir == 0) ? t2_coord : ((dir == 1) ? t1_coord : t2_coord);
    for (Eint s = 0; s < n_subfaces; ++s) {
      const PpmSubgridFaceDesc &sf = subfaces[s];
      if (c_idim >= sf.fistart && c_idim <= sf.fiend && c_jdim >= sf.fjstart &&
          c_jdim <= sf.fjend) {
        const std::size_t nfi = static_cast<std::size_t>(sf.fiend - sf.fistart + 1);
        const std::size_t foff = static_cast<std::size_t>(c_idim - sf.fistart) +
                                 static_cast<std::size_t>(c_jdim - sf.fjstart) * nfi;
        const std::size_t l_stride = sf.face_size;
        const std::size_t r_off = static_cast<std::size_t>(sf.nfields) * sf.face_size;
        auto write_f = [&](Eint field_idx, Real lf_v, Real rf_v) {
          const std::size_t b =
              sf.dim_offset + static_cast<std::size_t>(field_idx) * l_stride + foff;
          sf.h_flux_slab[b] = lf_v;
          sf.h_flux_slab[b + r_off] = rf_v;
        };
        write_f(gd.fb.dens, sc.df[sf.lface], sc.df[sf.rface]);
        write_f(gd.fb.te, sc.ef[sf.lface], sc.ef[sf.rface]);
        if (dir == 0) {
          write_f(gd.fb.vel1, sc.uf[sf.lface], sc.uf[sf.rface]);
          if (gd.active[1] > 1) {
            write_f(gd.fb.vel2, sc.vf[sf.lface], sc.vf[sf.rface]);
          }
          if (gd.active[2] > 1) {
            write_f(gd.fb.vel3, sc.wf[sf.lface], sc.wf[sf.rface]);
          }
        } else if (dir == 1) {
          if (gd.active[0] > 1) {
            write_f(gd.fb.vel1, sc.wf[sf.lface], sc.wf[sf.rface]);
          }
          write_f(gd.fb.vel2, sc.uf[sf.lface], sc.uf[sf.rface]);
          if (gd.active[2] > 1) {
            write_f(gd.fb.vel3, sc.vf[sf.lface], sc.vf[sf.rface]);
          }
        } else {
          if (gd.active[0] > 1) {
            write_f(gd.fb.vel1, sc.vf[sf.lface], sc.vf[sf.rface]);
          }
          if (gd.active[1] > 1) {
            write_f(gd.fb.vel2, sc.wf[sf.lface], sc.wf[sf.rface]);
          }
          write_f(gd.fb.vel3, sc.uf[sf.lface], sc.uf[sf.rface]);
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

Eint grid::SolvePPM_DE_SingleSource(Eint CycleNumber, Eint NumberOfSubgrids,
                                    fluxes *SubgridFluxes[], Real *CellWidthTemp[],
                                    std::int64_t GridGlobalStart[], Eint GravityOn,
                                    Eint NumberOfColours, Eint colnum[],
                                    Real MinimumSupportEnergyCoefficient) {
  grid *g_ptr = this;
  const std::int64_t *ggs_ptr = GridGlobalStart;
  const Real *const *cw_ptr = CellWidthTemp;
  const Eint *col_ptr = colnum;
  fluxes *const *sf_ptr = SubgridFluxes;
  return grid::SolvePPM_DE_Batch(&g_ptr, 1, CycleNumber, &NumberOfSubgrids, &sf_ptr, &ggs_ptr,
                                 &cw_ptr, &GravityOn, &NumberOfColours, &col_ptr,
                                 &MinimumSupportEnergyCoefficient);
}

Eint grid::SolvePPM_DE_Batch(grid *const *Grids, Eint NumberOfGrids, Eint CycleNumber,
                             const Eint *NumberOfSubgridsPerGrid,
                             fluxes *const *const *SubgridFluxesPerGrid,
                             const std::int64_t *const *GridGlobalStartPerGrid,
                             const Real *const *const *CellWidthTempPerGrid,
                             const Eint *GravityOnPerGrid, const Eint *NumberOfColoursPerGrid,
                             const Eint *const *ColnumPerGrid, const Real *MinSupportCoeffPerGrid) {
  using namespace enzo::ppm;
  if (NumberOfGrids <= 0 || Grids == nullptr) {
    return SUCCESS;
  }

  const bool use_gpu = enzo::target::gpu_active();
  Eint batch_ppm_diff = 0;
  Eint batch_ppm_flat = 0;
  Eint batch_ppm_steep = 0;
  for (Eint gidx = 0; gidx < NumberOfGrids; ++gidx) {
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
  std::vector<PpmGridDesc> h_descs;
  std::vector<grid *> active_grids;
  std::vector<std::size_t> h_cell_offsets;
  std::vector<Real> h_cw_all;
  std::vector<Eint> h_colnum_all;
  std::vector<PpmSubgridFaceDesc> h_subfaces[MAX_DIMENSION];
  std::vector<std::size_t> h_subface_elem_offsets[MAX_DIMENSION];

  h_descs.reserve(static_cast<std::size_t>(NumberOfGrids));
  active_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
  h_cell_offsets.reserve(static_cast<std::size_t>(NumberOfGrids) + 1);
  h_cell_offsets.push_back(0);

  std::size_t total_cells = 0;
  Eint max_rank = 1;
  Eint max_ncolors = 0;
  bool any_active_dir[MAX_DIMENSION] = {false, false, false};

  for (Eint gidx = 0; gidx < NumberOfGrids; ++gidx) {
    grid *g = Grids[gidx];
    if (g == nullptr || g->ProcessorNumber != MyProcessorNumber || g->NumberOfBaryonFields <= 0) {
      continue;
    }

    Eint DensNum = -1, GENum = -1, Vel1Num = -1, Vel2Num = -1, Vel3Num = -1, TENum = -1;
    Eint B1Num = -1, B2Num = -1, B3Num = -1, PhiNum = -1, CRNum = -1;
    if (g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                      B2Num, B3Num, PhiNum, CRNum) == FAIL) {
      ENZO_FAIL("SolvePPM_DE_Batch: IdentifyPhysicalQuantities failed.\n");
    }

    Eint DeNum = -1, HINum = -1, HIINum = -1, HeINum = -1, HeIINum = -1, HeIIINum = -1;
    Eint HMNum = -1, H2INum = -1, H2IINum = -1, DINum = -1, DIINum = -1, HDINum = -1;
    if (MultiSpecies > 1) {
      if (g->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                   H2IINum, DINum, DIINum, HDINum) == FAIL) {
        ENZO_FAIL("SolvePPM_DE_Batch: IdentifySpeciesFields failed.\n");
      }
    }

    Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
    if (MultiSpecies > 1) {
      if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                   g->Time) == FAIL) {
        ENZO_FAIL("SolvePPM_DE_Batch: GetUnits failed.\n");
      }
    }

    const Eint grav_on = (GravityOnPerGrid != nullptr) ? GravityOnPerGrid[gidx] : 0;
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
    for (Eint d = 0; d < MAX_DIMENSION; ++d) {
      gd.dims[d] = (d < g->GridRank) ? g->GridDimension[d] : 1;
      gd.start[d] = (d < g->GridRank) ? g->GridStartIndex[d] : 0;
      gd.end[d] = (d < g->GridRank) ? g->GridEndIndex[d] : 0;
      gd.active[d] = gd.end[d] - gd.start[d] + 1;
      if (gd.active[d] > 1 && d < g->GridRank) {
        any_active_dir[d] = true;
      }
      gcells *= static_cast<std::size_t>(gd.dims[d]);
      gd.cw_offset[d] = h_cw_all.size();
      for (Eint k = 0; k < gd.dims[d]; ++k) {
        h_cw_all.push_back(CellWidthTempPerGrid[gidx][d][k]);
      }
    }
    gd.cell_offset = total_cells;
    gd.total_cells = gcells;
    total_cells += gcells;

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

    gd.eos_p.rank = g->GridRank;
    gd.eos_p.max_vel_index = (g->GridRank > 1) ? g->GridRank : 1;
    if (UseMHD || HydroMethod == MHD_RK || UseMHDCT) {
      gd.eos_p.max_vel_index = 3;
    }
    gd.eos_p.hydro_method = static_cast<Eint>(HydroMethod);
    gd.eos_p.equation_of_state = EquationOfState;
    gd.eos_p.eos_type = EOSType;
    gd.eos_p.dual_energy = DualEnergyFormalism;
    gd.eos_p.use_mhd = UseMHD;
    gd.eos_p.use_mhd_ct = UseMHDCT;
    gd.eos_p.pressure_free = PressureFree;
    gd.eos_p.multi_species = MultiSpecies;
    gd.eos_p.cr_model = CRModel;
    gd.eos_p.include_crs = CRModel;
    gd.eos_p.gamma = Gamma;
    gd.eos_p.cr_gamma = CRgamma;
    gd.eos_p.iso_cs = IsothermalSoundSpeed;
    gd.eos_p.eos_cs = EOSSoundSpeed;
    gd.eos_p.eos_gamma = Gamma;
    gd.eos_p.eos_rho_cr = EOSCriticalDensity;
    gd.eos_p.eos_pmin_coeff = Real(0.0);
    gd.eos_p.min_support_coeff =
        (MinSupportCoeffPerGrid != nullptr) ? MinSupportCoeffPerGrid[gidx] : Real(0.0);
    gd.eos_p.temp_units = TemperatureUnits;
    gd.eos_p.tiny_val = tiny_number;

    const Eint nc = (NumberOfColoursPerGrid != nullptr) ? NumberOfColoursPerGrid[gidx] : 0;
    gd.ncolors = nc;
    gd.color_offset = static_cast<Eint>(h_colnum_all.size());
    for (Eint c = 0; c < nc; ++c) {
      h_colnum_all.push_back(ColnumPerGrid[gidx][c]);
    }
    if (nc > max_ncolors) {
      max_ncolors = nc;
    }

    const Eint local_g_idx = static_cast<Eint>(h_descs.size());
    const Eint nsub = (NumberOfSubgridsPerGrid != nullptr) ? NumberOfSubgridsPerGrid[gidx] : 0;
    for (Eint d = 0; d < MAX_DIMENSION; ++d) {
      gd.subgrid_offset[d] = static_cast<Eint>(h_subfaces[d].size());
      gd.subgrid_count[d] = 0;
    }
    for (Eint s = 0; s < nsub; ++s) {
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
      for (Eint d = 0; d < g->GridRank; ++d) {
        const Eint idim = (d == 0) ? 1 : 0;
        const Eint jdim = (d == 2) ? 1 : 2;
        PpmSubgridFaceDesc fd{};
        fd.d_flux_slab = sf->FluxDeviceSlab;
        fd.h_flux_slab = sf->FluxHostSlab;
        fd.dim_offset = sf->FluxDimOffset[d];
        fd.face_size = sf->FluxFaceSize[d];
        fd.nfields = sf->FluxNumFields;
        fd.fistart = static_cast<Eint>(sf->RightFluxStartGlobalIndex[d][idim] -
                                       GridGlobalStartPerGrid[gidx][idim]);
        fd.fiend = static_cast<Eint>(sf->RightFluxEndGlobalIndex[d][idim] -
                                     GridGlobalStartPerGrid[gidx][idim]);
        fd.fjstart = static_cast<Eint>(sf->RightFluxStartGlobalIndex[d][jdim] -
                                       GridGlobalStartPerGrid[gidx][jdim]);
        fd.fjend = static_cast<Eint>(sf->RightFluxEndGlobalIndex[d][jdim] -
                                     GridGlobalStartPerGrid[gidx][jdim]);
        fd.lface =
            static_cast<Eint>(sf->LeftFluxStartGlobalIndex[d][d] - GridGlobalStartPerGrid[gidx][d]);
        fd.rface = static_cast<Eint>(sf->RightFluxStartGlobalIndex[d][d] -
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

  const Eint ng = static_cast<Eint>(h_descs.size());
  if (ng == 0 || total_cells == 0) {
    return SUCCESS;
  }

  const Eint ixyz = CycleNumber % max_rank;

  /* ======================= CPU OpenMP + SIMD Path ======================= */
  if (!use_gpu) {
    thread_local std::vector<Real> cpu_pres_buf;
    if (cpu_pres_buf.size() < total_cells) {
      cpu_pres_buf.resize(total_cells);
    }
    Real *pres_all = cpu_pres_buf.data();

#ifdef _OPENMP
    const int nt_max = enzo_omp::in_parallel() ? 1 : enzo_omp::max_threads();
#endif

    /* Compute initial pressure once (read-only across all sweeps) */
#ifdef _OPENMP
#pragma omp parallel for if (nt_max > 1 && total_cells >= 4096) num_threads(nt_max) schedule(static)
#endif
    for (std::size_t idx = 0; idx < total_cells; ++idx) {
      const Eint g = find_grid_index(h_cell_offsets.data(), ng, idx);
      const PpmGridDesc &gd = h_descs[g];
      const std::size_t cell = idx - gd.cell_offset;
      pres_all[idx] =
          ppm_compute_pressure_cell(gd.baryon_slab, gd.baryon_stride, cell, gd.fb, gd.eos_p,
                                    base_sp.problem_type, base_sp.self_gravity);
    }

    struct CpuSliceTask {
      Eint g;
      Eint t1;
      Eint t2;
    };
    std::vector<CpuSliceTask> tasks;
    Eint any_fail = 0;

    thread_local std::vector<Real> cpu_diff_buf;
    Real *diff_all = nullptr;
    if (base_sp.ppm_diffusion != 0) {
      if (cpu_diff_buf.size() < total_cells) {
        cpu_diff_buf.resize(total_cells);
      }
      diff_all = cpu_diff_buf.data();
    }

    for (Eint step = 0; step < max_rank; ++step) {
      const Eint dir = (ixyz + step) % max_rank;
      if (!any_active_dir[dir]) {
        continue;
      }
      tasks.clear();
      const Eint t1_axis = (dir + 1) % 3;
      const Eint t2_axis = (dir + 2) % 3;
      for (Eint g = 0; g < ng; ++g) {
        if (dir >= h_descs[g].rank || h_descs[g].active[dir] <= 1) {
          continue;
        }
        for (Eint t2 = 0; t2 < h_descs[g].dims[t2_axis]; ++t2) {
          for (Eint t1 = 0; t1 < h_descs[g].dims[t1_axis]; ++t1) {
            tasks.push_back(CpuSliceTask{g, t1, t2});
          }
        }
      }
      const std::size_t ntasks = tasks.size();

      /* Precompute race-free 3D diffcoef snapshot before any pencil writes v/w (matches GPU Pass 1) */
      if (base_sp.ppm_diffusion != 0) {
#ifdef _OPENMP
#pragma omp parallel if (nt_max > 1 && ntasks >= 4) num_threads(nt_max)
#endif
        {
          thread_local std::vector<Real> dt_tmp, sig_tmp, kap_tmp;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
          for (std::size_t ti = 0; ti < ntasks; ++ti) {
            const CpuSliceTask tk = tasks[ti];
            const PpmGridDesc &gd = h_descs[tk.g];
            const Eint nx = gd.dims[0];
            const Eint ny = gd.dims[1];
            const Eint nline = gd.dims[dir];
            const Eint is = gd.start[dir];
            const Eint ie = gd.end[dir];
            const std::size_t stride_dir =
                (dir == 0)
                    ? 1
                    : ((dir == 1) ? static_cast<std::size_t>(nx)
                                  : static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
            Eint base_c[3] = {0, 0, 0};
            base_c[t1_axis] = tk.t1;
            base_c[t2_axis] = tk.t2;
            const std::size_t base_cell = cell_index_3d(base_c[0], base_c[1], base_c[2], nx, ny);
            Real *diff_dst = diff_all + gd.cell_offset + base_cell;
            const Eint u_f = dir_vel_field(gd.fb, dir, 0);
            const Eint v_f = dir_vel_field(gd.fb, dir, 1);
            const Eint w_f = dir_vel_field(gd.fb, dir, 2);
            const bool v_on = dir_vel_active(gd.rank, dir, 1) && (v_f >= 0);
            const bool w_on = dir_vel_active(gd.rank, dir, 2) && (w_f >= 0);
            for (Eint i = 0; i < nline; ++i) {
              diff_dst[static_cast<std::size_t>(i) * stride_dir] = Real(0.0);
            }
            if (base_sp.ppm_diffusion == 1) {
              for (Eint i = is; i <= ie + 1; ++i) {
                Eint c[3] = {base_c[0], base_c[1], base_c[2]};
                c[dir] = i;
                const std::size_t cell = base_cell + static_cast<std::size_t>(i) * stride_dir;
                const std::size_t cell_m1 =
                    base_cell + static_cast<std::size_t>(i - 1) * stride_dir;
                diff_dst[static_cast<std::size_t>(i) * stride_dir] =
                    compute_calcdiss_diff1(gd, h_cw_all.data(), dir, c[0], c[1], c[2], cell,
                                           cell_m1, u_f, v_f, w_f, v_on, w_on);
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
              const Real *dx = h_cw_all.data() + gd.cw_offset[dir];
              for (Eint i = is - 1; i <= ie + 1; ++i) {
                Eint c[3] = {base_c[0], base_c[1], base_c[2]};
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
                dt_tmp[i] = compute_calcdiss_difftemp2(gd, h_cw_all.data(), dir, c[0], c[1], c[2],
                                                       c0, cm2, cp1, u_f, v_f, w_f, v_on, w_on);
              }
              dt_tmp[is - 2] = dt_tmp[is - 1];
              dt_tmp[ie + 2] = dt_tmp[ie + 1];
              for (Eint i = is; i <= ie + 1; ++i) {
                const Real pm1 = p_src[static_cast<std::size_t>(i - 1) * stride_dir];
                const Real p0 = p_src[static_cast<std::size_t>(i) * stride_dir];
                const Real s = -fortran_sign(Real(1.0), pm1 - p0);
                const Real dtmax = enzo::max(dt_tmp[i - 1], enzo::max(dt_tmp[i], dt_tmp[i + 1]));
                const Real sk = enzo::max(sig_tmp[i - 1] * kap_tmp[i - 1] * kap_tmp[i - 1],
                                          sig_tmp[i] * kap_tmp[i] * kap_tmp[i]);
                diff_dst[static_cast<std::size_t>(i) * stride_dir] =
                    s * enzo::min(dtmax, (kNu2 + kNu3 * sk) * dx[i + 1] * s / gd.dt);
              }
            }
          }
        }
      }

#ifdef _OPENMP
#pragma omp parallel if (nt_max > 1 && ntasks >= 4) num_threads(nt_max)
#endif
      {
        thread_local CpuPpmLineScratch sc;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (std::size_t ti = 0; ti < ntasks; ++ti) {
          const CpuSliceTask tk = tasks[ti];
          const PpmGridDesc &gd = h_descs[tk.g];
          const PpmSweepParams sp = make_grid_sweep_params(base_sp, gd.dt, gd.rank, gd.gravity_on);
          const PpmSubgridFaceDesc *sf_ptr = (gd.subgrid_count[dir] > 0)
                                                 ? (h_subfaces[dir].data() + gd.subgrid_offset[dir])
                                                 : nullptr;
          const Real *diff_ptr = (diff_all != nullptr) ? (diff_all + gd.cell_offset) : nullptr;
          if (cpu_run_ppm_line(gd, h_cw_all.data(), h_colnum_all.data(), pres_all + gd.cell_offset,
                               diff_ptr, sf_ptr, gd.subgrid_count[dir], dir, tk.t1, tk.t2, sp,
                               sc) == FAIL) {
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
      for (Eint g = 0; g < ng; ++g) {
        active_grids[g]->ComputePressure(active_grids[g]->ReturnTime(),
                                         pres_all + h_descs[g].cell_offset);
      }
    }
    return SUCCESS;
  }

  /* ======================= GPU OpenMP Target Pure-SPMD Path ======================= */
  /* Precompute subgrid face element prefix sums per direction */
  std::size_t total_face_elems[MAX_DIMENSION] = {0, 0, 0};
  for (Eint d = 0; d < MAX_DIMENSION; ++d) {
    h_subface_elem_offsets[d].reserve(h_subfaces[d].size() + 1);
    h_subface_elem_offsets[d].push_back(0);
    for (const PpmSubgridFaceDesc &fd : h_subfaces[d]) {
      const std::size_t nfi = static_cast<std::size_t>(fd.fiend - fd.fistart + 1);
      const std::size_t nfj = static_cast<std::size_t>(fd.fjend - fd.fjstart + 1);
      total_face_elems[d] += nfi * nfj;
      h_subface_elem_offsets[d].push_back(total_face_elems[d]);
    }
  }

  /* Acquire single packed pooled device metadata buffer (1 alloc + 1 H2D instead of up to 12) */
  auto align16 = [](std::size_t n) noexcept -> std::size_t { return (n + 15u) & ~std::size_t(15u); };
  const std::size_t descs_bytes = h_descs.size() * sizeof(PpmGridDesc);
  const std::size_t offs_bytes = h_cell_offsets.size() * sizeof(std::size_t);
  const std::size_t cw_bytes = h_cw_all.size() * sizeof(Real);
  const std::size_t col_bytes = enzo::max<std::size_t>(h_colnum_all.size(), 1) * sizeof(Eint);
  const std::size_t flags_bytes = 2 * sizeof(std::int32_t); /* [0] = fatal err, [1] = HLL fallback */
  const std::size_t sp_bytes = sizeof(PpmSweepParams);

  std::size_t pack_off = 0;
  const std::size_t off_descs = pack_off;
  pack_off = align16(pack_off + descs_bytes);
  const std::size_t off_offs = pack_off;
  pack_off = align16(pack_off + offs_bytes);
  const std::size_t off_cw = pack_off;
  pack_off = align16(pack_off + cw_bytes);
  const std::size_t off_col = pack_off;
  pack_off = align16(pack_off + col_bytes);
  const std::size_t off_flags = pack_off;
  pack_off = align16(pack_off + flags_bytes);
  const std::size_t off_sp = pack_off;
  pack_off = align16(pack_off + sp_bytes);

  std::size_t sf_bytes[MAX_DIMENSION] = {0, 0, 0};
  std::size_t sfo_bytes[MAX_DIMENSION] = {0, 0, 0};
  std::size_t off_sf[MAX_DIMENSION] = {0, 0, 0};
  std::size_t off_sfo[MAX_DIMENSION] = {0, 0, 0};
  for (Eint d = 0; d < MAX_DIMENSION; ++d) {
    if (!h_subfaces[d].empty()) {
      sf_bytes[d] = h_subfaces[d].size() * sizeof(PpmSubgridFaceDesc);
      sfo_bytes[d] = h_subface_elem_offsets[d].size() * sizeof(std::size_t);
      off_sf[d] = pack_off;
      pack_off = align16(pack_off + sf_bytes[d]);
      off_sfo[d] = pack_off;
      pack_off = align16(pack_off + sfo_bytes[d]);
    }
  }
  const std::size_t meta_pack_bytes = pack_off;
  thread_local std::vector<std::uint8_t> h_meta_pack;
  if (h_meta_pack.size() < meta_pack_bytes) {
    h_meta_pack.resize(meta_pack_bytes);
  }
  std::memcpy(h_meta_pack.data() + off_descs, h_descs.data(), descs_bytes);
  std::memcpy(h_meta_pack.data() + off_offs, h_cell_offsets.data(), offs_bytes);
  std::memcpy(h_meta_pack.data() + off_cw, h_cw_all.data(), cw_bytes);
  if (!h_colnum_all.empty()) {
    std::memcpy(h_meta_pack.data() + off_col, h_colnum_all.data(),
                h_colnum_all.size() * sizeof(Eint));
  } else {
    const Eint zero_col = 0;
    std::memcpy(h_meta_pack.data() + off_col, &zero_col, sizeof(Eint));
  }
  const std::int32_t zero_flags[2] = {0, 0};
  std::memcpy(h_meta_pack.data() + off_flags, zero_flags, flags_bytes);
  std::memcpy(h_meta_pack.data() + off_sp, &base_sp, sp_bytes);
  for (Eint d = 0; d < MAX_DIMENSION; ++d) {
    if (sf_bytes[d] > 0) {
      std::memcpy(h_meta_pack.data() + off_sf[d], h_subfaces[d].data(), sf_bytes[d]);
      std::memcpy(h_meta_pack.data() + off_sfo[d], h_subface_elem_offsets[d].data(), sfo_bytes[d]);
    }
  }

  std::uint8_t *d_meta_pack =
      static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(meta_pack_bytes));
  enzo::device_pool::memcpy_h2d(d_meta_pack, h_meta_pack.data(), meta_pack_bytes, 0,
                                enzo::target::FieldGroupIndex::kCount);

  PpmGridDesc *d_descs = reinterpret_cast<PpmGridDesc *>(d_meta_pack + off_descs);
  std::size_t *d_offs = reinterpret_cast<std::size_t *>(d_meta_pack + off_offs);
  Real *d_cw = reinterpret_cast<Real *>(d_meta_pack + off_cw);
  Eint *d_colnum = reinterpret_cast<Eint *>(d_meta_pack + off_col);
  std::int32_t *d_err_flag = reinterpret_cast<std::int32_t *>(d_meta_pack + off_flags);
  PpmSweepParams *d_base_sp = reinterpret_cast<PpmSweepParams *>(d_meta_pack + off_sp);
  PpmSubgridFaceDesc *d_subfaces[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  std::size_t *d_subface_offs[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  for (Eint d = 0; d < MAX_DIMENSION; ++d) {
    if (sf_bytes[d] > 0) {
      d_subfaces[d] = reinterpret_cast<PpmSubgridFaceDesc *>(d_meta_pack + off_sf[d]);
      d_subface_offs[d] = reinterpret_cast<std::size_t *>(d_meta_pack + off_sfo[d]);
    }
  }

  /* Single pooled 3D workspace slab + optional batched colour workspace */
  const std::size_t ws_bytes = kWsTotalFields * total_cells * sizeof(Real);
  Real *d_ws = static_cast<Real *>(enzo::device_pool::alloc_device_slab(ws_bytes));

  Eint color_chunk = 0;
  Real *d_col_ws = nullptr;
  std::size_t col_ws_bytes = 0;
  bool fuse_4d_into_5b = false;
  if (max_ncolors > 0) {
    constexpr std::size_t kMaxColWsBytes = std::size_t(512) * 1024u * 1024u;
    const std::size_t bytes_per_color = 3 * enzo::max<std::size_t>(total_cells, 1) * sizeof(Real);
    const Eint mem_chunk =
        enzo::max<Eint>(4, static_cast<Eint>(kMaxColWsBytes / bytes_per_color));
    color_chunk = enzo::min<Eint>(max_ncolors, mem_chunk);
    if (max_ncolors > 4) {
      col_ws_bytes = static_cast<std::size_t>(color_chunk) * bytes_per_color;
      d_col_ws = static_cast<Real *>(enzo::device_pool::alloc_device_slab(col_ws_bytes));
      fuse_4d_into_5b = (color_chunk == max_ncolors);
    }
  }

  /* Kernel 0: Compute initial 3D Pressure once (read-only across all sweeps) */
  const Eint prob_type = base_sp.problem_type;
  const Eint self_grav = base_sp.self_gravity;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_descs, d_offs, d_ws)
#endif
  for (std::size_t idx = 0; idx < total_cells; ++idx) {
    const Eint g = find_grid_index(d_offs, ng, idx);
    const PpmGridDesc &gd = d_descs[g];
    const std::size_t cell = idx - gd.cell_offset;
    d_ws[kWsPres * total_cells + idx] = ppm_compute_pressure_cell(
        gd.baryon_slab, gd.baryon_stride, cell, gd.fb, gd.eos_p, prob_type, self_grav);
  }

  /* Sweep loop over active spatial dimensions */
  for (Eint step = 0; step < max_rank; ++step) {
    const Eint dir = (ixyz + step) % max_rank;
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
          const Eint g = find_grid_index(d_offs, ng, idx);
          const PpmGridDesc &gd = d_descs[g];
          const PpmSweepParams &bsp = *d_base_sp;
          if (dir >= gd.rank || gd_active(gd, dir) <= 1) {
            continue;
          }
          const std::size_t cell = idx - gd.cell_offset;
          const Eint nx = gd.dims[0];
          const Eint ny = gd.dims[1];
          const Eint ix = static_cast<Eint>(cell % static_cast<std::size_t>(nx));
          const Eint iy = static_cast<Eint>((cell / static_cast<std::size_t>(nx)) %
                                            static_cast<std::size_t>(ny));
          const Eint iz = static_cast<Eint>(
              cell / (static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny)));
          const Eint i_s = (dir == 0) ? ix : ((dir == 1) ? iy : iz);
          const Eint is = gd_start(gd, dir);
          const Eint ie = gd_end(gd, dir);
          if (i_s < is - 1 || i_s > ie + 1) {
            continue;
          }
          const std::size_t s_dir =
              (dir == 0)
                  ? 1
                  : ((dir == 1) ? static_cast<std::size_t>(nx)
                                : static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
          const Real *bslab = gd.baryon_slab;
          const std::size_t fstride = gd.baryon_stride;
          const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
          const Eint u_f = dir_vel_field(gd.fb, dir, 0);
          const Eint v_f = dir_vel_field(gd.fb, dir, 1);
          const Eint w_f = dir_vel_field(gd.fb, dir, 2);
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
          const Eint sgn1 = (dp1 >= Real(0.0)) ? 1 : -1;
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
        const Eint g = find_grid_index(d_offs, ng, idx);
        const PpmGridDesc &gd = d_descs[g];
        const PpmSweepParams &bsp = *d_base_sp;
        if (dir >= gd.rank || gd_active(gd, dir) <= 1) {
          continue;
        }
        const std::size_t cell = idx - gd.cell_offset;
        const Eint nx = gd.dims[0];
        const Eint ny = gd.dims[1];
        const Eint ix = static_cast<Eint>(cell % static_cast<std::size_t>(nx));
        const Eint iy =
            static_cast<Eint>((cell / static_cast<std::size_t>(nx)) % static_cast<std::size_t>(ny));
        const Eint iz =
            static_cast<Eint>(cell / (static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny)));
        const Eint i_s = (dir == 0) ? ix : ((dir == 1) ? iy : iz);
        const Eint is = gd_start(gd, dir);
        const Eint ie = gd_end(gd, dir);
        const std::size_t s_dir =
            (dir == 0) ? 1
                       : ((dir == 1) ? static_cast<std::size_t>(nx)
                                     : static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));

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
          const Eint u_f = dir_vel_field(gd.fb, dir, 0);
          const Eint v_f = dir_vel_field(gd.fb, dir, 1);
          const Eint w_f = dir_vel_field(gd.fb, dir, 2);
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
          diff_v = s * enzo::min(dtmax, (kNu2 + kNu3 * sk) * dx_s[i_s + 1] * s / gd.dt);
        }
        d_ws[kWsDiff * total_cells + idx] = diff_v;
      }
    }

    /* Stage 2: Parabolic reconstruction (12 parabola fields into kWsP0..kWsP11) */
    if (base_sp.cons_rec == 1) {
      /* Pass 2a: characteristic slopes over [is - 2, ie + 2] into kWsDf..kWsWf */
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_descs, d_offs, d_cw, d_ws, d_base_sp)
#endif
      for (std::size_t idx = 0; idx < total_cells; ++idx) {
        const Eint g = find_grid_index(d_offs, ng, idx);
        const PpmGridDesc &gd = d_descs[g];
        const PpmSweepParams &bsp = *d_base_sp;
        if (dir >= gd.rank || gd_active(gd, dir) <= 1) {
          continue;
        }
        const std::size_t cell = idx - gd.cell_offset;
        const Eint nx = gd.dims[0];
        const Eint ny = gd.dims[1];
        const Eint ix = static_cast<Eint>(cell % static_cast<std::size_t>(nx));
        const Eint iy =
            static_cast<Eint>((cell / static_cast<std::size_t>(nx)) % static_cast<std::size_t>(ny));
        const Eint iz =
            static_cast<Eint>(cell / (static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny)));
        const Eint i_s = (dir == 0) ? ix : ((dir == 1) ? iy : iz);
        const Eint is = gd_start(gd, dir);
        const Eint ie = gd_end(gd, dir);
        if (i_s < is - 2 || i_s > ie + 2) {
          continue;
        }
        const std::size_t s_dir =
            (dir == 0) ? 1
                       : ((dir == 1) ? static_cast<std::size_t>(nx)
                                     : static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
        const Real *bslab = gd.baryon_slab;
        const std::size_t fstride = gd.baryon_stride;
        const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
        const Real *dx_s = d_cw + gd_cw_offset(gd, dir);
        const Eint u_f = dir_vel_field(gd.fb, dir, 0);
        const Eint v_f = dir_vel_field(gd.fb, dir, 1);
        const Eint w_f = dir_vel_field(gd.fb, dir, 2);
        const bool v_on = dir_vel_active(gd.rank, dir, 1) && (v_f >= 0);
        const bool w_on = dir_vel_active(gd.rank, dir, 2) && (w_f >= 0);
        const std::size_t cm1 = cell - s_dir;
        const std::size_t cp1 = cell + s_dir;
        const Eint dx_m2_i = (i_s >= 2) ? (i_s - 2) : 0;
        const Eint dim_dir = gd_dim(gd, dir);
        const Eint dx_p1_i = (i_s + 1 < dim_dir) ? (i_s + 1) : (dim_dir - 1);
        const PpmInterpCoeff ic =
            ppm_compute_interp_coeff(dx_s[dx_m2_i], dx_s[i_s - 1], dx_s[i_s], dx_s[dx_p1_i], gd.dt);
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
        const Eint g = find_grid_index(d_offs, ng, idx);
        const PpmGridDesc &gd = d_descs[g];
        const PpmSweepParams &bsp = *d_base_sp;
        if (dir >= gd.rank || gd_active(gd, dir) <= 1) {
          continue;
        }
        const std::size_t cell = idx - gd.cell_offset;
        const Eint nx = gd.dims[0];
        const Eint ny = gd.dims[1];
        const Eint ix = static_cast<Eint>(cell % static_cast<std::size_t>(nx));
        const Eint iy =
            static_cast<Eint>((cell / static_cast<std::size_t>(nx)) % static_cast<std::size_t>(ny));
        const Eint iz =
            static_cast<Eint>(cell / (static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny)));
        const Eint i_s = (dir == 0) ? ix : ((dir == 1) ? iy : iz);
        const Eint is = gd_start(gd, dir);
        const Eint ie = gd_end(gd, dir);
        if (i_s < is - 1 || i_s > ie + 1) {
          continue;
        }
        const std::size_t s_dir =
            (dir == 0) ? 1
                       : ((dir == 1) ? static_cast<std::size_t>(nx)
                                     : static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
        const Real *bslab = gd.baryon_slab;
        const std::size_t fstride = gd.baryon_stride;
        const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
        const Real *dx_s = d_cw + gd_cw_offset(gd, dir);
        const Eint u_f = dir_vel_field(gd.fb, dir, 0);
        const Eint v_f = dir_vel_field(gd.fb, dir, 1);
        const Eint w_f = dir_vel_field(gd.fb, dir, 2);
        const bool v_on = dir_vel_active(gd.rank, dir, 1) && (v_f >= 0);
        const bool w_on = dir_vel_active(gd.rank, dir, 2) && (w_f >= 0);

        const std::size_t cm2 = cell - 2 * s_dir;
        const std::size_t cm1 = cell - s_dir;
        const std::size_t cp1 = cell + s_dir;
        const std::size_t cp2 = cell + 2 * s_dir;
        const PpmInterpCoeff ic0 =
            ppm_compute_interp_coeff(dx_s[i_s - 2], dx_s[i_s - 1], dx_s[i_s], dx_s[i_s + 1], gd.dt);
        const PpmInterpCoeff icp =
            ppm_compute_interp_coeff(dx_s[i_s - 1], dx_s[i_s], dx_s[i_s + 1], dx_s[i_s + 2], gd.dt);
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

        const PpmParabolaLR pp_lr = ppm_mono_flat_check(
            pres_g[cm1], pres_g[cell], pres_g[cp1],
            ic0.c3 * pres_g[cm1] + ic0.c4 * pres_g[cell] + ic0.c5 * dp_g[cm1] + ic0.c6 * dp_g[cell],
            icp.c3 * pres_g[cell] + icp.c4 * pres_g[cp1] + icp.c5 * dp_g[cell] + icp.c6 * dp_g[cp1],
            bsp.ppm_flattening, fv);
        out.pl = pp_lr.ql;
        out.pr = pp_lr.qr;

        const Real u_m1 = load_field_safe(bslab, fstride, u_f, cm1);
        const Real u_0 = load_field_safe(bslab, fstride, u_f, cell);
        const Real u_p1 = load_field_safe(bslab, fstride, u_f, cp1);
        const PpmParabolaLR up_lr = ppm_mono_flat_check(
            u_m1, u_0, u_p1,
            ic0.c3 * u_m1 + ic0.c4 * u_0 + ic0.c5 * du_g[cm1] + ic0.c6 * du_g[cell],
            icp.c3 * u_0 + icp.c4 * u_p1 + icp.c5 * du_g[cell] + icp.c6 * du_g[cp1],
            bsp.ppm_flattening, fv);
        out.ul = up_lr.ql;
        out.ur = up_lr.qr;

        const Real v_m1 = v_on ? load_field_safe(bslab, fstride, v_f, cm1) : Real(0.0);
        const Real v_0 = v_on ? load_field_safe(bslab, fstride, v_f, cell) : Real(0.0);
        const Real v_p1 = v_on ? load_field_safe(bslab, fstride, v_f, cp1) : Real(0.0);
        const PpmParabolaLR vp_lr = ppm_mono_flat_check(
            v_m1, v_0, v_p1,
            ic0.c3 * v_m1 + ic0.c4 * v_0 + ic0.c5 * dv_g[cm1] + ic0.c6 * dv_g[cell],
            icp.c3 * v_0 + icp.c4 * v_p1 + icp.c5 * dv_g[cell] + icp.c6 * dv_g[cp1],
            bsp.ppm_flattening, fv);
        out.vl = vp_lr.ql;
        out.vr = vp_lr.qr;

        const Real w_m1 = w_on ? load_field_safe(bslab, fstride, w_f, cm1) : Real(0.0);
        const Real w_0 = w_on ? load_field_safe(bslab, fstride, w_f, cell) : Real(0.0);
        const Real w_p1 = w_on ? load_field_safe(bslab, fstride, w_f, cp1) : Real(0.0);
        const PpmParabolaLR wp_lr = ppm_mono_flat_check(
            w_m1, w_0, w_p1,
            ic0.c3 * w_m1 + ic0.c4 * w_0 + ic0.c5 * dw_g[cm1] + ic0.c6 * dw_g[cell],
            icp.c3 * w_0 + icp.c4 * w_p1 + icp.c5 * dw_g[cell] + icp.c6 * dw_g[cp1],
            bsp.ppm_flattening, fv);
        out.wl = wp_lr.ql;
        out.wr = wp_lr.qr;

        if (bsp.dual_energy == 1 && gd.fb.ge >= 0) {
          const Eint dx_m3_i = (i_s >= 3) ? (i_s - 3) : 0;
          const PpmInterpCoeff icm = ppm_compute_interp_coeff(dx_s[dx_m3_i], dx_s[i_s - 2],
                                                              dx_s[i_s - 1], dx_s[i_s], gd.dt);
          const PpmParabolaLR gep = ppm_reconstruct_scalar_cell(
              load_field_safe(bslab, fstride, gd.fb.ge, cm2),
              load_field_safe(bslab, fstride, gd.fb.ge, cm1),
              load_field_safe(bslab, fstride, gd.fb.ge, cell),
              load_field_safe(bslab, fstride, gd.fb.ge, cp1),
              load_field_safe(bslab, fstride, gd.fb.ge, cp2), icm.c1, icm.c2, ic0.c1, ic0.c2,
              icp.c1, icp.c2, ic0.c3, ic0.c4, ic0.c5, ic0.c6, icp.c3, icp.c4, icp.c5, icp.c6, 0,
              Real(0.0), bsp.ppm_flattening, fv);
          out.gel = gep.ql;
          out.ger = gep.qr;
        }
        store_parabolas(d_ws, total_cells, idx, out);
      }
    } else {
      /* Standard primitive reconstruction (ConservativeReconstruction == 0) in 1 pure-SPMD pass */
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_descs, d_offs, d_cw, d_ws, d_base_sp)
#endif
      for (std::size_t idx = 0; idx < total_cells; ++idx) {
        const Eint g = find_grid_index(d_offs, ng, idx);
        const PpmGridDesc &gd = d_descs[g];
        const PpmSweepParams &bsp = *d_base_sp;
        if (dir >= gd.rank || gd_active(gd, dir) <= 1) {
          continue;
        }
        const std::size_t cell = idx - gd.cell_offset;
        const Eint nx = gd.dims[0];
        const Eint ny = gd.dims[1];
        const Eint ix = static_cast<Eint>(cell % static_cast<std::size_t>(nx));
        const Eint iy =
            static_cast<Eint>((cell / static_cast<std::size_t>(nx)) % static_cast<std::size_t>(ny));
        const Eint iz =
            static_cast<Eint>(cell / (static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny)));
        const Eint i_s = (dir == 0) ? ix : ((dir == 1) ? iy : iz);
        const Eint is = gd_start(gd, dir);
        const Eint ie = gd_end(gd, dir);
        if (i_s < is - 1 || i_s > ie + 1) {
          continue;
        }
        const std::size_t s_dir =
            (dir == 0) ? 1
                       : ((dir == 1) ? static_cast<std::size_t>(nx)
                                     : static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
        const Real *bslab = gd.baryon_slab;
        const std::size_t fstride = gd.baryon_stride;
        const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
        const Real *dx_s = d_cw + gd_cw_offset(gd, dir);
        const Eint u_f = dir_vel_field(gd.fb, dir, 0);
        const Eint v_f = dir_vel_field(gd.fb, dir, 1);
        const Eint w_f = dir_vel_field(gd.fb, dir, 2);
        const bool v_on = dir_vel_active(gd.rank, dir, 1) && (v_f >= 0);
        const bool w_on = dir_vel_active(gd.rank, dir, 2) && (w_f >= 0);

        const std::size_t cm2 = cell - 2 * s_dir;
        const std::size_t cm1 = cell - s_dir;
        const std::size_t cp1 = cell + s_dir;
        const std::size_t cp2 = cell + 2 * s_dir;

        const Eint dx_m3_i = (i_s >= 3) ? (i_s - 3) : 0;
        const PpmInterpCoeff icm =
            ppm_compute_interp_coeff(dx_s[dx_m3_i], dx_s[i_s - 2], dx_s[i_s - 1], dx_s[i_s], gd.dt);
        const PpmInterpCoeff ic0 =
            ppm_compute_interp_coeff(dx_s[i_s - 2], dx_s[i_s - 1], dx_s[i_s], dx_s[i_s + 1], gd.dt);
        const PpmInterpCoeff icp =
            ppm_compute_interp_coeff(dx_s[i_s - 1], dx_s[i_s], dx_s[i_s + 1], dx_s[i_s + 2], gd.dt);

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
        const PpmParabolaLR dp_lr = ppm_reconstruct_scalar_cell(
            d_m2, d_m1, d_0, d_p1, d_p2, icm.c1, icm.c2, ic0.c1, ic0.c2, icp.c1, icp.c2, ic0.c3,
            ic0.c4, ic0.c5, ic0.c6, icp.c3, icp.c4, icp.c5, icp.c6, bsp.ppm_steepening, stv,
            bsp.ppm_flattening, fv);
        out.dl = dp_lr.ql;
        out.dr = dp_lr.qr;

        const PpmParabolaLR pp_lr = ppm_reconstruct_scalar_cell(
            pres_g[cm2], pres_g[cm1], pres_g[cell], pres_g[cp1], pres_g[cp2], icm.c1, icm.c2,
            ic0.c1, ic0.c2, icp.c1, icp.c2, ic0.c3, ic0.c4, ic0.c5, ic0.c6, icp.c3, icp.c4, icp.c5,
            icp.c6, 0, Real(0.0), bsp.ppm_flattening, fv);
        out.pl = pp_lr.ql;
        out.pr = pp_lr.qr;

        const PpmParabolaLR up_lr = ppm_reconstruct_scalar_cell(
            load_field_safe(bslab, fstride, u_f, cm2), load_field_safe(bslab, fstride, u_f, cm1),
            load_field_safe(bslab, fstride, u_f, cell), load_field_safe(bslab, fstride, u_f, cp1),
            load_field_safe(bslab, fstride, u_f, cp2), icm.c1, icm.c2, ic0.c1, ic0.c2, icp.c1,
            icp.c2, ic0.c3, ic0.c4, ic0.c5, ic0.c6, icp.c3, icp.c4, icp.c5, icp.c6, 0, Real(0.0),
            bsp.ppm_flattening, fv);
        out.ul = up_lr.ql;
        out.ur = up_lr.qr;

        if (v_on) {
          const PpmParabolaLR vp_lr = ppm_reconstruct_scalar_cell(
              load_field_safe(bslab, fstride, v_f, cm2), load_field_safe(bslab, fstride, v_f, cm1),
              load_field_safe(bslab, fstride, v_f, cell), load_field_safe(bslab, fstride, v_f, cp1),
              load_field_safe(bslab, fstride, v_f, cp2), icm.c1, icm.c2, ic0.c1, ic0.c2, icp.c1,
              icp.c2, ic0.c3, ic0.c4, ic0.c5, ic0.c6, icp.c3, icp.c4, icp.c5, icp.c6, 0, Real(0.0),
              bsp.ppm_flattening, fv);
          out.vl = vp_lr.ql;
          out.vr = vp_lr.qr;
        }
        if (w_on) {
          const PpmParabolaLR wp_lr = ppm_reconstruct_scalar_cell(
              load_field_safe(bslab, fstride, w_f, cm2), load_field_safe(bslab, fstride, w_f, cm1),
              load_field_safe(bslab, fstride, w_f, cell), load_field_safe(bslab, fstride, w_f, cp1),
              load_field_safe(bslab, fstride, w_f, cp2), icm.c1, icm.c2, ic0.c1, ic0.c2, icp.c1,
              icp.c2, ic0.c3, ic0.c4, ic0.c5, ic0.c6, icp.c3, icp.c4, icp.c5, icp.c6, 0, Real(0.0),
              bsp.ppm_flattening, fv);
          out.wl = wp_lr.ql;
          out.wr = wp_lr.qr;
        }
        if (bsp.dual_energy == 1 && gd.fb.ge >= 0) {
          const PpmParabolaLR gep = ppm_reconstruct_scalar_cell(
              load_field_safe(bslab, fstride, gd.fb.ge, cm2),
              load_field_safe(bslab, fstride, gd.fb.ge, cm1),
              load_field_safe(bslab, fstride, gd.fb.ge, cell),
              load_field_safe(bslab, fstride, gd.fb.ge, cp1),
              load_field_safe(bslab, fstride, gd.fb.ge, cp2), icm.c1, icm.c2, ic0.c1, ic0.c2,
              icp.c1, icp.c2, ic0.c3, ic0.c4, ic0.c5, ic0.c6, icp.c3, icp.c4, icp.c5, icp.c6, 0,
              Real(0.0), bsp.ppm_flattening, fv);
          out.gel = gep.ql;
          out.ger = gep.qr;
        }
        store_parabolas(d_ws, total_cells, idx, out);
      }
    }

    /* Stage 3: Interface states + Riemann solver over i_s in [is, ie + 1] */
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_descs, d_offs, d_cw, d_ws, d_err_flag, d_base_sp)
#endif
    for (std::size_t idx = 0; idx < total_cells; ++idx) {
      if (idx == 0) {
        d_err_flag[1] = 0;
      }
      const Eint g = find_grid_index(d_offs, ng, idx);
      const PpmGridDesc &gd = d_descs[g];
      const PpmSweepParams &bsp = *d_base_sp;
      if (dir >= gd.rank || gd_active(gd, dir) <= 1) {
        continue;
      }
      const std::size_t cell = idx - gd.cell_offset;
      const Eint nx = gd.dims[0];
      const Eint ny = gd.dims[1];
      const Eint ix = static_cast<Eint>(cell % static_cast<std::size_t>(nx));
      const Eint iy =
          static_cast<Eint>((cell / static_cast<std::size_t>(nx)) % static_cast<std::size_t>(ny));
      const Eint iz =
          static_cast<Eint>(cell / (static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny)));
      const Eint i_s = (dir == 0) ? ix : ((dir == 1) ? iy : iz);
      const Eint is = gd_start(gd, dir);
      const Eint ie = gd_end(gd, dir);
      if (i_s < is || i_s > ie + 1) {
        continue;
      }
      const std::size_t s_dir =
          (dir == 0) ? 1
                     : ((dir == 1) ? static_cast<std::size_t>(nx)
                                   : static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
      const std::size_t cm1 = cell - s_dir;
      const std::size_t idx_m1 = idx - s_dir;
      const Real *bslab = gd.baryon_slab;
      const std::size_t fstride = gd.baryon_stride;
      const Real *aslab = gd.accel_slab;
      const std::size_t astride = gd.accel_stride;
      const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
      const Real *dx_s = d_cw + gd_cw_offset(gd, dir);

      const Eint u_f = dir_vel_field(gd.fb, dir, 0);
      const Eint v_f = dir_vel_field(gd.fb, dir, 1);
      const Eint w_f = dir_vel_field(gd.fb, dir, 2);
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
          d_m, pres_g[cm1], u_m, v_m, w_m, ge_m, gr_m, Real(0.5) / dx_s[i_s - 1], pm, d_p,
          pres_g[cell], u_p, v_p, w_p, ge_p, gr_p, Real(0.5) / dx_s[i_s],
          Real(0.5) * gd.dt / dx_s[i_s], pp, i_s, is, sp);
      const Real diffc = (bsp.ppm_diffusion != 0) ? d_ws[kWsDiff * total_cells + idx] : Real(0.0);
      const PpmRiemannOut r = ppm_solve_riemann(st, d_m, d_p, e_m, e_p, u_m, u_p, v_m, v_p, w_m,
                                                w_p, ge_m, ge_p, diffc, dx_s[i_s], sp);
      d_ws[kWsDf * total_cells + idx] = r.df;
      d_ws[kWsEf * total_cells + idx] = r.ef;
      d_ws[kWsUf * total_cells + idx] = r.uf;
      d_ws[kWsVf * total_cells + idx] = r.vf;
      d_ws[kWsWf * total_cells + idx] = r.wf;
      d_ws[kWsGef * total_cells + idx] = r.gef;
      d_ws[kWsUadv * total_cells + idx] = r.u_adv;
      d_ws[kWsColSl * total_cells + idx] = st.col_scale_l;
      d_ws[kWsColSr * total_cells + idx] = st.col_scale_r;
      d_ws[kWsColWl * total_cells + idx] = r.col_wl;
      d_ws[kWsColWr * total_cells + idx] = r.col_wr;
    }

    /* Stage 3b: Optional deterministic HLL fallback on cells with dnu <= 0 */
    if (base_sp.riemann_fallback != 0 && base_sp.riemann_solver != kPpmRiemannHLL) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_descs, d_offs, d_ws, d_err_flag)
#endif
      for (std::size_t idx = 0; idx < total_cells; ++idx) {
        const Eint g = find_grid_index(d_offs, ng, idx);
        const PpmGridDesc &gd = d_descs[g];
        if (dir < gd.rank && gd_active(gd, dir) > 1) {
          const std::size_t cell = idx - gd.cell_offset;
          const Eint nx = gd.dims[0];
          const Eint ny = gd.dims[1];
          const Eint ix = static_cast<Eint>(cell % static_cast<std::size_t>(nx));
          const Eint iy = static_cast<Eint>((cell / static_cast<std::size_t>(nx)) %
                                            static_cast<std::size_t>(ny));
          const Eint iz = static_cast<Eint>(
              cell / (static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny)));
          const Eint i_s = (dir == 0) ? ix : ((dir == 1) ? iy : iz);
          if (i_s >= gd_start(gd, dir) && i_s <= gd_end(gd, dir)) {
            const std::size_t s_dir =
                (dir == 0)
                    ? 1
                    : ((dir == 1) ? static_cast<std::size_t>(nx)
                                  : static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
            const Real d_old = load_field_safe(gd.baryon_slab, gd.baryon_stride, gd.fb.dens, cell);
            const Real e_old = load_field_safe(gd.baryon_slab, gd.baryon_stride, gd.fb.te, cell);
            const Real df_l = d_ws[kWsDf * total_cells + idx];
            const Real df_r = d_ws[kWsDf * total_cells + idx + s_dir];
            if (d_old + df_l - df_r <= Real(0.0) || e_old < Real(0.0)) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
              d_err_flag[1] = 1;
            }
          }
        }
      }
      std::int32_t fb_triggered = 0;
      enzo::device_pool::memcpy_d2h(&fb_triggered, d_err_flag + 1, sizeof(std::int32_t), 0,
                                    enzo::target::FieldGroupIndex::kCount);
      if (fb_triggered != 0) {
        std::uint8_t *d_fb_mask =
            static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(total_cells));
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_descs, d_offs, d_ws, d_fb_mask)
#endif
        for (std::size_t idx = 0; idx < total_cells; ++idx) {
          std::uint8_t m = 0;
          const Eint g = find_grid_index(d_offs, ng, idx);
          const PpmGridDesc &gd = d_descs[g];
          if (dir < gd.rank && gd_active(gd, dir) > 1) {
            const std::size_t cell = idx - gd.cell_offset;
            const Eint nx = gd.dims[0];
            const Eint ny = gd.dims[1];
            const Eint ix = static_cast<Eint>(cell % static_cast<std::size_t>(nx));
            const Eint iy = static_cast<Eint>((cell / static_cast<std::size_t>(nx)) %
                                              static_cast<std::size_t>(ny));
            const Eint iz = static_cast<Eint>(
                cell / (static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny)));
            const Eint i_s = (dir == 0) ? ix : ((dir == 1) ? iy : iz);
            if (i_s >= gd_start(gd, dir) && i_s <= gd_end(gd, dir)) {
              const std::size_t s_dir =
                  (dir == 0)
                      ? 1
                      : ((dir == 1) ? static_cast<std::size_t>(nx)
                                    : static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
              const Real d_old =
                  load_field_safe(gd.baryon_slab, gd.baryon_stride, gd.fb.dens, cell);
              const Real e_old = load_field_safe(gd.baryon_slab, gd.baryon_stride, gd.fb.te, cell);
              const Real df_l = d_ws[kWsDf * total_cells + idx];
              const Real df_r = d_ws[kWsDf * total_cells + idx + s_dir];
              if (d_old + df_l - df_r <= Real(0.0) || e_old < Real(0.0)) {
                m = 1;
              }
            }
          }
          d_fb_mask[idx] = m;
        }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_descs, d_offs, d_cw, d_ws, d_fb_mask, d_base_sp)
#endif
        for (std::size_t idx = 0; idx < total_cells; ++idx) {
          const Eint g = find_grid_index(d_offs, ng, idx);
          const PpmGridDesc &gd = d_descs[g];
          const PpmSweepParams &bsp = *d_base_sp;
          if (dir >= gd.rank || gd_active(gd, dir) <= 1) {
            continue;
          }
          const std::size_t cell = idx - gd.cell_offset;
          const Eint nx = gd.dims[0];
          const Eint ny = gd.dims[1];
          const Eint ix = static_cast<Eint>(cell % static_cast<std::size_t>(nx));
          const Eint iy = static_cast<Eint>((cell / static_cast<std::size_t>(nx)) %
                                            static_cast<std::size_t>(ny));
          const Eint iz = static_cast<Eint>(
              cell / (static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny)));
          const Eint i_s = (dir == 0) ? ix : ((dir == 1) ? iy : iz);
          const Eint is = gd_start(gd, dir);
          const Eint ie = gd_end(gd, dir);
          if (i_s < is || i_s > ie + 1) {
            continue;
          }
          const std::size_t s_dir =
              (dir == 0)
                  ? 1
                  : ((dir == 1) ? static_cast<std::size_t>(nx)
                                : static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
          const std::size_t idx_m1 = idx - s_dir;
          if (d_fb_mask[idx] == 0 && d_fb_mask[idx_m1] == 0) {
            continue;
          }
          const std::size_t cm1 = cell - s_dir;
          const Real *bslab = gd.baryon_slab;
          const std::size_t fstride = gd.baryon_stride;
          const Real *aslab = gd.accel_slab;
          const std::size_t astride = gd.accel_stride;
          const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
          const Real *dx_s = d_cw + gd_cw_offset(gd, dir);
          const Eint u_f = dir_vel_field(gd.fb, dir, 0);
          const Eint v_f = dir_vel_field(gd.fb, dir, 1);
          const Eint w_f = dir_vel_field(gd.fb, dir, 2);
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
              d_m, pres_g[cm1], u_m, v_m, w_m, ge_m, gr_m, Real(0.5) / dx_s[i_s - 1], pm, d_p,
              pres_g[cell], u_p, v_p, w_p, ge_p, gr_p, Real(0.5) / dx_s[i_s],
              Real(0.5) * gd.dt / dx_s[i_s], pp, i_s, is, sp);
          const Real diffc =
              (bsp.ppm_diffusion != 0) ? d_ws[kWsDiff * total_cells + idx] : Real(0.0);
          const PpmRiemannOut r = ppm_riemann_hll(st, d_m, d_p, e_m, e_p, u_m, u_p, v_m, v_p, w_m,
                                                  w_p, ge_m, ge_p, diffc, dx_s[i_s], sp);
          d_ws[kWsDf * total_cells + idx] = r.df;
          d_ws[kWsEf * total_cells + idx] = r.ef;
          d_ws[kWsUf * total_cells + idx] = r.uf;
          d_ws[kWsVf * total_cells + idx] = r.vf;
          d_ws[kWsWf * total_cells + idx] = r.wf;
          d_ws[kWsGef * total_cells + idx] = r.gef;
          d_ws[kWsUadv * total_cells + idx] = r.u_adv;
          d_ws[kWsColSl * total_cells + idx] = st.col_scale_l;
          d_ws[kWsColSr * total_cells + idx] = st.col_scale_r;
          d_ws[kWsColWl * total_cells + idx] = r.col_wl;
          d_ws[kWsColWr * total_cells + idx] = r.col_wr;
        }
        enzo::device_pool::free_device_slab(d_fb_mask, total_cells);
      }
    }

    /* Stage 4: Batched passive colours (all colors per chunk in 3 launches; Pass 4d fused into 5b) */
    for (Eint c0 = 0; c0 < max_ncolors; c0 += color_chunk) {
      const Eint nchunk = enzo::min<Eint>(color_chunk, max_ncolors - c0);
      Real *d_col_ql = (d_col_ws != nullptr) ? d_col_ws : (d_ws + kWsP0 * total_cells);
      Real *d_col_qr = d_col_ql + static_cast<std::size_t>(nchunk) * total_cells;
      Real *d_col_f = d_col_qr + static_cast<std::size_t>(nchunk) * total_cells;

      /* Pass 4a: reconstruct colour parabolas for [c0, c0 + nchunk) */
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_descs, d_offs, d_cw, d_colnum, d_ws, d_col_ql, d_col_qr, d_base_sp)
#endif
      for (std::size_t idx = 0; idx < total_cells; ++idx) {
        const Eint g = find_grid_index(d_offs, ng, idx);
        const PpmGridDesc &gd = d_descs[g];
        const PpmSweepParams &bsp = *d_base_sp;
        if (dir >= gd.rank || gd_active(gd, dir) <= 1 || c0 >= gd.ncolors) {
          continue;
        }
        const std::size_t cell = idx - gd.cell_offset;
        const Eint nx = gd.dims[0];
        const Eint ny = gd.dims[1];
        const Eint ix = static_cast<Eint>(cell % static_cast<std::size_t>(nx));
        const Eint iy =
            static_cast<Eint>((cell / static_cast<std::size_t>(nx)) % static_cast<std::size_t>(ny));
        const Eint iz =
            static_cast<Eint>(cell / (static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny)));
        const Eint i_s = (dir == 0) ? ix : ((dir == 1) ? iy : iz);
        if (i_s < gd_start(gd, dir) - 1 || i_s > gd_end(gd, dir) + 1) {
          continue;
        }
        const std::size_t s_dir =
            (dir == 0) ? 1
                       : ((dir == 1) ? static_cast<std::size_t>(nx)
                                     : static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
        const Real *dx_s = d_cw + gd_cw_offset(gd, dir);
        const Eint dx_m3_i = (i_s >= 3) ? (i_s - 3) : 0;
        const PpmInterpCoeff icm =
            ppm_compute_interp_coeff(dx_s[dx_m3_i], dx_s[i_s - 2], dx_s[i_s - 1], dx_s[i_s], gd.dt);
        const PpmInterpCoeff ic0 =
            ppm_compute_interp_coeff(dx_s[i_s - 2], dx_s[i_s - 1], dx_s[i_s], dx_s[i_s + 1], gd.dt);
        const PpmInterpCoeff icp =
            ppm_compute_interp_coeff(dx_s[i_s - 1], dx_s[i_s], dx_s[i_s + 1], dx_s[i_s + 2], gd.dt);
        const Real fv = (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + idx] : Real(0.0);
        const Eint lc_end = enzo::min<Eint>(nchunk, gd.ncolors - c0);
        for (Eint lc = 0; lc < lc_end; ++lc) {
          const Eint cf = d_colnum[gd.color_offset + c0 + lc];
          const Real *c_arr = gd.baryon_slab + static_cast<std::size_t>(cf) * gd.baryon_stride;
          const PpmParabolaLR cp = ppm_reconstruct_scalar_cell(
              c_arr[cell - 2 * s_dir], c_arr[cell - s_dir], c_arr[cell], c_arr[cell + s_dir],
              c_arr[cell + 2 * s_dir], icm.c1, icm.c2, ic0.c1, ic0.c2, icp.c1, icp.c2, ic0.c3,
              ic0.c4, ic0.c5, ic0.c6, icp.c3, icp.c4, icp.c5, icp.c6, 0, Real(0.0),
              bsp.ppm_flattening, fv);
          const std::size_t off_c = static_cast<std::size_t>(lc) * total_cells + idx;
          d_col_ql[off_c] = cp.ql;
          d_col_qr[off_c] = cp.qr;
        }
      }

      /* Pass 4b: colour fluxes colf for [c0, c0 + nchunk) */
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_descs, d_offs, d_cw, d_colnum, d_ws, d_col_ql, d_col_qr, d_col_f, d_base_sp)
#endif
      for (std::size_t idx = 0; idx < total_cells; ++idx) {
        const Eint g = find_grid_index(d_offs, ng, idx);
        const PpmGridDesc &gd = d_descs[g];
        const PpmSweepParams &bsp = *d_base_sp;
        if (dir >= gd.rank || gd_active(gd, dir) <= 1 || c0 >= gd.ncolors) {
          continue;
        }
        const std::size_t cell = idx - gd.cell_offset;
        const Eint nx = gd.dims[0];
        const Eint ny = gd.dims[1];
        const Eint ix = static_cast<Eint>(cell % static_cast<std::size_t>(nx));
        const Eint iy =
            static_cast<Eint>((cell / static_cast<std::size_t>(nx)) % static_cast<std::size_t>(ny));
        const Eint iz =
            static_cast<Eint>(cell / (static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny)));
        const Eint i_s = (dir == 0) ? ix : ((dir == 1) ? iy : iz);
        if (i_s < gd_start(gd, dir) || i_s > gd_end(gd, dir) + 1) {
          continue;
        }
        const std::size_t s_dir =
            (dir == 0) ? 1
                       : ((dir == 1) ? static_cast<std::size_t>(nx)
                                     : static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
        const std::size_t cm1 = cell - s_dir;
        const std::size_t idx_m1 = idx - s_dir;
        const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
        const Real *dx_s = d_cw + gd_cw_offset(gd, dir);
        const Eint u_f = dir_vel_field(gd.fb, dir, 0);

        const Real d_m = load_field_safe(gd.baryon_slab, gd.baryon_stride, gd.fb.dens, cm1);
        const Real d_p = load_field_safe(gd.baryon_slab, gd.baryon_stride, gd.fb.dens, cell);
        const Real u_m = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, cm1);
        const Real u_p = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, cell);
        Real cs_m = enzo::sqrt(bsp.gamma * pres_g[cm1] / d_m);
        Real cs_p = enzo::sqrt(bsp.gamma * pres_g[cell] / d_p);
        if (bsp.pressure_free == 1) {
          cs_m = bsp.tiny_val;
          cs_p = bsp.tiny_val;
        }
        const Real dx2i_m = Real(0.5) / dx_s[i_s - 1];
        const Real dx2i_p = Real(0.5) / dx_s[i_s];
        const Real wl_arg = (u_m <= Real(0.0)) ? (enzo::max(Real(0.0), gd.dt * (u_m + cs_m)) * dx2i_m)
                                               : (gd.dt * u_m * dx2i_m);
        const bool right_pos = (u_p >= Real(0.0));
        const Real wr_arg = right_pos ? (enzo::max(Real(0.0), -gd.dt * (u_p - cs_p)) * dx2i_p)
                                      : (gd.dt * u_p * dx2i_p);
        const Real col_sl = d_ws[kWsColSl * total_cells + idx];
        const Real col_sr = d_ws[kWsColSr * total_cells + idx];
        const Real col_wl = d_ws[kWsColWl * total_cells + idx];
        const Real col_wr = d_ws[kWsColWr * total_cells + idx];
        const Eint lc_end = enzo::min<Eint>(nchunk, gd.ncolors - c0);
        for (Eint lc = 0; lc < lc_end; ++lc) {
          const Eint cf = d_colnum[gd.color_offset + c0 + lc];
          const Real *c_arr = gd.baryon_slab + static_cast<std::size_t>(cf) * gd.baryon_stride;
          const std::size_t base_c = static_cast<std::size_t>(lc) * total_cells;
          const Real col_l_avg = ppm_char_avg_left(c_arr[cm1], d_col_ql[base_c + idx_m1],
                                                   d_col_qr[base_c + idx_m1], wl_arg);
          const Real col_r_avg =
              right_pos ? ppm_char_avg_right_pos(c_arr[cell], d_col_ql[base_c + idx],
                                                 d_col_qr[base_c + idx], wr_arg)
                        : ppm_char_avg_right(c_arr[cell], d_col_ql[base_c + idx],
                                             d_col_qr[base_c + idx], wr_arg);
          const Real colls_v = enzo::max(col_l_avg * col_sl, bsp.color_floor_val);
          const Real colrs_v = enzo::max(col_r_avg * col_sr, bsp.color_floor_val);
          d_col_f[base_c + idx] = col_wl * colls_v + col_wr * colrs_v;
        }
      }

      /* Pass 4c: conservative colour update for [c0, c0 + nchunk) */
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_descs, d_offs, d_colnum, d_col_f, d_base_sp)
#endif
      for (std::size_t idx = 0; idx < total_cells; ++idx) {
        const Eint g = find_grid_index(d_offs, ng, idx);
        const PpmGridDesc &gd = d_descs[g];
        const PpmSweepParams &bsp = *d_base_sp;
        if (dir >= gd.rank || gd_active(gd, dir) <= 1 || c0 >= gd.ncolors) {
          continue;
        }
        const std::size_t cell = idx - gd.cell_offset;
        const Eint nx = gd.dims[0];
        const Eint ny = gd.dims[1];
        const Eint ix = static_cast<Eint>(cell % static_cast<std::size_t>(nx));
        const Eint iy =
            static_cast<Eint>((cell / static_cast<std::size_t>(nx)) % static_cast<std::size_t>(ny));
        const Eint iz =
            static_cast<Eint>(cell / (static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny)));
        const Eint i_s = (dir == 0) ? ix : ((dir == 1) ? iy : iz);
        if (i_s < gd_start(gd, dir) || i_s > gd_end(gd, dir)) {
          continue;
        }
        const std::size_t s_dir =
            (dir == 0) ? 1
                       : ((dir == 1) ? static_cast<std::size_t>(nx)
                                     : static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
        const Eint lc_end = enzo::min<Eint>(nchunk, gd.ncolors - c0);
        for (Eint lc = 0; lc < lc_end; ++lc) {
          const Eint cf = d_colnum[gd.color_offset + c0 + lc];
          Real *c_arr = gd.baryon_slab + static_cast<std::size_t>(cf) * gd.baryon_stride;
          const std::size_t base_c = static_cast<std::size_t>(lc) * total_cells;
          const Real cn = c_arr[cell] + (d_col_f[base_c + idx] - d_col_f[base_c + idx + s_dir]);
          c_arr[cell] = enzo::max(cn, bsp.min_color_val);
        }
      }

      /* Pass 4d: save colour flux into device SubgridFluxes (skipped when fused into Stage 5b) */
      if (!fuse_4d_into_5b) {
        const std::size_t n_fe = total_face_elems[dir];
        const Eint n_sf = static_cast<Eint>(h_subfaces[dir].size());
        if (n_fe > 0 && n_sf > 0) {
          PpmSubgridFaceDesc *d_sfd = d_subfaces[dir];
          std::size_t *d_sfo = d_subface_offs[dir];
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_descs, d_colnum, d_col_f, d_sfd, d_sfo)
#endif
          for (std::size_t eidx = 0; eidx < n_fe; ++eidx) {
            const Eint s = find_grid_index(d_sfo, n_sf, eidx);
            const PpmSubgridFaceDesc &sf = d_sfd[s];
            const PpmGridDesc &gd = d_descs[sf.grid_idx];
            if (c0 >= gd.ncolors) {
              continue;
            }
            const std::size_t foff = eidx - d_sfo[s];
            const Eint nfi = sf.fiend - sf.fistart + 1;
            const Eint ci = sf.fistart + static_cast<Eint>(foff % static_cast<std::size_t>(nfi));
            const Eint cj = sf.fjstart + static_cast<Eint>(foff / static_cast<std::size_t>(nfi));
            const Eint nx = gd.dims[0];
            const Eint ny = gd.dims[1];
            const Eint lx = (dir == 0) ? sf.lface : ci;
            const Eint ly = (dir == 0) ? ci : ((dir == 1) ? sf.lface : cj);
            const Eint lz = (dir == 2) ? sf.lface : cj;
            const Eint rx = (dir == 0) ? sf.rface : ci;
            const Eint ry = (dir == 0) ? ci : ((dir == 1) ? sf.rface : cj);
            const Eint rz = (dir == 2) ? sf.rface : cj;
            const std::size_t l_idx = gd.cell_offset + cell_index_3d(lx, ly, lz, nx, ny);
            const std::size_t r_idx = gd.cell_offset + cell_index_3d(rx, ry, rz, nx, ny);
            const std::size_t r_off = static_cast<std::size_t>(sf.nfields) * sf.face_size;
            const Eint lc_end = enzo::min<Eint>(nchunk, gd.ncolors - c0);
            for (Eint lc = 0; lc < lc_end; ++lc) {
              const Eint cf = d_colnum[gd.color_offset + c0 + lc];
              const std::size_t base_l =
                  sf.dim_offset + static_cast<std::size_t>(cf) * sf.face_size + foff;
              const std::size_t base_c = static_cast<std::size_t>(lc) * total_cells;
              sf.d_flux_slab[base_l] = d_col_f[base_c + l_idx];
              sf.d_flux_slab[base_l + r_off] = d_col_f[base_c + r_idx];
            }
          }
        }
      }
    }

    /* Stage 5a: Conservative Eulerian Hydro Update + pre-store d*e in kWsP0 for pgas2d_dual */
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_descs, d_offs, d_cw, d_ws, d_err_flag, d_base_sp)
#endif
    for (std::size_t idx = 0; idx < total_cells; ++idx) {
      const Eint g = find_grid_index(d_offs, ng, idx);
      const PpmGridDesc &gd = d_descs[g];
      const PpmSweepParams &bsp = *d_base_sp;
      if (dir >= gd.rank || gd_active(gd, dir) <= 1) {
        continue;
      }
      const std::size_t cell = idx - gd.cell_offset;
      const Eint nx = gd.dims[0];
      const Eint ny = gd.dims[1];
      const Eint ix = static_cast<Eint>(cell % static_cast<std::size_t>(nx));
      const Eint iy =
          static_cast<Eint>((cell / static_cast<std::size_t>(nx)) % static_cast<std::size_t>(ny));
      const Eint iz =
          static_cast<Eint>(cell / (static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny)));
      const Eint i_s = (dir == 0) ? ix : ((dir == 1) ? iy : iz);
      Real *bslab = gd.baryon_slab;
      const std::size_t fstride = gd.baryon_stride;

      Real d_cur = load_field_safe(bslab, fstride, gd.fb.dens, cell);
      Real e_cur = load_field_safe(bslab, fstride, gd.fb.te, cell);

      if (i_s >= gd_start(gd, dir) && i_s <= gd_end(gd, dir)) {
        const std::size_t s_dir =
            (dir == 0) ? 1
                       : ((dir == 1) ? static_cast<std::size_t>(nx)
                                     : static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
        const std::size_t idx_p1 = idx + s_dir;
        const Eint u_f = dir_vel_field(gd.fb, dir, 0);
        const Eint v_f = dir_vel_field(gd.fb, dir, 1);
        const Eint w_f = dir_vel_field(gd.fb, dir, 2);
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
            d_cur, e_cur, u_old, v_old, w_old, ge_old, gr_v, dx_i, d_ws[kWsDf * total_cells + idx],
            d_ws[kWsDf * total_cells + idx_p1], d_ws[kWsEf * total_cells + idx],
            d_ws[kWsEf * total_cells + idx_p1], d_ws[kWsUf * total_cells + idx],
            d_ws[kWsUf * total_cells + idx_p1], d_ws[kWsVf * total_cells + idx],
            d_ws[kWsVf * total_cells + idx_p1], d_ws[kWsWf * total_cells + idx],
            d_ws[kWsWf * total_cells + idx_p1], d_ws[kWsGef * total_cells + idx],
            d_ws[kWsGef * total_cells + idx_p1], d_ws[kWsUadv * total_cells + idx],
            d_ws[kWsUadv * total_cells + idx_p1], sp);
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
      }

      if (bsp.dual_energy == 1) {
        d_ws[kWsP0 * total_cells + idx] = d_cur * e_cur;
      }
    }

    /* Stage 5b: Save hydro (+ fused colour) SubgridFluxes directly into device FluxDeviceSlab */
    {
      const std::size_t n_fe = total_face_elems[dir];
      const Eint n_sf = static_cast<Eint>(h_subfaces[dir].size());
      if (n_fe > 0 && n_sf > 0) {
        PpmSubgridFaceDesc *d_sfd = d_subfaces[dir];
        std::size_t *d_sfo = d_subface_offs[dir];
        const Real *d_fused_col_f =
            fuse_4d_into_5b ? (d_col_ws + 2 * static_cast<std::size_t>(color_chunk) * total_cells)
                            : nullptr;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_descs, d_colnum, d_ws, d_fused_col_f, d_sfd, d_sfo, d_base_sp)
#endif
        for (std::size_t eidx = 0; eidx < n_fe; ++eidx) {
          const Eint s = find_grid_index(d_sfo, n_sf, eidx);
          const PpmSubgridFaceDesc &sf = d_sfd[s];
          const PpmGridDesc &gd = d_descs[sf.grid_idx];
          const PpmSweepParams &bsp = *d_base_sp;
          const std::size_t foff = eidx - d_sfo[s];
          const Eint nfi = sf.fiend - sf.fistart + 1;
          const Eint ci = sf.fistart + static_cast<Eint>(foff % static_cast<std::size_t>(nfi));
          const Eint cj = sf.fjstart + static_cast<Eint>(foff / static_cast<std::size_t>(nfi));
          const Eint nx = gd.dims[0];
          const Eint ny = gd.dims[1];
          const Eint lx = (dir == 0) ? sf.lface : ci;
          const Eint ly = (dir == 0) ? ci : ((dir == 1) ? sf.lface : cj);
          const Eint lz = (dir == 2) ? sf.lface : cj;
          const Eint rx = (dir == 0) ? sf.rface : ci;
          const Eint ry = (dir == 0) ? ci : ((dir == 1) ? sf.rface : cj);
          const Eint rz = (dir == 2) ? sf.rface : cj;
          const std::size_t l_idx = gd.cell_offset + cell_index_3d(lx, ly, lz, nx, ny);
          const std::size_t r_idx = gd.cell_offset + cell_index_3d(rx, ry, rz, nx, ny);
          const std::size_t r_off = static_cast<std::size_t>(sf.nfields) * sf.face_size;

          const std::size_t b_d =
              sf.dim_offset + static_cast<std::size_t>(gd.fb.dens) * sf.face_size + foff;
          sf.d_flux_slab[b_d] = d_ws[kWsDf * total_cells + l_idx];
          sf.d_flux_slab[b_d + r_off] = d_ws[kWsDf * total_cells + r_idx];

          const std::size_t b_e =
              sf.dim_offset + static_cast<std::size_t>(gd.fb.te) * sf.face_size + foff;
          sf.d_flux_slab[b_e] = d_ws[kWsEf * total_cells + l_idx];
          sf.d_flux_slab[b_e + r_off] = d_ws[kWsEf * total_cells + r_idx];

          if (dir == 0) {
            const std::size_t b_v1 =
                sf.dim_offset + static_cast<std::size_t>(gd.fb.vel1) * sf.face_size + foff;
            sf.d_flux_slab[b_v1] = d_ws[kWsUf * total_cells + l_idx];
            sf.d_flux_slab[b_v1 + r_off] = d_ws[kWsUf * total_cells + r_idx];
            if (gd.active[1] > 1) {
              const std::size_t b_v2 =
                  sf.dim_offset + static_cast<std::size_t>(gd.fb.vel2) * sf.face_size + foff;
              sf.d_flux_slab[b_v2] = d_ws[kWsVf * total_cells + l_idx];
              sf.d_flux_slab[b_v2 + r_off] = d_ws[kWsVf * total_cells + r_idx];
            }
            if (gd.active[2] > 1) {
              const std::size_t b_v3 =
                  sf.dim_offset + static_cast<std::size_t>(gd.fb.vel3) * sf.face_size + foff;
              sf.d_flux_slab[b_v3] = d_ws[kWsWf * total_cells + l_idx];
              sf.d_flux_slab[b_v3 + r_off] = d_ws[kWsWf * total_cells + r_idx];
            }
          } else if (dir == 1) {
            if (gd.active[0] > 1) {
              const std::size_t b_v1 =
                  sf.dim_offset + static_cast<std::size_t>(gd.fb.vel1) * sf.face_size + foff;
              sf.d_flux_slab[b_v1] = d_ws[kWsWf * total_cells + l_idx];
              sf.d_flux_slab[b_v1 + r_off] = d_ws[kWsWf * total_cells + r_idx];
            }
            const std::size_t b_v2 =
                sf.dim_offset + static_cast<std::size_t>(gd.fb.vel2) * sf.face_size + foff;
            sf.d_flux_slab[b_v2] = d_ws[kWsUf * total_cells + l_idx];
            sf.d_flux_slab[b_v2 + r_off] = d_ws[kWsUf * total_cells + r_idx];
            if (gd.active[2] > 1) {
              const std::size_t b_v3 =
                  sf.dim_offset + static_cast<std::size_t>(gd.fb.vel3) * sf.face_size + foff;
              sf.d_flux_slab[b_v3] = d_ws[kWsVf * total_cells + l_idx];
              sf.d_flux_slab[b_v3 + r_off] = d_ws[kWsVf * total_cells + r_idx];
            }
          } else {
            if (gd.active[0] > 1) {
              const std::size_t b_v1 =
                  sf.dim_offset + static_cast<std::size_t>(gd.fb.vel1) * sf.face_size + foff;
              sf.d_flux_slab[b_v1] = d_ws[kWsVf * total_cells + l_idx];
              sf.d_flux_slab[b_v1 + r_off] = d_ws[kWsVf * total_cells + r_idx];
            }
            if (gd.active[1] > 1) {
              const std::size_t b_v2 =
                  sf.dim_offset + static_cast<std::size_t>(gd.fb.vel2) * sf.face_size + foff;
              sf.d_flux_slab[b_v2] = d_ws[kWsWf * total_cells + l_idx];
              sf.d_flux_slab[b_v2 + r_off] = d_ws[kWsWf * total_cells + r_idx];
            }
            const std::size_t b_v3 =
                sf.dim_offset + static_cast<std::size_t>(gd.fb.vel3) * sf.face_size + foff;
            sf.d_flux_slab[b_v3] = d_ws[kWsUf * total_cells + l_idx];
            sf.d_flux_slab[b_v3 + r_off] = d_ws[kWsUf * total_cells + r_idx];
          }

          if (bsp.dual_energy == 1 && gd.fb.ge >= 0) {
            const std::size_t b_ge =
                sf.dim_offset + static_cast<std::size_t>(gd.fb.ge) * sf.face_size + foff;
            sf.d_flux_slab[b_ge] = d_ws[kWsGef * total_cells + l_idx];
            sf.d_flux_slab[b_ge + r_off] = d_ws[kWsGef * total_cells + r_idx];
          }

          if (d_fused_col_f != nullptr) {
            for (Eint c = 0; c < gd.ncolors; ++c) {
              const Eint cf = d_colnum[gd.color_offset + c];
              const std::size_t b_c =
                  sf.dim_offset + static_cast<std::size_t>(cf) * sf.face_size + foff;
              const std::size_t base_c = static_cast<std::size_t>(c) * total_cells;
              sf.d_flux_slab[b_c] = d_fused_col_f[base_c + l_idx];
              sf.d_flux_slab[b_c + r_off] = d_fused_col_f[base_c + r_idx];
            }
          }
        }
      }
    }

    /* Stage 6: Dual-energy sync (pgas2d_dual over [is - 3, ie + 3], race-free via kWsP0) */
    if (base_sp.dual_energy == 1) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(128) \
    is_device_ptr(d_descs, d_offs, d_ws, d_base_sp)
#endif
      for (std::size_t idx = 0; idx < total_cells; ++idx) {
        const Eint g = find_grid_index(d_offs, ng, idx);
        const PpmGridDesc &gd = d_descs[g];
        const PpmSweepParams &bsp = *d_base_sp;
        if (dir >= gd.rank || gd_active(gd, dir) <= 1 || gd.fb.ge < 0) {
          continue;
        }
        const std::size_t cell = idx - gd.cell_offset;
        const Eint nx = gd.dims[0];
        const Eint ny = gd.dims[1];
        const Eint ix = static_cast<Eint>(cell % static_cast<std::size_t>(nx));
        const Eint iy =
            static_cast<Eint>((cell / static_cast<std::size_t>(nx)) % static_cast<std::size_t>(ny));
        const Eint iz =
            static_cast<Eint>(cell / (static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny)));
        const Eint i_s = (dir == 0) ? ix : ((dir == 1) ? iy : iz);
        const Eint i_lo = enzo::max(Eint(0), gd_start(gd, dir) - 3);
        const Eint i_hi = enzo::min(gd_dim(gd, dir) - 1, gd_end(gd, dir) + 3);
        if (i_s < i_lo || i_s > i_hi) {
          continue;
        }
        const std::size_t s_dir =
            (dir == 0) ? 1
                       : ((dir == 1) ? static_cast<std::size_t>(nx)
                                     : static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
        const std::size_t idx_m1 = (i_s > i_lo) ? (idx - s_dir) : idx;
        const std::size_t idx_p1 = (i_s < i_hi) ? (idx + s_dir) : idx;
        Real *bslab = gd.baryon_slab;
        const std::size_t fstride = gd.baryon_stride;
        const Eint u_f = dir_vel_field(gd.fb, dir, 0);
        const Eint v_f = dir_vel_field(gd.fb, dir, 1);
        const Eint w_f = dir_vel_field(gd.fb, dir, 2);
        const bool v_on = dir_vel_active(gd.rank, dir, 1) && (v_f >= 0);
        const bool w_on = dir_vel_active(gd.rank, dir, 2) && (w_f >= 0);

        const Real d_c = load_field_safe(bslab, fstride, gd.fb.dens, cell);
        const Real e_c = load_field_safe(bslab, fstride, gd.fb.te, cell);
        const Real ge_c = load_field_safe(bslab, fstride, gd.fb.ge, cell);
        const Real u_c = load_field_safe(bslab, fstride, u_f, cell);
        const Real v_c = v_on ? load_field_safe(bslab, fstride, v_f, cell) : Real(0.0);
        const Real w_c = w_on ? load_field_safe(bslab, fstride, w_f, cell) : Real(0.0);
        const PpmDualSyncOut ds = ppm_dual_energy_sync_cell(
            d_c, e_c, ge_c, u_c, v_c, w_c, d_ws[kWsP0 * total_cells + idx_m1],
            d_ws[kWsP0 * total_cells + idx_p1], bsp);
        bslab[static_cast<std::size_t>(gd.fb.te) * fstride + cell] = ds.e;
        bslab[static_cast<std::size_t>(gd.fb.ge) * fstride + cell] = ds.ge;
      }
    }
  }

  /* Check error flag once per batch (4 B D2H, tagged kCount) */
  std::int32_t gpu_err = 0;
  enzo::device_pool::memcpy_d2h(&gpu_err, d_err_flag, sizeof(std::int32_t), 0,
                                enzo::target::FieldGroupIndex::kCount);

  /* Release pooled device buffers */
  if (d_col_ws != nullptr) {
    enzo::device_pool::free_device_slab(d_col_ws, col_ws_bytes);
  }
  enzo::device_pool::free_device_slab(d_ws, ws_bytes);
  enzo::device_pool::free_device_slab(d_meta_pack, meta_pack_bytes);

  if (gpu_err != 0) {
    ENZO_VFAIL("SolvePPM_DE_Batch (GPU): negative density/energy error code {}.\n", gpu_err);
  }

  /* Polytropic EOS post-sweep energy consistency (rare EOSType > 0 path) */
  if (EOSType > 0) {
    for (Eint g = 0; g < ng; ++g) {
      std::vector<Real> ptmp(h_descs[g].total_cells);
      active_grids[g]->ComputePressure(active_grids[g]->ReturnTime(), ptmp.data());
    }
  }

  return SUCCESS;
}
