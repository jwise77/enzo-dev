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

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <vector>
#if defined(__AVX2__)
#include <immintrin.h>
#endif

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoBatchExec.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoEOS.h"
#include "EnzoExec.h"
#include "EnzoGridContext.h"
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

// Begin pure-value GPU target-resident PPM workspace indices and sweep helpers.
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

// In Pass 4ab/4c/5a/5b when max_ncolors <= 4, d_col_f aliases kWsP0..kWsP3
// (dl/dr/pl/pr are dead after Stage 3b). Guard the contiguous 4-slot range.
static_assert(kWsP0 + 4 == kWsP4 && kWsP4 < kWsPres + kWsTotalFields,
              "d_col_f 4-colour workspace alias requires 4 contiguous slots starting at kWsP0");
static_assert(kWsP0 > kWsDiff && kWsP3 < kWsDf,
              "d_col_f alias must not overlap live kWsPres/kWsFlat/kWsDiff/kWsDf..kWsDfOrig");

// Unpacks a flat grid-local cell index into (ix, iy, iz) using unsigned 32-bit div/mod
// (cheaper than 64-bit div on GPUs; requires per-grid cell counts < 2^32).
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

// Maps sweep direction `dir` and component (0=normal u, 1=v, 2=w) to its baryon velocity
// field index via cyclic permutation (dir + comp) % 3.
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

// Clones batch-shared sweep parameters and overrides per-grid `dt`, `rank`, and `gravity_on`.
inline PpmSweepParams make_grid_sweep_params(const PpmSweepParams &base, Real dt, int rank,
                                             int gravity_on) noexcept {
  PpmSweepParams out = base;
  out.dt = dt;
  out.rank = rank;
  out.gravity_on = gravity_on;
  return out;
}

// Gathers the 12 reconstructed hydro parabola states (kWsP0..kWsP11) for global batch cell
// `gcell` from the flat SoA 3D workspace.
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

// Scatters the 12 reconstructed hydro parabola states into SoA slots kWsP0..kWsP11 for
// global batch cell `gcell`.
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

// Returns symmetric transverse velocity difference across interface `cell - 1/2` at
// transverse stride offset `t_off` cells for `calcdiss` divergence weighting.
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

// Computes the Colella-Woodward `calcdiss` mode-1 artificial diffusion coefficient at
// interface `i_s - 1/2` (kKparam = 0.1 times positive multi-D velocity convergence in code
// velocity units). `cw_all` holds per-axis cell widths; `v_on`/`w_on` mask active transverse
// velocity axes. Pure host/device helper with no shared-memory writes.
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

// Computes the Colella-Woodward `calcdiss` mode-2 temporary divergence term
// `kNu1 * max(0, div u)` (`kNu1 = 2.0`) over longitudinal stencil `[i_s-2, i_s+1]` and
// transverse offset 2 (code velocity units). Used before the signed pressure-jump cap in
// Stage 1b and CPU diffusion precomputation; pure host/device helper.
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

  // Add mesh-ratio-weighted transverse convergence from active t1 and t2 axes (offset 2).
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

// Reconstructs left/right parabola edge values for one variable under conservative
// reconstruction using precomputed characteristic slopes and mesh coefficients `ic0`/`icp`.
inline PpmParabolaLR reconstruct_cons_parabola(Real q_m1, Real q_0, Real q_p1, Real dq_m1,
                                               Real dq_0, Real dq_p1, const PpmInterpCoeff &ic0,
                                               const PpmInterpCoeff &icp, int ppm_flattening,
                                               Real fv) noexcept {
  return ppm_mono_flat_check(
      q_m1, q_0, q_p1, ic0.c3 * q_m1 + ic0.c4 * q_0 + ic0.c5 * dq_m1 + ic0.c6 * dq_0,
      icp.c3 * q_0 + icp.c4 * q_p1 + icp.c5 * dq_0 + icp.c6 * dq_p1, ppm_flattening, fv);
}

// Adapts `PpmInterpCoeff` neighbor triplets to `ppm_reconstruct_scalar_cell` for primitive
// parabolic reconstruction with optional contact steepening and flattening.
inline PpmParabolaLR reconstruct_prim_parabola(Real q_m2, Real q_m1, Real q_0, Real q_p1, Real q_p2,
                                               const PpmInterpCoeff &icm, const PpmInterpCoeff &ic0,
                                               const PpmInterpCoeff &icp, int ppm_steepening,
                                               Real stv, int ppm_flattening, Real fv) noexcept {
  return ppm_reconstruct_scalar_cell(q_m2, q_m1, q_0, q_p1, q_p2, icm.c1, icm.c2, ic0.c1, ic0.c2,
                                     icp.c1, icp.c2, ic0.c3, ic0.c4, ic0.c5, ic0.c6, icp.c3, icp.c4,
                                     icp.c5, icp.c6, ppm_steepening, stv, ppm_flattening, fv);
}

// Persists Riemann interface fluxes, advection velocity, and passive-colour weights/scales
// to global batch index `idx` in SoA workspace `ws`. When `save_df_orig` is true, snapshots
// `r.df` into `kWsDfOrig` so Stage 3b fallback checks use unmodified primary mass fluxes.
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

struct PpmColourWaveCfl {
  Real w_arg;
  bool use_cs;
};

inline Real ppm_colour_sound_speed(Real p, Real d, const PpmSweepParams &sp) noexcept {
  return (sp.pressure_free == 1) ? sp.tiny_val : enzo::sqrt(sp.gamma * p / d);
}

// Computes the passive-colour characteristic CFL fraction `w_arg` from precomputed sound
// speed `cs` (`u + cs` for left outgoing state when `u <= 0`, `-(u - cs)` for right when
// `u >= 0`), flagging `use_cs` when acoustic tracing is active.
inline PpmColourWaveCfl ppm_colour_wave_cfl_with_cs(bool is_left, Real u, Real cs, Real dt,
                                                    Real dx2i) noexcept {
  const bool use_cs = is_left ? (u <= Real(0.0)) : (u >= Real(0.0));
  if (use_cs) {
    const Real dt_wave = is_left ? (dt * (u + cs)) : (-dt * (u - cs));
    return PpmColourWaveCfl{enzo::max(Real(0.0), dt_wave) * dx2i, true};
  }
  return PpmColourWaveCfl{dt * u * dx2i, false};
}

// Lazy `ppm_colour_wave_cfl_with_cs` variant that evaluates `cs` from pressure and density
// only when the upwind direction selects the acoustic branch.
inline PpmColourWaveCfl ppm_colour_wave_cfl_cell(bool is_left, Real u, const Real *bslab,
                                                 std::size_t fstride, int dens_f,
                                                 const Real *pres_g, std::size_t cell, Real dt,
                                                 Real dx2i, const PpmSweepParams &sp) noexcept {
  const bool use_cs = is_left ? (u <= Real(0.0)) : (u >= Real(0.0));
  if (!use_cs) {
    return PpmColourWaveCfl{dt * u * dx2i, false};
  }
  const Real cs =
      (sp.pressure_free == 1)
          ? sp.tiny_val
          : ppm_colour_sound_speed(pres_g[cell], load_field_safe(bslab, fstride, dens_f, cell), sp);
  const Real dt_wave = is_left ? (dt * (u + cs)) : (-dt * (u - cs));
  return PpmColourWaveCfl{enzo::max(Real(0.0), dt_wave) * dx2i, true};
}

struct PpmSubBox {
  int lo[3];
  int sz[3];
};

// Computes the grid-local 3D bounding box for sweep `dir`, spanning `[start+lo_off,
// end+hi_off]` clamped to `[0, dims-1]` along `dir`. Completed sweep axes `prune0`/`prune1`
// are trimmed to active cells; returns an empty box if `dir` is inactive on `gd`.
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

// Unpacks a flat 32-bit element index within `PpmSubBox b` into grid-local (ix, iy, iz)
// using unsigned 32-bit arithmetic. Returns false for padded tail elements beyond the box.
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

// Evaluates PPM left/right interface states and solves the 1D Riemann problem (compile-time
// Two-Shock, HLL, HLLC, or runtime dispatch when kRiemann == -1) at interface `idx` along `dir`.
// Stores fluxes into `d_ws` (code units) and atomically sets `*d_fb_flag = 1` on density/energy
// positivity fallback triggers. Always-inlined inside GPU target kernels (maxLOCAL = 0).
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

  // Reconstruct characteristic interface states from neighbor parabolas and solve Riemann flux.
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

// Maps flat subgrid-face index `foff` along `dir` to global batch cell indices `l_idx` and
// `r_idx` corresponding to `sf.lface` and `sf.rface` within grid `gd`.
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

inline void eval_interface_riemann_fallback_noinline(
    const PpmGridDesc &gd, const PpmSweepParams &bsp, const Real *d_cw, Real *d_ws,
    std::size_t total_cells, std::size_t idx, std::size_t cell, int dir, int i_s, int is,
    std::size_t s_dir) noexcept {
  eval_interface_riemann_device<kPpmRiemannHLL>(gd, bsp, d_cw, d_ws, total_cells, idx, cell, dir,
                                                i_s, is, s_dir, true, false, nullptr);
}

// Checks whether either cell adjacent to interface `idx` fails positivity under unmodified primary
// mass flux `kWsDfOrig` and applies in-place HLL fallback at `idx` when triggered.
inline bool maybe_apply_interface_hll_fallback_device(
    const PpmGridDesc &gd, const PpmSweepParams &bsp, const Real *d_cw, Real *d_ws,
    std::size_t total_cells, std::size_t idx, std::size_t cell, int dir, int i_s, int is, int ie,
    std::size_t s_dir) noexcept {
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
  if (trigger) {
    eval_interface_riemann_fallback_noinline(gd, bsp, d_cw, d_ws, total_cells, idx, cell, dir, i_s,
                                             is, s_dir);
  }
  return trigger;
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

// End GPU target-resident device helpers before host parameter construction.
ENZO_END_DECLARE_TARGET

// Populates batch-shared `PpmSweepParams` from Enzo globals and batch `calcdiss` controls,
// translating `RiemannSolver` enum values into pure-value kernel IDs. Sets precision-aware
// `twoshock_tol` (1e-6 FP32, 1e-14 FP64), `color_floor_val = 1e-35`, and
// `min_color_val = 1e-5 * tiny_number`. Host-only; copied to device in `meta_pack`.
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

struct ENZO_CACHELINE_ALIGNED CpuPpmLineScratch {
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

  // Grows the contiguous 59-field 1D pencil buffer to `n` cells and rebinds typed pointers.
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
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
__attribute__((min_vector_width(512)))
#endif
inline void cpu_reconstruct_scalar_line_uniform(enzo::RestrictPtr<const Real> q,
                                                enzo::RestrictPtr<Real> dq,
                                                enzo::RestrictPtr<Real> ql,
                                                enzo::RestrictPtr<Real> qr,
                                                enzo::RestrictPtr<const Real> flat, int is, int ie,
                                                int ppm_flattening) noexcept {
  constexpr Real kHalf = Real(0.5);
  constexpr Real kSixth = Real(1.0) / Real(6.0);
#ifdef _OPENMP
#pragma omp simd
#endif
  for (int i = is - 2; i <= ie + 2; ++i) {
    dq[i] = ppm_monotonized_slope(q[i - 1], q[i], q[i + 1], kHalf, kHalf);
  }
  if (ppm_flattening == 0) {
#ifdef _OPENMP
#pragma omp simd
#endif
    for (int i = is - 1; i <= ie + 1; ++i) {
      const Real qm1 = q[i - 1];
      const Real q0 = q[i];
      const Real qp1 = q[i + 1];
      const Real qli = kHalf * (qm1 + q0) + kSixth * (dq[i - 1] - dq[i]);
      const Real qri = kHalf * (q0 + qp1) + kSixth * (dq[i] - dq[i + 1]);
      const PpmParabolaLR lr = ppm_mono_flat_check(qm1, q0, qp1, qli, qri, 0, Real(0.0));
      ql[i] = lr.ql;
      qr[i] = lr.qr;
    }
  } else {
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
}

// Non-uniform-grid counterpart to `cpu_reconstruct_scalar_line_uniform`. Computes each
// cell's monotonized slope once over `[is-2, ie+2]` via precomputed `c1..c6` coefficients,
// then builds flattened left/right parabola edges over `[is-1, ie+1]` with SIMD loops.
// Caller must supply non-aliasing 1D pencil buffers.
inline void cpu_reconstruct_scalar_line_general(
    enzo::RestrictPtr<const Real> q, enzo::RestrictPtr<Real> dq, enzo::RestrictPtr<Real> ql,
    enzo::RestrictPtr<Real> qr, enzo::RestrictPtr<const Real> c1, enzo::RestrictPtr<const Real> c2,
    enzo::RestrictPtr<const Real> c3, enzo::RestrictPtr<const Real> c4,
    enzo::RestrictPtr<const Real> c5, enzo::RestrictPtr<const Real> c6,
    enzo::RestrictPtr<const Real> flat, int is, int ie, int ppm_flattening) noexcept {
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

// Evaluates characteristic interface states and Riemann fluxes at interface `i` (between
// cells `i-1` and `i`) within thread-local pencil scratch `sc`, saving hydro fluxes,
// `u_adv`, and passive-colour scaling/weights. `force_hll=true` runs HLL for fallback.
inline void cpu_eval_interface_riemann(CpuPpmLineScratch &sc, Real dx_i, Real diff_i, int i,
                                       int is, const PpmSweepParams &sp, bool force_hll) noexcept {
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
                                  sc.ge[i], diff_i, dx_i, sp)
                : ppm_solve_riemann(st, sc.d[i - 1], sc.d[i], sc.e[i - 1], sc.e[i], sc.u[i - 1],
                                    sc.u[i], sc.v[i - 1], sc.v[i], sc.w[i - 1], sc.w[i],
                                    sc.ge[i - 1], sc.ge[i], diff_i, dx_i, sp);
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

// Executes a complete 1D PPM_DE directional sweep along pencil `(t1_coord, t2_coord)` of
// grid `gd` on CPU using pure-value kernels from `PpmKernels.h`.
//
// Governing discretization (Colella & Woodward 1984; Enzo PPM_DE): applies `calcdiss`
// flattening/diffusion, piecewise-parabolic reconstruction (primitive or conservative
// characteristic slopes with optional contact steepening), characteristic tracing and
// Riemann solve (TwoShock/HLL/HLLC with cell-local HLL fallback on negative updated density
// or negative total energy), upwind passive-colour advection, conservative Eulerian update
// with gravity source, and `pgas2d_dual` dual-energy synchronization.
//
// Algorithm steps (matching inline `Step k:` markers below):
//   Step 1: Gather 1D pencil from `baryon_slab`/`pres_grid`/`diff_grid` and compute
//           `calcdiss` flattening weights.
//   Step 2: Build interpolation coefficients (fast uniform-dx fill or general mesh ratios).
//   Step 3: Reconstruct parabolic left/right hydro states (conservative or primitive).
//   Step 4: Solve interface Riemann problems over `[is, ie+1]` with optional HLL fallback.
//   Step 5: Precompute intersecting subgrid faces, hoist sound speed/CFL fractions, advect
//           passive colour fields, and save colour `SubgridFluxes`.
//   Step 6: Apply conservative Eulerian update over `[is, ie]` and record error flag.
//   Step 7: Synchronize dual energy (`pgas2d_dual`) over `[is-3, ie+3]`.
//   Step 8: Scatter updated hydro fields (and `e`/`ge` over `[is-3, ie+3]`) plus active
//           MC tracer density fluxes.
//   Step 9: Save hydro `SubgridFluxes` reusing the precomputed intersecting-face table.
//
// Thread safety & invariants: each `(g, t1, t2)` task owns disjoint active cells along
// `dir` and private `CpuPpmLineScratch`, reads immutable precomputed `pres_grid` and
// `diff_grid` snapshots, and returns `FAIL` if any active cell yields negative density or
// energy error status. All quantities are in Enzo code units.
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
__attribute__((noinline, min_vector_width(512)))
#endif
int cpu_run_ppm_line(const PpmGridDesc &gd, const Real *cw_all, const int *colnum_all,
                     const Real *pres_grid, const Real *diff_grid,
                     const PpmSubgridFaceDesc *subfaces, int n_subfaces, int dir, int t1_coord,
                     int t2_coord, PpmSweepParams sp, CpuPpmLineScratch &sc,
                     bool is_last_pruned = false) {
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

  // Size thread-local pencil scratch (+4 guard cells) and bind source field pointers.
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

  // Fast contiguous memcpy gather for unit-stride x-pencils; zero inactive optional fields.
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
    }
    if (sp.ppm_flattening != 0) {
      std::fill_n(sc.flat, nline, Real(0.0));
    }
  } else {
    // Strided gather for y- and z-pencils (stride_dir = nx or nx*ny).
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
    }
    if (diff_src != nullptr) {
      for (int i = 0; i < nline; ++i) {
        sc.diff[i] = diff_src[static_cast<std::size_t>(i) * stride_dir];
      }
    }
    if (sp.ppm_flattening != 0) {
      std::fill_n(sc.flat, nline, Real(0.0));
    }
  }

  /* Step 1: calcdiss flattening (diffcoef was precomputed read-only across all pencils) */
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

  /* Step 2: Interpolation coefficients (fast uniform-dx path avoids ~15 divs/cell) */
  const bool uniform_dx = (gd.uniform_dx[dir] != 0);
  const Real dx0 = dx[0];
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
    // Non-uniform mesh: clamp stencil indices at grid boundaries for endpoint ratios.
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

  /* Step 3: Parabolic reconstruction */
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
    // Assemble 5-field conservative parabolas with optional density contact steepening.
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

      // Reconstruct pressure and velocity components without contact steepening.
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
    // Internal energy ge always uses scalar primitive reconstruction under dual energy.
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
    // Primitive reconstruction path: specialize uniform vs non-uniform grid stencils.
    if (uniform_dx) {
      constexpr Real kHalf = Real(0.5);
      constexpr Real kSixth = Real(1.0) / Real(6.0);
      enzo::RestrictPtr<const Real> d_a = sc.d;
      enzo::RestrictPtr<const Real> p_a = sc.p;
      enzo::RestrictPtr<const Real> flat_a = sc.flat;
      enzo::RestrictPtr<Real> dd_a = sc.dd;
      enzo::RestrictPtr<Real> dl_a = sc.dl;
      enzo::RestrictPtr<Real> dr_a = sc.dr;
#ifdef _OPENMP
#pragma omp simd
#endif
      for (int i = is - 2; i <= ie + 2; ++i) {
        dd_a[i] = ppm_monotonized_slope(d_a[i - 1], d_a[i], d_a[i + 1], kHalf, kHalf);
      }
      // Uniform density parabola edges with optional contact steepening and flattening.
      if (sp.ppm_steepening == 0 && sp.ppm_flattening == 0) {
#ifdef _OPENMP
#pragma omp simd
#endif
        for (int i = is - 1; i <= ie + 1; ++i) {
          const Real dm1 = d_a[i - 1];
          const Real d0 = d_a[i];
          const Real dp1 = d_a[i + 1];
          const Real dl_v = kHalf * (dm1 + d0) + kSixth * (dd_a[i - 1] - dd_a[i]);
          const Real dr_v = kHalf * (d0 + dp1) + kSixth * (dd_a[i] - dd_a[i + 1]);
          const PpmParabolaLR dp_lr = ppm_mono_flat_check(dm1, d0, dp1, dl_v, dr_v, 0, Real(0.0));
          dl_a[i] = dp_lr.ql;
          dr_a[i] = dp_lr.qr;
        }
      } else {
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
      }
      // Remaining primitive fields share uniform-dx single-pass slope reconstruction.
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
      // Non-uniform primitive path using precomputed `c1..c6` mesh coefficients.
      enzo::RestrictPtr<const Real> d_a = sc.d;
      enzo::RestrictPtr<const Real> p_a = sc.p;
      enzo::RestrictPtr<const Real> flat_a = sc.flat;
      enzo::RestrictPtr<Real> dd_a = sc.dd;
      enzo::RestrictPtr<Real> dl_a = sc.dl;
      enzo::RestrictPtr<Real> dr_a = sc.dr;
#ifdef _OPENMP
#pragma omp simd
#endif
      for (int i = is - 2; i <= ie + 2; ++i) {
        dd_a[i] = ppm_monotonized_slope(d_a[i - 1], d_a[i], d_a[i + 1], sc.c1[i], sc.c2[i]);
      }
      // Non-uniform density parabola edges with optional contact steepening.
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
      // Remaining primitive fields use general non-uniform slope reconstruction.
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

  /* Step 4: Interface states + Riemann solver */
  const bool has_diff = (diff_src != nullptr);
  for (int i = is; i <= ie + 1; ++i) {
    cpu_eval_interface_riemann(sc, uniform_dx ? dx0 : dx[i], has_diff ? sc.diff[i] : Real(0.0), i,
                               is, sp, false);
  }

  /* Step 4b: RiemannSolverFallback to HLL if any active cell yields dnu <= 0 */
  if (sp.riemann_fallback != 0 && sp.riemann_solver != kPpmRiemannHLL) {
    for (int i = is; i <= ie; ++i) {
      if (sc.d[i] + sc.df[i] - sc.df[i + 1] <= Real(0.0) || sc.e[i] < Real(0.0)) {
        for (int fi = i; fi <= i + 1; ++fi) {
          cpu_eval_interface_riemann(sc, uniform_dx ? dx0 : dx[fi],
                                     has_diff ? sc.diff[fi] : Real(0.0), fi, is, sp, true);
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

  /* Step 5: Passive colour advection + SubgridFluxes colour save (before u/d/p overwrite).
     Hoist sound speed and characteristic CFL fractions out of the per-colour loop so
     sqrt/div run once per cell instead of once per colour field (10-15x fewer sqrt/div!). */
  if (gd.ncolors > 0) {
    enzo::RestrictPtr<const Real> p_a = sc.p;
    enzo::RestrictPtr<const Real> d_a = sc.d;
    enzo::RestrictPtr<const Real> u_a = sc.u;
    enzo::RestrictPtr<const Real> dx2i_a = sc.dx2i;
    enzo::RestrictPtr<Real> cs_a = sc.col_cs;
    enzo::RestrictPtr<Real> cfl_l_a = sc.col_cfl_l;
    enzo::RestrictPtr<Real> cfl_r_a = sc.col_cfl_r;
    if (sp.pressure_free == 1) {
      std::fill_n(cs_a + (is - 1), ie - is + 3, sp.tiny_val);
    } else {
#ifdef _OPENMP
#pragma omp simd
#endif
      for (int i = is - 1; i <= ie + 1; ++i) {
        cs_a[i] = ppm_colour_sound_speed(p_a[i], d_a[i], sp);
      }
    }
#ifdef _OPENMP
#pragma omp simd
#endif
    for (int i = is; i <= ie + 1; ++i) {
      cfl_l_a[i] =
          ppm_colour_wave_cfl_with_cs(true, u_a[i - 1], cs_a[i - 1], sp.dt, dx2i_a[i - 1]).w_arg;
      cfl_r_a[i] = ppm_colour_wave_cfl_with_cs(false, u_a[i], cs_a[i], sp.dt, dx2i_a[i]).w_arg;
    }
  }
  // Alias restrict pointers once outside the colour loop for SIMD codegen.
  enzo::RestrictPtr<const Real> u_c_a = sc.u;
  enzo::RestrictPtr<const Real> cfl_l_c = sc.col_cfl_l;
  enzo::RestrictPtr<const Real> cfl_r_c = sc.col_cfl_r;
  enzo::RestrictPtr<const Real> col_sl_c = sc.col_sl;
  enzo::RestrictPtr<const Real> col_sr_c = sc.col_sr;
  enzo::RestrictPtr<const Real> col_wl_c = sc.col_wl;
  enzo::RestrictPtr<const Real> col_wr_c = sc.col_wr;
  enzo::RestrictPtr<Real> coll_c = sc.coll;
  enzo::RestrictPtr<Real> colr_c = sc.colr;
  enzo::RestrictPtr<Real> colf_c = sc.colf;
  enzo::RestrictPtr<Real> coldq_c = sc.col_dq;
  for (int c = 0; c < gd.ncolors; ++c) {
    const int cf = colnum_all[gd.color_offset + c];
    Real *c_ptr = bslab + static_cast<std::size_t>(cf) * fstride + base_cell;
    const Real *col_in = nullptr;
    if (stride_dir == 1) {
      col_in = c_ptr;
    } else {
      for (int i = 0; i < nline; ++i) {
        sc.col[i] = c_ptr[static_cast<std::size_t>(i) * stride_dir];
      }
      col_in = sc.col;
    }
    // Reconstruct colour parabola and evaluate weighted left/right characteristic fluxes.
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
    // Conservative colour update clamped at `min_color_val` (unit-stride SIMD fast path).
    if (stride_dir == 1) {
      Real *c_dst = c_ptr;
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

  /* Step 6: Conservative Eulerian update */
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

  /* Step 7: Dual-energy sync (pgas2d_dual over [is - 3, ie + 3], or active-only on final pruned sweep) */
  if (sp.dual_energy == 1) {
    const int i_lo = enzo::max(int(0), is - 3);
    const int i_hi = enzo::min(nline - 1, ie + 3);
    const int de_lo = is_last_pruned ? enzo::max(i_lo, is - 1) : i_lo;
    const int de_hi = is_last_pruned ? enzo::min(i_hi, ie + 1) : i_hi;
    const int sync_lo = is_last_pruned ? is : i_lo;
    const int sync_hi = is_last_pruned ? ie : i_hi;
    for (int i = de_lo; i <= de_hi; ++i) {
      sc.de_prod[i] = sc.d[i] * sc.e[i];
    }
    for (int i = sync_lo; i <= sync_hi; ++i) {
      const int im1 = (i > i_lo) ? (i - 1) : i_lo;
      const int ip1 = (i < i_hi) ? (i + 1) : i_hi;
      const PpmDualSyncOut ds =
          ppm_dual_energy_sync_cell(sc.d[i], sc.e[i], sc.ge[i], sc.u[i], sc.v[i], sc.w[i],
                                    sc.de_prod[im1], sc.de_prod[ip1], sp);
      sc.e[i] = ds.e;
      sc.ge[i] = ds.ge;
    }
  }

  /* Step 8: Scatter updated fields back to BaryonSlab (including [is-3..ie+3] for e, ge unless final pruned) */
  Real *d_dst = bslab + static_cast<std::size_t>(gd.fb.dens) * fstride + base_cell;
  Real *e_dst = bslab + static_cast<std::size_t>(gd.fb.te) * fstride + base_cell;
  Real *u_dst = bslab + static_cast<std::size_t>(u_f) * fstride + base_cell;
  Real *v_dst = v_on ? (bslab + static_cast<std::size_t>(v_f) * fstride + base_cell) : nullptr;
  Real *w_dst = w_on ? (bslab + static_cast<std::size_t>(w_f) * fstride + base_cell) : nullptr;
  Real *ge_dst = (sp.dual_energy == 1 && gd.fb.ge >= 0)
                     ? (bslab + static_cast<std::size_t>(gd.fb.ge) * fstride + base_cell)
                     : nullptr;

  const int w_lo = (sp.dual_energy == 1 && !is_last_pruned) ? enzo::max(int(0), is - 3) : is;
  const int w_hi = (sp.dual_energy == 1 && !is_last_pruned) ? enzo::min(nline - 1, ie + 3) : ie;
  if (stride_dir == 1) {
    const std::size_t n_act_bytes = static_cast<std::size_t>(ie - is + 1) * sizeof(Real);
    const std::size_t n_w_bytes = static_cast<std::size_t>(w_hi - w_lo + 1) * sizeof(Real);
    std::memcpy(d_dst + is, sc.d + is, n_act_bytes);
    std::memcpy(e_dst + w_lo, sc.e + w_lo, n_w_bytes);
    std::memcpy(u_dst + is, sc.u + is, n_act_bytes);
    if (v_dst != nullptr) {
      std::memcpy(v_dst + is, sc.v + is, n_act_bytes);
    }
    if (w_dst != nullptr) {
      std::memcpy(w_dst + is, sc.w + is, n_act_bytes);
    }
    if (ge_dst != nullptr) {
      std::memcpy(ge_dst + w_lo, sc.ge + w_lo, n_w_bytes);
    }
  } else {
    for (int i = is; i <= ie; ++i) {
      const std::size_t off = static_cast<std::size_t>(i) * stride_dir;
      d_dst[off] = sc.d[i];
      e_dst[off] = sc.e[i];
      u_dst[off] = sc.u[i];
      if (v_dst != nullptr) {
        v_dst[off] = sc.v[i];
      }
      if (w_dst != nullptr) {
        w_dst[off] = sc.w[i];
      }
      if (ge_dst != nullptr) {
        ge_dst[off] = sc.ge[i];
      }
    }
    if (w_lo < is) {
      for (int i = w_lo; i < is; ++i) {
        const std::size_t off = static_cast<std::size_t>(i) * stride_dir;
        e_dst[off] = sc.e[i];
        if (ge_dst != nullptr) {
          ge_dst[off] = sc.ge[i];
        }
      }
    }
    if (w_hi > ie) {
      for (int i = ie + 1; i <= w_hi; ++i) {
        const std::size_t off = static_cast<std::size_t>(i) * stride_dir;
        e_dst[off] = sc.e[i];
        if (ge_dst != nullptr) {
          ge_dst[off] = sc.ge[i];
        }
      }
    }
  }

  /* Step 8b: Save active-bounding interface density fluxes for Monte Carlo tracers. */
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

  /* Step 9: SubgridFluxes hydro save on host (reusing precomputed hit_sf_idx table) */
  if (n_subfaces > 0 && (n_hit_sf > 0 || hit_sf_overflow)) {
    auto save_hydro_subface = [&](int s, std::size_t foff) {
      const PpmSubgridFaceDesc &sf = subfaces[s];
      const std::size_t l_stride = sf.face_size;
      const std::size_t r_off = static_cast<std::size_t>(sf.nfields) * sf.face_size;
      auto write_f = [&](int field_idx, Real lf_v, Real rf_v) {
        const std::size_t b = sf.dim_offset + static_cast<std::size_t>(field_idx) * l_stride + foff;
        sf.h_flux_slab[b] = lf_v;
        sf.h_flux_slab[b + r_off] = rf_v;
      };
      write_f(gd.fb.dens, sc.df[sf.lface], sc.df[sf.rface]);
      write_f(gd.fb.te, sc.ef[sf.lface], sc.ef[sf.rface]);
      // Save normal momentum unconditionally; transverse components only on active axes.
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
    };
    // Use cached intersection indices unless >32 subgrid faces crossed this pencil.
    if (!hit_sf_overflow) {
      for (int h = 0; h < n_hit_sf; ++h) {
        save_hydro_subface(hit_sf_idx[h], hit_sf_foff[h]);
      }
    } else {
      for (int s = 0; s < n_subfaces; ++s) {
        const PpmSubgridFaceDesc &sf = subfaces[s];
        if (c_idim >= sf.fistart && c_idim <= sf.fiend && c_jdim >= sf.fjstart &&
            c_jdim <= sf.fjend) {
          const std::size_t nfi = static_cast<std::size_t>(sf.fiend - sf.fistart + 1);
          const std::size_t foff = static_cast<std::size_t>(c_idim - sf.fistart) +
                                   static_cast<std::size_t>(c_jdim - sf.fjstart) * nfi;
          save_hydro_subface(s, foff);
        }
      }
    }
  }

  return (line_err != 0) ? FAIL : SUCCESS;
}

// Reconstructs parabolic left/right states across `W` contiguous x-lanes in lockstep
// (uniform dx, no flattening), giving full-width AVX-512 vectorization with zero remainder.
template <int W>
#if defined(__clang__) && defined(__AVX512F__)
__attribute__((min_vector_width(512)))
#endif
inline void cpu_reconstruct_scalar_xstrip(enzo::RestrictPtr<const Real> q,
                                          enzo::RestrictPtr<Real> dq, enzo::RestrictPtr<Real> ql,
                                          enzo::RestrictPtr<Real> qr, int is, int ie) noexcept {
  constexpr Real kHalf = Real(0.5);
  constexpr Real kSixth = Real(1.0) / Real(6.0);
  for (int i = is - 2; i <= ie + 2; ++i) {
    const int bm1 = (i - 1) * W;
    const int b0 = i * W;
    const int bp1 = (i + 1) * W;
#ifdef _OPENMP
#pragma omp simd
#endif
    for (int v = 0; v < W; ++v) {
      dq[b0 + v] = ppm_monotonized_slope(q[bm1 + v], q[b0 + v], q[bp1 + v], kHalf, kHalf);
    }
  }
  for (int i = is - 1; i <= ie + 1; ++i) {
    const int bm1 = (i - 1) * W;
    const int b0 = i * W;
    const int bp1 = (i + 1) * W;
#ifdef _OPENMP
#pragma omp simd
#endif
    for (int v = 0; v < W; ++v) {
      const Real qm1 = q[bm1 + v];
      const Real q0 = q[b0 + v];
      const Real qp1 = q[bp1 + v];
      const Real dqm1 = dq[bm1 + v];
      const Real dq0 = dq[b0 + v];
      const Real dqp1 = dq[bp1 + v];
      const Real qli = kHalf * (qm1 + q0) + kSixth * (dqm1 - dq0);
      const Real qri = kHalf * (q0 + qp1) + kSixth * (dq0 - dqp1);
      const PpmParabolaLR lr = ppm_mono_flat_check(qm1, q0, qp1, qli, qri, 0, Real(0.0));
      ql[b0 + v] = lr.ql;
      qr[b0 + v] = lr.qr;
    }
  }
}

#if defined(__AVX2__)
inline void avx2_transpose_8x8_f32(const float *s0, const float *s1, const float *s2,
                                   const float *s3, const float *s4, const float *s5,
                                   const float *s6, const float *s7, float *d0,
                                   std::size_t dst_stride) noexcept {
  const __m256 r0 = _mm256_loadu_ps(s0);
  const __m256 r1 = _mm256_loadu_ps(s1);
  const __m256 r2 = _mm256_loadu_ps(s2);
  const __m256 r3 = _mm256_loadu_ps(s3);
  const __m256 r4 = _mm256_loadu_ps(s4);
  const __m256 r5 = _mm256_loadu_ps(s5);
  const __m256 r6 = _mm256_loadu_ps(s6);
  const __m256 r7 = _mm256_loadu_ps(s7);

  const __m256 t0 = _mm256_unpacklo_ps(r0, r1);
  const __m256 t1 = _mm256_unpackhi_ps(r0, r1);
  const __m256 t2 = _mm256_unpacklo_ps(r2, r3);
  const __m256 t3 = _mm256_unpackhi_ps(r2, r3);
  const __m256 t4 = _mm256_unpacklo_ps(r4, r5);
  const __m256 t5 = _mm256_unpackhi_ps(r4, r5);
  const __m256 t6 = _mm256_unpacklo_ps(r6, r7);
  const __m256 t7 = _mm256_unpackhi_ps(r6, r7);

  const __m256 s_0 = _mm256_shuffle_ps(t0, t2, _MM_SHUFFLE(1, 0, 1, 0));
  const __m256 s_1 = _mm256_shuffle_ps(t0, t2, _MM_SHUFFLE(3, 2, 3, 2));
  const __m256 s_2 = _mm256_shuffle_ps(t1, t3, _MM_SHUFFLE(1, 0, 1, 0));
  const __m256 s_3 = _mm256_shuffle_ps(t1, t3, _MM_SHUFFLE(3, 2, 3, 2));
  const __m256 s_4 = _mm256_shuffle_ps(t4, t6, _MM_SHUFFLE(1, 0, 1, 0));
  const __m256 s_5 = _mm256_shuffle_ps(t4, t6, _MM_SHUFFLE(3, 2, 3, 2));
  const __m256 s_6 = _mm256_shuffle_ps(t5, t7, _MM_SHUFFLE(1, 0, 1, 0));
  const __m256 s_7 = _mm256_shuffle_ps(t5, t7, _MM_SHUFFLE(3, 2, 3, 2));

  _mm256_storeu_ps(d0 + 0 * dst_stride, _mm256_permute2f128_ps(s_0, s_4, 0x20));
  _mm256_storeu_ps(d0 + 1 * dst_stride, _mm256_permute2f128_ps(s_1, s_5, 0x20));
  _mm256_storeu_ps(d0 + 2 * dst_stride, _mm256_permute2f128_ps(s_2, s_6, 0x20));
  _mm256_storeu_ps(d0 + 3 * dst_stride, _mm256_permute2f128_ps(s_3, s_7, 0x20));
  _mm256_storeu_ps(d0 + 4 * dst_stride, _mm256_permute2f128_ps(s_0, s_4, 0x31));
  _mm256_storeu_ps(d0 + 5 * dst_stride, _mm256_permute2f128_ps(s_1, s_5, 0x31));
  _mm256_storeu_ps(d0 + 6 * dst_stride, _mm256_permute2f128_ps(s_2, s_6, 0x31));
  _mm256_storeu_ps(d0 + 7 * dst_stride, _mm256_permute2f128_ps(s_3, s_7, 0x31));
}
#endif

// Gathers `W` adjacent pencils into contiguous `[i * W + v]` AoSoA layout.
// For `dir == 0` (x-sweep), transposes `W` consecutive y-rows of length `nline == nx`
// using AVX2 8x8 tiles when available; for `dir == 1, 2`, copies `W` unit-stride x-lanes.
template <int W>
inline void ppm_xstrip_gather(const Real *src, int dir, int nx, std::size_t stride_dir, int nline,
                              Real *dst) noexcept {
  if (dir == 0) {
    const std::size_t row_stride = static_cast<std::size_t>(nx);
    int i0 = 0;
#if defined(__AVX2__)
    if constexpr (sizeof(Real) == 4 && (W == 8 || W == 16)) {
      for (; i0 + 8 <= nline; i0 += 8) {
        for (int vb = 0; vb < W; vb += 8) {
          const float *base = src + static_cast<std::size_t>(vb) * row_stride + i0;
          avx2_transpose_8x8_f32(base + 0 * row_stride, base + 1 * row_stride,
                                 base + 2 * row_stride, base + 3 * row_stride,
                                 base + 4 * row_stride, base + 5 * row_stride,
                                 base + 6 * row_stride, base + 7 * row_stride,
                                 dst + static_cast<std::size_t>(i0 * W + vb),
                                 static_cast<std::size_t>(W));
        }
      }
    }
#endif
    for (int v = 0; v < W; ++v) {
      const Real *row = src + static_cast<std::size_t>(v) * row_stride;
      for (int i = i0; i < nline; ++i) {
        dst[static_cast<std::size_t>(i * W + v)] = row[i];
      }
    }
  } else {
    constexpr std::size_t kStripBytes = static_cast<std::size_t>(W) * sizeof(Real);
    for (int i = 0; i < nline; ++i) {
      std::memcpy(dst + static_cast<std::size_t>(i * W),
                  src + static_cast<std::size_t>(i) * stride_dir, kStripBytes);
    }
  }
}

// Scatters `[i_lo, i_hi]` across `W` lanes from `[i * W + v]` AoSoA back to BaryonSlab.
template <int W>
inline void ppm_xstrip_scatter(const Real *src, int dir, int nx, std::size_t stride_dir, int i_lo,
                               int i_hi, Real *dst) noexcept {
  if (i_lo > i_hi) {
    return;
  }
  if (dir == 0) {
    const std::size_t row_stride = static_cast<std::size_t>(nx);
    int i0 = i_lo;
#if defined(__AVX2__)
    if constexpr (sizeof(Real) == 4 && (W == 8 || W == 16)) {
      for (; i0 + 8 <= i_hi + 1; i0 += 8) {
        for (int vb = 0; vb < W; vb += 8) {
          const float *sbase = src + static_cast<std::size_t>(i0 * W + vb);
          avx2_transpose_8x8_f32(sbase + 0 * W, sbase + 1 * W, sbase + 2 * W, sbase + 3 * W,
                                 sbase + 4 * W, sbase + 5 * W, sbase + 6 * W, sbase + 7 * W,
                                 dst + static_cast<std::size_t>(vb) * row_stride + i0, row_stride);
        }
      }
    }
#endif
    for (int v = 0; v < W; ++v) {
      Real *row = dst + static_cast<std::size_t>(v) * row_stride;
      for (int i = i0; i <= i_hi; ++i) {
        row[i] = src[static_cast<std::size_t>(i * W + v)];
      }
    }
  } else {
    constexpr std::size_t kStripBytes = static_cast<std::size_t>(W) * sizeof(Real);
    for (int i = i_lo; i <= i_hi; ++i) {
      std::memcpy(dst + static_cast<std::size_t>(i) * stride_dir,
                  src + static_cast<std::size_t>(i * W), kStripBytes);
    }
  }
}

// Executes `W` adjacent pencils simultaneously for x- (`dir==0`, `W` consecutive y-rows),
// y- (`dir==1`, `W` consecutive x-columns), or z- (`dir==2`, `W` consecutive x-columns) sweeps
// on uniform 3D grids without flattening/steepening/diffusion/MCTP, giving full-width AVX-512
// SIMD across `W` with zero remainder.
template <int W>
#if defined(__clang__) && defined(__AVX512F__)
__attribute__((min_vector_width(512)))
#endif
int cpu_run_ppm_xstrip(const PpmGridDesc &gd, const Real *cw_all, const int *colnum_all,
                       const Real *pres_grid, const PpmSubgridFaceDesc *subfaces, int n_subfaces,
                       int dir, int x0, int other_coord, PpmSweepParams sp, CpuPpmLineScratch &sc,
                       bool is_last_pruned = false) {
  const int nx = gd.dims[0];
  const int ny = gd.dims[1];
  const int nline = gd.dims[dir];
  const int is = gd.start[dir];
  const int ie = gd.end[dir];
  const Real dx0 = cw_all[gd.cw_offset[dir]];
  const Real dx2i_u = Real(0.5) / dx0;
  const Real dxdt2_u = Real(0.5) * sp.dt / dx0;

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
  // dir == 0 (x-sweep): x0 = y0, other_coord = z;
  // dir == 1 (y-sweep): x0 = x0, other_coord = z;
  // dir == 2 (z-sweep): x0 = x0, other_coord = y.
  const std::size_t base_cell0 =
      (dir == 0) ? cell_index_3d(0, x0, other_coord, nx, ny)
                 : ((dir == 1) ? cell_index_3d(x0, 0, other_coord, nx, ny)
                               : cell_index_3d(x0, other_coord, 0, nx, ny));

  const std::size_t strip_total = static_cast<std::size_t>(nline) * static_cast<std::size_t>(W);
  sc.ensure(static_cast<std::size_t>(nline + 4) * static_cast<std::size_t>(W));

  const Real *d_src = bslab + static_cast<std::size_t>(gd.fb.dens) * fstride + base_cell0;
  const Real *e_src = bslab + static_cast<std::size_t>(gd.fb.te) * fstride + base_cell0;
  const Real *u_src = bslab + static_cast<std::size_t>(u_f) * fstride + base_cell0;
  const Real *v_src =
      v_on ? (bslab + static_cast<std::size_t>(v_f) * fstride + base_cell0) : nullptr;
  const Real *w_src =
      w_on ? (bslab + static_cast<std::size_t>(w_f) * fstride + base_cell0) : nullptr;
  const Real *ge_src = (sp.dual_energy == 1 && gd.fb.ge >= 0)
                           ? (bslab + static_cast<std::size_t>(gd.fb.ge) * fstride + base_cell0)
                           : nullptr;
  const Real *gr_src = (sp.gravity_on == 1 && aslab != nullptr)
                           ? (aslab + static_cast<std::size_t>(dir) * astride + base_cell0)
                           : nullptr;
  const Real *p_src = pres_grid + base_cell0;

  ppm_xstrip_gather<W>(d_src, dir, nx, stride_dir, nline, sc.d);
  ppm_xstrip_gather<W>(e_src, dir, nx, stride_dir, nline, sc.e);
  ppm_xstrip_gather<W>(p_src, dir, nx, stride_dir, nline, sc.p);
  ppm_xstrip_gather<W>(u_src, dir, nx, stride_dir, nline, sc.u);
  if (v_src != nullptr) {
    ppm_xstrip_gather<W>(v_src, dir, nx, stride_dir, nline, sc.v);
  } else {
    std::fill_n(sc.v, strip_total, Real(0.0));
  }
  if (w_src != nullptr) {
    ppm_xstrip_gather<W>(w_src, dir, nx, stride_dir, nline, sc.w);
  } else {
    std::fill_n(sc.w, strip_total, Real(0.0));
  }
  if (ge_src != nullptr) {
    ppm_xstrip_gather<W>(ge_src, dir, nx, stride_dir, nline, sc.ge);
  } else {
    std::fill_n(sc.ge, strip_total, Real(0.0));
  }
  if (gr_src != nullptr) {
    ppm_xstrip_gather<W>(gr_src, dir, nx, stride_dir, nline, sc.gr);
  } else {
    std::fill_n(sc.gr, strip_total, Real(0.0));
  }

  // Step 3: Uniform primitive parabolic reconstruction across all W x-lanes.
  cpu_reconstruct_scalar_xstrip<W>(sc.d, sc.dd, sc.dl, sc.dr, is, ie);
  cpu_reconstruct_scalar_xstrip<W>(sc.p, sc.dp, sc.pl, sc.pr, is, ie);
  cpu_reconstruct_scalar_xstrip<W>(sc.u, sc.du, sc.ul, sc.ur, is, ie);
  cpu_reconstruct_scalar_xstrip<W>(sc.v, sc.dv, sc.vl, sc.vr, is, ie);
  cpu_reconstruct_scalar_xstrip<W>(sc.w, sc.dw, sc.wl, sc.wr, is, ie);
  if (sp.dual_energy == 1) {
    cpu_reconstruct_scalar_xstrip<W>(sc.ge, sc.col_dq, sc.gel, sc.ger, is, ie);
  } else {
    std::fill_n(sc.gel + static_cast<std::size_t>((is - 1) * W),
                static_cast<std::size_t>((ie - is + 3) * W), Real(0.0));
    std::fill_n(sc.ger + static_cast<std::size_t>((is - 1) * W),
                static_cast<std::size_t>((ie - is + 3) * W), Real(0.0));
  }

  // Step 4: Interface states + Riemann solver vectorized across W x-lanes.
  if (sp.riemann_solver == kPpmRiemannHLLC) {
    for (int i = is; i <= ie + 1; ++i) {
      const int bm = (i - 1) * W;
      const int bp = i * W;
      for (int v = 0; v < W; ++v) {
        const int im = bm + v;
        const int ip = bp + v;
        const PpmHydroParabolas pm{sc.dl[im], sc.dr[im], sc.pl[im],  sc.pr[im],
                                   sc.ul[im], sc.ur[im], sc.vl[im],  sc.vr[im],
                                   sc.wl[im], sc.wr[im], sc.gel[im], sc.ger[im]};
        const PpmHydroParabolas pp{sc.dl[ip], sc.dr[ip], sc.pl[ip],  sc.pr[ip],
                                   sc.ul[ip], sc.ur[ip], sc.vl[ip],  sc.vr[ip],
                                   sc.wl[ip], sc.wr[ip], sc.gel[ip], sc.ger[ip]};
        const PpmInterfaceHydro st = ppm_compute_interface_states(
            sc.d[im], sc.p[im], sc.u[im], sc.v[im], sc.w[im], sc.ge[im], sc.gr[im], dx2i_u, pm,
            sc.d[ip], sc.p[ip], sc.u[ip], sc.v[ip], sc.w[ip], sc.ge[ip], sc.gr[ip], dx2i_u, dxdt2_u,
            pp, i, is, sp);
        const PpmRiemannOut r =
            ppm_riemann_hllc(st, sc.d[im], sc.d[ip], sc.e[im], sc.e[ip], sc.u[im], sc.u[ip],
                             sc.v[im], sc.v[ip], sc.w[im], sc.w[ip], sc.ge[im], sc.ge[ip],
                             Real(0.0), dx0, sp);
        sc.df[ip] = r.df;
        sc.ef[ip] = r.ef;
        sc.uf[ip] = r.uf;
        sc.vf[ip] = r.vf;
        sc.wf[ip] = r.wf;
        sc.gef[ip] = r.gef;
        sc.u_adv[ip] = r.u_adv;
        sc.col_sl[ip] = st.col_scale_l;
        sc.col_sr[ip] = st.col_scale_r;
        sc.col_wl[ip] = r.col_wl;
        sc.col_wr[ip] = r.col_wr;
      }
    }
  } else {
    for (int i = is; i <= ie + 1; ++i) {
      const int bm = (i - 1) * W;
      const int bp = i * W;
      for (int v = 0; v < W; ++v) {
        const int im = bm + v;
        const int ip = bp + v;
        const PpmHydroParabolas pm{sc.dl[im], sc.dr[im], sc.pl[im],  sc.pr[im],
                                   sc.ul[im], sc.ur[im], sc.vl[im],  sc.vr[im],
                                   sc.wl[im], sc.wr[im], sc.gel[im], sc.ger[im]};
        const PpmHydroParabolas pp{sc.dl[ip], sc.dr[ip], sc.pl[ip],  sc.pr[ip],
                                   sc.ul[ip], sc.ur[ip], sc.vl[ip],  sc.vr[ip],
                                   sc.wl[ip], sc.wr[ip], sc.gel[ip], sc.ger[ip]};
        const PpmInterfaceHydro st = ppm_compute_interface_states(
            sc.d[im], sc.p[im], sc.u[im], sc.v[im], sc.w[im], sc.ge[im], sc.gr[im], dx2i_u, pm,
            sc.d[ip], sc.p[ip], sc.u[ip], sc.v[ip], sc.w[ip], sc.ge[ip], sc.gr[ip], dx2i_u, dxdt2_u,
            pp, i, is, sp);
        const PpmRiemannOut r =
            ppm_solve_riemann(st, sc.d[im], sc.d[ip], sc.e[im], sc.e[ip], sc.u[im], sc.u[ip],
                              sc.v[im], sc.v[ip], sc.w[im], sc.w[ip], sc.ge[im], sc.ge[ip],
                              Real(0.0), dx0, sp);
        sc.df[ip] = r.df;
        sc.ef[ip] = r.ef;
        sc.uf[ip] = r.uf;
        sc.vf[ip] = r.vf;
        sc.wf[ip] = r.wf;
        sc.gef[ip] = r.gef;
        sc.u_adv[ip] = r.u_adv;
        sc.col_sl[ip] = st.col_scale_l;
        sc.col_sr[ip] = st.col_scale_r;
        sc.col_wl[ip] = r.col_wl;
        sc.col_wr[ip] = r.col_wr;
      }
    }
  }

  // Step 4b: Rare cell-local HLL fallback matching cpu_run_ppm_line exactly.
  if (sp.riemann_fallback != 0 && sp.riemann_solver != kPpmRiemannHLL) {
    for (int i = is; i <= ie; ++i) {
      const int b0 = i * W;
      const int bp1 = (i + 1) * W;
      bool any_bad = false;
      for (int v = 0; v < W; ++v) {
        if (sc.d[b0 + v] + sc.df[b0 + v] - sc.df[bp1 + v] <= Real(0.0) || sc.e[b0 + v] < Real(0.0)) {
          any_bad = true;
          break;
        }
      }
      if (any_bad) {
        for (int v = 0; v < W; ++v) {
          if (sc.d[b0 + v] + sc.df[b0 + v] - sc.df[bp1 + v] <= Real(0.0) ||
              sc.e[b0 + v] < Real(0.0)) {
            for (int fi = i; fi <= i + 1; ++fi) {
              const int im = (fi - 1) * W + v;
              const int ip = fi * W + v;
              const PpmHydroParabolas pm{sc.dl[im], sc.dr[im], sc.pl[im],  sc.pr[im],
                                         sc.ul[im], sc.ur[im], sc.vl[im],  sc.vr[im],
                                         sc.wl[im], sc.wr[im], sc.gel[im], sc.ger[im]};
              const PpmHydroParabolas pp{sc.dl[ip], sc.dr[ip], sc.pl[ip],  sc.pr[ip],
                                         sc.ul[ip], sc.ur[ip], sc.vl[ip],  sc.vr[ip],
                                         sc.wl[ip], sc.wr[ip], sc.gel[ip], sc.ger[ip]};
              const PpmInterfaceHydro st = ppm_compute_interface_states(
                  sc.d[im], sc.p[im], sc.u[im], sc.v[im], sc.w[im], sc.ge[im], sc.gr[im], dx2i_u,
                  pm, sc.d[ip], sc.p[ip], sc.u[ip], sc.v[ip], sc.w[ip], sc.ge[ip], sc.gr[ip],
                  dx2i_u, dxdt2_u, pp, fi, is, sp);
              const PpmRiemannOut r =
                  ppm_riemann_hll(st, sc.d[im], sc.d[ip], sc.e[im], sc.e[ip], sc.u[im], sc.u[ip],
                                  sc.v[im], sc.v[ip], sc.w[im], sc.w[ip], sc.ge[im], sc.ge[ip],
                                  Real(0.0), dx0, sp);
              sc.df[ip] = r.df;
              sc.ef[ip] = r.ef;
              sc.uf[ip] = r.uf;
              sc.vf[ip] = r.vf;
              sc.wf[ip] = r.wf;
              sc.gef[ip] = r.gef;
              sc.u_adv[ip] = r.u_adv;
              sc.col_sl[ip] = st.col_scale_l;
              sc.col_sr[ip] = st.col_scale_r;
              sc.col_wl[ip] = r.col_wl;
              sc.col_wr[ip] = r.col_wr;
            }
          }
        }
      }
    }
  }

  // Precompute subgrid faces overlapping [x0, x0 + W - 1] at fixed c_jdim = other_coord.
  const int c_jdim = other_coord;
  int hit_sf_idx[32];
  int hit_sf_vlo[32];
  int hit_sf_vhi[32];
  int n_hit_sf = 0;
  bool hit_sf_overflow = false;
  for (int s = 0; s < n_subfaces; ++s) {
    const PpmSubgridFaceDesc &sf = subfaces[s];
    if (c_jdim >= sf.fjstart && c_jdim <= sf.fjend && x0 <= sf.fiend && (x0 + W - 1) >= sf.fistart) {
      if (n_hit_sf < 32) {
        hit_sf_idx[n_hit_sf] = s;
        hit_sf_vlo[n_hit_sf] = enzo::max(0, sf.fistart - x0);
        hit_sf_vhi[n_hit_sf] = enzo::min(W - 1, sf.fiend - x0);
        ++n_hit_sf;
      } else {
        hit_sf_overflow = true;
        break;
      }
    }
  }

  // Step 5: Contiguous AVX-512 passive colour advection across all W x-lanes.
  if (gd.ncolors > 0) {
    if (sp.pressure_free == 1) {
      std::fill_n(sc.col_cs + static_cast<std::size_t>((is - 1) * W),
                  static_cast<std::size_t>((ie - is + 3) * W), sp.tiny_val);
    } else {
      for (int i = is - 1; i <= ie + 1; ++i) {
        const int b0 = i * W;
#ifdef _OPENMP
#pragma omp simd
#endif
        for (int v = 0; v < W; ++v) {
          sc.col_cs[b0 + v] = ppm_colour_sound_speed(sc.p[b0 + v], sc.d[b0 + v], sp);
        }
      }
    }
    for (int i = is; i <= ie + 1; ++i) {
      const int bm = (i - 1) * W;
      const int bp = i * W;
      for (int v = 0; v < W; ++v) {
        sc.col_cfl_l[bp + v] =
            ppm_colour_wave_cfl_with_cs(true, sc.u[bm + v], sc.col_cs[bm + v], sp.dt, dx2i_u).w_arg;
        sc.col_cfl_r[bp + v] =
            ppm_colour_wave_cfl_with_cs(false, sc.u[bp + v], sc.col_cs[bp + v], sp.dt, dx2i_u)
                .w_arg;
      }
    }
    for (int c = 0; c < gd.ncolors; ++c) {
      const int cf = colnum_all[gd.color_offset + c];
      Real *c_ptr = bslab + static_cast<std::size_t>(cf) * fstride + base_cell0;
      ppm_xstrip_gather<W>(c_ptr, dir, nx, stride_dir, nline, sc.col);
      cpu_reconstruct_scalar_xstrip<W>(sc.col, sc.col_dq, sc.coll, sc.colr, is, ie);
      for (int i = is; i <= ie + 1; ++i) {
        const int bm = (i - 1) * W;
        const int bp = i * W;
#ifdef _OPENMP
#pragma omp simd
#endif
        for (int v = 0; v < W; ++v) {
          const int im = bm + v;
          const int ip = bp + v;
          const Real col_l_avg =
              ppm_char_avg_left(sc.col[im], sc.coll[im], sc.colr[im], sc.col_cfl_l[ip]);
          const Real col_r_avg =
              (sc.u[ip] >= Real(0.0))
                  ? ppm_char_avg_right_pos(sc.col[ip], sc.coll[ip], sc.colr[ip], sc.col_cfl_r[ip])
                  : ppm_char_avg_right(sc.col[ip], sc.coll[ip], sc.colr[ip], sc.col_cfl_r[ip]);
          const Real colls_v = enzo::max(col_l_avg * sc.col_sl[ip], sp.color_floor_val);
          const Real colrs_v = enzo::max(col_r_avg * sc.col_sr[ip], sp.color_floor_val);
          sc.colf[ip] = sc.col_wl[ip] * colls_v + sc.col_wr[ip] * colrs_v;
        }
      }
      if (dir == 0) {
        for (int i = is; i <= ie; ++i) {
          const int b0 = i * W;
          const int bp = (i + 1) * W;
#ifdef _OPENMP
#pragma omp simd
#endif
          for (int v = 0; v < W; ++v) {
            sc.col[b0 + v] = enzo::max(sc.col[b0 + v] + (sc.colf[b0 + v] - sc.colf[bp + v]),
                                       sp.min_color_val);
          }
        }
        ppm_xstrip_scatter<W>(sc.col, 0, nx, stride_dir, is, ie, c_ptr);
      } else {
        for (int i = is; i <= ie; ++i) {
          const int b0 = i * W;
          const int bp = (i + 1) * W;
          Real *cdst = c_ptr + static_cast<std::size_t>(i) * stride_dir;
#ifdef _OPENMP
#pragma omp simd
#endif
          for (int v = 0; v < W; ++v) {
            cdst[v] = enzo::max(sc.col[b0 + v] + (sc.colf[b0 + v] - sc.colf[bp + v]),
                                sp.min_color_val);
          }
        }
      }
      if (n_subfaces > 0 && (n_hit_sf > 0 || hit_sf_overflow)) {
        auto save_col_sf = [&](int s, int vlo, int vhi) {
          const PpmSubgridFaceDesc &sf = subfaces[s];
          const std::size_t nfi = static_cast<std::size_t>(sf.fiend - sf.fistart + 1);
          const std::size_t joff = static_cast<std::size_t>(c_jdim - sf.fjstart) * nfi;
          const std::size_t base_l = sf.dim_offset + static_cast<std::size_t>(cf) * sf.face_size;
          const std::size_t base_r = base_l + static_cast<std::size_t>(sf.nfields) * sf.face_size;
          const int lf_b = sf.lface * W;
          const int rf_b = sf.rface * W;
          for (int v = vlo; v <= vhi; ++v) {
            const std::size_t foff = joff + static_cast<std::size_t>(x0 + v - sf.fistart);
            sf.h_flux_slab[base_l + foff] = sc.colf[lf_b + v];
            sf.h_flux_slab[base_r + foff] = sc.colf[rf_b + v];
          }
        };
        if (!hit_sf_overflow) {
          for (int hi = 0; hi < n_hit_sf; ++hi) {
            save_col_sf(hit_sf_idx[hi], hit_sf_vlo[hi], hit_sf_vhi[hi]);
          }
        } else {
          for (int s = 0; s < n_subfaces; ++s) {
            const PpmSubgridFaceDesc &sf = subfaces[s];
            if (c_jdim >= sf.fjstart && c_jdim <= sf.fjend && x0 <= sf.fiend &&
                (x0 + W - 1) >= sf.fistart) {
              save_col_sf(s, enzo::max(0, sf.fistart - x0), enzo::min(W - 1, sf.fiend - x0));
            }
          }
        }
      }
    }
  }

  // Step 6: Conservative Eulerian update across all W x-lanes.
  std::int32_t strip_err = 0;
  for (int i = is; i <= ie; ++i) {
    const int b0 = i * W;
    const int bp = (i + 1) * W;
    for (int v = 0; v < W; ++v) {
      const int idx = b0 + v;
      const int idxp = bp + v;
      const PpmCellUpdateOut upd = ppm_euler_update_cell(
          sc.d[idx], sc.e[idx], sc.u[idx], sc.v[idx], sc.w[idx], sc.ge[idx], sc.gr[idx], dx0,
          sc.df[idx], sc.df[idxp], sc.ef[idx], sc.ef[idxp], sc.uf[idx], sc.uf[idxp], sc.vf[idx],
          sc.vf[idxp], sc.wf[idx], sc.wf[idxp], sc.gef[idx], sc.gef[idxp], sc.u_adv[idx],
          sc.u_adv[idxp], sp);
      strip_err |= upd.err;
      sc.d[idx] = upd.d;
      sc.e[idx] = upd.e;
      sc.u[idx] = upd.u;
      sc.v[idx] = upd.v;
      sc.w[idx] = upd.w;
      sc.ge[idx] = upd.ge;
    }
  }

  // Step 7: Dual-energy sync across all W x-lanes.
  if (sp.dual_energy == 1) {
    const int i_lo = enzo::max(int(0), is - 3);
    const int i_hi = enzo::min(nline - 1, ie + 3);
    const int de_lo = is_last_pruned ? enzo::max(i_lo, is - 1) : i_lo;
    const int de_hi = is_last_pruned ? enzo::min(i_hi, ie + 1) : i_hi;
    const int sync_lo = is_last_pruned ? is : i_lo;
    const int sync_hi = is_last_pruned ? ie : i_hi;
    for (int i = de_lo; i <= de_hi; ++i) {
      const int b0 = i * W;
#ifdef _OPENMP
#pragma omp simd
#endif
      for (int v = 0; v < W; ++v) {
        sc.de_prod[b0 + v] = sc.d[b0 + v] * sc.e[b0 + v];
      }
    }
    for (int i = sync_lo; i <= sync_hi; ++i) {
      const int im1 = ((i > i_lo) ? (i - 1) : i_lo) * W;
      const int b0 = i * W;
      const int ip1 = ((i < i_hi) ? (i + 1) : i_hi) * W;
#ifdef _OPENMP
#pragma omp simd
#endif
      for (int v = 0; v < W; ++v) {
        const int idx = b0 + v;
        const PpmDualSyncOut ds =
            ppm_dual_energy_sync_cell(sc.d[idx], sc.e[idx], sc.ge[idx], sc.u[idx], sc.v[idx],
                                      sc.w[idx], sc.de_prod[im1 + v], sc.de_prod[ip1 + v], sp);
        sc.e[idx] = ds.e;
        sc.ge[idx] = ds.ge;
      }
    }
  }

  // Step 8: Contiguous unit-stride scatter back to BaryonSlab.
  Real *d_dst = bslab + static_cast<std::size_t>(gd.fb.dens) * fstride + base_cell0;
  Real *e_dst = bslab + static_cast<std::size_t>(gd.fb.te) * fstride + base_cell0;
  Real *u_dst = bslab + static_cast<std::size_t>(u_f) * fstride + base_cell0;
  Real *v_dst = v_on ? (bslab + static_cast<std::size_t>(v_f) * fstride + base_cell0) : nullptr;
  Real *w_dst = w_on ? (bslab + static_cast<std::size_t>(w_f) * fstride + base_cell0) : nullptr;
  Real *ge_dst = (sp.dual_energy == 1 && gd.fb.ge >= 0)
                     ? (bslab + static_cast<std::size_t>(gd.fb.ge) * fstride + base_cell0)
                     : nullptr;

  const int w_lo = (sp.dual_energy == 1 && !is_last_pruned) ? enzo::max(int(0), is - 3) : is;
  const int w_hi = (sp.dual_energy == 1 && !is_last_pruned) ? enzo::min(nline - 1, ie + 3) : ie;
  ppm_xstrip_scatter<W>(sc.d, dir, nx, stride_dir, is, ie, d_dst);
  ppm_xstrip_scatter<W>(sc.e, dir, nx, stride_dir, w_lo, w_hi, e_dst);
  ppm_xstrip_scatter<W>(sc.u, dir, nx, stride_dir, is, ie, u_dst);
  if (v_dst != nullptr) {
    ppm_xstrip_scatter<W>(sc.v, dir, nx, stride_dir, is, ie, v_dst);
  }
  if (w_dst != nullptr) {
    ppm_xstrip_scatter<W>(sc.w, dir, nx, stride_dir, is, ie, w_dst);
  }
  if (ge_dst != nullptr) {
    ppm_xstrip_scatter<W>(sc.ge, dir, nx, stride_dir, w_lo, w_hi, ge_dst);
  }

  // Step 9: Save hydro SubgridFluxes for any intersecting subfaces.
  if (n_subfaces > 0 && (n_hit_sf > 0 || hit_sf_overflow)) {
    auto save_hydro_sf = [&](int s, int vlo, int vhi) {
      const PpmSubgridFaceDesc &sf = subfaces[s];
      const std::size_t nfi = static_cast<std::size_t>(sf.fiend - sf.fistart + 1);
      const std::size_t joff = static_cast<std::size_t>(c_jdim - sf.fjstart) * nfi;
      const std::size_t l_stride = sf.face_size;
      const std::size_t r_off = static_cast<std::size_t>(sf.nfields) * sf.face_size;
      const int lf_b = sf.lface * W;
      const int rf_b = sf.rface * W;
      auto write_strip = [&](int field_idx, const Real *arr) {
        const std::size_t b = sf.dim_offset + static_cast<std::size_t>(field_idx) * l_stride + joff;
        for (int v = vlo; v <= vhi; ++v) {
          const std::size_t foff = static_cast<std::size_t>(x0 + v - sf.fistart);
          sf.h_flux_slab[b + foff] = arr[lf_b + v];
          sf.h_flux_slab[b + r_off + foff] = arr[rf_b + v];
        }
      };
      write_strip(gd.fb.dens, sc.df);
      write_strip(gd.fb.te, sc.ef);
      for (int axis = 0; axis < 3; ++axis) {
        const int comp = (axis - dir + 3) % 3;
        if (comp == 0 || gd.active[axis] > 1) {
          const Real *f_arr = (comp == 0) ? sc.uf : ((comp == 1) ? sc.vf : sc.wf);
          const int v_fld = dir_vel_field(gd.fb, dir, comp);
          write_strip(v_fld, f_arr);
        }
      }
      if (sp.dual_energy == 1) {
        write_strip(gd.fb.ge, sc.gef);
      }
    };
    if (!hit_sf_overflow) {
      for (int h = 0; h < n_hit_sf; ++h) {
        save_hydro_sf(hit_sf_idx[h], hit_sf_vlo[h], hit_sf_vhi[h]);
      }
    } else {
      for (int s = 0; s < n_subfaces; ++s) {
        const PpmSubgridFaceDesc &sf = subfaces[s];
        if (c_jdim >= sf.fjstart && c_jdim <= sf.fjend && x0 <= sf.fiend &&
            (x0 + W - 1) >= sf.fistart) {
          save_hydro_sf(s, enzo::max(0, sf.fistart - x0), enzo::min(W - 1, sf.fiend - x0));
        }
      }
    }
  }

  return (strip_err != 0) ? FAIL : SUCCESS;
}

inline bool can_use_ppm_xstrip(const PpmGridDesc &gd, int dir, const PpmSweepParams &sp) noexcept {
  return (gd.rank == 3 && gd.uniform_dx[dir] != 0 && gd.mctp_mass_flux[dir] == nullptr &&
          sp.ppm_diffusion == 0 && sp.ppm_flattening == 0 && sp.ppm_steepening == 0 &&
          sp.cons_rec == 0);
}

}  // namespace

bool ForceLegacyFortranPPM() noexcept {
  return legacy_fortran_flag();
}

void SetForceLegacyFortranPPM(bool force) noexcept {
  legacy_fortran_flag() = force;
}

}  // namespace enzo::ppm

// Single-grid convenience wrapper delegating to `grid::SolvePPM_DE_Batch` with count 1.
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

struct PpmFieldLayout {
  int DensNum = -1, GENum = -1, Vel1Num = -1, Vel2Num = -1, Vel3Num = -1, TENum = -1;
  int B1Num = -1, B2Num = -1, B3Num = -1, PhiNum = -1, CRNum = -1;
  int DeNum = -1, HINum = -1, HIINum = -1, HeINum = -1, HeIINum = -1, HeIIINum = -1;
  int HMNum = -1, H2INum = -1, H2IINum = -1, DINum = -1, DIINum = -1, HDINum = -1;
};

struct PpmTileSlot {
  std::vector<std::int32_t> host;
  enzo::staging::Slice<std::int32_t> slice{};
  const std::int32_t *dev = nullptr;
  std::int32_t cached_ntiles = -1;

  bool empty() const noexcept { return (cached_ntiles >= 0) ? (cached_ntiles == 0) : host.empty(); }
  std::int32_t ntiles() const noexcept {
    return (cached_ntiles >= 0) ? cached_ntiles : (host.empty() ? 0 : host.back());
  }

  void reserve(enzo::staging::StagingPack &pack) {
    if (!host.empty()) {
      slice = pack.reserve(host);
    }
  }
  void copy_in(enzo::staging::StagingPack &pack) {
    if (!slice.empty()) {
      pack.copy_in(slice, host);
    }
  }
  void bind(enzo::staging::StagingPack &pack) {
    if (!slice.empty()) {
      dev = pack.device_ptr(slice);
    }
  }
};

struct PpmSweepTilePlan {
  PpmTileSlot pad1_256[MAX_DIMENSION];
  PpmTileSlot iface_128[MAX_DIMENSION];
  PpmTileSlot iface_256[MAX_DIMENSION];
  PpmTileSlot s5_128[MAX_DIMENSION];
  PpmTileSlot s6_256[MAX_DIMENSION];

  // Applies `fn` to all five active-subbox tile-offset slots for sweep steps `< max_rank`.
  template <typename Fn>
  void for_each_slot(int max_rank, Fn &&fn) {
    for (int step = 0; step < max_rank; ++step) {
      fn(pad1_256[step]);
      fn(iface_128[step]);
      fn(iface_256[step]);
      fn(s5_128[step]);
      fn(s6_256[step]);
    }
  }

  void clear_slots() noexcept {
    for_each_slot(MAX_DIMENSION, [](PpmTileSlot &s) noexcept {
      s.host.clear();
      s.slice = {};
      s.dev = nullptr;
      s.cached_ntiles = -1;
    });
  }
};

// Lightweight view of caller-provided per-grid arguments for a PPM_DE sub-batch.
struct PpmSubbatchInput {
  grid *const *Grids = nullptr;
  int NumberOfGrids = 0;
  const int *NumberOfSubgridsPerGrid = nullptr;
  fluxes *const *const *SubgridFluxesPerGrid = nullptr;
  const std::int64_t *const *GridGlobalStartPerGrid = nullptr;
  const Real *const *const *CellWidthTempPerGrid = nullptr;
  const int *GravityOnPerGrid = nullptr;
  const int *NumberOfColoursPerGrid = nullptr;
  const int *const *ColnumPerGrid = nullptr;
  const Real *MinSupportCoeffPerGrid = nullptr;
};

// Host-side descriptor and flattened metadata tables for an active PPM_DE sub-batch.
struct PpmBatchHostPlan {
  enzo::ppm::PpmSweepParams base_sp{};
  std::vector<enzo::ppm::PpmGridDesc> h_descs;
  std::vector<grid *> active_grids;
  std::vector<std::size_t> h_cell_offsets;
  std::vector<Real> h_cw_all;
  std::vector<int> h_colnum_all;
  std::vector<enzo::ppm::PpmSubgridFaceDesc> h_subfaces[MAX_DIMENSION];
  std::vector<std::size_t> h_subface_elem_offsets[MAX_DIMENSION];
  std::size_t total_cells = 0;
  int max_rank = 1;
  int max_ncolors = 0;
  bool any_active_dir[MAX_DIMENSION] = {false, false, false};

  // Resets host-side descriptor vectors and counters while retaining allocations across
  // sub-batches. Seeds `h_cell_offsets` with leading 0 and reserves heuristic capacities
  // for cell widths (64/grid) and colour field indices (24/grid).
  void clear_and_reserve(int num_grids) {
    h_descs.clear();
    active_grids.clear();
    h_cell_offsets.clear();
    h_cw_all.clear();
    h_colnum_all.clear();
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      h_subfaces[d].clear();
      h_subface_elem_offsets[d].clear();
      any_active_dir[d] = false;
    }
    total_cells = 0;
    max_rank = 1;
    max_ncolors = 0;

    const std::size_t cap = static_cast<std::size_t>(num_grids > 0 ? num_grids : 1);
    h_descs.reserve(cap);
    active_grids.reserve(cap);
    h_cell_offsets.reserve(cap + 1);
    h_cell_offsets.push_back(0);
    h_cw_all.reserve(cap * 64u);
    h_colnum_all.reserve(cap * 24u);
  }
};

struct CpuSliceTask {
  int g;
  int t1;
  int t2;
  int width = 1;
};

struct ENZO_CACHELINE_ALIGNED CpuDiffLineScratch {
  std::vector<Real> dt_tmp, sig_tmp, kap_tmp;
};

// Device-staged metadata pointers, active-subbox tile plans, and pooled 3D workspaces.
struct PpmGpuDeviceContext {
  enzo::staging::StagingPack meta_pack;
  enzo::staging::Slice<std::int32_t> sl_err{};
  enzo::staging::Slice<std::int32_t> sl_fb{};
  PpmSweepTilePlan &tiles;
  explicit PpmGpuDeviceContext(PpmSweepTilePlan &t) noexcept : tiles(t) { tiles.clear_slots(); }
  enzo::ppm::PpmGridDesc *d_descs = nullptr;
  std::size_t *d_offs = nullptr;
  Real *d_cw = nullptr;
  int *d_colnum = nullptr;
  std::int32_t *d_err_flag = nullptr;
  std::int32_t *d_fb_flag_base = nullptr;
  std::int32_t *h_fb_pinned = nullptr;
  enzo::ppm::PpmSweepParams *d_base_sp = nullptr;
  enzo::ppm::PpmSubgridFaceDesc *d_subfaces[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  std::size_t *d_subface_offs[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  std::size_t total_face_elems[MAX_DIMENSION] = {0, 0, 0};
  bool can_prune_transverse = false;
  bool all_unif_dir_arr[MAX_DIMENSION] = {true, true, true};
  Real *d_ws = nullptr;
  std::size_t ws_bytes = 0;
  int color_chunk = 0;
  Real *d_col_ws = nullptr;
  std::size_t col_ws_bytes = 0;
  bool fuse_col_post = false;
};

// Validates rank-local grids, memoizes field layouts and CGS units, transitions baryon,
// acceleration, and subgrid-flux slabs to target residency, and populates `plan`.
void build_ppm_subbatch_plan(const PpmSubbatchInput &in, bool use_gpu, PpmBatchHostPlan &plan) {
  using namespace enzo::ppm;
  grid *const *Grids = in.Grids;
  const int NumberOfGrids = in.NumberOfGrids;
  const int *NumberOfSubgridsPerGrid = in.NumberOfSubgridsPerGrid;
  fluxes *const *const *SubgridFluxesPerGrid = in.SubgridFluxesPerGrid;
  const std::int64_t *const *GridGlobalStartPerGrid = in.GridGlobalStartPerGrid;
  const Real *const *const *CellWidthTempPerGrid = in.CellWidthTempPerGrid;
  const int *GravityOnPerGrid = in.GravityOnPerGrid;
  const int *NumberOfColoursPerGrid = in.NumberOfColoursPerGrid;
  const int *const *ColnumPerGrid = in.ColnumPerGrid;
  const Real *MinSupportCoeffPerGrid = in.MinSupportCoeffPerGrid;

  int batch_ppm_diff = 0;
  int batch_ppm_flat = 0;
  int batch_ppm_steep = 0;
  for (int gidx = 0; gidx < NumberOfGrids; ++gidx) {
    if (Grids[gidx] != nullptr) {
      batch_ppm_diff = Grids[gidx]->ReturnPPMDiffusionParameter();
      batch_ppm_flat = Grids[gidx]->ReturnPPMFlatteningParameter();
      batch_ppm_steep = Grids[gidx]->ReturnPPMSteepeningParameter();
      break;
    }
  }
  plan.base_sp = build_base_sweep_params(batch_ppm_diff, batch_ppm_flat, batch_ppm_steep);
  plan.clear_and_reserve(NumberOfGrids);

  auto &h_descs = plan.h_descs;
  auto &active_grids = plan.active_grids;
  auto &h_cell_offsets = plan.h_cell_offsets;
  auto &h_cw_all = plan.h_cw_all;
  auto &h_colnum_all = plan.h_colnum_all;
  auto &h_subfaces = plan.h_subfaces;
  std::size_t &total_cells = plan.total_cells;
  int &max_rank = plan.max_rank;
  int &max_ncolors = plan.max_ncolors;
  bool *any_active_dir = plan.any_active_dir;

  // Cache field indices and CGS units across uniform-field/same-time grids in the batch
  // (avoids redundant linear FieldType scans and GetUnits calls on multi-thousand-grid levels).
  enzo::ctx::FieldLayoutMemo<PpmFieldLayout, MAX_NUMBER_OF_BARYON_FIELDS> field_memo;
  int ft_buf[MAX_NUMBER_OF_BARYON_FIELDS] = {};

  bool have_cached_units = false;
  FLOAT cached_units_time = FLOAT(0.0);
  Real c_DensityUnits = 1, c_LengthUnits = 1, c_TemperatureUnits = 1, c_TimeUnits = 1,
       c_VelocityUnits = 1;

  for (int gidx = 0; gidx < NumberOfGrids; ++gidx) {
    grid *g = Grids[gidx];
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    const int nbf = g->ReturnNumberOfBaryonFields();
    if (nbf <= 0) {
      continue;
    }
    g->ReturnFieldType(ft_buf);

    // Memoize field-index bundle per distinct `(nbf, FieldType[])` signature across grids.
    if (!field_memo.matches(nbf, ft_buf)) {
      PpmFieldLayout fl{};
      if (g->IdentifyPhysicalQuantities(fl.DensNum, fl.GENum, fl.Vel1Num, fl.Vel2Num, fl.Vel3Num,
                                        fl.TENum, fl.B1Num, fl.B2Num, fl.B3Num, fl.PhiNum,
                                        fl.CRNum) == FAIL) {
        ENZO_FAIL("SolvePPM_DE_Batch: IdentifyPhysicalQuantities failed.\n");
      }
      if (MultiSpecies > 1) {
        if (g->IdentifySpeciesFields(fl.DeNum, fl.HINum, fl.HIINum, fl.HeINum, fl.HeIINum,
                                     fl.HeIIINum, fl.HMNum, fl.H2INum, fl.H2IINum, fl.DINum,
                                     fl.DIINum, fl.HDINum) == FAIL) {
          ENZO_FAIL("SolvePPM_DE_Batch: IdentifySpeciesFields failed.\n");
        }
      }
      field_memo.store(nbf, ft_buf, fl);
    }
    const PpmFieldLayout &fl = field_memo.meta;
    const int DensNum = fl.DensNum, GENum = fl.GENum, Vel1Num = fl.Vel1Num, Vel2Num = fl.Vel2Num,
              Vel3Num = fl.Vel3Num, TENum = fl.TENum;
    const int B1Num = fl.B1Num, B2Num = fl.B2Num, B3Num = fl.B3Num, CRNum = fl.CRNum;
    const int DeNum = fl.DeNum, HINum = fl.HINum, HIINum = fl.HIINum, HeINum = fl.HeINum,
              HeIINum = fl.HeIINum, HeIIINum = fl.HeIIINum, H2INum = fl.H2INum,
              H2IINum = fl.H2IINum;

    // Reuse CGS unit conversion factors across grids sharing identical `g_time`.
    const FLOAT g_time = g->ReturnTime();
    if (MultiSpecies > 1 || EOSType > 0) {
      if (!have_cached_units || g_time != cached_units_time) {
        if (GetUnits(&c_DensityUnits, &c_LengthUnits, &c_TemperatureUnits, &c_TimeUnits,
                     &c_VelocityUnits, g_time) == FAIL) {
          ENZO_FAIL("SolvePPM_DE_Batch: GetUnits failed.\n");
        }
        cached_units_time = g_time;
        have_cached_units = true;
      }
    }
    const Real DensityUnits = c_DensityUnits, TemperatureUnits = c_TemperatureUnits,
               VelocityUnits = c_VelocityUnits;

    // Enforce target residency (device vs host) for baryon and optional accel slabs.
    const int grav_on = (GravityOnPerGrid != nullptr) ? GravityOnPerGrid[gidx] : 0;
    const bool has_accel = (grav_on != 0 && g->HasAccelerationField(0));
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

    const int rank = g->GetGridRank();
    PpmGridDesc gd{};
    gd.baryon_slab = use_gpu ? g->GetDeviceBaryonSlab() : g->GetBaryonSlabHost();
    gd.baryon_stride = static_cast<std::size_t>(g->GetBaryonFieldStride());
    gd.accel_slab =
        has_accel ? (use_gpu ? g->GetDeviceAccelSlab() : g->GetAccelSlabHost()) : nullptr;
    gd.accel_stride = has_accel ? static_cast<std::size_t>(g->GetAccelFieldStride()) : 0;
    gd.rank = rank;
    gd.gravity_on = has_accel ? 1 : 0;
    gd.dt = g->ReturnTimeStep();
    if (gd.rank > max_rank) {
      max_rank = gd.rank;
    }

    // Compute per-axis active spans, total cell counts, and uniform-dx flags.
    std::size_t gcells = 1;
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      gd.dims[d] = (d < rank) ? g->GetGridDimension(d) : 1;
      gd.start[d] = (d < rank) ? g->GetGridStartIndex(d) : 0;
      gd.end[d] = (d < rank) ? g->GetGridEndIndex(d) : 0;
      gd.active[d] = gd.end[d] - gd.start[d] + 1;
      if (gd.active[d] > 1 && d < rank) {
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

    // Populate field-index bundle and CGS/EOS parameters for `ppm_compute_pressure_cell`.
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
    gd.eos_p = enzo::eos::make_cell_eos_params_with_units(rank, static_cast<double>(DensityUnits),
                                                          static_cast<double>(VelocityUnits),
                                                          TemperatureUnits, min_sup, CRModel);

    // Flatten per-grid passive colour field indices into the batch `h_colnum_all` table.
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
    // Ensure subgrid flux slab residency and record per-axis face descriptors.
    for (int s = 0; s < nsub; ++s) {
      fluxes *sf = SubgridFluxesPerGrid[gidx][s];
      if (sf == nullptr) {
        continue;
      }
      if (use_gpu) {
        if (!sf->FluxDeviceValid || sf->FluxDeviceSlab == nullptr) {
          if (sf->FluxHostSlab == nullptr && sf->FluxDeviceSlab == nullptr) {
            AllocateFluxesSlab(sf, rank, nbf, true, true);
          }
          RequireFluxesOnDevice(sf, rank, nbf, enzo::target::AccessMode::kWriteOverwrite);
        }
      } else {
        if (sf->FluxHostSlab == nullptr && sf->FluxDeviceSlab == nullptr) {
          AllocateFluxesSlab(sf, rank, nbf, true, false);
        } else if (sf->FluxHostSlab == nullptr) {
          AllocateFluxesSlab(sf, rank, nbf, true, false);
        }
        sf->FluxHostValid = true;
        sf->FluxDeviceValid = false;
      }
      // Convert global subgrid face bounds to grid-local indices along each sweep axis.
      for (int d = 0; d < rank; ++d) {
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
}

// Vectorized 256-cell chunked DualEnergy ideal-gas + MultiSpecies > 1 H2 pressure kernel
// matching Grid_ComputePressure.C and ppm_compute_pressure_cell without loading unused te/v*.
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
__attribute__((noinline, min_vector_width(512)))
#endif
void ppm_pressure_dual_h2_chunk(
    int n, enzo::RestrictPtr<Real> pressure, enzo::RestrictPtr<const Real> dens,
    enzo::RestrictPtr<const Real> ge, enzo::RestrictPtr<const Real> de,
    enzo::RestrictPtr<const Real> hi, enzo::RestrictPtr<const Real> hii,
    enzo::RestrictPtr<const Real> he1, enzo::RestrictPtr<const Real> he2,
    enzo::RestrictPtr<const Real> he3, enzo::RestrictPtr<const Real> h2i,
    enzo::RestrictPtr<const Real> h2ii, Real gm1, Real inv_gm1, Real tiny_v, Real min_sup_gm1,
    Real temp_units) noexcept {
  int any_vib = 0;
  for (int i = 0; i < n; ++i) {
    const Real d = dens[i];
    Real p = gm1 * d * ge[i];
    if (!(p >= tiny_v)) {
      p = tiny_v;
    }
    const Real min_p = min_sup_gm1 * d * d;
    if (!(p >= min_p)) {
      p = min_p;
    }
    const Real nd_raw = Real(0.25) * (he1[i] + he2[i] + he3[i]) + hi[i] + hii[i] + de[i];
    const Real nd = (nd_raw == Real(0.0)) ? tiny_v : nd_raw;
    const Real nh2 = Real(0.5) * (h2i[i] + h2ii[i]);
    if (nh2 > Real(1.0e-3) * nd) {
      any_vib = 1;
    }
    const Real gamma1_m1 = (nh2 + nd) / (nh2 * Real(2.5) + nd * inv_gm1);
    pressure[i] = p * (gamma1_m1 * inv_gm1);
  }
  if (any_vib) {
    for (int i = 0; i < n; ++i) {
      const Real nd_raw = Real(0.25) * (he1[i] + he2[i] + he3[i]) + hi[i] + hii[i] + de[i];
      const Real nd = (nd_raw == Real(0.0)) ? tiny_v : nd_raw;
      const Real nh2 = Real(0.5) * (h2i[i] + h2ii[i]);
      if (nh2 > Real(1.0e-3) * nd) {
        const Real d = dens[i];
        Real p = gm1 * d * ge[i];
        if (!(p >= tiny_v)) {
          p = tiny_v;
        }
        const Real min_p = min_sup_gm1 * d * d;
        if (!(p >= min_p)) {
          p = min_p;
        }
        const Real temp = enzo::max(temp_units * p / (nd + nh2), Real(1.0));
        const Real x = Real(6100.0) / temp;
        if (x < Real(10.0)) {
          const Real ex = enzo::exp(x);
          const Real exm1 = ex - Real(1.0);
          const Real gh2_inv = Real(0.5) * (Real(5.0) + Real(2.0) * x * x * ex / (exm1 * exm1));
          const Real gamma1_m1 = (nh2 + nd) / (nh2 * gh2_inv + nd * inv_gm1);
          pressure[i] = p * (gamma1_m1 * inv_gm1);
        }
      }
    }
  }
}

#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
__attribute__((noinline, min_vector_width(512)))
#endif
void ppm_pressure_dual_ideal_chunk(int n, enzo::RestrictPtr<Real> pressure,
                                   enzo::RestrictPtr<const Real> dens,
                                   enzo::RestrictPtr<const Real> ge, Real gm1, Real tiny_v,
                                   Real min_sup_gm1) noexcept {
  for (int i = 0; i < n; ++i) {
    const Real d = dens[i];
    Real p = gm1 * d * ge[i];
    if (!(p >= tiny_v)) {
      p = tiny_v;
    }
    const Real min_p = min_sup_gm1 * d * d;
    if (!(p >= min_p)) {
      p = min_p;
    }
    pressure[i] = p;
  }
}

inline void ppm_compute_pressure_grid_host(const enzo::ppm::PpmGridDesc &gd, Real *dst,
                                           std::size_t gcells, int problem_type, int self_gravity,
                                           [[maybe_unused]] int par_nt = 1) noexcept {
  const auto &ep = gd.eos_p;
  const auto &fb = gd.fb;
  const Real *const bslab = gd.baryon_slab;
  const std::size_t fstride = gd.baryon_stride;
  const bool fast_dual_ideal =
      (ep.equation_of_state == 0 && ep.eos_type == 0 && ep.dual_energy != 0 && ep.use_mhd == 0 &&
       ep.use_mhd_ct == 0 && ep.hydro_method != Zeus_Hydro && ep.cr_model == 0 &&
       !((problem_type == 60 || problem_type == 61) && self_gravity == 1) && fb.dens >= 0 &&
       fb.ge >= 0);

  if (fast_dual_ideal && ep.multi_species > 1 &&
      enzo::abs(ep.gamma - Real(1.0)) > Real(10.0) * enzo::real_epsilon && fb.de >= 0 &&
      fb.hi >= 0 && fb.hii >= 0 && fb.hei >= 0 && fb.heii >= 0 && fb.heiii >= 0 && fb.h2i >= 0 &&
      fb.h2ii >= 0) {
    const Real gm1 = ep.gamma - Real(1.0);
    const Real inv_gm1 = Real(1.0) / gm1;
    const Real tiny_v = ep.tiny_val;
    const Real min_sup_gm1 = ep.min_support_coeff * gm1;
    const Real temp_units = ep.temp_units;
    const Real *dens_p = bslab + static_cast<std::size_t>(fb.dens) * fstride;
    const Real *ge_p = bslab + static_cast<std::size_t>(fb.ge) * fstride;
    const Real *de_p = bslab + static_cast<std::size_t>(fb.de) * fstride;
    const Real *hi_p = bslab + static_cast<std::size_t>(fb.hi) * fstride;
    const Real *hii_p = bslab + static_cast<std::size_t>(fb.hii) * fstride;
    const Real *he1_p = bslab + static_cast<std::size_t>(fb.hei) * fstride;
    const Real *he2_p = bslab + static_cast<std::size_t>(fb.heii) * fstride;
    const Real *he3_p = bslab + static_cast<std::size_t>(fb.heiii) * fstride;
    const Real *h2i_p = bslab + static_cast<std::size_t>(fb.h2i) * fstride;
    const Real *h2ii_p = bslab + static_cast<std::size_t>(fb.h2ii) * fstride;
    constexpr std::size_t kChunk = 256u;
    const std::size_t nchunks = (gcells + kChunk - 1u) / kChunk;
#ifdef _OPENMP
#pragma omp parallel for if (par_nt > 1 && gcells >= 32768u) num_threads(par_nt) schedule(static)
#endif
    for (std::size_t ch = 0; ch < nchunks; ++ch) {
      const std::size_t c0 = ch * kChunk;
      const int n = static_cast<int>(enzo::min(kChunk, gcells - c0));
      ppm_pressure_dual_h2_chunk(n, dst + c0, dens_p + c0, ge_p + c0, de_p + c0, hi_p + c0,
                                 hii_p + c0, he1_p + c0, he2_p + c0, he3_p + c0, h2i_p + c0,
                                 h2ii_p + c0, gm1, inv_gm1, tiny_v, min_sup_gm1, temp_units);
    }
    return;
  }

  if (fast_dual_ideal && ep.multi_species <= 1) {
    const Real gm1 = ep.gamma - Real(1.0);
    const Real tiny_v = ep.tiny_val;
    const Real min_sup_gm1 = ep.min_support_coeff * gm1;
    const Real *dens_p = bslab + static_cast<std::size_t>(fb.dens) * fstride;
    const Real *ge_p = bslab + static_cast<std::size_t>(fb.ge) * fstride;
    constexpr std::size_t kChunk = 256u;
    const std::size_t nchunks = (gcells + kChunk - 1u) / kChunk;
#ifdef _OPENMP
#pragma omp parallel for if (par_nt > 1 && gcells >= 32768u) num_threads(par_nt) schedule(static)
#endif
    for (std::size_t ch = 0; ch < nchunks; ++ch) {
      const std::size_t c0 = ch * kChunk;
      const int n = static_cast<int>(enzo::min(kChunk, gcells - c0));
      ppm_pressure_dual_ideal_chunk(n, dst + c0, dens_p + c0, ge_p + c0, gm1, tiny_v, min_sup_gm1);
    }
    return;
  }

#ifdef _OPENMP
#pragma omp parallel for if (par_nt > 1 && gcells >= 32768u) num_threads(par_nt) schedule(static)
#endif
  for (std::size_t cell = 0; cell < gcells; ++cell) {
    dst[cell] = enzo::ppm::ppm_compute_pressure_cell(bslab, fstride, cell, fb, ep, problem_type,
                                                     self_gravity);
  }
}

// Evaluates initial 3D pressure across all grids in `plan` on the CPU (read-only across sweeps).
void compute_ppm_cpu_initial_pressure(const PpmBatchHostPlan &plan, Real *pres_all,
                                      [[maybe_unused]] int nt_max) {
  using namespace enzo::ppm;
  const int ng = static_cast<int>(plan.h_descs.size());
  const PpmSweepParams &base_sp = plan.base_sp;
#ifdef _OPENMP
  const int pres_work_t = static_cast<int>(plan.total_cells / static_cast<std::size_t>(32768));
  const int pres_nt = enzo::max(1, enzo::min(nt_max, pres_work_t));
#else
  const int pres_nt = 1;
#endif
  const PpmGridDesc *const pres_descs_ptr = plan.h_descs.data();
  const std::size_t *const pres_offs_ptr = plan.h_cell_offsets.data();
  if (ng == 1) {
    const PpmGridDesc &gd = pres_descs_ptr[0];
    const std::size_t gcells = pres_offs_ptr[1] - pres_offs_ptr[0];
    ppm_compute_pressure_grid_host(gd, pres_all, gcells, base_sp.problem_type,
                                   base_sp.self_gravity, pres_nt);
  } else {
#ifdef _OPENMP
#pragma omp parallel for if (pres_nt > 1 && ng >= 2) num_threads(pres_nt) schedule(dynamic, 1)
#endif
    for (int g = 0; g < ng; ++g) {
      const PpmGridDesc &gd = pres_descs_ptr[g];
      Real *const dst = pres_all + gd.cell_offset;
      const std::size_t gcells = pres_offs_ptr[g + 1] - pres_offs_ptr[g];
      ppm_compute_pressure_grid_host(gd, dst, gcells, base_sp.problem_type, base_sp.self_gravity,
                                     1);
    }
  }
}

// Precomputes a race-free 3D artificial-diffusion snapshot on CPU before 1D pencil updates.
void precompute_ppm_cpu_sweep_diffusion(const PpmBatchHostPlan &plan, const CpuSliceTask *tasks_ptr,
                                        std::size_t ntasks, int dir, const Real *pres_all,
                                        Real *diff_all, CpuDiffLineScratch *cpu_diff_ptr,
                                        [[maybe_unused]] int nt_max) {
  using namespace enzo::ppm;
  const PpmSweepParams &base_sp = plan.base_sp;
  const PpmGridDesc *const descs_ptr = plan.h_descs.data();
  const Real *const cw_ptr = plan.h_cw_all.data();
  const int t1_axis = (dir + 1) % 3;
  const int t2_axis = (dir + 2) % 3;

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
    // Each (grid, t1, t2) pencil writes disjoint diffusion entries along `dir`.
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
      // Mode 1: velocity-divergence diffusion coefficient across interface `i - 1/2`.
      if (base_sp.ppm_diffusion == 1) {
        for (int i = is; i <= ie + 1; ++i) {
          int c[3] = {base_c[0], base_c[1], base_c[2]};
          c[dir] = i;
          const std::size_t cell = base_cell + static_cast<std::size_t>(i) * stride_dir;
          const std::size_t cell_m1 = base_cell + static_cast<std::size_t>(i - 1) * stride_dir;
          diff_dst[static_cast<std::size_t>(i) * stride_dir] = compute_calcdiss_diff1(
              gd, cw_ptr, dir, c[0], c[1], c[2], cell, cell_m1, u_f, v_f, w_f, v_on, w_on);
        }
        // Mode 2: shock-steepened diffusion (`kNu2 = 0.1`, `kNu3 = 0.2333`) with pressure cap.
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
        // Evaluate `sigma`, `kappa`, and 4-cell `difftemp2` over `[is-1, ie+1]`.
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
          // Upwind `calcdiss` steepening indicators and divergence term on cell `i`.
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
              load_field_safe(bslab, fstride, u_f, cm1), load_field_safe(bslab, fstride, u_f, cp1),
              load_field_safe(bslab, fstride, u_f, c_ism),
              load_field_safe(bslab, fstride, u_f, c_isp), base_sp.gamma, base_sp.tiny_val,
              base_sp.ppm_flattening, 2);
          sig_tmp[i] = ft.sigma;
          kap_tmp[i] = ft.kappa;
          const std::size_t c0 = base_cell + static_cast<std::size_t>(i) * stride_dir;
          dt_tmp[i] = compute_calcdiss_difftemp2(gd, cw_ptr, dir, c[0], c[1], c[2], c0, cm2, cp1,
                                                 u_f, v_f, w_f, v_on, w_on);
        }
        // Pad endpoint `dt_tmp` ghosts and form signed pressure-gradient-capped coefficient.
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

// Executes the CPU OpenMP + SIMD directional 1D-pencil sweeps for a prepared sub-batch.
int execute_ppm_subbatch_cpu(const PpmBatchHostPlan &plan, int ixyz) {
  using namespace enzo::ppm;
  const PpmSweepParams &base_sp = plan.base_sp;
  const auto &h_descs = plan.h_descs;
  const auto &active_grids = plan.active_grids;
  const auto &h_subfaces = plan.h_subfaces;
  const int ng = static_cast<int>(h_descs.size());
  const std::size_t total_cells = plan.total_cells;
  const int max_rank = plan.max_rank;

#ifdef _OPENMP
  const int nt_max = enzo_omp::in_parallel() ? 1 : enzo_omp::max_threads();
  const std::size_t nt_alloc = static_cast<std::size_t>(nt_max > 0 ? nt_max : 1);
#else
  const int nt_max = 1;
  const std::size_t nt_alloc = 1;
#endif

  // Match GPU transverse ghost-plane pruning: bit-exact on all active cells and subgrid fluxes,
  // disabled when ppm_diffusion != 0 or ng == 1 (standalone single-grid test callers).
  const bool can_prune_transverse = (base_sp.ppm_diffusion == 0 && ng > 1);

  thread_local std::vector<CpuPpmLineScratch> cpu_line_tls;
  if (cpu_line_tls.size() < nt_alloc) {
    cpu_line_tls.resize(nt_alloc);
  }
  CpuPpmLineScratch *const cpu_line_ptr = cpu_line_tls.data();
  const PpmGridDesc *const descs_ptr = h_descs.data();
  const Real *const cw_ptr = plan.h_cw_all.data();
  const int *const colnum_ptr = plan.h_colnum_all.data();

  // Check whether per-grid L2-resident fused execution has enough balanced grids to keep all
  // threads busy (each thread runs pressure -> x -> y -> z on one grid in private L2 cache,
  // avoiding multi-MB pres_all allocation, serial task-vector builds, and 3x DRAM re-reads).
  std::size_t max_gcells = 0;
  for (int g = 0; g < ng; ++g) {
    if (descs_ptr[g].total_cells > max_gcells) {
      max_gcells = descs_ptr[g].total_cells;
    }
  }
  const bool use_fused_per_grid =
      (base_sp.ppm_diffusion == 0) &&
      (nt_max == 1 || (ng >= nt_max && max_gcells * static_cast<std::size_t>(nt_max) <=
                                           total_cells * static_cast<std::size_t>(2)));

  if (use_fused_per_grid) {
    thread_local std::vector<int> grid_order;
    grid_order.resize(static_cast<std::size_t>(ng));
    for (int g = 0; g < ng; ++g) {
      grid_order[static_cast<std::size_t>(g)] = g;
    }
    if (ng > 1 && nt_max > 1) {
      std::sort(grid_order.begin(), grid_order.end(), [&](int a, int b) {
        return descs_ptr[a].total_cells > descs_ptr[b].total_cells;
      });
    }
    thread_local std::vector<std::vector<Real>> pres_tls;
    if (pres_tls.size() < nt_alloc) {
      pres_tls.resize(nt_alloc);
    }
    std::vector<Real> *const pres_tls_ptr = pres_tls.data();
    int any_fail = 0;
    int fail_dir = -1;
    const int *const order_ptr = grid_order.data();
#ifdef _OPENMP
    const int grid_nt = enzo::max(1, enzo::min(nt_max, ng));
#pragma omp parallel if (grid_nt > 1) num_threads(grid_nt)
#endif
    {
#ifdef _OPENMP
      const std::size_t tid = static_cast<std::size_t>(omp_get_thread_num());
#else
      const std::size_t tid = 0;
#endif
      CpuPpmLineScratch &sc = cpu_line_ptr[tid];
      std::vector<Real> &pres_vec = pres_tls_ptr[tid];
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
      for (int gi = 0; gi < ng; ++gi) {
        const int g = order_ptr[gi];
        const PpmGridDesc &gd = descs_ptr[g];
        const std::size_t gcells = gd.total_cells;
        if (pres_vec.size() < gcells) {
          pres_vec.resize(gcells);
        }
        Real *const pres_grid = pres_vec.data();
        ppm_compute_pressure_grid_host(gd, pres_grid, gcells, base_sp.problem_type,
                                       base_sp.self_gravity, 1);
        const PpmSweepParams sp = make_grid_sweep_params(base_sp, gd.dt, gd.rank, gd.gravity_on);
        for (int step = 0; step < max_rank; ++step) {
          const int dir = (ixyz + step) % max_rank;
          if (dir >= gd.rank || gd.active[dir] <= 1) {
            continue;
          }
          const int t1_axis = (dir + 1) % 3;
          const int t2_axis = (dir + 2) % 3;
          const int prune0 = (can_prune_transverse && step >= 1) ? ixyz : -1;
          const int prune1 = (can_prune_transverse && step >= 2) ? ((ixyz + 1) % max_rank) : -1;
          const bool is_last_pruned = (can_prune_transverse && step == max_rank - 1);
          const bool prune_t1 = (t1_axis == prune0 || t1_axis == prune1);
          const bool prune_t2 = (t2_axis == prune0 || t2_axis == prune1);
          const int t1_lo = prune_t1 ? gd.start[t1_axis] : 0;
          const int t1_hi = prune_t1 ? gd.end[t1_axis] : (gd.dims[t1_axis] - 1);
          const int t2_lo = prune_t2 ? gd.start[t2_axis] : 0;
          const int t2_hi = prune_t2 ? gd.end[t2_axis] : (gd.dims[t2_axis] - 1);
          const PpmSubgridFaceDesc *sf_ptr =
              (gd.subgrid_count[dir] > 0) ? (h_subfaces[dir].data() + gd.subgrid_offset[dir])
                                          : nullptr;
          bool grid_failed = false;
          const bool use_strip = can_use_ppm_xstrip(gd, dir, sp);
          if (dir == 1) {
            for (int t1 = t1_lo; t1 <= t1_hi && !grid_failed; ++t1) {
              int t2 = t2_lo;
              if (use_strip) {
                for (; t2 + 16 <= t2_hi + 1; t2 += 16) {
                  if (cpu_run_ppm_xstrip<16>(gd, cw_ptr, colnum_ptr, pres_grid, sf_ptr,
                                             gd.subgrid_count[dir], dir, t2, t1, sp, sc,
                                             is_last_pruned) == FAIL) {
                    grid_failed = true;
                    break;
                  }
                }
                if (!grid_failed && t2 + 8 <= t2_hi + 1) {
                  if (cpu_run_ppm_xstrip<8>(gd, cw_ptr, colnum_ptr, pres_grid, sf_ptr,
                                            gd.subgrid_count[dir], dir, t2, t1, sp, sc,
                                            is_last_pruned) == FAIL) {
                    grid_failed = true;
                  }
                  t2 += 8;
                }
                if (!grid_failed && t2 + 4 <= t2_hi + 1) {
                  if (cpu_run_ppm_xstrip<4>(gd, cw_ptr, colnum_ptr, pres_grid, sf_ptr,
                                            gd.subgrid_count[dir], dir, t2, t1, sp, sc,
                                            is_last_pruned) == FAIL) {
                    grid_failed = true;
                  }
                  t2 += 4;
                }
              }
              for (; t2 <= t2_hi && !grid_failed; ++t2) {
                if (cpu_run_ppm_line(gd, cw_ptr, colnum_ptr, pres_grid, nullptr, sf_ptr,
                                     gd.subgrid_count[dir], dir, t1, t2, sp, sc,
                                     is_last_pruned) == FAIL) {
                  grid_failed = true;
                  break;
                }
              }
            }
          } else if (use_strip) {
            for (int t2 = t2_lo; t2 <= t2_hi && !grid_failed; ++t2) {
              int t1 = t1_lo;
              for (; t1 + 16 <= t1_hi + 1; t1 += 16) {
                if (cpu_run_ppm_xstrip<16>(gd, cw_ptr, colnum_ptr, pres_grid, sf_ptr,
                                           gd.subgrid_count[dir], dir, t1, t2, sp, sc,
                                           is_last_pruned) == FAIL) {
                  grid_failed = true;
                  break;
                }
              }
              if (!grid_failed && t1 + 8 <= t1_hi + 1) {
                if (cpu_run_ppm_xstrip<8>(gd, cw_ptr, colnum_ptr, pres_grid, sf_ptr,
                                          gd.subgrid_count[dir], dir, t1, t2, sp, sc,
                                          is_last_pruned) == FAIL) {
                  grid_failed = true;
                }
                t1 += 8;
              }
              if (!grid_failed && t1 + 4 <= t1_hi + 1) {
                if (cpu_run_ppm_xstrip<4>(gd, cw_ptr, colnum_ptr, pres_grid, sf_ptr,
                                          gd.subgrid_count[dir], dir, t1, t2, sp, sc,
                                          is_last_pruned) == FAIL) {
                  grid_failed = true;
                }
                t1 += 4;
              }
              for (; t1 <= t1_hi && !grid_failed; ++t1) {
                if (cpu_run_ppm_line(gd, cw_ptr, colnum_ptr, pres_grid, nullptr, sf_ptr,
                                     gd.subgrid_count[dir], dir, t1, t2, sp, sc,
                                     is_last_pruned) == FAIL) {
                  grid_failed = true;
                  break;
                }
              }
            }
          } else {
            for (int t2 = t2_lo; t2 <= t2_hi && !grid_failed; ++t2) {
              for (int t1 = t1_lo; t1 <= t1_hi; ++t1) {
                if (cpu_run_ppm_line(gd, cw_ptr, colnum_ptr, pres_grid, nullptr, sf_ptr,
                                     gd.subgrid_count[dir], dir, t1, t2, sp, sc,
                                     is_last_pruned) == FAIL) {
                  grid_failed = true;
                  break;
                }
              }
            }
          }
          if (grid_failed) {
#ifdef _OPENMP
#pragma omp critical(ppm_cpu_grid_fail)
#endif
            {
              any_fail = 1;
              if (fail_dir < 0) {
                fail_dir = dir;
              }
            }
            break;
          }
        }
        if (EOSType > 0) {
          active_grids[g]->ComputePressure(active_grids[g]->ReturnTime(), pres_grid);
        }
      }
    }
    if (any_fail != 0) {
      ENZO_VFAIL("SolvePPM_DE_Batch (CPU): negative density/energy in sweep dir={}.\n", fail_dir);
    }
    return SUCCESS;
  }

  thread_local std::vector<Real> cpu_pres_buf;
  if (cpu_pres_buf.size() < total_cells) {
    cpu_pres_buf.resize(total_cells);
  }
  Real *pres_all = cpu_pres_buf.data();

  compute_ppm_cpu_initial_pressure(plan, pres_all, nt_max);

  // Allocate reusable thread-local slice task list and diffusion/line scratch buffers.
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

  thread_local std::vector<CpuDiffLineScratch> cpu_diff_tls;
  if (base_sp.ppm_diffusion != 0 && cpu_diff_tls.size() < nt_alloc) {
    cpu_diff_tls.resize(nt_alloc);
  }
  CpuDiffLineScratch *const cpu_diff_ptr =
      (base_sp.ppm_diffusion != 0) ? cpu_diff_tls.data() : nullptr;

  // Execute directional sweeps in cyclic `(ixyz + step) % max_rank` order.
  for (int step = 0; step < max_rank; ++step) {
    const int dir = (ixyz + step) % max_rank;
    if (!plan.any_active_dir[dir]) {
      continue;
    }
    tasks.clear();
    const int t1_axis = (dir + 1) % 3;
    const int t2_axis = (dir + 2) % 3;
    const int prune0 = (can_prune_transverse && step >= 1) ? ixyz : -1;
    const int prune1 = (can_prune_transverse && step >= 2) ? ((ixyz + 1) % max_rank) : -1;
    const bool is_last_pruned = (can_prune_transverse && step == max_rank - 1);
    const bool prune_t1 = (t1_axis == prune0 || t1_axis == prune1);
    const bool prune_t2 = (t2_axis == prune0 || t2_axis == prune1);
    for (int g = 0; g < ng; ++g) {
      if (dir >= h_descs[g].rank || h_descs[g].active[dir] <= 1) {
        continue;
      }
      const int t1_lo = prune_t1 ? h_descs[g].start[t1_axis] : 0;
      const int t1_hi = prune_t1 ? h_descs[g].end[t1_axis] : (h_descs[g].dims[t1_axis] - 1);
      const int t2_lo = prune_t2 ? h_descs[g].start[t2_axis] : 0;
      const int t2_hi = prune_t2 ? h_descs[g].end[t2_axis] : (h_descs[g].dims[t2_axis] - 1);
      const PpmSweepParams g_sp =
          make_grid_sweep_params(base_sp, h_descs[g].dt, h_descs[g].rank, h_descs[g].gravity_on);
      const bool use_strip = can_use_ppm_xstrip(h_descs[g], dir, g_sp);
      if (dir == 1) {
        // For y-sweep (t1=z, t2=x), emit contiguous 16/8/4-wide x-strips when eligible.
        for (int t1 = t1_lo; t1 <= t1_hi; ++t1) {
          int t2 = t2_lo;
          if (use_strip) {
            for (; t2 + 16 <= t2_hi + 1; t2 += 16) {
              tasks.push_back(CpuSliceTask{g, t1, t2, 16});
            }
            if (t2 + 8 <= t2_hi + 1) {
              tasks.push_back(CpuSliceTask{g, t1, t2, 8});
              t2 += 8;
            }
            if (t2 + 4 <= t2_hi + 1) {
              tasks.push_back(CpuSliceTask{g, t1, t2, 4});
              t2 += 4;
            }
          }
          for (; t2 <= t2_hi; ++t2) {
            tasks.push_back(CpuSliceTask{g, t1, t2, 1});
          }
        }
      } else if (use_strip) {
        // For x-sweep (t1=y, t2=z) and z-sweep (t1=x, t2=y), emit 16/8/4-wide strips.
        for (int t2 = t2_lo; t2 <= t2_hi; ++t2) {
          int t1 = t1_lo;
          for (; t1 + 16 <= t1_hi + 1; t1 += 16) {
            tasks.push_back(CpuSliceTask{g, t1, t2, 16});
          }
          if (t1 + 8 <= t1_hi + 1) {
            tasks.push_back(CpuSliceTask{g, t1, t2, 8});
            t1 += 8;
          }
          if (t1 + 4 <= t1_hi + 1) {
            tasks.push_back(CpuSliceTask{g, t1, t2, 4});
            t1 += 4;
          }
          for (; t1 <= t1_hi; ++t1) {
            tasks.push_back(CpuSliceTask{g, t1, t2, 1});
          }
        }
      } else {
        for (int t2 = t2_lo; t2 <= t2_hi; ++t2) {
          for (int t1 = t1_lo; t1 <= t1_hi; ++t1) {
            tasks.push_back(CpuSliceTask{g, t1, t2, 1});
          }
        }
      }
    }
    const std::size_t ntasks = tasks.size();
    const CpuSliceTask *const tasks_ptr = tasks.data();
    const PpmSubgridFaceDesc *const sf_dir_ptr = h_subfaces[dir].data();

    // Snapshot artificial diffusion read-only before launching concurrent pencil updates.
    if (base_sp.ppm_diffusion != 0) {
      precompute_ppm_cpu_sweep_diffusion(plan, tasks_ptr, ntasks, dir, pres_all, diff_all,
                                         cpu_diff_ptr, nt_max);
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
      // Run independent 1D pencils in parallel; aggregate failures after region exit.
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
        int rc = SUCCESS;
        if (tk.width == 16) {
          const int x0 = (dir == 1) ? tk.t2 : tk.t1;
          const int other = (dir == 1) ? tk.t1 : tk.t2;
          rc = cpu_run_ppm_xstrip<16>(gd, cw_ptr, colnum_ptr, pres_all + gd.cell_offset, sf_ptr,
                                      gd.subgrid_count[dir], dir, x0, other, sp, sc,
                                      is_last_pruned);
        } else if (tk.width == 8) {
          const int x0 = (dir == 1) ? tk.t2 : tk.t1;
          const int other = (dir == 1) ? tk.t1 : tk.t2;
          rc = cpu_run_ppm_xstrip<8>(gd, cw_ptr, colnum_ptr, pres_all + gd.cell_offset, sf_ptr,
                                     gd.subgrid_count[dir], dir, x0, other, sp, sc, is_last_pruned);
        } else if (tk.width == 4) {
          const int x0 = (dir == 1) ? tk.t2 : tk.t1;
          const int other = (dir == 1) ? tk.t1 : tk.t2;
          rc = cpu_run_ppm_xstrip<4>(gd, cw_ptr, colnum_ptr, pres_all + gd.cell_offset, sf_ptr,
                                     gd.subgrid_count[dir], dir, x0, other, sp, sc, is_last_pruned);
        } else {
          rc = cpu_run_ppm_line(gd, cw_ptr, colnum_ptr, pres_all + gd.cell_offset, diff_ptr, sf_ptr,
                                gd.subgrid_count[dir], dir, tk.t1, tk.t2, sp, sc, is_last_pruned);
        }
        if (rc == FAIL) {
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

  // Refresh pressure snapshot after sweeps when using non-ideal equations of state.
  if (EOSType > 0) {
    for (int g = 0; g < ng; ++g) {
      active_grids[g]->ComputePressure(active_grids[g]->ReturnTime(),
                                       pres_all + h_descs[g].cell_offset);
    }
  }
  return SUCCESS;
}

// 64-entry associative LRU persistent VRAM cache for geometry-invariant PPM metadata and tile
// plans keyed by (dev, first_grid, ng, ixyz): keeps h_cell_offsets, h_cw_all, h_colnum_all,
// h_subface_elem_offsets, and all 15 active-subbox tile-offset arrays resident in VRAM across
// substeps and sub-batches within the same RebuildHierarchy epoch.
struct PpmStaticMetaCache {
  bool valid = false;
  int dev = -1;
  int ixyz = -1;
  const grid *first_grid = nullptr;
  std::uint64_t last_use = 0;
  int ng = 0;
  std::size_t total_cells = 0;
  int max_rank = 0;
  int max_ncolors = 0;
  int ppm_diffusion = 0;
  int cons_rec = 0;
  int dual_energy = 0;
  bool any_active_dir[MAX_DIMENSION] = {};
  bool can_prune_transverse = false;
  bool all_unif_dir_arr[MAX_DIMENSION] = {};
  std::size_t total_face_elems[MAX_DIMENSION] = {};
  void *d_static = nullptr;
  std::size_t static_bytes = 0;
  std::size_t *d_offs = nullptr;
  Real *d_cw = nullptr;
  int *d_colnum = nullptr;
  std::size_t *d_subface_offs[MAX_DIMENSION] = {};
  const std::int32_t *d_tiles[15] = {};
  std::int32_t tile_ntiles[15] = {};
  std::vector<int> grid_geom;  // per grid: dims[3], start[3], end[3], uniform_dx[3]
  std::vector<Real> cw_all;
  std::vector<int> colnum_all;
  std::vector<int> subface_extents[MAX_DIMENSION];  // per subface: fistart, fiend, fjstart, fjend
};

constexpr int kPpmStaticCacheSlots = 64;
static PpmStaticMetaCache g_ppm_static_cache[kPpmStaticCacheSlots];
static std::uint64_t g_ppm_static_lru_clock = 0;

// Persistent grow-only pinned host + device staging buffer for per-call dynamic PPM
// metadata (descs, err, fb, base_sp, subfaces) on static-cache hits, eliminating per-call
// StagingPack host/device pool alloc/free mutex locks across 8k+ substeps.
struct PpmDynamicMetaBuf {
  int dev = -1;
  std::size_t cap_bytes = 0;
  void *h_buf = nullptr;
  void *d_buf = nullptr;
  // Intentionally no static-destructor device_pool free at process exit.
};

void stage_ppm_dynamic_meta_persistent(const PpmBatchHostPlan &plan, PpmGpuDeviceContext &ctx) {
  static PpmDynamicMetaBuf s_dyn;
  const auto &h_descs = plan.h_descs;
  const auto &h_subfaces = plan.h_subfaces;
  const enzo::ppm::PpmSweepParams &base_sp = plan.base_sp;

  std::size_t off = 0;
  const std::size_t o_descs = off;
  const std::size_t b_descs = h_descs.size() * sizeof(enzo::ppm::PpmGridDesc);
  off = enzo::staging::align128(off + b_descs);

  const std::size_t o_err = off;
  off = enzo::staging::align128(off + sizeof(std::int32_t));

  const std::size_t o_fb = off;
  off = enzo::staging::align128(off + sizeof(std::int32_t));

  const std::size_t o_sp = off;
  off = enzo::staging::align128(off + sizeof(enzo::ppm::PpmSweepParams));

  std::size_t o_sf[MAX_DIMENSION] = {0, 0, 0};
  std::size_t b_sf[MAX_DIMENSION] = {0, 0, 0};
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    if (!h_subfaces[d].empty()) {
      o_sf[d] = off;
      b_sf[d] = h_subfaces[d].size() * sizeof(enzo::ppm::PpmSubgridFaceDesc);
      off = enzo::staging::align128(off + b_sf[d]);
    }
  }
  const std::size_t total_bytes = off;
  const int dev = enzo::target::target_device();
  const bool um = enzo::target::unified_memory_compiled();

  if (s_dyn.dev != dev || s_dyn.cap_bytes < total_bytes) {
    if (s_dyn.d_buf != nullptr && !um && s_dyn.d_buf != s_dyn.h_buf) {
      enzo::device_pool::free_device_slab(s_dyn.d_buf, s_dyn.cap_bytes);
    }
    if (s_dyn.h_buf != nullptr) {
      enzo::device_pool::free_host_slab(s_dyn.h_buf, s_dyn.cap_bytes);
    }
    const std::size_t new_cap =
        enzo::staging::align128(std::max<std::size_t>(total_bytes + total_bytes / 2u, 4096u));
    s_dyn.h_buf = enzo::device_pool::alloc_host_slab(new_cap);
    if (!um && s_dyn.h_buf != nullptr) {
      enzo::device_pool::pin_host_slab(s_dyn.h_buf);
    }
    s_dyn.d_buf = um ? s_dyn.h_buf : enzo::device_pool::alloc_device_slab(new_cap);
    s_dyn.cap_bytes = new_cap;
    s_dyn.dev = dev;
  }

  auto *hb = static_cast<char *>(s_dyn.h_buf);
  if (b_descs > 0) {
    std::memcpy(hb + o_descs, h_descs.data(), b_descs);
  }
  *reinterpret_cast<std::int32_t *>(hb + o_err) = 0;
  *reinterpret_cast<std::int32_t *>(hb + o_fb) = 0;
  std::memcpy(hb + o_sp, &base_sp, sizeof(enzo::ppm::PpmSweepParams));
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    if (b_sf[d] > 0) {
      std::memcpy(hb + o_sf[d], h_subfaces[d].data(), b_sf[d]);
    }
  }
  if (!um) {
    enzo::device_pool::memcpy_h2d(s_dyn.d_buf, s_dyn.h_buf, total_bytes, 0,
                                  enzo::target::FieldGroupIndex::kCount);
  }

  auto *db = static_cast<char *>(s_dyn.d_buf);
  ctx.d_descs = reinterpret_cast<enzo::ppm::PpmGridDesc *>(db + o_descs);
  ctx.d_err_flag = reinterpret_cast<std::int32_t *>(db + o_err);
  ctx.d_fb_flag_base = reinterpret_cast<std::int32_t *>(db + o_fb);
  ctx.h_fb_pinned = reinterpret_cast<std::int32_t *>(hb + o_fb);
  ctx.d_base_sp = reinterpret_cast<enzo::ppm::PpmSweepParams *>(db + o_sp);
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    ctx.d_subfaces[d] =
        (b_sf[d] > 0) ? reinterpret_cast<enzo::ppm::PpmSubgridFaceDesc *>(db + o_sf[d]) : nullptr;
  }
}

// Builds GPU subgrid-face prefix sums, pruned active-subbox tile plans, coalesced metadata H2D
// staging, and pooled 3D hydro/colour workspace allocations.
void prepare_ppm_gpu_device_context(PpmBatchHostPlan &plan, int ixyz, PpmGpuDeviceContext &ctx) {
  using namespace enzo::ppm;
  const PpmSweepParams &base_sp = plan.base_sp;
  auto &h_descs = plan.h_descs;
  auto &h_cell_offsets = plan.h_cell_offsets;
  auto &h_cw_all = plan.h_cw_all;
  auto &h_colnum_all = plan.h_colnum_all;
  auto &h_subfaces = plan.h_subfaces;
  auto &h_subface_elem_offsets = plan.h_subface_elem_offsets;
  const int ng = static_cast<int>(h_descs.size());
  const std::size_t total_cells = plan.total_cells;
  const int max_rank = plan.max_rank;
  const int max_ncolors = plan.max_ncolors;
  const bool *any_active_dir = plan.any_active_dir;

  const int dev = enzo::target::target_device();
  const grid *first_grid = (!plan.active_grids.empty()) ? plan.active_grids[0] : nullptr;
  const bool can_use_static_cache =
      (first_grid != nullptr && ixyz >= 0 && ixyz < MAX_DIMENSION);

  // Check associative LRU persistent VRAM static-plan cache before recomputing tile prefix sums.
  bool static_cache_hit = false;
  int target_slot = -1;
  if (can_use_static_cache) {
    std::uint64_t oldest_use = ~std::uint64_t(0);
    int evict_slot = 0;
    for (int si = 0; si < kPpmStaticCacheSlots; ++si) {
      const PpmStaticMetaCache &cand = g_ppm_static_cache[si];
      if (!cand.valid) {
        evict_slot = si;
        oldest_use = 0;
      } else if (cand.last_use < oldest_use) {
        oldest_use = cand.last_use;
        evict_slot = si;
      }
      if (cand.valid && cand.dev == dev && cand.ixyz == ixyz && cand.first_grid == first_grid &&
          cand.ng == ng && cand.total_cells == total_cells) {
        target_slot = si;
        break;
      }
    }
    if (target_slot < 0) {
      target_slot = evict_slot;
    }

    PpmStaticMetaCache &c = g_ppm_static_cache[target_slot];
    bool hit = (c.valid && c.dev == dev && c.ixyz == ixyz && c.first_grid == first_grid &&
                c.ng == ng && c.total_cells == total_cells && c.max_rank == max_rank &&
                c.max_ncolors == max_ncolors && c.ppm_diffusion == base_sp.ppm_diffusion &&
                c.cons_rec == base_sp.cons_rec && c.dual_energy == base_sp.dual_energy &&
                c.cw_all.size() == h_cw_all.size() && c.colnum_all.size() == h_colnum_all.size());
    for (int d = 0; d < MAX_DIMENSION && hit; ++d) {
      if (c.any_active_dir[d] != any_active_dir[d] ||
          c.subface_extents[d].size() != h_subfaces[d].size() * 4u) {
        hit = false;
      }
    }
    if (hit) {
      for (int g = 0; g < ng; ++g) {
        const PpmGridDesc &gd = h_descs[static_cast<std::size_t>(g)];
        const int *cg = &c.grid_geom[static_cast<std::size_t>(g) * 12u];
        if (cg[0] != gd.dims[0] || cg[1] != gd.dims[1] || cg[2] != gd.dims[2] ||
            cg[3] != gd.start[0] || cg[4] != gd.start[1] || cg[5] != gd.start[2] ||
            cg[6] != gd.end[0] || cg[7] != gd.end[1] || cg[8] != gd.end[2] ||
            cg[9] != gd.uniform_dx[0] || cg[10] != gd.uniform_dx[1] || cg[11] != gd.uniform_dx[2]) {
          hit = false;
          break;
        }
      }
    }
    if (hit) {
      for (int d = 0; d < MAX_DIMENSION && hit; ++d) {
        const auto &sfs = h_subfaces[d];
        const int *ce = c.subface_extents[d].data();
        for (std::size_t s = 0; s < sfs.size(); ++s) {
          if (ce[s * 4u + 0u] != sfs[s].fistart || ce[s * 4u + 1u] != sfs[s].fiend ||
              ce[s * 4u + 2u] != sfs[s].fjstart || ce[s * 4u + 3u] != sfs[s].fjend) {
            hit = false;
            break;
          }
        }
      }
    }
    if (hit && !h_cw_all.empty() &&
        std::memcmp(c.cw_all.data(), h_cw_all.data(), h_cw_all.size() * sizeof(Real)) != 0) {
      hit = false;
    }
    if (hit && !h_colnum_all.empty() &&
        std::memcmp(c.colnum_all.data(), h_colnum_all.data(), h_colnum_all.size() * sizeof(int)) !=
            0) {
      hit = false;
    }

    if (hit) {
      static_cache_hit = true;
      c.last_use = ++g_ppm_static_lru_clock;
      ctx.can_prune_transverse = c.can_prune_transverse;
      for (int d = 0; d < MAX_DIMENSION; ++d) {
        ctx.all_unif_dir_arr[d] = c.all_unif_dir_arr[d];
        ctx.total_face_elems[d] = c.total_face_elems[d];
        ctx.d_subface_offs[d] = c.d_subface_offs[d];
      }
      ctx.d_offs = c.d_offs;
      ctx.d_cw = c.d_cw;
      ctx.d_colnum = c.d_colnum;
      int ti = 0;
      ctx.tiles.for_each_slot(max_rank, [&](PpmTileSlot &slot) {
        slot.dev = c.d_tiles[ti];
        slot.cached_ntiles = c.tile_ntiles[ti];
        ++ti;
      });

      // Stage ONLY the dynamic slices (descs, err, fb, base_sp, subfaces) in 1 pinned H2D.
      stage_ppm_dynamic_meta_persistent(plan, ctx);
    }
  }

  if (!static_cache_hit) {
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      ctx.total_face_elems[d] = 0;
      h_subface_elem_offsets[d].reserve(h_subfaces[d].size() + 1);
      h_subface_elem_offsets[d].push_back(0);
      for (const PpmSubgridFaceDesc &fd : h_subfaces[d]) {
        const std::size_t nfi = static_cast<std::size_t>(fd.fiend - fd.fistart + 1);
        const std::size_t nfj = static_cast<std::size_t>(fd.fjend - fd.fjstart + 1);
        ctx.total_face_elems[d] += nfi * nfj;
        h_subface_elem_offsets[d].push_back(ctx.total_face_elems[d]);
      }
    }

    ctx.can_prune_transverse = (base_sp.ppm_diffusion == 0 && ng > 1);
    for (int d = 0; d < max_rank; ++d) {
      ctx.all_unif_dir_arr[d] = true;
      for (int g = 0; g < ng; ++g) {
        if (h_descs[static_cast<std::size_t>(g)].uniform_dx[d] == 0) {
          ctx.all_unif_dir_arr[d] = false;
          break;
        }
      }
    }

    auto fill_box_toffs = [&](std::vector<std::int32_t> &out, int dir, int prune0, int prune1,
                              int lo_off, int hi_off, std::int32_t kTile) {
      out.clear();
      out.reserve(static_cast<std::size_t>(ng) + 1);
      out.push_back(0);
      for (int g = 0; g < ng; ++g) {
        const PpmSubBox b =
            ppm_sweep_subbox(h_descs[static_cast<std::size_t>(g)], dir, prune0, prune1, lo_off,
                             hi_off);
        enzo::batch::append_tile_offset(out, b.sz[0] * b.sz[1] * b.sz[2], kTile);
      }
    };
    for (int step = 0; step < max_rank; ++step) {
      const int dir = (ixyz + step) % max_rank;
      if (!any_active_dir[dir]) {
        continue;
      }
      const int prune0 = (ctx.can_prune_transverse && step >= 1) ? ixyz : -1;
      const int prune1 = (ctx.can_prune_transverse && step >= 2) ? ((ixyz + 1) % max_rank) : -1;
      const bool is_last_pruned = (ctx.can_prune_transverse && step == max_rank - 1);
      if (base_sp.cons_rec == 0 && ctx.all_unif_dir_arr[dir]) {
        fill_box_toffs(ctx.tiles.pad1_256[step].host, dir, prune0, prune1, -1, 1, 256);
      }
      fill_box_toffs(ctx.tiles.iface_128[step].host, dir, prune0, prune1, 0, 1, 128);
      if (max_ncolors > 0 && ctx.all_unif_dir_arr[dir]) {
        fill_box_toffs(ctx.tiles.iface_256[step].host, dir, prune0, prune1, 0, 1, 256);
      }
      fill_box_toffs(ctx.tiles.s5_128[step].host, dir, prune0, prune1, is_last_pruned ? 0 : -3,
                     is_last_pruned ? 0 : 3, 128);
      if (base_sp.dual_energy == 1) {
        fill_box_toffs(ctx.tiles.s6_256[step].host, dir, prune0, prune1, is_last_pruned ? 0 : -3,
                       is_last_pruned ? 0 : 3, 128);
      }
    }

    if (can_use_static_cache) {
      // Pack geometry-invariant slices into persistent VRAM slab (<= 64 MiB cap) for future hits.
      enzo::staging::StagingPack spack;
      const auto sl_offs = spack.reserve(h_cell_offsets);
      const auto sl_cw = spack.reserve(h_cw_all);
      const auto sl_col = spack.reserve<int>(enzo::max<std::size_t>(h_colnum_all.size(), 1));
      enzo::staging::Slice<std::size_t> sl_sfo[MAX_DIMENSION];
      for (int d = 0; d < MAX_DIMENSION; ++d) {
        if (!h_subfaces[d].empty()) {
          sl_sfo[d] = spack.reserve(h_subface_elem_offsets[d]);
        }
      }
      ctx.tiles.for_each_slot(max_rank, [&](PpmTileSlot &slot) { slot.reserve(spack); });
      const std::size_t sbytes = spack.total_bytes();
      if (sbytes > 0 && sbytes <= std::size_t(64) * 1024u * 1024u) {
        spack.allocate();
        spack.copy_in(sl_offs, h_cell_offsets);
        spack.copy_in(sl_cw, h_cw_all);
        if (!h_colnum_all.empty()) {
          spack.copy_in(sl_col, h_colnum_all);
        } else {
          spack.zero_in(sl_col);
        }
        for (int d = 0; d < MAX_DIMENSION; ++d) {
          if (!sl_sfo[d].empty()) {
            spack.copy_in(sl_sfo[d], h_subface_elem_offsets[d]);
          }
        }
        ctx.tiles.for_each_slot(max_rank, [&](PpmTileSlot &slot) { slot.copy_in(spack); });

        PpmStaticMetaCache &c = g_ppm_static_cache[target_slot];
        if (c.d_static != nullptr) {
          enzo::device_pool::free_device_slab(c.d_static, c.static_bytes);
        }
        void *d_stat = enzo::device_pool::alloc_device_slab(sbytes);
        if (enzo::target::unified_memory_compiled()) {
          std::memcpy(d_stat, spack.host_base(), sbytes);
        } else {
          enzo::device_pool::memcpy_h2d(d_stat, spack.host_base(), sbytes, 0,
                                        enzo::target::FieldGroupIndex::kCount);
        }
        auto *sb = static_cast<char *>(d_stat);
        c.valid = true;
        c.dev = dev;
        c.ixyz = ixyz;
        c.first_grid = first_grid;
        c.last_use = ++g_ppm_static_lru_clock;
        c.ng = ng;
        c.total_cells = total_cells;
        c.max_rank = max_rank;
        c.max_ncolors = max_ncolors;
        c.ppm_diffusion = base_sp.ppm_diffusion;
        c.cons_rec = base_sp.cons_rec;
        c.dual_energy = base_sp.dual_energy;
        c.can_prune_transverse = ctx.can_prune_transverse;
        c.d_static = d_stat;
        c.static_bytes = sbytes;
        c.d_offs = reinterpret_cast<std::size_t *>(sb + sl_offs.offset);
        c.d_cw = reinterpret_cast<Real *>(sb + sl_cw.offset);
        c.d_colnum = reinterpret_cast<int *>(sb + sl_col.offset);
        for (int d = 0; d < MAX_DIMENSION; ++d) {
          c.any_active_dir[d] = any_active_dir[d];
          c.all_unif_dir_arr[d] = ctx.all_unif_dir_arr[d];
          c.total_face_elems[d] = ctx.total_face_elems[d];
          c.d_subface_offs[d] =
              sl_sfo[d].empty() ? nullptr : reinterpret_cast<std::size_t *>(sb + sl_sfo[d].offset);
          c.subface_extents[d].resize(h_subfaces[d].size() * 4u);
          for (std::size_t s = 0; s < h_subfaces[d].size(); ++s) {
            c.subface_extents[d][s * 4u + 0u] = h_subfaces[d][s].fistart;
            c.subface_extents[d][s * 4u + 1u] = h_subfaces[d][s].fiend;
            c.subface_extents[d][s * 4u + 2u] = h_subfaces[d][s].fjstart;
            c.subface_extents[d][s * 4u + 3u] = h_subfaces[d][s].fjend;
          }
        }
        c.grid_geom.resize(static_cast<std::size_t>(ng) * 12u);
        for (int g = 0; g < ng; ++g) {
          const PpmGridDesc &gd = h_descs[static_cast<std::size_t>(g)];
          int *cg = &c.grid_geom[static_cast<std::size_t>(g) * 12u];
          cg[0] = gd.dims[0];
          cg[1] = gd.dims[1];
          cg[2] = gd.dims[2];
          cg[3] = gd.start[0];
          cg[4] = gd.start[1];
          cg[5] = gd.start[2];
          cg[6] = gd.end[0];
          cg[7] = gd.end[1];
          cg[8] = gd.end[2];
          cg[9] = gd.uniform_dx[0];
          cg[10] = gd.uniform_dx[1];
          cg[11] = gd.uniform_dx[2];
        }
        c.cw_all = h_cw_all;
        c.colnum_all = h_colnum_all;
        int ti = 0;
        ctx.tiles.for_each_slot(max_rank, [&](PpmTileSlot &slot) {
          c.d_tiles[ti] =
              slot.slice.empty() ? nullptr : reinterpret_cast<const std::int32_t *>(sb + slot.slice.offset);
          c.tile_ntiles[ti] = slot.host.empty() ? 0 : slot.host.back();
          slot.dev = c.d_tiles[ti];
          slot.cached_ntiles = c.tile_ntiles[ti];
          ++ti;
        });

        ctx.d_offs = c.d_offs;
        ctx.d_cw = c.d_cw;
        ctx.d_colnum = c.d_colnum;
        for (int d = 0; d < MAX_DIMENSION; ++d) {
          ctx.d_subface_offs[d] = c.d_subface_offs[d];
        }

        // Upload dynamic slices (descs, err, fb, base_sp, subfaces) via persistent pinned buffer.
        stage_ppm_dynamic_meta_persistent(plan, ctx);
        static_cache_hit = true;
      }
    }

    if (!static_cache_hit) {
      /* Fallback: single packed pooled device metadata buffer when static cache ineligible. */
      auto &meta_pack = ctx.meta_pack;
      const auto sl_descs = meta_pack.reserve(h_descs);
      const auto sl_offs = meta_pack.reserve(h_cell_offsets);
      const auto sl_cw = meta_pack.reserve(h_cw_all);
      const auto sl_col = meta_pack.reserve<int>(enzo::max<std::size_t>(h_colnum_all.size(), 1));
      ctx.sl_err = meta_pack.reserve<std::int32_t>(1);
      ctx.sl_fb = meta_pack.reserve<std::int32_t>(1);
      const auto sl_sp = meta_pack.reserve<PpmSweepParams>(1);
      enzo::staging::Slice<PpmSubgridFaceDesc> sl_sf[MAX_DIMENSION];
      enzo::staging::Slice<std::size_t> sl_sfo[MAX_DIMENSION];
      for (int d = 0; d < MAX_DIMENSION; ++d) {
        if (!h_subfaces[d].empty()) {
          sl_sf[d] = meta_pack.reserve(h_subfaces[d]);
          sl_sfo[d] = meta_pack.reserve(h_subface_elem_offsets[d]);
        }
      }
      ctx.tiles.for_each_slot(max_rank, [&](PpmTileSlot &slot) { slot.reserve(meta_pack); });
      meta_pack.allocate();
      meta_pack.copy_in(sl_descs, h_descs);
      meta_pack.copy_in(sl_offs, h_cell_offsets);
      meta_pack.copy_in(sl_cw, h_cw_all);
      if (!h_colnum_all.empty()) {
        meta_pack.copy_in(sl_col, h_colnum_all);
      } else {
        meta_pack.zero_in(sl_col);
      }
      meta_pack.zero_in(ctx.sl_err);
      meta_pack.zero_in(ctx.sl_fb);
      meta_pack.copy_in_scalar(sl_sp, base_sp);
      for (int d = 0; d < MAX_DIMENSION; ++d) {
        if (!sl_sf[d].empty()) {
          meta_pack.copy_in(sl_sf[d], h_subfaces[d]);
          meta_pack.copy_in(sl_sfo[d], h_subface_elem_offsets[d]);
        }
      }
      ctx.tiles.for_each_slot(max_rank, [&](PpmTileSlot &slot) { slot.copy_in(meta_pack); });
      meta_pack.upload(0, enzo::target::FieldGroupIndex::kCount);

      ctx.d_descs = meta_pack.device_ptr(sl_descs);
      ctx.d_offs = meta_pack.device_ptr(sl_offs);
      ctx.d_cw = meta_pack.device_ptr(sl_cw);
      ctx.d_colnum = meta_pack.device_ptr(sl_col);
      ctx.d_err_flag = meta_pack.device_ptr(ctx.sl_err);
      ctx.d_fb_flag_base = meta_pack.device_ptr(ctx.sl_fb);
      ctx.d_base_sp = meta_pack.device_ptr(sl_sp);
      for (int d = 0; d < MAX_DIMENSION; ++d) {
        if (!sl_sf[d].empty()) {
          ctx.d_subfaces[d] = meta_pack.device_ptr(sl_sf[d]);
          ctx.d_subface_offs[d] = meta_pack.device_ptr(sl_sfo[d]);
        }
      }
      ctx.tiles.for_each_slot(max_rank, [&](PpmTileSlot &slot) { slot.bind(meta_pack); });
    }
  }

  /* Single pooled 3D workspace slab + optional batched colour workspace */
  ctx.ws_bytes = kWsTotalFields * total_cells * sizeof(Real);
  ctx.d_ws = static_cast<Real *>(enzo::device_pool::alloc_device_slab(ctx.ws_bytes));

  if (max_ncolors > 0) {
    constexpr std::size_t kMaxColWsBytes = std::size_t(2048) * 1024u * 1024u;
    const std::size_t bytes_per_color = enzo::max<std::size_t>(total_cells, 1) * sizeof(Real);
    const int mem_chunk = enzo::max<int>(4, static_cast<int>(kMaxColWsBytes / bytes_per_color));
    ctx.color_chunk = enzo::min<int>(max_ncolors, mem_chunk);
    if (max_ncolors > 4) {
      ctx.col_ws_bytes = static_cast<std::size_t>(ctx.color_chunk) * bytes_per_color;
      ctx.d_col_ws = static_cast<Real *>(enzo::device_pool::alloc_device_slab(ctx.col_ws_bytes));
    }
    ctx.fuse_col_post = (ctx.color_chunk == max_ncolors);
  }
}

// Returns pooled 3D hydro and optional passive-colour device workspace slabs to
// `enzo::device_pool` and clears their pointers and tracked byte sizes.
void release_ppm_gpu_workspaces(PpmGpuDeviceContext &ctx) noexcept {
  if (ctx.d_col_ws != nullptr) {
    enzo::device_pool::free_device_slab(ctx.d_col_ws, ctx.col_ws_bytes);
    ctx.d_col_ws = nullptr;
    ctx.col_ws_bytes = 0;
  }
  if (ctx.d_ws != nullptr) {
    enzo::device_pool::free_device_slab(ctx.d_ws, ctx.ws_bytes);
    ctx.d_ws = nullptr;
    ctx.ws_bytes = 0;
  }
}

// GPU Kernel 0: Computes initial 3D pressure once into `kWsPres` (read-only across all sweeps).
void launch_ppm_gpu_initial_pressure(const PpmBatchHostPlan &plan, PpmGpuDeviceContext &ctx) {
  using namespace enzo::ppm;
  const int ng = static_cast<int>(plan.h_descs.size());
  const std::size_t total_cells = plan.total_cells;
  PpmGridDesc *d_descs = ctx.d_descs;
  std::size_t *d_offs = ctx.d_offs;
  Real *d_ws = ctx.d_ws;
  const int prob_type = plan.base_sp.problem_type;
  const int self_grav = plan.base_sp.self_gravity;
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
}

// GPU Sweep Stage 1: `calcdiss` flattening and artificial diffusion (`kWsFlat`, `kWsDiff`).
void launch_ppm_gpu_stage1_dissipation(const PpmBatchHostPlan &plan, PpmGpuDeviceContext &ctx,
                                       int dir) {
  using namespace enzo::ppm;
  const PpmSweepParams &base_sp = plan.base_sp;
  if (base_sp.ppm_flattening == 0 && base_sp.ppm_diffusion == 0) {
    return;
  }
  const int ng = static_cast<int>(plan.h_descs.size());
  const std::size_t total_cells = plan.total_cells;
  PpmGridDesc *d_descs = ctx.d_descs;
  std::size_t *d_offs = ctx.d_offs;
  Real *d_cw = ctx.d_cw;
  Real *d_ws = ctx.d_ws;
  PpmSweepParams *d_base_sp = ctx.d_base_sp;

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
      // Resolve longitudinal stencil neighbors and pressure-gradient sign for `calcdiss`.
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

      // Evaluate `flattemp`, `sigma`, `kappa`, and optional mode-2 `difftemp2` term.
      const PpmFlatTempOut ft = ppm_calcdiss_flattemp_cell(
          load_field_safe(bslab, fstride, gd.fb.dens, cm2),
          load_field_safe(bslab, fstride, gd.fb.dens, cp2),
          load_field_safe(bslab, fstride, gd.fb.dens, c_ism),
          load_field_safe(bslab, fstride, gd.fb.dens, c_isp), pm2, pm1, pp1, pp2, p_is_v,
          pres_g[c_isp], load_field_safe(bslab, fstride, gd.fb.te, cm2),
          load_field_safe(bslab, fstride, gd.fb.te, cm1),
          load_field_safe(bslab, fstride, gd.fb.te, cp1),
          load_field_safe(bslab, fstride, gd.fb.te, cp2), load_field_safe(bslab, fstride, u_f, cm1),
          load_field_safe(bslab, fstride, u_f, cp1), load_field_safe(bslab, fstride, u_f, c_ism),
          load_field_safe(bslab, fstride, u_f, c_isp), bsp.gamma, bsp.tiny_val, bsp.ppm_flattening,
          bsp.ppm_diffusion);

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

    // Finalize upwind flattening weight `flat_v` over `[is-1, ie+1]` (0 elsewhere).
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

    // Finalize interface diffusion coefficient (mode 1 direct, mode 2 pressure-capped).
    Real diff_v = Real(0.0);
    if (bsp.ppm_diffusion == 1 && i_s >= is && i_s <= ie + 1) {
      const int u_f = dir_vel_field(gd.fb, dir, 0);
      const int v_f = dir_vel_field(gd.fb, dir, 1);
      const int w_f = dir_vel_field(gd.fb, dir, 2);
      const bool v_on = dir_vel_active(gd.rank, dir, 1) && (v_f >= 0);
      const bool w_on = dir_vel_active(gd.rank, dir, 2) && (w_f >= 0);
      diff_v = compute_calcdiss_diff1(gd, d_cw, dir, ix, iy, iz, cell, cell - s_dir, u_f, v_f, w_f,
                                      v_on, w_on);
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

// GPU Sweep Stage 2: Parabolic reconstruction (12 parabola fields into `kWsP0..kWsP11`).
void launch_ppm_gpu_stage2_reconstruction(const PpmBatchHostPlan &plan, PpmGpuDeviceContext &ctx,
                                          int step, int dir, int prune0, int prune1) {
  using namespace enzo::ppm;
  const PpmSweepParams &base_sp = plan.base_sp;
  const int ng = static_cast<int>(plan.h_descs.size());
  const std::size_t total_cells = plan.total_cells;
  const bool all_unif_dir = ctx.all_unif_dir_arr[dir];
  PpmGridDesc *d_descs = ctx.d_descs;
  std::size_t *d_offs = ctx.d_offs;
  Real *d_cw = ctx.d_cw;
  Real *d_ws = ctx.d_ws;
  PpmSweepParams *d_base_sp = ctx.d_base_sp;
  PpmSweepTilePlan &tiles = ctx.tiles;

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
      // Load longitudinal neighbors and mesh interpolation weights for characteristic slopes.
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
      // Project primitive slopes into characteristic basis and stash in `kWsDf..kWsWf`.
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
      // Resolve mesh coefficients `ic0`/`icp` and flattening weight for Pass 2b.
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
          (gd.uniform_dx[dir] != 0) ? ic0
                                    : ppm_compute_interp_coeff(dx_s[i_s - 1], dx_s[i_s],
                                                               dx_s[i_s + 1], dx_s[i_s + 2], gd.dt);
      const Real fv = (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + idx] : Real(0.0);

      // Read characteristic slopes from `kWsDf..kWsWf` and steepen density contact.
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
      // Enforce monotonicity/flattening on density parabola before packing `out`.
      PpmHydroParabolas out{};
      const PpmParabolaLR dp_lr =
          ppm_mono_flat_check(d_m1, d_0, d_p1, dl_v, dr_v, bsp.ppm_flattening, fv);
      out.dl = dp_lr.ql;
      out.dr = dp_lr.qr;

      // Reconstruct pressure and velocity parabola edges from characteristic slopes.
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

      // Reconstruct internal energy `ge` primitively under dual energy and scatter all 12.
      if (bsp.dual_energy == 1 && gd.fb.ge >= 0) {
        const int dx_m3_i = (i_s >= 3) ? (i_s - 3) : 0;
        const PpmInterpCoeff icm = (gd.uniform_dx[dir] != 0)
                                       ? ic0
                                       : ppm_compute_interp_coeff(dx_s[dx_m3_i], dx_s[i_s - 2],
                                                                  dx_s[i_s - 1], dx_s[i_s], gd.dt);
        const PpmParabolaLR gep =
            reconstruct_prim_parabola(load_field_safe(bslab, fstride, gd.fb.ge, cm2),
                                      load_field_safe(bslab, fstride, gd.fb.ge, cm1),
                                      load_field_safe(bslab, fstride, gd.fb.ge, cell),
                                      load_field_safe(bslab, fstride, gd.fb.ge, cp1),
                                      load_field_safe(bslab, fstride, gd.fb.ge, cp2), icm, ic0, icp,
                                      0, Real(0.0), bsp.ppm_flattening, fv);
        out.gel = gep.ql;
        out.ger = gep.qr;
      }
      store_parabolas(d_ws, total_cells, idx, out);
    }
  } else if (all_unif_dir) {
    /* Single-source uniform-grid primitive reconstruction specialized on clean limiters. */
    const std::int32_t ntiles_s2 = tiles.pad1_256[step].ntiles();
    auto launch_s2_uniform = [&](auto clean_tag) {
      constexpr bool kClean = decltype(clean_tag)::value;
      constexpr std::int32_t kRegCapS2 = kClean ? 768 : 256;
      enzo::batch::for_each_tile_offsets_batch<256, 256, kRegCapS2>(
          tiles.pad1_256[step].dev, static_cast<std::size_t>(ng), ntiles_s2,
          [=](std::int32_t g, std::int32_t elem) noexcept {
            const PpmGridDesc &gd = d_descs[g];
            const PpmSubBox b = ppm_sweep_subbox(gd, dir, prune0, prune1, -1, 1);
            int ix, iy, iz;
            if (!ppm_unpack_subbox(b, elem, ix, iy, iz)) {
              return;
            }
            // Compute cell indices, velocity field indices, and active transverse flags.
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

            // Omit flattening/steepening branches at compile time when `kClean` is true.
            const std::size_t cm2 = cell - 2 * s_dir;
            const std::size_t cm1 = cell - s_dir;
            const std::size_t cp1 = cell + s_dir;
            const std::size_t cp2 = cell + 2 * s_dir;
            const Real fv = (!kClean && bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + idx]
                                                                 : Real(0.0);
            const int flat_flag = kClean ? 0 : bsp.ppm_flattening;
            const int steep_flag = kClean ? 0 : bsp.ppm_steepening;

            const Real d_m2 = load_field_safe(bslab, fstride, gd.fb.dens, cm2);
            const Real d_m1 = load_field_safe(bslab, fstride, gd.fb.dens, cm1);
            const Real d_0 = load_field_safe(bslab, fstride, gd.fb.dens, cell);
            const Real d_p1 = load_field_safe(bslab, fstride, gd.fb.dens, cp1);
            const Real d_p2 = load_field_safe(bslab, fstride, gd.fb.dens, cp2);
            Real stv = Real(0.0);
            if constexpr (!kClean) {
              if (bsp.ppm_steepening != 0) {
                const Real dx0 = d_cw[gd_cw_offset(gd, dir)];
                stv = ppm_steepen_coeff(d_m2, d_m1, d_0, d_p1, d_p2, pres_g[cm1], pres_g[cp1], dx0,
                                        dx0, dx0, dx0, dx0, bsp.gamma, bsp.tiny_val);
              }
            }

            // Reconstruct density, pressure, and velocities and store directly to d_ws
            // to keep live register pressure <= 80 regs/thread (+50% SM occupancy on sm_90).
            const PpmParabolaLR dp_lr = reconstruct_prim_parabola_uniform(
                d_m2, d_m1, d_0, d_p1, d_p2, steep_flag, stv, flat_flag, fv);
            d_ws[kWsP0 * total_cells + idx] = dp_lr.ql;
            d_ws[kWsP1 * total_cells + idx] = dp_lr.qr;

            const PpmParabolaLR pp_lr = reconstruct_prim_parabola_uniform(
                pres_g[cm2], pres_g[cm1], pres_g[cell], pres_g[cp1], pres_g[cp2], 0, Real(0.0),
                flat_flag, fv);
            d_ws[kWsP2 * total_cells + idx] = pp_lr.ql;
            d_ws[kWsP3 * total_cells + idx] = pp_lr.qr;

            const PpmParabolaLR up_lr = reconstruct_prim_parabola_uniform(
                load_field_safe(bslab, fstride, u_f, cm2),
                load_field_safe(bslab, fstride, u_f, cm1),
                load_field_safe(bslab, fstride, u_f, cell),
                load_field_safe(bslab, fstride, u_f, cp1),
                load_field_safe(bslab, fstride, u_f, cp2), 0, Real(0.0), flat_flag, fv);
            d_ws[kWsP4 * total_cells + idx] = up_lr.ql;
            d_ws[kWsP5 * total_cells + idx] = up_lr.qr;

            // Reconstruct active transverse velocities `v` and `w`.
            if (v_on) {
              const PpmParabolaLR vp_lr = reconstruct_prim_parabola_uniform(
                  load_field_safe(bslab, fstride, v_f, cm2),
                  load_field_safe(bslab, fstride, v_f, cm1),
                  load_field_safe(bslab, fstride, v_f, cell),
                  load_field_safe(bslab, fstride, v_f, cp1),
                  load_field_safe(bslab, fstride, v_f, cp2), 0, Real(0.0), flat_flag, fv);
              d_ws[kWsP6 * total_cells + idx] = vp_lr.ql;
              d_ws[kWsP7 * total_cells + idx] = vp_lr.qr;
            } else {
              d_ws[kWsP6 * total_cells + idx] = Real(0.0);
              d_ws[kWsP7 * total_cells + idx] = Real(0.0);
            }
            if (w_on) {
              const PpmParabolaLR wp_lr = reconstruct_prim_parabola_uniform(
                  load_field_safe(bslab, fstride, w_f, cm2),
                  load_field_safe(bslab, fstride, w_f, cm1),
                  load_field_safe(bslab, fstride, w_f, cell),
                  load_field_safe(bslab, fstride, w_f, cp1),
                  load_field_safe(bslab, fstride, w_f, cp2), 0, Real(0.0), flat_flag, fv);
              d_ws[kWsP8 * total_cells + idx] = wp_lr.ql;
              d_ws[kWsP9 * total_cells + idx] = wp_lr.qr;
            } else {
              d_ws[kWsP8 * total_cells + idx] = Real(0.0);
              d_ws[kWsP9 * total_cells + idx] = Real(0.0);
            }
            // Reconstruct dual-energy `ge` parabola directly into `kWsP10..kWsP11`.
            if (bsp.dual_energy == 1 && gd.fb.ge >= 0) {
              const PpmParabolaLR gep = reconstruct_prim_parabola_uniform(
                  load_field_safe(bslab, fstride, gd.fb.ge, cm2),
                  load_field_safe(bslab, fstride, gd.fb.ge, cm1),
                  load_field_safe(bslab, fstride, gd.fb.ge, cell),
                  load_field_safe(bslab, fstride, gd.fb.ge, cp1),
                  load_field_safe(bslab, fstride, gd.fb.ge, cp2), 0, Real(0.0), flat_flag, fv);
              d_ws[kWsP10 * total_cells + idx] = gep.ql;
              d_ws[kWsP11 * total_cells + idx] = gep.qr;
            } else {
              d_ws[kWsP10 * total_cells + idx] = Real(0.0);
              d_ws[kWsP11 * total_cells + idx] = Real(0.0);
            }
          });
    };
    if (base_sp.ppm_steepening == 0 && base_sp.ppm_flattening == 0) {
      launch_s2_uniform(std::true_type{});
    } else {
      launch_s2_uniform(std::false_type{});
    }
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
      // Load field bases and active transverse velocity masks for general primitive pass.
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

      // Compute triplet of mesh interpolation coefficients and contact steepening factor.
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
                  : ppm_compute_interp_coeff(dx_s[i_s - 1], dx_s[i_s], dx_s[i_s + 1], dx_s[i_s + 2],
                                             gd.dt);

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

      // Reconstruct density (steepened), pressure, and normal velocity parabolas.
      PpmHydroParabolas out{};
      const PpmParabolaLR dp_lr =
          reconstruct_prim_parabola(d_m2, d_m1, d_0, d_p1, d_p2, icm, ic0, icp, bsp.ppm_steepening,
                                    stv, bsp.ppm_flattening, fv);
      out.dl = dp_lr.ql;
      out.dr = dp_lr.qr;

      const PpmParabolaLR pp_lr = reconstruct_prim_parabola(pres_g[cm2], pres_g[cm1], pres_g[cell],
                                                            pres_g[cp1], pres_g[cp2], icm, ic0, icp,
                                                            0, Real(0.0), bsp.ppm_flattening, fv);
      out.pl = pp_lr.ql;
      out.pr = pp_lr.qr;

      const PpmParabolaLR up_lr = reconstruct_prim_parabola(
          load_field_safe(bslab, fstride, u_f, cm2), load_field_safe(bslab, fstride, u_f, cm1),
          load_field_safe(bslab, fstride, u_f, cell), load_field_safe(bslab, fstride, u_f, cp1),
          load_field_safe(bslab, fstride, u_f, cp2), icm, ic0, icp, 0, Real(0.0),
          bsp.ppm_flattening, fv);
      out.ul = up_lr.ql;
      out.ur = up_lr.qr;

      // Reconstruct active transverse velocity parabolas.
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
      // Reconstruct dual-energy `ge` parabola and write all 12 slots to `d_ws`.
      if (bsp.dual_energy == 1 && gd.fb.ge >= 0) {
        const PpmParabolaLR gep =
            reconstruct_prim_parabola(load_field_safe(bslab, fstride, gd.fb.ge, cm2),
                                      load_field_safe(bslab, fstride, gd.fb.ge, cm1),
                                      load_field_safe(bslab, fstride, gd.fb.ge, cell),
                                      load_field_safe(bslab, fstride, gd.fb.ge, cp1),
                                      load_field_safe(bslab, fstride, gd.fb.ge, cp2), icm, ic0, icp,
                                      0, Real(0.0), bsp.ppm_flattening, fv);
        out.gel = gep.ql;
        out.ger = gep.qr;
      }
      store_parabolas(d_ws, total_cells, idx, out);
    }
  }
}

// GPU Sweep Stage 3 & 3b: Interface states, specialized Riemann solver, and race-free HLL fallback.
// Returns true if the HLL fallback pass triggered on this directional sweep.
bool launch_ppm_gpu_stage3_riemann_and_fallback(const PpmBatchHostPlan &plan,
                                                PpmGpuDeviceContext &ctx, int step, int dir,
                                                int prune0, int prune1,
                                                bool &deferred_fb_to_stage4_out,
                                                bool &post_s4_fb_fixup_out) {
  deferred_fb_to_stage4_out = false;
  post_s4_fb_fixup_out = false;
  using namespace enzo::ppm;
  const PpmSweepParams &base_sp = plan.base_sp;
  const int ng = static_cast<int>(plan.h_descs.size());
  const std::size_t total_cells = plan.total_cells;
  PpmGridDesc *d_descs = ctx.d_descs;
  Real *d_cw = ctx.d_cw;
  Real *d_ws = ctx.d_ws;
  PpmSweepParams *d_base_sp = ctx.d_base_sp;
  std::int32_t *d_fb_flag_base = ctx.d_fb_flag_base;
  PpmSweepTilePlan &tiles = ctx.tiles;
  enzo::staging::StagingPack &meta_pack = ctx.meta_pack;
  const auto sl_fb = ctx.sl_fb;

  // Specialize kernel template on Riemann solver to trim dead branches and register pressure.
  const bool do_fb_stage =
      (base_sp.riemann_fallback != 0 && base_sp.riemann_solver != kPpmRiemannHLL);
  std::int32_t *d_fb_flag = do_fb_stage ? d_fb_flag_base : nullptr;
  const std::int32_t ntiles_s3 = tiles.iface_128[step].ntiles();
  auto launch_stage3 = [&](auto riemann_tag) {
    constexpr int kRiemann = decltype(riemann_tag)::value;
    enzo::batch::for_each_tile_offsets_batch<128>(
        tiles.iface_128[step].dev, static_cast<std::size_t>(ng), ntiles_s3,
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
          eval_interface_riemann_device<kRiemann>(gd, *d_base_sp, d_cw, d_ws, total_cells, idx,
                                                  cell, dir, i_s, is, s_dir, false, do_fb_stage,
                                                  d_fb_flag);
        });
  };
  // Dispatch compile-time specialized primary Riemann kernel (fallback flag set atomically).
  if (base_sp.riemann_solver == kPpmRiemannTwoShock) {
    launch_stage3(std::integral_constant<int, kPpmRiemannTwoShock>{});
  } else if (base_sp.riemann_solver == kPpmRiemannHLLC) {
    launch_stage3(std::integral_constant<int, kPpmRiemannHLLC>{});
  } else {
    launch_stage3(std::integral_constant<int, -1>{});
  }

  /* Stage 3b: Race-free single-pass in-place HLL fallback.
       On HLLC with dedicated d_col_ws and > 264 tiles (L0-L5 + heavy L6, > 2 blocks/SM on H200),
       run Stage 4 first with kUpwindOnly=true (REG<=64, 4 blocks/SM) followed by a single
       device-gated post-Stage-4 HLL fallback + two-sided colour fixup kernel (0 D2H syncs;
       early-returns immediately when d_fb_flag[0] == 0). For tiny batches (<= 264 tiles, L6-L12),
       fuse Stage 3b directly into Stage 4 to eliminate 1 kernel launch with no occupancy loss. */
  const bool can_post_s4_fb =
      (do_fb_stage && base_sp.riemann_solver == kPpmRiemannHLLC && ctx.d_col_ws != nullptr &&
       ctx.fuse_col_post && ctx.all_unif_dir_arr[dir] && plan.max_ncolors > 0);
  if (can_post_s4_fb && ntiles_s3 > 512) {
    post_s4_fb_fixup_out = true;
    return false;
  }
  const bool device_gated_fb =
      (do_fb_stage && base_sp.riemann_solver != kPpmRiemannTwoShock && ntiles_s3 <= 512);
  const bool fuse_fb_into_s4 = (device_gated_fb && ctx.fuse_col_post && ctx.all_unif_dir_arr[dir] &&
                                plan.max_ncolors > 0);
  if (fuse_fb_into_s4) {
    deferred_fb_to_stage4_out = true;
    return false;
  }
  bool run_fb_stage = false;
  if (do_fb_stage && !device_gated_fb) {
    if (ctx.h_fb_pinned != nullptr) {
      if (enzo::target::unified_memory_compiled()) {
        run_fb_stage = (*d_fb_flag_base != 0);
      } else {
        enzo::device_pool::memcpy_d2h(ctx.h_fb_pinned, d_fb_flag_base, sizeof(std::int32_t), 0,
                                      enzo::target::FieldGroupIndex::kCount);
        run_fb_stage = (*ctx.h_fb_pinned != 0);
      }
    } else {
      run_fb_stage =
          (meta_pack.download_scalar(sl_fb, 0, enzo::target::FieldGroupIndex::kCount) != 0);
    }
  }
  if (run_fb_stage || device_gated_fb) {
    if (run_fb_stage) {
      if (ctx.h_fb_pinned != nullptr) {
        *ctx.h_fb_pinned = 0;
        if (!enzo::target::unified_memory_compiled()) {
          enzo::device_pool::memcpy_h2d(d_fb_flag_base, ctx.h_fb_pinned, sizeof(std::int32_t), 0,
                                        enzo::target::FieldGroupIndex::kCount);
        } else {
          *d_fb_flag_base = 0;
        }
      } else {
        meta_pack.zero_in(sl_fb);
        meta_pack.upload_slice(sl_fb, 0, enzo::target::FieldGroupIndex::kCount);
      }
    }
    enzo::batch::for_each_tile_offsets_batch<128>(
        tiles.iface_128[step].dev, static_cast<std::size_t>(ng), ntiles_s3,
        [=](std::int32_t g, std::int32_t elem) noexcept {
          if (device_gated_fb && d_fb_flag[0] == 0) {
            return;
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
          maybe_apply_interface_hll_fallback_device(gd, *d_base_sp, d_cw, d_ws, total_cells, idx,
                                                    cell, dir, i_s, is, ie, s_dir);
        });
  }
  return run_fb_stage;
}

// GPU Sweep Stage 4: Fused upwind passive-colour reconstruction + flux evaluation (and multi-chunk
// fallback update when `color_chunk < max_ncolors`). Returns `d_fused_col_f` for single-chunk
// fusion.
const Real *launch_ppm_gpu_stage4_passive_colours(const PpmBatchHostPlan &plan,
                                                  PpmGpuDeviceContext &ctx, int step, int dir,
                                                  int prune0, int prune1, bool run_fb_stage,
                                                  bool deferred_fb_from_stage3) {
  using namespace enzo::ppm;
  const PpmSweepParams &base_sp = plan.base_sp;
  const int ng = static_cast<int>(plan.h_descs.size());
  const std::size_t total_cells = plan.total_cells;
  const int max_ncolors = plan.max_ncolors;
  const int color_chunk = ctx.color_chunk;
  const bool all_unif_dir = ctx.all_unif_dir_arr[dir];
  const bool fuse_col_post = ctx.fuse_col_post;
  PpmGridDesc *d_descs = ctx.d_descs;
  std::size_t *d_offs = ctx.d_offs;
  Real *d_cw = ctx.d_cw;
  int *d_colnum = ctx.d_colnum;
  Real *d_ws = ctx.d_ws;
  Real *d_col_ws = ctx.d_col_ws;
  PpmSweepParams *d_base_sp = ctx.d_base_sp;
  std::int32_t *d_fb_flag = ctx.d_fb_flag_base;
  PpmSweepTilePlan &tiles = ctx.tiles;
  const std::size_t *total_face_elems = ctx.total_face_elems;
  const auto &h_subfaces = plan.h_subfaces;
  PpmSubgridFaceDesc **d_subfaces = ctx.d_subfaces;
  std::size_t **d_subface_offs = ctx.d_subface_offs;

  Real *d_col_f_base = nullptr;
  for (int c0 = 0; c0 < max_ncolors; c0 += color_chunk) {
    const int nchunk = enzo::min<int>(color_chunk, max_ncolors - c0);
    Real *d_col_f = (d_col_ws != nullptr) ? d_col_ws : (d_ws + kWsP0 * total_cells);
    d_col_f_base = d_col_f;

    if (all_unif_dir) {
      /* Unified uniform-grid Pass 4ab kernel over exact active-interface subbox.
           When kUpwindOnly is true (TwoShock Riemann without HLL fallback), col_wl and
           col_wr are mutually exclusive so the dead two-sided HLL/HLLC branch is omitted
           at compile time to slash register count and maximize SM occupancy. */
      auto launch_pass4ab_uniform = [&](auto upwind_only_tag, auto deferred_fb_tag,
                                        auto no_flat_tag) {
        constexpr bool kUpwindOnly = decltype(upwind_only_tag)::value;
        constexpr bool kDeferredFb = decltype(deferred_fb_tag)::value;
        constexpr bool kNoFlat = decltype(no_flat_tag)::value;
        constexpr std::int32_t kTile4 = kDeferredFb ? 128 : 256;
        constexpr std::int32_t kRegCap4 =
            (kUpwindOnly && !kDeferredFb && kNoFlat) ? 1024 : kTile4;
        const auto &tile_slot = kDeferredFb ? tiles.iface_128[step] : tiles.iface_256[step];
        const std::int32_t ntiles_4ab = tile_slot.ntiles();
        enzo::batch::for_each_tile_offsets_batch<kTile4, kTile4, kRegCap4>(
            tile_slot.dev, static_cast<std::size_t>(ng), ntiles_4ab,
            [=](std::int32_t g, std::int32_t elem) noexcept {
              const PpmGridDesc &gd = d_descs[g];
              const bool run_fb_here =
                  (kDeferredFb && !kUpwindOnly && d_fb_flag != nullptr && d_fb_flag[0] != 0);
              if (!run_fb_here && c0 >= gd.ncolors) {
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
              if constexpr (kDeferredFb && !kUpwindOnly) {
                if (run_fb_here) {
                  const int i_s = coord_along(dir, ix, iy, iz);
                  const std::size_t s_dir_fb = axis_stride(dir, nx, ny);
                  maybe_apply_interface_hll_fallback_device(gd, bsp, d_cw, d_ws, total_cells, idx,
                                                            cell, dir, i_s, gd_start(gd, dir),
                                                            gd_end(gd, dir), s_dir_fb);
                }
              }
              if (c0 >= gd.ncolors) {
                return;
              }
              // Zero flux for all chunk colours when both Riemann upwind weights vanish.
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

              // Single-sided upwind fast path: compute char weights once across all colours.
              if (kUpwindOnly || (need_l != need_r)) {
                const std::size_t q_cell = need_l ? (cell - s_dir) : cell;
                const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
                const Real u_q = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, q_cell);
                const PpmColourWaveCfl wc =
                    ppm_colour_wave_cfl_cell(need_l, u_q, gd.baryon_slab, gd.baryon_stride,
                                             gd.fb.dens, pres_g, q_cell, gd.dt, dx2i, bsp);
                const Real col_s = d_ws[(need_l ? kWsColSl : kWsColSr) * total_cells + idx];
                const Real col_w = need_l ? col_wl : col_wr;
                Real b_q = Real(0.0);
                Real b_l = Real(0.0);
                Real b_r = Real(0.0);
                ppm_upwind_char_weights(need_l, wc.use_cs, wc.w_arg, col_s, b_q, b_l, b_r);
                const int flat_flag = kNoFlat ? 0 : bsp.ppm_flattening;
                const Real fv_q = (!kNoFlat && bsp.ppm_flattening != 0)
                                      ? d_ws[kWsFlat * total_cells + (need_l ? (idx - s_dir) : idx)]
                                      : Real(0.0);
                const std::ptrdiff_t sd = static_cast<std::ptrdiff_t>(s_dir);
                const Real floor_v = bsp.color_floor_val;

                // Apply shared characteristic weights across each colour field in this chunk.
                for (int lc = 0; lc < lc_end; ++lc) {
                  const int cf = d_colnum[gd.color_offset + c0 + lc];
                  const Real *cq_ptr =
                      gd.baryon_slab + static_cast<std::size_t>(cf) * gd.baryon_stride + q_cell;
                  const Real cq = cq_ptr[0];
                  const PpmParabolaLR cp = reconstruct_prim_parabola_uniform(
                      cq_ptr[-2 * sd], cq_ptr[-sd], cq, cq_ptr[sd], cq_ptr[2 * sd], 0, Real(0.0),
                      flat_flag, fv_q);
                  const Real col_v = enzo::max(b_q * cq + b_l * cp.ql + b_r * cp.qr, floor_v);
                  d_col_f[static_cast<std::size_t>(lc) * total_cells + idx] = col_w * col_v;
                }
              } else {
                // Two-sided HLL/HLLC branch: evaluate both left and right CFL fractions once.
                if constexpr (!kUpwindOnly) {
                  const std::size_t cm1 = cell - s_dir;
                  const std::size_t idx_m1 = idx - s_dir;
                  const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
                  const Real u_m = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, cm1);
                  const PpmColourWaveCfl wcl =
                      ppm_colour_wave_cfl_cell(true, u_m, gd.baryon_slab, gd.baryon_stride,
                                               gd.fb.dens, pres_g, cm1, gd.dt, dx2i, bsp);
                  const Real wl_arg = wcl.w_arg;
                  const Real u_p = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, cell);
                  const PpmColourWaveCfl wcr =
                      ppm_colour_wave_cfl_cell(false, u_p, gd.baryon_slab, gd.baryon_stride,
                                               gd.fb.dens, pres_g, cell, gd.dt, dx2i, bsp);
                  const bool right_pos = wcr.use_cs;
                  const Real wr_arg = wcr.w_arg;
                  const Real col_sl = d_ws[kWsColSl * total_cells + idx];
                  const Real col_sr = d_ws[kWsColSr * total_cells + idx];
                  const int flat_flag = kNoFlat ? 0 : bsp.ppm_flattening;
                  const Real fv_m = (!kNoFlat && bsp.ppm_flattening != 0)
                                        ? d_ws[kWsFlat * total_cells + idx_m1]
                                        : Real(0.0);
                  const Real fv_p = (!kNoFlat && bsp.ppm_flattening != 0)
                                        ? d_ws[kWsFlat * total_cells + idx]
                                        : Real(0.0);
                  const std::size_t cm3 = cell - 3 * s_dir;
                  const std::size_t cm2 = cell - 2 * s_dir;
                  const std::size_t cp1 = cell + s_dir;
                  const std::size_t cp2 = cell + 2 * s_dir;
                  // Reconstruct left/right adjacent parabolas and blend weighted colour flux.
                  for (int lc = 0; lc < lc_end; ++lc) {
                    const int cf = d_colnum[gd.color_offset + c0 + lc];
                    const Real *c_arr =
                        gd.baryon_slab + static_cast<std::size_t>(cf) * gd.baryon_stride;
                    const Real c_m2 = c_arr[cm2];
                    const Real c_m1 = c_arr[cm1];
                    const Real c_0 = c_arr[cell];
                    const Real c_p1 = c_arr[cp1];
                    const PpmParabolaLR cp_m = reconstruct_prim_parabola_uniform(
                        c_arr[cm3], c_m2, c_m1, c_0, c_p1, 0, Real(0.0), flat_flag, fv_m);
                    const PpmParabolaLR cp_p = reconstruct_prim_parabola_uniform(
                        c_m2, c_m1, c_0, c_p1, c_arr[cp2], 0, Real(0.0), flat_flag, fv_p);
                    const Real colls_v =
                        enzo::max(ppm_char_avg_left(c_m1, cp_m.ql, cp_m.qr, wl_arg) * col_sl,
                                  bsp.color_floor_val);
                    const Real col_r_avg =
                        right_pos ? ppm_char_avg_right_pos(c_0, cp_p.ql, cp_p.qr, wr_arg)
                                  : ppm_char_avg_right(c_0, cp_p.ql, cp_p.qr, wr_arg);
                    const Real colrs_v = enzo::max(col_r_avg * col_sr, bsp.color_floor_val);
                    d_col_f[static_cast<std::size_t>(lc) * total_cells + idx] =
                        col_wl * colls_v + col_wr * colrs_v;
                  }
                }
              }
            });
      };
      // Check deferred_fb_from_stage3 FIRST so device-gated Stage 3b HLL fallback is never
      // shadowed by the kUpwindOnly fast path (HLL fallback can produce two-sided weights).
      // Otherwise, TwoShock and HLLC without HLL fallback have mutually exclusive upwind weights
      // (sl == 0 || sr == 0); specializing kNoFlat drops REG <= 64 (4 blocks/SM on sm_90).
      if (deferred_fb_from_stage3) {
        if (base_sp.ppm_flattening == 0) {
          launch_pass4ab_uniform(std::false_type{}, std::true_type{}, std::true_type{});
        } else {
          launch_pass4ab_uniform(std::false_type{}, std::true_type{}, std::false_type{});
        }
      } else if ((base_sp.riemann_solver == kPpmRiemannTwoShock ||
                  base_sp.riemann_solver == kPpmRiemannHLLC) &&
                 !run_fb_stage) {
        if (base_sp.ppm_flattening == 0) {
          launch_pass4ab_uniform(std::true_type{}, std::false_type{}, std::true_type{});
        } else {
          launch_pass4ab_uniform(std::true_type{}, std::false_type{}, std::false_type{});
        }
      } else {
        launch_pass4ab_uniform(std::false_type{}, std::false_type{}, std::false_type{});
      }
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
        // Short-circuit inactive interfaces where both colour weights are identically zero.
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

        /* General path: two-sided HLL/HLLC weights or non-uniform cell widths.
           (Uniform-dx batches already took the tiled fast paths above.) */
        Real wl_arg = Real(0.0);
        Real col_sl = Real(0.0);
        Real fv_m = Real(0.0);
        PpmInterpCoeff icm_l{}, ic0_l{}, icp_l{};
        if (need_l) {
          const Real u_m = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, cm1);
          const Real dx2i_m = kHalf / (is_unif ? dx_s[0] : dx_s[i_s - 1]);
          const PpmColourWaveCfl wcl =
              ppm_colour_wave_cfl_cell(true, u_m, gd.baryon_slab, gd.baryon_stride, gd.fb.dens,
                                       pres_g, cm1, gd.dt, dx2i_m, bsp);
          wl_arg = wcl.w_arg;
          col_sl = d_ws[kWsColSl * total_cells + idx];
          fv_m = (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + idx_m1] : Real(0.0);
          if (!is_unif) {
            const int im1 = i_s - 1;
            const int dx_m3_i = (im1 >= 3) ? (im1 - 3) : 0;
            icm_l = ppm_compute_interp_coeff(dx_s[dx_m3_i], dx_s[im1 - 2], dx_s[im1 - 1], dx_s[im1],
                                             gd.dt);
            ic0_l = ppm_compute_interp_coeff(dx_s[im1 - 2], dx_s[im1 - 1], dx_s[im1], dx_s[im1 + 1],
                                             gd.dt);
            icp_l = ppm_compute_interp_coeff(dx_s[im1 - 1], dx_s[im1], dx_s[im1 + 1], dx_s[im1 + 2],
                                             gd.dt);
          }
        }

        // Precompute right-side characteristic CFL fraction and non-uniform mesh coeffs.
        Real wr_arg = Real(0.0);
        Real col_sr = Real(0.0);
        Real fv_p = Real(0.0);
        bool right_pos = false;
        PpmInterpCoeff icm_r{}, ic0_r{}, icp_r{};
        if (need_r) {
          const Real u_p = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, cell);
          const Real dx2i_p = kHalf / (is_unif ? dx_s[0] : dx_s[i_s]);
          const PpmColourWaveCfl wcr =
              ppm_colour_wave_cfl_cell(false, u_p, gd.baryon_slab, gd.baryon_stride, gd.fb.dens,
                                       pres_g, cell, gd.dt, dx2i_p, bsp);
          right_pos = wcr.use_cs;
          wr_arg = wcr.w_arg;
          col_sr = d_ws[kWsColSr * total_cells + idx];
          fv_p = (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + idx] : Real(0.0);
          if (!is_unif) {
            const int dx_m3_i = (i_s >= 3) ? (i_s - 3) : 0;
            icm_r = ppm_compute_interp_coeff(dx_s[dx_m3_i], dx_s[i_s - 2], dx_s[i_s - 1], dx_s[i_s],
                                             gd.dt);
            ic0_r = ppm_compute_interp_coeff(dx_s[i_s - 2], dx_s[i_s - 1], dx_s[i_s], dx_s[i_s + 1],
                                             gd.dt);
            icp_r = ppm_compute_interp_coeff(dx_s[i_s - 1], dx_s[i_s], dx_s[i_s + 1], dx_s[i_s + 2],
                                             gd.dt);
          }
        }

        const std::size_t cm3 = cell - 3 * s_dir;
        const std::size_t cm2 = cell - 2 * s_dir;
        const std::size_t cp1 = cell + s_dir;
        const std::size_t cp2 = cell + 2 * s_dir;

        // Evaluate left and/or right characteristic-averaged colour flux for each field.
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
                is_unif ? ppm_reconstruct_scalar_cell(
                              c_m3, c_m2, c_m1, c_0, c_p1, kHalf, kHalf, kHalf, kHalf, kHalf, kHalf,
                              kHalf, kHalf, kSixth, -kSixth, kHalf, kHalf, kSixth, -kSixth, 0,
                              Real(0.0), bsp.ppm_flattening, fv_m)
                        : ppm_reconstruct_scalar_cell(
                              c_m3, c_m2, c_m1, c_0, c_p1, icm_l.c1, icm_l.c2, ic0_l.c1, ic0_l.c2,
                              icp_l.c1, icp_l.c2, ic0_l.c3, ic0_l.c4, ic0_l.c5, ic0_l.c6, icp_l.c3,
                              icp_l.c4, icp_l.c5, icp_l.c6, 0, Real(0.0), bsp.ppm_flattening, fv_m);
            const Real col_l_avg = ppm_char_avg_left(c_m1, cp_m.ql, cp_m.qr, wl_arg);
            const Real colls_v = enzo::max(col_l_avg * col_sl, bsp.color_floor_val);
            flux_v += col_wl * colls_v;
          }
          // Add right-side contribution using acoustic or advective tracing branch.
          if (need_r) {
            const Real c_p2 = c_arr[cp2];
            const PpmParabolaLR cp_p =
                is_unif ? ppm_reconstruct_scalar_cell(
                              c_m2, c_m1, c_0, c_p1, c_p2, kHalf, kHalf, kHalf, kHalf, kHalf, kHalf,
                              kHalf, kHalf, kSixth, -kSixth, kHalf, kHalf, kSixth, -kSixth, 0,
                              Real(0.0), bsp.ppm_flattening, fv_p)
                        : ppm_reconstruct_scalar_cell(
                              c_m2, c_m1, c_0, c_p1, c_p2, icm_r.c1, icm_r.c2, ic0_r.c1, ic0_r.c2,
                              icp_r.c1, icp_r.c2, ic0_r.c3, ic0_r.c4, ic0_r.c5, ic0_r.c6, icp_r.c3,
                              icp_r.c4, icp_r.c5, icp_r.c6, 0, Real(0.0), bsp.ppm_flattening, fv_p);
            const Real col_r_avg = right_pos ? ppm_char_avg_right_pos(c_0, cp_p.ql, cp_p.qr, wr_arg)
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
        // Apply conservative colour flux divergence on active cells with minimum floor.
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

      // Record chunk colour fluxes onto device-resident subgrid boundary faces.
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
  return fuse_col_post ? d_col_f_base : nullptr;
}

// GPU Sweep Stage 5: Conservative Eulerian hydro + gravity source + fused passive-colour update
// (and `d*e` snapshot into `kWsDfOrig` for Stage 6 dual-energy synchronization).
void launch_ppm_gpu_stage5_conservative_update(const PpmBatchHostPlan &plan,
                                               PpmGpuDeviceContext &ctx, int step, int dir,
                                               int prune0, int prune1, bool is_last_pruned,
                                               const Real *d_fused_col_f) {
  using namespace enzo::ppm;
  const int ng = static_cast<int>(plan.h_descs.size());
  const std::size_t total_cells = plan.total_cells;
  PpmGridDesc *d_descs = ctx.d_descs;
  Real *d_cw = ctx.d_cw;
  int *d_colnum = ctx.d_colnum;
  Real *d_ws = ctx.d_ws;
  std::int32_t *d_err_flag = ctx.d_err_flag;
  std::int32_t *d_fb_flag_base = ctx.d_fb_flag_base;
  PpmSweepParams *d_base_sp = ctx.d_base_sp;
  PpmSweepTilePlan &tiles = ctx.tiles;

  // Prune longitudinal stencil padding on the final sweep when no later axis reads it.
  const int s5_lo_off = is_last_pruned ? 0 : -3;
  const int s5_hi_off = is_last_pruned ? 0 : 3;
  const std::int32_t ntiles_s5 = tiles.s5_128[step].ntiles();
  auto launch_s5 = [&](auto has_mctp_tag) {
    constexpr bool kHasMctp = decltype(has_mctp_tag)::value;
    enzo::batch::for_each_tile_offsets_batch<128>(
        tiles.s5_128[step].dev, static_cast<std::size_t>(ng), ntiles_s5,
        [=](std::int32_t g, std::int32_t elem) noexcept {
          if (g == 0 && elem == 0 && d_fb_flag_base != nullptr) {
            d_fb_flag_base[0] = 0;
          }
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

          // Update active cells conservatively; padded ghost cells only cache `d*e` below.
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
            // Apply Eulerian flux divergence + gravity source and record any negative error.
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

            // Record active-bounding interface density fluxes for Monte Carlo tracers.
            if constexpr (kHasMctp) {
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
            }

            // Fuse single-chunk passive colour update to avoid an extra full-grid HBM pass.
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
  };
  if (MCTracerParams.Enabled) {
    launch_s5(std::true_type{});
  } else {
    launch_s5(std::false_type{});
  }
}

// GPU Sweep Stage 6 + SubgridFluxes fused single-launch kernel:
// Runs Dual-Energy synchronization (`pgas2d_dual`) on tiles [0, ntiles_s6) and
// subgrid boundary flux recording on tiles [ntiles_s6, ntiles_s6 + ntiles_sf) in ONE
// 256-thread-per-team target launch (100% data-independent, zero warp divergence, cuts
// 3 GPU launches + syncs per PPM call across L0-L12).
void launch_ppm_gpu_stage6_and_subgrid_flux_save(const PpmBatchHostPlan &plan,
                                                 PpmGpuDeviceContext &ctx, int step, int dir,
                                                 int prune0, int prune1, bool is_last_pruned,
                                                 const Real *d_fused_col_f) {
  using namespace enzo::ppm;
  const bool run_s6 = (plan.base_sp.dual_energy == 1);
  const std::int32_t ntiles_s6 = run_s6 ? ctx.tiles.s6_256[step].ntiles() : 0;
  const std::size_t n_fe = ctx.total_face_elems[dir];
  const int n_sf = static_cast<int>(plan.h_subfaces[dir].size());
  const bool run_sf = (n_fe > 0 && n_sf > 0);
  const std::int32_t ntiles_sf = run_sf ? static_cast<std::int32_t>((n_fe + 127u) / 128u) : 0;
  const std::int32_t total_tiles = ntiles_s6 + ntiles_sf;
  if (total_tiles <= 0) {
    return;
  }

  const int ng = static_cast<int>(plan.h_descs.size());
  const std::size_t ng_sz = static_cast<std::size_t>(ng);
  const std::size_t total_cells = plan.total_cells;
  const int s6_lo_off = is_last_pruned ? 0 : -3;
  const int s6_hi_off = is_last_pruned ? 0 : 3;
  PpmGridDesc *d_descs = ctx.d_descs;
  int *d_colnum = ctx.d_colnum;
  Real *d_ws = ctx.d_ws;
  PpmSweepParams *d_base_sp = ctx.d_base_sp;
  const std::int32_t *d_s6_toffs = run_s6 ? ctx.tiles.s6_256[step].dev : nullptr;
  PpmSubgridFaceDesc *d_sfd = run_sf ? ctx.d_subfaces[dir] : nullptr;
  std::size_t *d_sfo = run_sf ? ctx.d_subface_offs[dir] : nullptr;
  const std::size_t nthr = static_cast<std::size_t>(total_tiles) * 128u;

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  const int dev = enzo::target::target_device();
#pragma omp target teams distribute parallel for num_teams(total_tiles) thread_limit(128) \
    dist_schedule(static, 128) device(dev)                                                \
    is_device_ptr(d_descs, d_colnum, d_ws, d_base_sp, d_s6_toffs, d_fused_col_f, d_sfd, d_sfo) \
    firstprivate(ntiles_s6, ng_sz, total_cells, dir, prune0, prune1, s6_lo_off, s6_hi_off, \
                 is_last_pruned, n_sf, n_fe, nthr)
#endif
  for (std::size_t wi = 0; wi < nthr; ++wi) {
    const std::int32_t bid = static_cast<std::int32_t>(wi >> 7);
    const std::int32_t lane = static_cast<std::int32_t>(wi & 127u);
    if (bid < ntiles_s6) {
      const std::int32_t g =
          static_cast<std::int32_t>(enzo::batch::upper_bound_segment(d_s6_toffs, ng_sz, bid));
      const std::int32_t elem = static_cast<std::int32_t>(
          static_cast<std::int64_t>(bid - d_s6_toffs[g]) * 128LL + lane);
      const PpmGridDesc &gd = d_descs[g];
      if (gd.fb.ge < 0) {
        continue;
      }
      const PpmSubBox b = ppm_sweep_subbox(gd, dir, prune0, prune1, s6_lo_off, s6_hi_off);
      int ix, iy, iz;
      if (!ppm_unpack_subbox(b, elem, ix, iy, iz)) {
        continue;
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
    } else {
      const std::size_t eidx =
          static_cast<std::size_t>(bid - ntiles_s6) * 128u + static_cast<std::size_t>(lane);
      if (eidx >= n_fe) {
        continue;
      }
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

// Device-gated post-Stage-4 HLL fallback + passive colour fixup kernel for HLLC sweeps with
// dedicated d_col_ws. Early-returns immediately when d_fb_flag[0] == 0 (zero D2H syncs) while
// preserving bit-exact two-sided HLL colour fluxes on the rare interfaces where fallback triggers.
void launch_ppm_gpu_post_s4_hll_fixup(const PpmBatchHostPlan &plan, PpmGpuDeviceContext &ctx,
                                      int step, int dir, int prune0, int prune1,
                                      Real *d_col_f) {
  using namespace enzo::ppm;
  if (d_col_f == nullptr) {
    return;
  }
  const int ng = static_cast<int>(plan.h_descs.size());
  const std::size_t total_cells = plan.total_cells;
  PpmGridDesc *d_descs = ctx.d_descs;
  Real *d_cw = ctx.d_cw;
  int *d_colnum = ctx.d_colnum;
  Real *d_ws = ctx.d_ws;
  PpmSweepParams *d_base_sp = ctx.d_base_sp;
  std::int32_t *d_fb_flag = ctx.d_fb_flag_base;
  const std::int32_t ntiles_fb = ctx.tiles.iface_128[step].ntiles();
  enzo::batch::for_each_tile_offsets_batch<128>(
      ctx.tiles.iface_128[step].dev, static_cast<std::size_t>(ng), ntiles_fb,
      [=](std::int32_t g, std::int32_t elem) noexcept {
        if (d_fb_flag[0] == 0) {
          return;
        }
        const PpmGridDesc &gd = d_descs[g];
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
        const int i_s = coord_along(dir, ix, iy, iz);
        const std::size_t s_dir = axis_stride(dir, nx, ny);
        if (!maybe_apply_interface_hll_fallback_device(gd, bsp, d_cw, d_ws, total_cells, idx, cell,
                                                       dir, i_s, gd_start(gd, dir), gd_end(gd, dir),
                                                       s_dir)) {
          return;
        }
        const int lc_end = gd.ncolors;
        if (lc_end <= 0) {
          return;
        }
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
        const Real dx2i = Real(0.5) / d_cw[gd_cw_offset(gd, dir)];
        const int u_f = dir_vel_field(gd.fb, dir, 0);
        const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
        if (need_l != need_r) {
          const std::size_t q_cell = need_l ? (cell - s_dir) : cell;
          const Real u_q = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, q_cell);
          const PpmColourWaveCfl wc =
              ppm_colour_wave_cfl_cell(need_l, u_q, gd.baryon_slab, gd.baryon_stride, gd.fb.dens,
                                       pres_g, q_cell, gd.dt, dx2i, bsp);
          const Real col_s = d_ws[(need_l ? kWsColSl : kWsColSr) * total_cells + idx];
          const Real col_w = need_l ? col_wl : col_wr;
          Real b_q = Real(0.0), b_l = Real(0.0), b_r = Real(0.0);
          ppm_upwind_char_weights(need_l, wc.use_cs, wc.w_arg, col_s, b_q, b_l, b_r);
          const Real fv_q = (bsp.ppm_flattening != 0)
                                ? d_ws[kWsFlat * total_cells + (need_l ? (idx - s_dir) : idx)]
                                : Real(0.0);
          const std::ptrdiff_t sd = static_cast<std::ptrdiff_t>(s_dir);
          const Real floor_v = bsp.color_floor_val;
          for (int lc = 0; lc < lc_end; ++lc) {
            const int cf = d_colnum[gd.color_offset + lc];
            const Real *cq_ptr =
                gd.baryon_slab + static_cast<std::size_t>(cf) * gd.baryon_stride + q_cell;
            const Real cq = cq_ptr[0];
            const PpmParabolaLR cp = reconstruct_prim_parabola_uniform(
                cq_ptr[-2 * sd], cq_ptr[-sd], cq, cq_ptr[sd], cq_ptr[2 * sd], 0, Real(0.0),
                bsp.ppm_flattening, fv_q);
            const Real col_v = enzo::max(b_q * cq + b_l * cp.ql + b_r * cp.qr, floor_v);
            d_col_f[static_cast<std::size_t>(lc) * total_cells + idx] = col_w * col_v;
          }
        } else {
          const std::size_t cm1 = cell - s_dir;
          const std::size_t idx_m1 = idx - s_dir;
          const Real u_m = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, cm1);
          const PpmColourWaveCfl wcl =
              ppm_colour_wave_cfl_cell(true, u_m, gd.baryon_slab, gd.baryon_stride, gd.fb.dens,
                                       pres_g, cm1, gd.dt, dx2i, bsp);
          const Real u_p = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, cell);
          const PpmColourWaveCfl wcr =
              ppm_colour_wave_cfl_cell(false, u_p, gd.baryon_slab, gd.baryon_stride, gd.fb.dens,
                                       pres_g, cell, gd.dt, dx2i, bsp);
          const Real col_sl = d_ws[kWsColSl * total_cells + idx];
          const Real col_sr = d_ws[kWsColSr * total_cells + idx];
          const Real fv_m = (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + idx_m1]
                                                      : Real(0.0);
          const Real fv_p = (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + idx]
                                                      : Real(0.0);
          const std::size_t cm3 = cell - 3 * s_dir;
          const std::size_t cm2 = cell - 2 * s_dir;
          const std::size_t cp1 = cell + s_dir;
          const std::size_t cp2 = cell + 2 * s_dir;
          for (int lc = 0; lc < lc_end; ++lc) {
            const int cf = d_colnum[gd.color_offset + lc];
            const Real *c_arr = gd.baryon_slab + static_cast<std::size_t>(cf) * gd.baryon_stride;
            const Real c_m2 = c_arr[cm2];
            const Real c_m1 = c_arr[cm1];
            const Real c_0 = c_arr[cell];
            const Real c_p1 = c_arr[cp1];
            const PpmParabolaLR cp_m = reconstruct_prim_parabola_uniform(
                c_arr[cm3], c_m2, c_m1, c_0, c_p1, 0, Real(0.0), bsp.ppm_flattening, fv_m);
            const PpmParabolaLR cp_p = reconstruct_prim_parabola_uniform(
                c_m2, c_m1, c_0, c_p1, c_arr[cp2], 0, Real(0.0), bsp.ppm_flattening, fv_p);
            const Real colls_v =
                enzo::max(ppm_char_avg_left(c_m1, cp_m.ql, cp_m.qr, wcl.w_arg) * col_sl,
                          bsp.color_floor_val);
            const Real col_r_avg =
                wcr.use_cs ? ppm_char_avg_right_pos(c_0, cp_p.ql, cp_p.qr, wcr.w_arg)
                           : ppm_char_avg_right(c_0, cp_p.ql, cp_p.qr, wcr.w_arg);
            const Real colrs_v = enzo::max(col_r_avg * col_sr, bsp.color_floor_val);
            d_col_f[static_cast<std::size_t>(lc) * total_cells + idx] =
                col_wl * colls_v + col_wr * colrs_v;
          }
        }
      });
}

// Persistent device-resident sticky error flag shared across PPM sub-batches so small
// subcycles skip per-call 4-byte D2H roundtrips while still checking errors every 16 calls.
std::int32_t *get_ppm_sticky_err_device() {
  static std::int32_t *s_d_err = nullptr;
  static int s_err_dev = -1;
  const int dev = enzo::target::target_device();
  if (s_d_err == nullptr || s_err_dev != dev) {
    s_d_err = static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(sizeof(std::int32_t)));
    enzo::device_pool::zero_device_slab(s_d_err, sizeof(std::int32_t));
    s_err_dev = dev;
  }
  return s_d_err;
}

// Executes the GPU OpenMP target pure-SPMD directional sweeps for a prepared sub-batch.
int execute_ppm_subbatch_gpu(PpmBatchHostPlan &plan, int ixyz) {
  thread_local PpmSweepTilePlan s_tiles_cache;
  PpmGpuDeviceContext ctx(s_tiles_cache);
  prepare_ppm_gpu_device_context(plan, ixyz, ctx);
  ctx.d_err_flag = get_ppm_sticky_err_device();
  launch_ppm_gpu_initial_pressure(plan, ctx);

  const int max_rank = plan.max_rank;
  for (int step = 0; step < max_rank; ++step) {
    const int dir = (ixyz + step) % max_rank;
    if (!plan.any_active_dir[dir]) {
      continue;
    }
    const int prune0 = (ctx.can_prune_transverse && step >= 1) ? ixyz : -1;
    const int prune1 = (ctx.can_prune_transverse && step >= 2) ? ((ixyz + 1) % max_rank) : -1;
    const bool is_last_pruned = (ctx.can_prune_transverse && step == max_rank - 1);

    launch_ppm_gpu_stage1_dissipation(plan, ctx, dir);
    launch_ppm_gpu_stage2_reconstruction(plan, ctx, step, dir, prune0, prune1);
    bool deferred_fb_to_stage4 = false;
    bool post_s4_fb_fixup = false;
    const bool run_fb_stage = launch_ppm_gpu_stage3_riemann_and_fallback(
        plan, ctx, step, dir, prune0, prune1, deferred_fb_to_stage4, post_s4_fb_fixup);
    const Real *d_fused_col_f = launch_ppm_gpu_stage4_passive_colours(
        plan, ctx, step, dir, prune0, prune1, run_fb_stage, deferred_fb_to_stage4);
    if (post_s4_fb_fixup) {
      launch_ppm_gpu_post_s4_hll_fixup(plan, ctx, step, dir, prune0, prune1, ctx.d_col_ws);
    }
    launch_ppm_gpu_stage5_conservative_update(plan, ctx, step, dir, prune0, prune1, is_last_pruned,
                                              d_fused_col_f);
    launch_ppm_gpu_stage6_and_subgrid_flux_save(plan, ctx, step, dir, prune0, prune1,
                                                is_last_pruned, d_fused_col_f);
  }

  release_ppm_gpu_workspaces(ctx);

  static int s_ppm_err_calls = 0;
  ++s_ppm_err_calls;
  if (s_ppm_err_calls >= 16 || plan.total_cells >= std::size_t(16777216)) {
    s_ppm_err_calls = 0;
    std::int32_t gpu_err = 0;
    if (enzo::target::unified_memory_compiled()) {
      gpu_err = *ctx.d_err_flag;
    } else {
      enzo::device_pool::memcpy_d2h(&gpu_err, ctx.d_err_flag, sizeof(std::int32_t), 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }
    if (gpu_err != 0) {
      enzo::device_pool::zero_device_slab(ctx.d_err_flag, sizeof(std::int32_t));
      ENZO_VFAIL("SolvePPM_DE_Batch (GPU): negative density/energy error code {}.\n", gpu_err);
    }
  }
  return SUCCESS;
}

// Validates, stages, and dispatches one PPM_DE sub-batch on CPU or GPU.
int run_ppm_subbatch(const PpmSubbatchInput &in, int CycleNumber, bool use_gpu) {
  thread_local PpmBatchHostPlan plan;
  build_ppm_subbatch_plan(in, use_gpu, plan);
  if (plan.h_descs.empty() || plan.total_cells == 0) {
    return SUCCESS;
  }
  const int ixyz = CycleNumber % plan.max_rank;
  return use_gpu ? execute_ppm_subbatch_gpu(plan, ixyz) : execute_ppm_subbatch_cpu(plan, ixyz);
}

// Computes VRAM-bounded maximum cell capacity per GPU sub-batch and total local cells across
// `AllGrids[0..AllNumberOfGrids)` so large AMR levels never spill into managed-memory fallback.
std::size_t compute_ppm_gpu_subbatch_cell_cap(grid *const *AllGrids, int AllNumberOfGrids,
                                              const int *AllNumberOfColoursPerGrid,
                                              std::size_t &all_cells_out) {
  using namespace enzo::ppm;
  constexpr std::size_t kMaxWsBytes = std::size_t(4096) * 1024u * 1024u;
  constexpr std::size_t kMaxColBytes = std::size_t(2048) * 1024u * 1024u;
  std::size_t ws_budget = kMaxWsBytes;
  std::size_t col_budget = kMaxColBytes;
  std::size_t free_vram = 0;
  std::size_t total_vram = 0;
  if (enzo::device_pool::query_vram_info_cached(0, &free_vram, &total_vram) && free_vram > 0) {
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

  // Sum local cell count and peak colour count to cap chunk size for workspace + colours.
  int max_cols_all = 0;
  all_cells_out = 0;
  for (int gidx = 0; gidx < AllNumberOfGrids; ++gidx) {
    grid *g = AllGrids[gidx];
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
        g->ReturnNumberOfBaryonFields() <= 0) {
      continue;
    }
    std::size_t gc = 1;
    const int rank = g->GetGridRank();
    for (int d = 0; d < rank; ++d) {
      gc *= static_cast<std::size_t>(g->GetGridDimension(d));
    }
    all_cells_out += gc;
    const int nc = (AllNumberOfColoursPerGrid != nullptr) ? AllNumberOfColoursPerGrid[gidx] : 0;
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
  return chunk_cell_cap;
}

}  // namespace

// Top-level batched driver for single-source CPU/GPU 3D `PPM_DE` hydrodynamics.
// Slices caller-provided per-grid pointer arrays into VRAM-bounded contiguous sub-batches
// when GPU offload is active and `all_cells > chunk_cell_cap`, preventing managed-memory
// spill on large AMR levels while keeping CPU calls in a single pass. All quantities are
// in Enzo code units; returns `FAIL` if any sub-batch reports negative density or energy.
int grid::SolvePPM_DE_Batch(grid *const *AllGrids, int AllNumberOfGrids, int CycleNumber,
                            const int *AllNumberOfSubgridsPerGrid,
                            fluxes *const *const *AllSubgridFluxesPerGrid,
                            const std::int64_t *const *AllGridGlobalStartPerGrid,
                            const Real *const *const *AllCellWidthTempPerGrid,
                            const int *AllGravityOnPerGrid, const int *AllNumberOfColoursPerGrid,
                            const int *const *AllColnumPerGrid,
                            const Real *AllMinSupportCoeffPerGrid) {
  if (AllNumberOfGrids <= 0 || AllGrids == nullptr) {
    return SUCCESS;
  }

  // Build a non-owning sub-batch view covering `[offset, offset + count)`.
  auto make_subbatch_slice = [&](int offset, int count) -> PpmSubbatchInput {
    PpmSubbatchInput in{};
    in.Grids = AllGrids + offset;
    in.NumberOfGrids = count;
    in.NumberOfSubgridsPerGrid =
        (AllNumberOfSubgridsPerGrid != nullptr) ? (AllNumberOfSubgridsPerGrid + offset) : nullptr;
    in.SubgridFluxesPerGrid =
        (AllSubgridFluxesPerGrid != nullptr) ? (AllSubgridFluxesPerGrid + offset) : nullptr;
    in.GridGlobalStartPerGrid =
        (AllGridGlobalStartPerGrid != nullptr) ? (AllGridGlobalStartPerGrid + offset) : nullptr;
    in.CellWidthTempPerGrid =
        (AllCellWidthTempPerGrid != nullptr) ? (AllCellWidthTempPerGrid + offset) : nullptr;
    in.GravityOnPerGrid =
        (AllGravityOnPerGrid != nullptr) ? (AllGravityOnPerGrid + offset) : nullptr;
    in.NumberOfColoursPerGrid =
        (AllNumberOfColoursPerGrid != nullptr) ? (AllNumberOfColoursPerGrid + offset) : nullptr;
    in.ColnumPerGrid = (AllColnumPerGrid != nullptr) ? (AllColnumPerGrid + offset) : nullptr;
    in.MinSupportCoeffPerGrid =
        (AllMinSupportCoeffPerGrid != nullptr) ? (AllMinSupportCoeffPerGrid + offset) : nullptr;
    return in;
  };

  // Partition multi-grid GPU launches into VRAM-safe contiguous sub-batches.
  const bool use_gpu = enzo::target::gpu_active();
  if (use_gpu && AllNumberOfGrids > 1) {
    std::size_t all_cells = 0;
    const std::size_t chunk_cell_cap = compute_ppm_gpu_subbatch_cell_cap(
        AllGrids, AllNumberOfGrids, AllNumberOfColoursPerGrid, all_cells);
    if (all_cells > chunk_cell_cap) {
      int start = 0;
      while (start < AllNumberOfGrids) {
        std::size_t chunk_cells = 0;
        int end = start;
        while (end < AllNumberOfGrids) {
          grid *g = AllGrids[end];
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
        // Dispatch chunk once adding the next local grid would exceed `chunk_cell_cap`.
        if (run_ppm_subbatch(make_subbatch_slice(start, end - start), CycleNumber, use_gpu) ==
            FAIL) {
          return FAIL;
        }
        start = end;
      }
      return SUCCESS;
    }
  }

  return run_ppm_subbatch(make_subbatch_slice(0, AllNumberOfGrids), CycleNumber, use_gpu);
}
