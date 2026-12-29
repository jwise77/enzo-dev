/***********************************************************************
/
/  SINGLE-SOURCE PPM_DE SWEEP STAGE HELPERS & KERNEL BODIES
/
/  PURPOSE:
/    Pure-value device-offloadable workspace layout, subbox geometry,
/    and per-cell/per-tile PPM_DE sweep stage kernels shared across:
/      - CPU & OpenMP target offload (`Grid_SolvePPM_DE_Tiled.C`)
/      - Intel Level Zero SPIR-V GPU graphs (`EnzoGraphKernels_PPM.clcpp`)
/      - NVIDIA CUDA / AMD HIP GPU graphs (`EnzoGraphKernels_PPM.cu`)
/
************************************************************************/

#ifndef ENZO_PPM_STAGE_HELPERS_H_
#define ENZO_PPM_STAGE_HELPERS_H_

#include "ppm/PpmKernels.h"

namespace enzo::ppm {

// Device-resident per-step dynamic control block for cached GPU graph replay.
// Updating `dt_override` (16 bytes) lets a cached GraphExecHandle replay across
// timesteps without rebuilding metadata descriptors or re-instantiating the graph.
struct PpmStepControl {
  Real dt_override = Real(0.0);
  std::int32_t use_dt_override = 0;
  std::int32_t err_flag = 0;
  std::int32_t fb_flag = 0;
  std::int32_t fb_used = 0;
  std::int32_t *d_err_ext = nullptr;
  std::int32_t *d_fb_used_ext = nullptr;
};

// Fixed-address device binding block for topology-independent `SharedPpmGraph`
// replay across arbitrary AMR levels, grid counts, and Strang `ixyz` permutations.
struct PpmGraphLiveBind {
  const PpmGridDesc *d_descs = nullptr;
  const std::size_t *d_offs = nullptr;
  const Real *d_cw = nullptr;
  const int *d_colnum = nullptr;
  Real *d_ws = nullptr;
  Real *d_col_ws = nullptr;
  const PpmSweepParams *d_base_sp = nullptr;
  PpmStepControl *d_ctrl = nullptr;
  std::int32_t *d_err_ext = nullptr;
  std::int32_t *d_fb_used_ext = nullptr;
  const void *d_copy_old = nullptr;
  const std::int32_t *d_copy_old_toffs = nullptr;
  const PpmSubgridFaceDesc *d_subfaces[3] = {nullptr, nullptr, nullptr};
  const std::size_t *d_subface_offs[3] = {nullptr, nullptr, nullptr};
  std::uint64_t total_face_elems[3] = {0, 0, 0};
  std::int32_t subface_counts[3] = {0, 0, 0};
  const std::int32_t *d_pad1_256[3] = {nullptr, nullptr, nullptr};
  std::int32_t n_pad1_256[3] = {0, 0, 0};
  const std::int32_t *d_iface_128[3] = {nullptr, nullptr, nullptr};
  std::int32_t n_iface_128[3] = {0, 0, 0};
  const std::int32_t *d_iface_256[3] = {nullptr, nullptr, nullptr};
  std::int32_t n_iface_256[3] = {0, 0, 0};
  const std::int32_t *d_s5_128[3] = {nullptr, nullptr, nullptr};
  std::int32_t n_s5_128[3] = {0, 0, 0};
  const std::int32_t *d_s6_256[3] = {nullptr, nullptr, nullptr};
  std::int32_t n_s6_256[3] = {0, 0, 0};
  std::int32_t step_dir[3] = {0, 1, 2};
  std::int32_t step_prune0[3] = {-1, -1, -1};
  std::int32_t step_prune1[3] = {-1, -1, -1};
  std::int32_t step_is_last_pruned[3] = {0, 0, 0};
  std::uint64_t total_cells = 0;
  Real dt_override = Real(0.0);
  std::int32_t use_dt_override = 0;
  std::int32_t ng = 0;
  std::int32_t max_ncolors = 0;
  std::int32_t n_copy_old = 0;
  std::int32_t n_copy_old_tiles = 0;
  std::int32_t prob_type = 0;
  std::int32_t self_grav = 0;
  std::int32_t do_fb = 0;
};

ENZO_BEGIN_DECLARE_TARGET

/* 27 scalar 3D workspace slots per cell (reused cleanly across sweep stages). */
inline constexpr std::size_t kWsPres = 0;
inline constexpr std::size_t kWsFlat = 1;
inline constexpr std::size_t kWsDiff = 2;
inline constexpr std::size_t kWsP0 = 3;   /* dl  / flattemp / col_l / de_prod */
inline constexpr std::size_t kWsP1 = 4;   /* dr  / sigma    / col_r */
inline constexpr std::size_t kWsP2 = 5;   /* pl  / kappa    / colf */
inline constexpr std::size_t kWsP3 = 6;   /* pr */
inline constexpr std::size_t kWsP4 = 7;   /* ul */
inline constexpr std::size_t kWsP5 = 8;   /* ur */
inline constexpr std::size_t kWsP6 = 9;   /* vl */
inline constexpr std::size_t kWsP7 = 10;  /* vr */
inline constexpr std::size_t kWsP8 = 11;  /* wl */
inline constexpr std::size_t kWsP9 = 12;  /* wr */
inline constexpr std::size_t kWsP10 = 13; /* gel */
inline constexpr std::size_t kWsP11 = 14; /* ger */
inline constexpr std::size_t kWsDf = 15;  /* df  / char_dd / difftemp */
inline constexpr std::size_t kWsEf = 16;  /* ef  / char_du */
inline constexpr std::size_t kWsUf = 17;  /* uf  / char_dv */
inline constexpr std::size_t kWsVf = 18;  /* vf  / char_dw */
inline constexpr std::size_t kWsWf = 19;  /* wf  / char_dp */
inline constexpr std::size_t kWsGef = 20;
inline constexpr std::size_t kWsUadv = 21;
inline constexpr std::size_t kWsColSl = 22;
inline constexpr std::size_t kWsColSr = 23;
inline constexpr std::size_t kWsColWl = 24;
inline constexpr std::size_t kWsColWr = 25;
inline constexpr std::size_t kWsDfOrig = 26;
inline constexpr std::size_t kWsTotalFields = 27;

// In Pass 4ab/4c/5a/5b when max_ncolors <= 4, d_col_f aliases kWsP0..kWsP3
// (dl/dr/pl/pr are dead after Stage 3b). Guard the contiguous 4-slot range.
static_assert(kWsP0 + 4 == kWsP4 && kWsP4 < kWsPres + kWsTotalFields,
              "d_col_f 4-colour workspace alias requires 4 contiguous slots starting at kWsP0");
static_assert(kWsP0 > kWsDiff && kWsP3 < kWsDf,
              "d_col_f alias must not overlap live kWsPres/kWsFlat/kWsDiff/kWsDf..kWsDfOrig");

// Portable relaxed atomic flag store for error/fallback flags across OpenMP,
// OpenCL C++2021 (Level Zero SPIR-V), CUDA, HIP, and host CPU.
ENZO_HD inline void ppm_atomic_store_flag(std::int32_t *ptr, std::int32_t val) noexcept {
#if defined(ENZO_GRAPH_OPENCL_CPP)
  atomic_store_explicit(reinterpret_cast<volatile atomic_int *>(ptr), static_cast<int>(val),
                        memory_order_relaxed);
#elif defined(ENZO_GPU_GRAPH_DEVICE) && (defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__))
  atomicExch(reinterpret_cast<int *>(ptr), static_cast<int>(val));
#elif defined(_OPENMP)
#pragma omp atomic write
  *ptr = val;
#else
  *ptr = val;
#endif
}

template <typename OffsetT, typename IdxT>
ENZO_HD inline std::size_t ppm_upper_bound_segment(const OffsetT *prefix, std::size_t n_seg,
                                                   IdxT idx) noexcept {
  std::size_t lo = 0;
  std::size_t hi = n_seg;
  while (lo + 1 < hi) {
    const std::size_t mid = lo + ((hi - lo) >> 1);
    if (prefix[mid] <= idx) {
      lo = mid;
    } else {
      hi = mid;
    }
  }
  return lo;
}

ENZO_HD inline Real ppm_effective_dt(const PpmGridDesc &gd, const PpmStepControl *ctrl) noexcept {
  return (ctrl != nullptr && ctrl->use_dt_override != 0) ? ctrl->dt_override : gd.dt;
}

// Unpacks a flat grid-local cell index into (ix, iy, iz) using unsigned 32-bit div/mod.
ENZO_HD inline void unpack_cell_coords_32(std::size_t cell, int nx, int ny, int &ix, int &iy,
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

ENZO_HD inline int gd_dim(const PpmGridDesc &gd, int axis) noexcept {
  return (axis == 0) ? gd.dims[0] : ((axis == 1) ? gd.dims[1] : gd.dims[2]);
}
ENZO_HD inline int gd_start(const PpmGridDesc &gd, int axis) noexcept {
  return (axis == 0) ? gd.start[0] : ((axis == 1) ? gd.start[1] : gd.start[2]);
}
ENZO_HD inline int gd_end(const PpmGridDesc &gd, int axis) noexcept {
  return (axis == 0) ? gd.end[0] : ((axis == 1) ? gd.end[1] : gd.end[2]);
}
ENZO_HD inline int gd_active(const PpmGridDesc &gd, int axis) noexcept {
  return (axis == 0) ? gd.active[0] : ((axis == 1) ? gd.active[1] : gd.active[2]);
}
ENZO_HD inline std::size_t gd_cw_offset(const PpmGridDesc &gd, int axis) noexcept {
  return (axis == 0) ? gd.cw_offset[0] : ((axis == 1) ? gd.cw_offset[1] : gd.cw_offset[2]);
}

ENZO_HD inline int find_grid_index(const std::size_t *offsets, int ngrids,
                                   std::size_t idx) noexcept {
  return static_cast<int>(ppm_upper_bound_segment(offsets, static_cast<std::size_t>(ngrids), idx));
}

ENZO_HD inline int dir_vel_field(const enzo::eos::FieldIndexBundle &fb, int dir,
                                 int comp) noexcept {
  const int axis = (dir + comp) % 3;
  if (axis == 0) {
    return fb.vel1;
  }
  if (axis == 1) {
    return fb.vel2;
  }
  return fb.vel3;
}

ENZO_HD inline bool dir_vel_active(int rank, int dir, int comp) noexcept {
  const int axis = (dir + comp) % 3;
  return (axis < rank);
}

ENZO_HD inline Real load_field_safe(const Real *bslab, std::size_t stride, int field_idx,
                                    std::size_t cell) noexcept {
  return (field_idx >= 0) ? bslab[static_cast<std::size_t>(field_idx) * stride + cell] : Real(0.0);
}

ENZO_HD inline std::size_t axis_stride(int axis, int nx, int ny) noexcept {
  return (axis == 0) ? std::size_t(1)
                     : ((axis == 1) ? static_cast<std::size_t>(nx)
                                    : static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
}

ENZO_HD inline int coord_along(int axis, int ix, int iy, int iz) noexcept {
  return (axis == 0) ? ix : ((axis == 1) ? iy : iz);
}

ENZO_HD inline std::size_t cell_index_3d(int ix, int iy, int iz, int nx, int ny) noexcept {
  return (static_cast<std::size_t>(iz) * static_cast<std::size_t>(ny) +
          static_cast<std::size_t>(iy)) *
             static_cast<std::size_t>(nx) +
         static_cast<std::size_t>(ix);
}

ENZO_HD inline PpmSweepParams make_grid_sweep_params(const PpmSweepParams &base, Real dt, int rank,
                                                     int gravity_on) noexcept {
  PpmSweepParams out = base;
  out.dt = dt;
  out.rank = rank;
  out.gravity_on = gravity_on;
  return out;
}

ENZO_HD inline PpmHydroParabolas load_parabolas(const Real *ws, std::size_t total_cells,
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

ENZO_HD inline void store_parabolas(Real *ws, std::size_t total_cells, std::size_t gcell,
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

ENZO_HD inline Real transverse_vel_diff(const Real *bslab, std::size_t fstride, int vel_f,
                                        std::size_t cell, std::size_t s_dir, std::size_t s_t,
                                        std::size_t t_off) noexcept {
  const std::size_t cm = cell - t_off * s_t;
  const std::size_t cp = cell + t_off * s_t;
  const Real vm0 = load_field_safe(bslab, fstride, vel_f, cm);
  const Real vmm = load_field_safe(bslab, fstride, vel_f, cm - s_dir);
  const Real vp0 = load_field_safe(bslab, fstride, vel_f, cp);
  const Real vpm = load_field_safe(bslab, fstride, vel_f, cp - s_dir);
  return (vm0 + vmm) - (vp0 + vpm);
}

ENZO_HD inline Real compute_calcdiss_diff1(const PpmGridDesc &gd, const Real *cw_all, int dir,
                                           int ix, int iy, int iz, std::size_t cell,
                                           std::size_t cell_m1, int u_f, int v_f, int w_f,
                                           bool v_on, bool w_on) noexcept {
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

  const int dim_t1 = gd_dim(gd, t1_axis);
  if (dim_t1 > 1 && t1 > 0 && t1 < dim_t1 - 1 && v_on) {
    const Real vdiff1 = transverse_vel_diff(bslab, fstride, v_f, cell, s_dir, s_t1, 1);
    const Real qv = Real(0.25) * (dx_s[i_s] + dx_s[i_s - 1]) /
                    (Real(0.5) * (dy_s[t1 + 1] + dy_s[t1 - 1]) + dy_s[t1]);
    diff += qv * vdiff1;
  }

  const int dim_t2 = gd_dim(gd, t2_axis);
  if (gd_active(gd, t2_axis) > 1 && dim_t2 > 1 && t2 > 0 && t2 < dim_t2 - 1 && w_on) {
    const Real wdiff1 = transverse_vel_diff(bslab, fstride, w_f, cell, s_dir, s_t2, 1);
    const Real qw = Real(0.25) * (dx_s[i_s] + dx_s[i_s - 1]) /
                    (Real(0.5) * (dz_s[t2 + 1] + dz_s[t2 - 1]) + dz_s[t2]);
    diff += qw * wdiff1;
  }

  return kKparam * enzo::max(Real(0.0), diff);
}

ENZO_HD inline Real compute_calcdiss_difftemp2(const PpmGridDesc &gd, const Real *cw_all, int dir,
                                               int ix, int iy, int iz, std::size_t cell,
                                               std::size_t cell_m2, std::size_t cell_p1, int u_f,
                                               int v_f, int w_f, bool v_on, bool w_on) noexcept {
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

ENZO_HD inline PpmParabolaLR reconstruct_cons_parabola(Real q_m1, Real q_0, Real q_p1, Real dq_m1,
                                                       Real dq_0, Real dq_p1,
                                                       const PpmInterpCoeff &ic0,
                                                       const PpmInterpCoeff &icp,
                                                       int ppm_flattening, Real fv) noexcept {
  return ppm_mono_flat_check(
      q_m1, q_0, q_p1, ic0.c3 * q_m1 + ic0.c4 * q_0 + ic0.c5 * dq_m1 + ic0.c6 * dq_0,
      icp.c3 * q_0 + icp.c4 * q_p1 + icp.c5 * dq_0 + icp.c6 * dq_p1, ppm_flattening, fv);
}

ENZO_HD inline PpmParabolaLR reconstruct_prim_parabola(Real q_m2, Real q_m1, Real q_0, Real q_p1,
                                                       Real q_p2, const PpmInterpCoeff &icm,
                                                       const PpmInterpCoeff &ic0,
                                                       const PpmInterpCoeff &icp,
                                                       int ppm_steepening, Real stv,
                                                       int ppm_flattening, Real fv) noexcept {
  return ppm_reconstruct_scalar_cell(q_m2, q_m1, q_0, q_p1, q_p2, icm.c1, icm.c2, ic0.c1, ic0.c2,
                                     icp.c1, icp.c2, ic0.c3, ic0.c4, ic0.c5, ic0.c6, icp.c3, icp.c4,
                                     icp.c5, icp.c6, ppm_steepening, stv, ppm_flattening, fv);
}

ENZO_HD inline void store_riemann_ws(Real *ws, std::size_t total_cells, std::size_t idx,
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

ENZO_HD inline Real ppm_colour_sound_speed(Real p, Real d, const PpmSweepParams &sp) noexcept {
  return (sp.pressure_free == 1) ? sp.tiny_val : enzo::sqrt(sp.gamma * p / d);
}

ENZO_HD inline PpmColourWaveCfl ppm_colour_wave_cfl_with_cs(bool is_left, Real u, Real cs, Real dt,
                                                            Real dx2i) noexcept {
  const bool use_cs = is_left ? (u <= Real(0.0)) : (u >= Real(0.0));
  if (use_cs) {
    const Real dt_wave = is_left ? (dt * (u + cs)) : (-dt * (u - cs));
    return PpmColourWaveCfl{enzo::max(Real(0.0), dt_wave) * dx2i, true};
  }
  return PpmColourWaveCfl{dt * u * dx2i, false};
}

ENZO_HD inline PpmColourWaveCfl ppm_colour_wave_cfl_cell(bool is_left, Real u, const Real *bslab,
                                                         std::size_t fstride, int dens_f,
                                                         const Real *pres_g, std::size_t cell,
                                                         Real dt, Real dx2i,
                                                         const PpmSweepParams &sp) noexcept {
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

ENZO_HD inline PpmSubBox ppm_sweep_subbox(const PpmGridDesc &gd, int dir, int prune0, int prune1,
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

ENZO_HD inline bool ppm_unpack_subbox(const PpmSubBox &b, std::int32_t elem, int &ix, int &iy,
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
[[gnu::always_inline]] ENZO_HD inline void eval_interface_riemann_device(
    const PpmGridDesc &gd, const PpmSweepParams &bsp, const Real *d_cw, Real *d_ws,
    std::size_t total_cells, std::size_t idx, std::size_t cell, int dir, int i_s, int is,
    std::size_t s_dir, bool force_hll, bool save_df_orig, std::int32_t *d_fb_flag = nullptr,
    const PpmStepControl *ctrl = nullptr) noexcept {
  const std::size_t cm1 = cell - s_dir;
  const std::size_t idx_m1 = idx - s_dir;
  const Real *bslab = gd.baryon_slab;
  const std::size_t fstride = gd.baryon_stride;
  const Real *aslab = gd.accel_slab;
  const std::size_t astride = gd.accel_stride;
  const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
  const Real *dx_s = d_cw + gd_cw_offset(gd, dir);
  const Real dt_eff = ppm_effective_dt(gd, ctrl);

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
  const PpmSweepParams sp = make_grid_sweep_params(bsp, dt_eff, gd.rank, gd.gravity_on);
  const PpmInterfaceHydro st = ppm_compute_interface_states(
      d_m, pres_g[cm1], u_m, v_m, w_m, ge_m, gr_m, Real(0.5) / dx_s[i_s - 1], pm, d_p, pres_g[cell],
      u_p, v_p, w_p, ge_p, gr_p, Real(0.5) / dx_s[i_s], Real(0.5) * dt_eff / dx_s[i_s], pp, i_s, is,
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
      ppm_atomic_store_flag(d_fb_flag, 1);
    }
  }
}

ENZO_HD inline void subface_lr_cells(const PpmSubgridFaceDesc &sf, const PpmGridDesc &gd, int dir,
                                     std::size_t foff, std::size_t &l_idx,
                                     std::size_t &r_idx) noexcept {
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

ENZO_HD inline void write_device_subface_flux(const PpmSubgridFaceDesc &sf, std::size_t foff,
                                              std::size_t r_off, int field_idx, Real lf_val,
                                              Real rf_val) noexcept {
  const std::size_t b = sf.dim_offset + static_cast<std::size_t>(field_idx) * sf.face_size + foff;
  sf.d_flux_slab[b] = lf_val;
  sf.d_flux_slab[b + r_off] = rf_val;
}

ENZO_HD inline void eval_interface_riemann_fallback(const PpmGridDesc &gd,
                                                    const PpmSweepParams &bsp, const Real *d_cw,
                                                    Real *d_ws, std::size_t total_cells,
                                                    std::size_t idx, std::size_t cell, int dir,
                                                    int i_s, int is, std::size_t s_dir,
                                                    const PpmStepControl *ctrl = nullptr) noexcept {
  eval_interface_riemann_device<kPpmRiemannHLL>(gd, bsp, d_cw, d_ws, total_cells, idx, cell, dir,
                                                i_s, is, s_dir, true, false, nullptr, ctrl);
}

// Checks whether either cell adjacent to interface `idx` fails positivity under unmodified primary
// mass flux `kWsDfOrig` and applies in-place HLL fallback at `idx` when triggered.
ENZO_HD inline bool maybe_apply_interface_hll_fallback_device(
    const PpmGridDesc &gd, const PpmSweepParams &bsp, const Real *d_cw, Real *d_ws,
    std::size_t total_cells, std::size_t idx, std::size_t cell, int dir, int i_s, int is, int ie,
    std::size_t s_dir, const PpmStepControl *ctrl = nullptr) noexcept {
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
    eval_interface_riemann_fallback(gd, bsp, d_cw, d_ws, total_cells, idx, cell, dir, i_s, is,
                                    s_dir, ctrl);
  }
  return trigger;
}

[[gnu::always_inline]] ENZO_HD inline PpmParabolaLR reconstruct_prim_parabola_uniform(
    Real q_m2, Real q_m1, Real q_0, Real q_p1, Real q_p2, int steepen, Real steep_val, int flatten,
    Real flat_val) noexcept {
  constexpr Real kHalf = Real(0.5);
  constexpr Real kSixth = Real(1.0) / Real(6.0);
  return ppm_reconstruct_scalar_cell(q_m2, q_m1, q_0, q_p1, q_p2, kHalf, kHalf, kHalf, kHalf, kHalf,
                                     kHalf, kHalf, kHalf, kSixth, -kSixth, kHalf, kHalf, kSixth,
                                     -kSixth, steepen, steep_val, flatten, flat_val);
}

// ============================================================================
// Single-Source Per-Cell / Per-Tile Stage Kernel Bodies (OpenMP & GPU Graphs)
// ============================================================================

[[gnu::always_inline]] ENZO_HD inline void ppm_body_init_pressure(const PpmGridDesc *d_descs, const std::size_t *d_offs,
                                           int ng, std::size_t total_cells, Real *d_ws,
                                           int prob_type, int self_grav, std::size_t idx) noexcept {
  const int g = find_grid_index(d_offs, ng, idx);
  const PpmGridDesc &gd = d_descs[g];
  const std::size_t cell = idx - gd.cell_offset;
  d_ws[kWsPres * total_cells + idx] = ppm_compute_pressure_cell(
      gd.baryon_slab, gd.baryon_stride, cell, gd.fb, gd.eos_p, prob_type, self_grav);
}

ENZO_HD inline void ppm_body_stage1a(const PpmGridDesc *d_descs, const std::size_t *d_offs, int ng,
                                     std::size_t total_cells, const Real *d_cw, Real *d_ws,
                                     const PpmSweepParams &bsp, int dir, std::size_t idx) noexcept {
  const int g = find_grid_index(d_offs, ng, idx);
  const PpmGridDesc &gd = d_descs[g];
  if (dir >= gd.rank || gd_active(gd, dir) <= 1) {
    return;
  }
  const std::size_t cell = idx - gd.cell_offset;
  const int nx = gd.dims[0];
  const int ny = gd.dims[1];
  int ix = 0, iy = 0, iz = 0;
  unpack_cell_coords_32(cell, nx, ny, ix, iy, iz);
  const int i_s = coord_along(dir, ix, iy, iz);
  const int is = gd_start(gd, dir);
  const int ie = gd_end(gd, dir);
  if (i_s < is - 1 || i_s > ie + 1) {
    return;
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
      load_field_safe(bslab, fstride, gd.fb.dens, c_isp), pm2, pm1, pp1, pp2, p_is_v, pres_g[c_isp],
      load_field_safe(bslab, fstride, gd.fb.te, cm2),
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

ENZO_HD inline void ppm_body_stage1b(const PpmGridDesc *d_descs, const std::size_t *d_offs, int ng,
                                     std::size_t total_cells, const Real *d_cw, Real *d_ws,
                                     const PpmSweepParams &bsp, const PpmStepControl *ctrl, int dir,
                                     std::size_t idx) noexcept {
  const int g = find_grid_index(d_offs, ng, idx);
  const PpmGridDesc &gd = d_descs[g];
  if (dir >= gd.rank || gd_active(gd, dir) <= 1) {
    return;
  }
  const std::size_t cell = idx - gd.cell_offset;
  const int nx = gd.dims[0];
  const int ny = gd.dims[1];
  int ix = 0, iy = 0, iz = 0;
  unpack_cell_coords_32(cell, nx, ny, ix, iy, iz);
  const int i_s = coord_along(dir, ix, iy, iz);
  const int is = gd_start(gd, dir);
  const int ie = gd_end(gd, dir);
  const std::size_t s_dir = axis_stride(dir, nx, ny);
  const Real dt_eff = ppm_effective_dt(gd, ctrl);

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
    diff_v = s * enzo::min(dtmax, (kNu2 + kNu3 * sk) * dx_s[i_s + 1] / dt_eff);
  }
  d_ws[kWsDiff * total_cells + idx] = diff_v;
}

template <bool kClean>
[[gnu::always_inline]] ENZO_HD inline void ppm_body_stage2_unif_elem(const PpmGridDesc &gd, const PpmSweepParams &bsp,
                                              const Real *d_cw, Real *d_ws, std::size_t total_cells,
                                              int dir, int prune0, int prune1,
                                              std::int32_t elem) noexcept {
  const PpmSubBox b = ppm_sweep_subbox(gd, dir, prune0, prune1, -1, 1);
  int ix = 0, iy = 0, iz = 0;
  if (!ppm_unpack_subbox(b, elem, ix, iy, iz)) {
    return;
  }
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
  const Real fv =
      (!kClean && bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + idx] : Real(0.0);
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
      stv = ppm_steepen_coeff(d_m2, d_m1, d_0, d_p1, d_p2, pres_g[cm1], pres_g[cp1], dx0, dx0, dx0,
                              dx0, dx0, bsp.gamma, bsp.tiny_val);
    }
  }

  PpmHydroParabolas out{};
  const PpmParabolaLR dp_lr = reconstruct_prim_parabola_uniform(d_m2, d_m1, d_0, d_p1, d_p2,
                                                                steep_flag, stv, flat_flag, fv);
  out.dl = dp_lr.ql;
  out.dr = dp_lr.qr;

  const PpmParabolaLR pp_lr =
      reconstruct_prim_parabola_uniform(pres_g[cm2], pres_g[cm1], pres_g[cell], pres_g[cp1],
                                        pres_g[cp2], 0, Real(0.0), flat_flag, fv);
  out.pl = pp_lr.ql;
  out.pr = pp_lr.qr;

  const PpmParabolaLR up_lr = reconstruct_prim_parabola_uniform(
      load_field_safe(bslab, fstride, u_f, cm2), load_field_safe(bslab, fstride, u_f, cm1),
      load_field_safe(bslab, fstride, u_f, cell), load_field_safe(bslab, fstride, u_f, cp1),
      load_field_safe(bslab, fstride, u_f, cp2), 0, Real(0.0), flat_flag, fv);
  out.ul = up_lr.ql;
  out.ur = up_lr.qr;

  if (v_on) {
    const PpmParabolaLR vp_lr = reconstruct_prim_parabola_uniform(
        load_field_safe(bslab, fstride, v_f, cm2), load_field_safe(bslab, fstride, v_f, cm1),
        load_field_safe(bslab, fstride, v_f, cell), load_field_safe(bslab, fstride, v_f, cp1),
        load_field_safe(bslab, fstride, v_f, cp2), 0, Real(0.0), flat_flag, fv);
    out.vl = vp_lr.ql;
    out.vr = vp_lr.qr;
  }
  if (w_on) {
    const PpmParabolaLR wp_lr = reconstruct_prim_parabola_uniform(
        load_field_safe(bslab, fstride, w_f, cm2), load_field_safe(bslab, fstride, w_f, cm1),
        load_field_safe(bslab, fstride, w_f, cell), load_field_safe(bslab, fstride, w_f, cp1),
        load_field_safe(bslab, fstride, w_f, cp2), 0, Real(0.0), flat_flag, fv);
    out.wl = wp_lr.ql;
    out.wr = wp_lr.qr;
  }
  if (bsp.dual_energy == 1 && gd.fb.ge >= 0) {
    const PpmParabolaLR gep = reconstruct_prim_parabola_uniform(
        load_field_safe(bslab, fstride, gd.fb.ge, cm2),
        load_field_safe(bslab, fstride, gd.fb.ge, cm1),
        load_field_safe(bslab, fstride, gd.fb.ge, cell),
        load_field_safe(bslab, fstride, gd.fb.ge, cp1),
        load_field_safe(bslab, fstride, gd.fb.ge, cp2), 0, Real(0.0), flat_flag, fv);
    out.gel = gep.ql;
    out.ger = gep.qr;
  }
  store_parabolas(d_ws, total_cells, idx, out);
}

ENZO_HD inline void ppm_body_stage2_general_cell(const PpmGridDesc *d_descs,
                                                 const std::size_t *d_offs, int ng,
                                                 std::size_t total_cells, const Real *d_cw,
                                                 Real *d_ws, const PpmSweepParams &bsp,
                                                 const PpmStepControl *ctrl, int dir,
                                                 std::size_t idx) noexcept {
  const int g = find_grid_index(d_offs, ng, idx);
  const PpmGridDesc &gd = d_descs[g];
  if (dir >= gd.rank || gd_active(gd, dir) <= 1) {
    return;
  }
  const std::size_t cell = idx - gd.cell_offset;
  const int nx = gd.dims[0];
  const int ny = gd.dims[1];
  int ix = 0, iy = 0, iz = 0;
  unpack_cell_coords_32(cell, nx, ny, ix, iy, iz);
  const int i_s = coord_along(dir, ix, iy, iz);
  const int is = gd_start(gd, dir);
  const int ie = gd_end(gd, dir);
  if (i_s < is - 1 || i_s > ie + 1) {
    return;
  }
  const std::size_t s_dir = axis_stride(dir, nx, ny);
  const Real *bslab = gd.baryon_slab;
  const std::size_t fstride = gd.baryon_stride;
  const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
  const Real *dx_s = d_cw + gd_cw_offset(gd, dir);
  const Real dt_eff = ppm_effective_dt(gd, ctrl);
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
  const PpmInterpCoeff ic0 = is_unif ? ppm_uniform_interp_coeff(dx_s[0], dt_eff)
                                     : ppm_compute_interp_coeff(dx_s[i_s - 2], dx_s[i_s - 1],
                                                                dx_s[i_s], dx_s[i_s + 1], dt_eff);
  const PpmInterpCoeff icm = is_unif ? PpmInterpCoeff(ic0)
                                     : ppm_compute_interp_coeff(dx_s[dx_m3_i], dx_s[i_s - 2],
                                                                dx_s[i_s - 1], dx_s[i_s], dt_eff);
  const PpmInterpCoeff icp = is_unif
                                 ? PpmInterpCoeff(ic0)
                                 : ppm_compute_interp_coeff(dx_s[i_s - 1], dx_s[i_s], dx_s[i_s + 1],
                                                            dx_s[i_s + 2], dt_eff);

  const Real fv = (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + idx] : Real(0.0);
  const Real d_m2 = load_field_safe(bslab, fstride, gd.fb.dens, cm2);
  const Real d_m1 = load_field_safe(bslab, fstride, gd.fb.dens, cm1);
  const Real d_0 = load_field_safe(bslab, fstride, gd.fb.dens, cell);
  const Real d_p1 = load_field_safe(bslab, fstride, gd.fb.dens, cp1);
  const Real d_p2 = load_field_safe(bslab, fstride, gd.fb.dens, cp2);
  const Real stv = (bsp.ppm_steepening != 0)
                       ? ppm_steepen_coeff(d_m2, d_m1, d_0, d_p1, d_p2, pres_g[cm1], pres_g[cp1],
                                           dx_s[i_s - 2], dx_s[i_s - 1], dx_s[i_s], dx_s[i_s + 1],
                                           dx_s[i_s + 2], bsp.gamma, bsp.tiny_val)
                       : Real(0.0);

  PpmHydroParabolas out{};
  const PpmParabolaLR dp_lr = reconstruct_prim_parabola(
      d_m2, d_m1, d_0, d_p1, d_p2, icm, ic0, icp, bsp.ppm_steepening, stv, bsp.ppm_flattening, fv);
  out.dl = dp_lr.ql;
  out.dr = dp_lr.qr;

  const PpmParabolaLR pp_lr =
      reconstruct_prim_parabola(pres_g[cm2], pres_g[cm1], pres_g[cell], pres_g[cp1], pres_g[cp2],
                                icm, ic0, icp, 0, Real(0.0), bsp.ppm_flattening, fv);
  out.pl = pp_lr.ql;
  out.pr = pp_lr.qr;

  const PpmParabolaLR up_lr = reconstruct_prim_parabola(
      load_field_safe(bslab, fstride, u_f, cm2), load_field_safe(bslab, fstride, u_f, cm1),
      load_field_safe(bslab, fstride, u_f, cell), load_field_safe(bslab, fstride, u_f, cp1),
      load_field_safe(bslab, fstride, u_f, cp2), icm, ic0, icp, 0, Real(0.0), bsp.ppm_flattening,
      fv);
  out.ul = up_lr.ql;
  out.ur = up_lr.qr;

  if (v_on) {
    const PpmParabolaLR vp_lr = reconstruct_prim_parabola(
        load_field_safe(bslab, fstride, v_f, cm2), load_field_safe(bslab, fstride, v_f, cm1),
        load_field_safe(bslab, fstride, v_f, cell), load_field_safe(bslab, fstride, v_f, cp1),
        load_field_safe(bslab, fstride, v_f, cp2), icm, ic0, icp, 0, Real(0.0), bsp.ppm_flattening,
        fv);
    out.vl = vp_lr.ql;
    out.vr = vp_lr.qr;
  }
  if (w_on) {
    const PpmParabolaLR wp_lr = reconstruct_prim_parabola(
        load_field_safe(bslab, fstride, w_f, cm2), load_field_safe(bslab, fstride, w_f, cm1),
        load_field_safe(bslab, fstride, w_f, cell), load_field_safe(bslab, fstride, w_f, cp1),
        load_field_safe(bslab, fstride, w_f, cp2), icm, ic0, icp, 0, Real(0.0), bsp.ppm_flattening,
        fv);
    out.wl = wp_lr.ql;
    out.wr = wp_lr.qr;
  }
  if (bsp.dual_energy == 1 && gd.fb.ge >= 0) {
    const PpmParabolaLR gep =
        reconstruct_prim_parabola(load_field_safe(bslab, fstride, gd.fb.ge, cm2),
                                  load_field_safe(bslab, fstride, gd.fb.ge, cm1),
                                  load_field_safe(bslab, fstride, gd.fb.ge, cell),
                                  load_field_safe(bslab, fstride, gd.fb.ge, cp1),
                                  load_field_safe(bslab, fstride, gd.fb.ge, cp2), icm, ic0, icp, 0,
                                  Real(0.0), bsp.ppm_flattening, fv);
    out.gel = gep.ql;
    out.ger = gep.qr;
  }
  store_parabolas(d_ws, total_cells, idx, out);
}

ENZO_HD inline void ppm_body_stage2a_cons_cell(const PpmGridDesc *d_descs,
                                               const std::size_t *d_offs, int ng,
                                               std::size_t total_cells, const Real *d_cw,
                                               Real *d_ws, const PpmSweepParams &bsp,
                                               const PpmStepControl *ctrl, int dir,
                                               std::size_t idx) noexcept {
  const int g = find_grid_index(d_offs, ng, idx);
  const PpmGridDesc &gd = d_descs[g];
  if (dir >= gd.rank || gd_active(gd, dir) <= 1) {
    return;
  }
  const std::size_t cell = idx - gd.cell_offset;
  const int nx = gd.dims[0];
  const int ny = gd.dims[1];
  int ix = 0, iy = 0, iz = 0;
  unpack_cell_coords_32(cell, nx, ny, ix, iy, iz);
  const int i_s = coord_along(dir, ix, iy, iz);
  const int is = gd_start(gd, dir);
  const int ie = gd_end(gd, dir);
  if (i_s < is - 2 || i_s > ie + 2) {
    return;
  }
  const std::size_t s_dir = axis_stride(dir, nx, ny);
  const Real *bslab = gd.baryon_slab;
  const std::size_t fstride = gd.baryon_stride;
  const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
  const Real *dx_s = d_cw + gd_cw_offset(gd, dir);
  const Real dt_eff = ppm_effective_dt(gd, ctrl);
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
                                ? ppm_uniform_interp_coeff(dx_s[0], dt_eff)
                                : ppm_compute_interp_coeff(dx_s[dx_m2_i], dx_s[i_s - 1], dx_s[i_s],
                                                           dx_s[dx_p1_i], dt_eff);
  const PpmPrimSlope5 sl = ppm_char_slope_cell(
      load_field_safe(bslab, fstride, gd.fb.dens, cm1),
      load_field_safe(bslab, fstride, gd.fb.dens, cell),
      load_field_safe(bslab, fstride, gd.fb.dens, cp1), load_field_safe(bslab, fstride, u_f, cm1),
      load_field_safe(bslab, fstride, u_f, cell), load_field_safe(bslab, fstride, u_f, cp1),
      v_on ? load_field_safe(bslab, fstride, v_f, cm1) : Real(0.0),
      v_on ? load_field_safe(bslab, fstride, v_f, cell) : Real(0.0),
      v_on ? load_field_safe(bslab, fstride, v_f, cp1) : Real(0.0),
      w_on ? load_field_safe(bslab, fstride, w_f, cm1) : Real(0.0),
      w_on ? load_field_safe(bslab, fstride, w_f, cell) : Real(0.0),
      w_on ? load_field_safe(bslab, fstride, w_f, cp1) : Real(0.0), pres_g[cm1], pres_g[cell],
      pres_g[cp1], ic.c1, ic.c2, ic.dxdt2, bsp.gamma, bsp.tiny_val, bsp.pressure_free, bsp.pos_rec);
  d_ws[kWsDf * total_cells + idx] = sl.dd;
  d_ws[kWsEf * total_cells + idx] = sl.du;
  d_ws[kWsUf * total_cells + idx] = sl.dv;
  d_ws[kWsVf * total_cells + idx] = sl.dw;
  d_ws[kWsWf * total_cells + idx] = sl.dp;
}

ENZO_HD inline void ppm_body_stage2b_cons_cell(const PpmGridDesc *d_descs,
                                               const std::size_t *d_offs, int ng,
                                               std::size_t total_cells, const Real *d_cw,
                                               Real *d_ws, const PpmSweepParams &bsp,
                                               const PpmStepControl *ctrl, int dir,
                                               std::size_t idx) noexcept {
  const int g = find_grid_index(d_offs, ng, idx);
  const PpmGridDesc &gd = d_descs[g];
  if (dir >= gd.rank || gd_active(gd, dir) <= 1) {
    return;
  }
  const std::size_t cell = idx - gd.cell_offset;
  const int nx = gd.dims[0];
  const int ny = gd.dims[1];
  int ix = 0, iy = 0, iz = 0;
  unpack_cell_coords_32(cell, nx, ny, ix, iy, iz);
  const int i_s = coord_along(dir, ix, iy, iz);
  const int is = gd_start(gd, dir);
  const int ie = gd_end(gd, dir);
  if (i_s < is - 1 || i_s > ie + 1) {
    return;
  }
  const std::size_t s_dir = axis_stride(dir, nx, ny);
  const Real *bslab = gd.baryon_slab;
  const std::size_t fstride = gd.baryon_stride;
  const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
  const Real *dx_s = d_cw + gd_cw_offset(gd, dir);
  const Real dt_eff = ppm_effective_dt(gd, ctrl);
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
                                 ? ppm_uniform_interp_coeff(dx_s[0], dt_eff)
                                 : ppm_compute_interp_coeff(dx_s[i_s - 2], dx_s[i_s - 1], dx_s[i_s],
                                                            dx_s[i_s + 1], dt_eff);
  const PpmInterpCoeff icp = (gd.uniform_dx[dir] != 0)
                                 ? PpmInterpCoeff(ic0)
                                 : ppm_compute_interp_coeff(dx_s[i_s - 1], dx_s[i_s], dx_s[i_s + 1],
                                                            dx_s[i_s + 2], dt_eff);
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
    const Real stv = ppm_steepen_coeff(
        load_field_safe(bslab, fstride, gd.fb.dens, cm2), d_m1, d_0, d_p1,
        load_field_safe(bslab, fstride, gd.fb.dens, cp2), pres_g[cm1], pres_g[cp1], dx_s[i_s - 2],
        dx_s[i_s - 1], dx_s[i_s], dx_s[i_s + 1], dx_s[i_s + 2], bsp.gamma, bsp.tiny_val);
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

  const PpmParabolaLR vp_lr =
      reconstruct_cons_parabola(v_on ? load_field_safe(bslab, fstride, v_f, cm1) : Real(0.0),
                                v_on ? load_field_safe(bslab, fstride, v_f, cell) : Real(0.0),
                                v_on ? load_field_safe(bslab, fstride, v_f, cp1) : Real(0.0),
                                dv_g[cm1], dv_g[cell], dv_g[cp1], ic0, icp, bsp.ppm_flattening, fv);
  out.vl = vp_lr.ql;
  out.vr = vp_lr.qr;

  const PpmParabolaLR wp_lr =
      reconstruct_cons_parabola(w_on ? load_field_safe(bslab, fstride, w_f, cm1) : Real(0.0),
                                w_on ? load_field_safe(bslab, fstride, w_f, cell) : Real(0.0),
                                w_on ? load_field_safe(bslab, fstride, w_f, cp1) : Real(0.0),
                                dw_g[cm1], dw_g[cell], dw_g[cp1], ic0, icp, bsp.ppm_flattening, fv);
  out.wl = wp_lr.ql;
  out.wr = wp_lr.qr;

  if (bsp.dual_energy == 1 && gd.fb.ge >= 0) {
    const int dx_m3_i = (i_s >= 3) ? (i_s - 3) : 0;
    const PpmInterpCoeff icm = (gd.uniform_dx[dir] != 0)
                                   ? PpmInterpCoeff(ic0)
                                   : ppm_compute_interp_coeff(dx_s[dx_m3_i], dx_s[i_s - 2],
                                                              dx_s[i_s - 1], dx_s[i_s], dt_eff);
    const PpmParabolaLR gep =
        reconstruct_prim_parabola(load_field_safe(bslab, fstride, gd.fb.ge, cm2),
                                  load_field_safe(bslab, fstride, gd.fb.ge, cm1),
                                  load_field_safe(bslab, fstride, gd.fb.ge, cell),
                                  load_field_safe(bslab, fstride, gd.fb.ge, cp1),
                                  load_field_safe(bslab, fstride, gd.fb.ge, cp2), icm, ic0, icp, 0,
                                  Real(0.0), bsp.ppm_flattening, fv);
    out.gel = gep.ql;
    out.ger = gep.qr;
  }
  store_parabolas(d_ws, total_cells, idx, out);
}

template <int kRiemann>
[[gnu::always_inline]] ENZO_HD inline void ppm_body_stage3_elem(const PpmGridDesc &gd, const PpmSweepParams &bsp,
                                         const Real *d_cw, Real *d_ws, std::size_t total_cells,
                                         int dir, int prune0, int prune1, bool do_fb_stage,
                                         std::int32_t *d_fb_flag, const PpmStepControl *ctrl,
                                         std::int32_t elem) noexcept {
  const PpmSubBox b = ppm_sweep_subbox(gd, dir, prune0, prune1, 0, 1);
  int ix = 0, iy = 0, iz = 0;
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
  eval_interface_riemann_device<kRiemann>(gd, bsp, d_cw, d_ws, total_cells, idx, cell, dir, i_s, is,
                                          s_dir, false, do_fb_stage, d_fb_flag, ctrl);
}

ENZO_HD inline void ppm_body_stage3b_fallback_elem(const PpmGridDesc &gd, const PpmSweepParams &bsp,
                                                   const Real *d_cw, Real *d_ws,
                                                   std::size_t total_cells, int dir, int prune0,
                                                   int prune1, const PpmStepControl *ctrl,
                                                   std::int32_t elem) noexcept {
  const PpmSubBox b = ppm_sweep_subbox(gd, dir, prune0, prune1, 0, 1);
  int ix = 0, iy = 0, iz = 0;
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
  eval_interface_riemann_fallback(gd, bsp, d_cw, d_ws, total_cells, idx, cell, dir, i_s, is, s_dir,
                                  ctrl);
}

template <bool kUpwindOnly>
[[gnu::always_inline]] ENZO_HD inline void ppm_body_stage4_unif_elem(
    const PpmGridDesc &gd, const PpmSweepParams &bsp, const Real *d_cw, const int *d_colnum,
    const Real *d_ws, Real *d_col_f, std::size_t total_cells, int dir, int prune0, int prune1,
    int c0, int nchunk, const PpmStepControl *ctrl, std::int32_t elem) noexcept {
  if (c0 >= gd.ncolors) {
    return;
  }
  const PpmSubBox b = ppm_sweep_subbox(gd, dir, prune0, prune1, 0, 1);
  int ix = 0, iy = 0, iz = 0;
  if (!ppm_unpack_subbox(b, elem, ix, iy, iz)) {
    return;
  }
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
  const Real dt_eff = ppm_effective_dt(gd, ctrl);
  const int u_f = dir_vel_field(gd.fb, dir, 0);

  if (kUpwindOnly || (need_l != need_r)) {
    const std::size_t q_cell = need_l ? (cell - s_dir) : cell;
    const std::size_t q_idx = need_l ? (idx - s_dir) : idx;
    const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
    const Real u_q = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, q_cell);
    const PpmColourWaveCfl wc =
        ppm_colour_wave_cfl_cell(need_l, u_q, gd.baryon_slab, gd.baryon_stride, gd.fb.dens, pres_g,
                                 q_cell, dt_eff, dx2i, bsp);
    const Real col_s = d_ws[(need_l ? kWsColSl : kWsColSr) * total_cells + idx];
    const Real col_w = need_l ? col_wl : col_wr;
    Real b_q = Real(0.0);
    Real b_l = Real(0.0);
    Real b_r = Real(0.0);
    ppm_upwind_char_weights(need_l, wc.use_cs, wc.w_arg, col_s, b_q, b_l, b_r);
    const Real fv_q = (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + q_idx] : Real(0.0);
    const std::size_t qm2 = q_cell - 2 * s_dir;
    const std::size_t qm1 = q_cell - s_dir;
    const std::size_t qp1 = q_cell + s_dir;
    const std::size_t qp2 = q_cell + 2 * s_dir;

    for (int lc = 0; lc < lc_end; ++lc) {
      const int cf = d_colnum[gd.color_offset + c0 + lc];
      const Real *c_arr = gd.baryon_slab + static_cast<std::size_t>(cf) * gd.baryon_stride;
      const Real cq = c_arr[q_cell];
      const PpmParabolaLR cp =
          reconstruct_prim_parabola_uniform(c_arr[qm2], c_arr[qm1], cq, c_arr[qp1], c_arr[qp2], 0,
                                            Real(0.0), bsp.ppm_flattening, fv_q);
      const Real col_v = enzo::max(b_q * cq + b_l * cp.ql + b_r * cp.qr, bsp.color_floor_val);
      d_col_f[static_cast<std::size_t>(lc) * total_cells + idx] = col_w * col_v;
    }
  } else {
    if constexpr (!kUpwindOnly) {
      const std::size_t cm1 = cell - s_dir;
      const std::size_t idx_m1 = idx - s_dir;
      const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
      const Real u_m = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, cm1);
      const PpmColourWaveCfl wcl = ppm_colour_wave_cfl_cell(
          true, u_m, gd.baryon_slab, gd.baryon_stride, gd.fb.dens, pres_g, cm1, dt_eff, dx2i, bsp);
      const Real wl_arg = wcl.w_arg;
      const Real u_p = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, cell);
      const PpmColourWaveCfl wcr =
          ppm_colour_wave_cfl_cell(false, u_p, gd.baryon_slab, gd.baryon_stride, gd.fb.dens, pres_g,
                                   cell, dt_eff, dx2i, bsp);
      const bool right_pos = wcr.use_cs;
      const Real wr_arg = wcr.w_arg;
      const Real col_sl = d_ws[kWsColSl * total_cells + idx];
      const Real col_sr = d_ws[kWsColSr * total_cells + idx];
      const Real fv_m =
          (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + idx_m1] : Real(0.0);
      const Real fv_p = (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + idx] : Real(0.0);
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
        const PpmParabolaLR cp_m = reconstruct_prim_parabola_uniform(
            c_arr[cm3], c_m2, c_m1, c_0, c_p1, 0, Real(0.0), bsp.ppm_flattening, fv_m);
        const PpmParabolaLR cp_p = reconstruct_prim_parabola_uniform(
            c_m2, c_m1, c_0, c_p1, c_arr[cp2], 0, Real(0.0), bsp.ppm_flattening, fv_p);
        const Real colls_v = enzo::max(ppm_char_avg_left(c_m1, cp_m.ql, cp_m.qr, wl_arg) * col_sl,
                                       bsp.color_floor_val);
        const Real col_r_avg = right_pos ? ppm_char_avg_right_pos(c_0, cp_p.ql, cp_p.qr, wr_arg)
                                         : ppm_char_avg_right(c_0, cp_p.ql, cp_p.qr, wr_arg);
        const Real colrs_v = enzo::max(col_r_avg * col_sr, bsp.color_floor_val);
        d_col_f[static_cast<std::size_t>(lc) * total_cells + idx] =
            col_wl * colls_v + col_wr * colrs_v;
      }
    }
  }
}

ENZO_HD inline void ppm_body_stage4_general_cell(const PpmGridDesc *d_descs,
                                                 const std::size_t *d_offs, int ng,
                                                 std::size_t total_cells, const Real *d_cw,
                                                 const int *d_colnum, const Real *d_ws,
                                                 Real *d_col_f, const PpmSweepParams &bsp,
                                                 const PpmStepControl *ctrl, int dir, int c0,
                                                 int nchunk, std::size_t idx) noexcept {
  const int g = find_grid_index(d_offs, ng, idx);
  const PpmGridDesc &gd = d_descs[g];
  if (dir >= gd.rank || gd_active(gd, dir) <= 1 || c0 >= gd.ncolors) {
    return;
  }
  const std::size_t cell = idx - gd.cell_offset;
  const int nx = gd.dims[0];
  const int ny = gd.dims[1];
  int ix = 0, iy = 0, iz = 0;
  unpack_cell_coords_32(cell, nx, ny, ix, iy, iz);
  const int i_s = coord_along(dir, ix, iy, iz);
  if (i_s < gd_start(gd, dir) || i_s > gd_end(gd, dir) + 1) {
    return;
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
    return;
  }
  const std::size_t s_dir = axis_stride(dir, nx, ny);
  const std::size_t cm1 = cell - s_dir;
  const std::size_t idx_m1 = idx - s_dir;
  const Real *pres_g = d_ws + kWsPres * total_cells + gd.cell_offset;
  const Real *dx_s = d_cw + gd_cw_offset(gd, dir);
  const Real dt_eff = ppm_effective_dt(gd, ctrl);
  const int u_f = dir_vel_field(gd.fb, dir, 0);
  const bool is_unif = (gd.uniform_dx[dir] != 0);
  constexpr Real kHalf = Real(0.5);
  constexpr Real kSixth = Real(1.0) / Real(6.0);

  Real wl_arg = Real(0.0);
  Real col_sl = Real(0.0);
  Real fv_m = Real(0.0);
  PpmInterpCoeff icm_l{}, ic0_l{}, icp_l{};
  if (need_l) {
    const Real u_m = load_field_safe(gd.baryon_slab, gd.baryon_stride, u_f, cm1);
    const Real dx2i_m = kHalf / (is_unif ? dx_s[0] : dx_s[i_s - 1]);
    const PpmColourWaveCfl wcl = ppm_colour_wave_cfl_cell(
        true, u_m, gd.baryon_slab, gd.baryon_stride, gd.fb.dens, pres_g, cm1, dt_eff, dx2i_m, bsp);
    wl_arg = wcl.w_arg;
    col_sl = d_ws[kWsColSl * total_cells + idx];
    fv_m = (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + idx_m1] : Real(0.0);
    if (!is_unif) {
      const int im1 = i_s - 1;
      const int dx_m3_i = (im1 >= 3) ? (im1 - 3) : 0;
      icm_l =
          ppm_compute_interp_coeff(dx_s[dx_m3_i], dx_s[im1 - 2], dx_s[im1 - 1], dx_s[im1], dt_eff);
      ic0_l =
          ppm_compute_interp_coeff(dx_s[im1 - 2], dx_s[im1 - 1], dx_s[im1], dx_s[im1 + 1], dt_eff);
      icp_l =
          ppm_compute_interp_coeff(dx_s[im1 - 1], dx_s[im1], dx_s[im1 + 1], dx_s[im1 + 2], dt_eff);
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
    const PpmColourWaveCfl wcr =
        ppm_colour_wave_cfl_cell(false, u_p, gd.baryon_slab, gd.baryon_stride, gd.fb.dens, pres_g,
                                 cell, dt_eff, dx2i_p, bsp);
    right_pos = wcr.use_cs;
    wr_arg = wcr.w_arg;
    col_sr = d_ws[kWsColSr * total_cells + idx];
    fv_p = (bsp.ppm_flattening != 0) ? d_ws[kWsFlat * total_cells + idx] : Real(0.0);
    if (!is_unif) {
      const int dx_m3_i = (i_s >= 3) ? (i_s - 3) : 0;
      icm_r =
          ppm_compute_interp_coeff(dx_s[dx_m3_i], dx_s[i_s - 2], dx_s[i_s - 1], dx_s[i_s], dt_eff);
      ic0_r =
          ppm_compute_interp_coeff(dx_s[i_s - 2], dx_s[i_s - 1], dx_s[i_s], dx_s[i_s + 1], dt_eff);
      icp_r =
          ppm_compute_interp_coeff(dx_s[i_s - 1], dx_s[i_s], dx_s[i_s + 1], dx_s[i_s + 2], dt_eff);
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
          is_unif ? ppm_reconstruct_scalar_cell(c_m3, c_m2, c_m1, c_0, c_p1, kHalf, kHalf, kHalf,
                                                kHalf, kHalf, kHalf, kHalf, kHalf, kSixth, -kSixth,
                                                kHalf, kHalf, kSixth, -kSixth, 0, Real(0.0),
                                                bsp.ppm_flattening, fv_m)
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
          is_unif ? ppm_reconstruct_scalar_cell(c_m2, c_m1, c_0, c_p1, c_p2, kHalf, kHalf, kHalf,
                                                kHalf, kHalf, kHalf, kHalf, kHalf, kSixth, -kSixth,
                                                kHalf, kHalf, kSixth, -kSixth, 0, Real(0.0),
                                                bsp.ppm_flattening, fv_p)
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

ENZO_HD inline void ppm_body_stage4_multichunk_update_cell(
    const PpmGridDesc *d_descs, const std::size_t *d_offs, int ng, std::size_t total_cells,
    const int *d_colnum, const Real *d_col_f, const PpmSweepParams &bsp, int dir, int prune0,
    int prune1, int c0, int nchunk, std::size_t idx) noexcept {
  const int g = find_grid_index(d_offs, ng, idx);
  const PpmGridDesc &gd = d_descs[g];
  if (dir >= gd.rank || gd_active(gd, dir) <= 1 || c0 >= gd.ncolors) {
    return;
  }
  const std::size_t cell = idx - gd.cell_offset;
  const int nx = gd.dims[0];
  const int ny = gd.dims[1];
  int ix = 0, iy = 0, iz = 0;
  unpack_cell_coords_32(cell, nx, ny, ix, iy, iz);
  if (prune0 >= 0 && prune0 < gd.rank && gd.active[prune0] > 1) {
    const int c_p0 = coord_along(prune0, ix, iy, iz);
    if (c_p0 < gd.start[prune0] || c_p0 > gd.end[prune0]) {
      return;
    }
  }
  if (prune1 >= 0 && prune1 < gd.rank && gd.active[prune1] > 1) {
    const int c_p1 = coord_along(prune1, ix, iy, iz);
    if (c_p1 < gd.start[prune1] || c_p1 > gd.end[prune1]) {
      return;
    }
  }
  const int i_s = coord_along(dir, ix, iy, iz);
  if (i_s < gd_start(gd, dir) || i_s > gd_end(gd, dir)) {
    return;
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

ENZO_HD inline void ppm_body_stage4_multichunk_subface_elem(
    const PpmGridDesc *d_descs, const int *d_colnum, const Real *d_col_f,
    const PpmSubgridFaceDesc *d_sfd, const std::size_t *d_sfo, int n_sf, std::size_t total_cells,
    int dir, int c0, int nchunk, std::size_t eidx) noexcept {
  const int s = find_grid_index(d_sfo, n_sf, eidx);
  const PpmSubgridFaceDesc &sf = d_sfd[s];
  const PpmGridDesc &gd = d_descs[sf.grid_idx];
  if (c0 >= gd.ncolors) {
    return;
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

[[gnu::always_inline]] ENZO_HD inline void ppm_body_stage5_elem(const PpmGridDesc &gd, const PpmSweepParams &bsp,
                                         const Real *d_cw, const int *d_colnum, Real *d_ws,
                                         const Real *d_fused_col_f, std::int32_t *d_err_flag,
                                         const PpmStepControl *ctrl, std::size_t total_cells,
                                         int dir, int prune0, int prune1, bool is_last_pruned,
                                         std::int32_t elem) noexcept {
  const int s5_lo_off = is_last_pruned ? 0 : -3;
  const int s5_hi_off = is_last_pruned ? 0 : 3;
  const PpmSubBox b = ppm_sweep_subbox(gd, dir, prune0, prune1, s5_lo_off, s5_hi_off);
  int ix = 0, iy = 0, iz = 0;
  if (!ppm_unpack_subbox(b, elem, ix, iy, iz)) {
    return;
  }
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
    const Real gr_v = (gd.gravity_on == 1 && gd.accel_slab != nullptr)
                          ? gd.accel_slab[static_cast<std::size_t>(dir) * gd.accel_stride + cell]
                          : Real(0.0);
    const Real dx_i = d_cw[gd_cw_offset(gd, dir) + i_s];
    const Real dt_eff = ppm_effective_dt(gd, ctrl);
    const PpmSweepParams sp = make_grid_sweep_params(bsp, dt_eff, gd.rank, gd.gravity_on);
    const PpmCellUpdateOut upd = ppm_euler_update_cell(
        d_cur, e_cur, u_old, v_old, w_old, ge_old, gr_v, dx_i, d_ws[kWsDf * total_cells + idx],
        d_ws[kWsDf * total_cells + idx_p1], d_ws[kWsEf * total_cells + idx],
        d_ws[kWsEf * total_cells + idx_p1], d_ws[kWsUf * total_cells + idx],
        d_ws[kWsUf * total_cells + idx_p1], d_ws[kWsVf * total_cells + idx],
        d_ws[kWsVf * total_cells + idx_p1], d_ws[kWsWf * total_cells + idx],
        d_ws[kWsWf * total_cells + idx_p1], d_ws[kWsGef * total_cells + idx],
        d_ws[kWsGef * total_cells + idx_p1], d_ws[kWsUadv * total_cells + idx],
        d_ws[kWsUadv * total_cells + idx_p1], sp);
    if (upd.err != 0 && d_err_flag != nullptr) {
      ppm_atomic_store_flag(d_err_flag, upd.err);
      if (ctrl != nullptr && ctrl->d_err_ext != nullptr) {
        ppm_atomic_store_flag(ctrl->d_err_ext, upd.err);
      }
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
      const bool y_ok = (dir == 1) || (gd.rank < 2) || (iy >= gd.start[1] && iy <= gd.end[1]);
      const bool z_ok = (dir == 2) || (gd.rank < 3) || (iz >= gd.start[2] && iz <= gd.end[2]);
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
    d_ws[kWsDfOrig * total_cells + idx] = d_cur * e_cur;
  }
}

[[gnu::always_inline]] ENZO_HD inline void ppm_body_stage6_elem(const PpmGridDesc &gd, const PpmSweepParams &bsp,
                                         const Real *d_ws, std::size_t total_cells, int dir,
                                         int prune0, int prune1, bool is_last_pruned,
                                         std::int32_t elem) noexcept {
  if (gd.fb.ge < 0) {
    return;
  }
  const int s6_lo_off = is_last_pruned ? 0 : -3;
  const int s6_hi_off = is_last_pruned ? 0 : 3;
  const PpmSubBox b = ppm_sweep_subbox(gd, dir, prune0, prune1, s6_lo_off, s6_hi_off);
  int ix = 0, iy = 0, iz = 0;
  if (!ppm_unpack_subbox(b, elem, ix, iy, iz)) {
    return;
  }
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
}

ENZO_HD inline void ppm_body_stage7_subface_elem(
    const PpmGridDesc *d_descs, const int *d_colnum, const Real *d_ws, const Real *d_fused_col_f,
    const PpmSubgridFaceDesc *d_sfd, const std::size_t *d_sfo, const PpmSweepParams &bsp, int n_sf,
    std::size_t total_cells, int dir, std::size_t eidx) noexcept {
  const int s = find_grid_index(d_sfo, n_sf, eidx);
  const PpmSubgridFaceDesc &sf = d_sfd[s];
  const PpmGridDesc &gd = d_descs[sf.grid_idx];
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

ENZO_END_DECLARE_TARGET

}  // namespace enzo::ppm

#endif  // ENZO_PPM_STAGE_HELPERS_H_
