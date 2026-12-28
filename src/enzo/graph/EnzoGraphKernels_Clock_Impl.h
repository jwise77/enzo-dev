/***********************************************************************
/
/  SHARED GPU GRAPH KERNELS: DEVICE CLOCK, COSMOLOGY, CFL, COPYOLD,
/  ACCEL, COMOVING EXPANSION, & CONSERVATIVE UFG RESTRICTION (PHASE 2)
/
/  PURPOSE:
/    Eliminates per-subcycle host round-trips for CFL timestep reduction,
/    cosmology expansion a(t)/da/dt, CopyBaryonFieldToOldBaryonField,
/    potential-gradient acceleration, comoving Hubble terms, and
/    fine-to-coarse UFG projection.
/
************************************************************************/

#ifndef ENZO_GRAPH_KERNELS_CLOCK_IMPL_H_
#define ENZO_GRAPH_KERNELS_CLOCK_IMPL_H_

#include "CosmologyDevice.h"
#include "EnzoAccelKernels.h"
#include "EnzoDeviceIntrinsics.h"
#include "EnzoEOS.h"
#include "EnzoTraits.h"
#include "graph/DeviceSubtreeState.h"
#include "graph/EnzoGraphKernelCompat.h"

namespace enzo::graph::clock_detail {

ENZO_HD inline Real compute_cell_hydro_dt(const LevelGridDeviceDesc &gd, std::size_t cell,
                                          Real a_cur, Real courant) noexcept {
  const Real *bslab = gd.baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const Real rho = bslab[static_cast<std::size_t>(gd.fb.dens) * fs + cell];
  const Real te =
      (gd.fb.te >= 0) ? bslab[static_cast<std::size_t>(gd.fb.te) * fs + cell] : Real(0.0);
  const Real ge =
      (gd.fb.ge >= 0) ? bslab[static_cast<std::size_t>(gd.fb.ge) * fs + cell] : Real(0.0);
  const Real vx =
      (gd.fb.vel1 >= 0) ? bslab[static_cast<std::size_t>(gd.fb.vel1) * fs + cell] : Real(0.0);
  const Real vy = (gd.rank > 1 && gd.fb.vel2 >= 0)
                      ? bslab[static_cast<std::size_t>(gd.fb.vel2) * fs + cell]
                      : Real(0.0);
  const Real vz = (gd.rank > 2 && gd.fb.vel3 >= 0)
                      ? bslab[static_cast<std::size_t>(gd.fb.vel3) * fs + cell]
                      : Real(0.0);
  const Real pres =
      enzo::eos::compute_cell_pressure(rho, te, ge, vx, vy, vz, Real(0.0), Real(0.0), Real(0.0),
                                       Real(0.0), Real(0.0), Real(0.0), gd.eos_p);
  const Real cs = enzo::eos::compute_cell_sound_speed(rho, pres, gd.eos_p);
  const Real a_safe = (a_cur > Real(0.0)) ? a_cur : Real(1.0);
  Real dt = Real(1.0e20);
  const Real dtx = gd.dx[0] * a_safe / enzo::max(cs + enzo::abs(vx), gd.eos_p.tiny_val);
  dt = enzo::min(dt, dtx);
  if (gd.rank > 1) {
    const Real dty = gd.dx[1] * a_safe / enzo::max(cs + enzo::abs(vy), gd.eos_p.tiny_val);
    dt = enzo::min(dt, dty);
  }
  if (gd.rank > 2) {
    const Real dtz = gd.dx[2] * a_safe / enzo::max(cs + enzo::abs(vz), gd.eos_p.tiny_val);
    dt = enzo::min(dt, dtz);
  }
  return courant * dt;
}

ENZO_HD inline void clock_mark_numeric_bailout(DeviceSubtreeState &st,
                                               std::int32_t level) noexcept {
  st.bailout_mask |= kBailoutNumeric;
  st.bailout_level = level;
  st.dt[level] = Coord(0.0);
  st.ppm_ctrl[level].dt_override = Real(0.0);
  st.ppm_ctrl[level].use_dt_override = 1;
  st.ppm_ctrl[level].err_flag = 1;
  st.ppm_ctrl[level].fb_flag = 0;
}

ENZO_HD inline Real comoving_mid_field(const Real *bslab, const Real *obslab, std::size_t fs,
                                       std::size_t ofs, int field, std::size_t c, Real c_new,
                                       Real c_old) noexcept {
  if (field < 0) {
    return Real(0.0);
  }
  const Real v_new = bslab[static_cast<std::size_t>(field) * fs + c];
  return c_new * v_new + ((obslab != nullptr)
                              ? c_old * obslab[static_cast<std::size_t>(field) * ofs + c]
                              : Real(0.0));
}

}  // namespace enzo::graph::clock_detail

// Stage A: Per-grid 3D hydro CFL reduction (1 workgroup per grid -> d_grid_dt[g]).
// Uses 256-thread workgroup reduction in global scratch `d_wg_scr[ng * 256]` so it
// works portably across FP32 & FP64 on Level Zero, CUDA, and HIP with zero FP64 atomics.
ENZO_GRAPH_GLOBAL void enzo_graph_cfl_reduce_level(
    ENZO_GRAPH_CPTR(enzo::graph::LevelGridDeviceDesc) d_grids,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceSubtreeState) d_state, ENZO_GRAPH_PTR(Real) d_wg_scr,
    ENZO_GRAPH_PTR(Real) d_grid_dt, std::int32_t ng, std::int32_t level) {
  const std::int32_t g = ENZO_GRAPH_BID_X();
  if (g >= ng || d_state->bailout_mask != enzo::graph::kBailoutNone) {
    return;
  }
  const std::int32_t lid = ENZO_GRAPH_LID_X();
  const std::int32_t bdim = ENZO_GRAPH_BDIM_X();
  const enzo::graph::LevelGridDeviceDesc gd = d_grids[g];
  const Real a_cur = static_cast<Real>(d_state->a_cur[level]);
  const Real courant = d_state->courant_safety;

  const int ax = gd.end[0] - gd.start[0] + 1;
  const int ay = (gd.rank > 1) ? (gd.end[1] - gd.start[1] + 1) : 1;
  const int az = (gd.rank > 2) ? (gd.end[2] - gd.start[2] + 1) : 1;
  const int tot = ax * ay * az;
  const int nx = gd.dims[0];
  const int ny = gd.dims[1];

  Real loc_min = Real(1.0e20);
  for (int idx = lid; idx < tot; idx += bdim) {
    const int k_loc = idx / (ax * ay);
    const int rem = idx - k_loc * (ax * ay);
    const int j_loc = rem / ax;
    const int i_loc = rem - j_loc * ax;
    const int ix = gd.start[0] + i_loc;
    const int iy = (gd.rank > 1) ? (gd.start[1] + j_loc) : 0;
    const int iz = (gd.rank > 2) ? (gd.start[2] + k_loc) : 0;
    const std::size_t cell = (static_cast<std::size_t>(iz) * static_cast<std::size_t>(ny) +
                              static_cast<std::size_t>(iy)) *
                                 static_cast<std::size_t>(nx) +
                             static_cast<std::size_t>(ix);
    const Real dt_c = enzo::graph::clock_detail::compute_cell_hydro_dt(gd, cell, a_cur, courant);
    if (dt_c < loc_min) {
      loc_min = dt_c;
    }
  }

  Real *slot = d_wg_scr + static_cast<std::size_t>(g) * static_cast<std::size_t>(bdim);
  slot[lid] = loc_min;
  enzo::device::team_barrier();

  if (lid == 0) {
    Real gmin = Real(1.0e20);
    for (int t = 0; t < bdim; ++t) {
      if (slot[t] < gmin) {
        gmin = slot[t];
      }
    }
    d_grid_dt[g] = gmin;
  }
}

// Stage B: 1-thread device clock & cosmology update for level `level`.
// Reduces `d_grid_dt[0..ng-1]`, applies cosmology expansion dt cap, applies
// SetLevelTimeStep's 1.05x snapping rule, computes a(t)/dadt at t and t+0.5*dt,
// writes `ppm_ctrl[level].dt_override`, and checks numeric/RT/output bailouts.
ENZO_GRAPH_GLOBAL void enzo_graph_clock_update_level(
    ENZO_GRAPH_PTR(enzo::graph::DeviceSubtreeState) d_state,
    ENZO_GRAPH_CPTR(enzo::cosmo::CosmologyDeviceTable) d_cosmo, ENZO_GRAPH_CPTR(Real) d_grid_dt,
    std::int32_t ng, std::int32_t level) {
  if (ENZO_GRAPH_GID_X() != 0 || d_state->bailout_mask != enzo::graph::kBailoutNone) {
    return;
  }
  Real dt_min = Real(1.0e20);
  for (int g = 0; g < ng; ++g) {
    const Real v = d_grid_dt[g];
    if (!(v > Real(0.0)) || !enzo::is_finite_bits(v)) {
      enzo::graph::clock_detail::clock_mark_numeric_bailout(*d_state, level);
      return;
    }
    if (v < dt_min) {
      dt_min = v;
    }
  }

  const Coord t_now = d_state->time[level];
  if (d_cosmo != nullptr && d_cosmo->comoving_coordinates != 0) {
    Real dt_exp = Real(1.0e20);
    if (!enzo::cosmo::cosmo_compute_expansion_dt(*d_cosmo, t_now, dt_exp)) {
      enzo::graph::clock_detail::clock_mark_numeric_bailout(*d_state, level);
      return;
    }
    if (dt_exp < dt_min) {
      dt_min = dt_exp;
    }
  }

  d_state->dt_min_scratch[level] = dt_min;
  Coord dt_actual = static_cast<Coord>(dt_min);
  const Coord dt_so_far = d_state->dt_so_far[level];
  const Coord dt_parent = d_state->dt_parent[level];

  // Exact SetLevelTimeStep.C 1.05x snapping rule (avoids tiny trailing subcycles).
  Coord dt_so_far_next = dt_so_far;
  if (dt_so_far + dt_actual * Coord(1.05) >= dt_parent) {
    dt_actual = dt_parent - dt_so_far;
    dt_so_far_next = dt_parent;
  } else {
    dt_so_far_next = dt_so_far + dt_actual;
  }

  if (!(dt_actual > Coord(0.0))) {
    enzo::graph::clock_detail::clock_mark_numeric_bailout(*d_state, level);
    return;
  }

  // Evaluate cosmology a(t), da/dt at t_now and t_half = t_now + 0.5*dt_actual before mutating clocks.
  Coord a_c = Coord(1.0);
  Coord dadt_c = Coord(0.0);
  Coord a_h = Coord(1.0);
  Coord dadt_h = Coord(0.0);
  if (d_cosmo != nullptr && d_cosmo->comoving_coordinates != 0) {
    if (!enzo::cosmo::cosmo_compute_expansion_factor(*d_cosmo, t_now, a_c, dadt_c) ||
        !enzo::cosmo::cosmo_compute_expansion_factor(*d_cosmo, t_now + Coord(0.5) * dt_actual, a_h,
                                                     dadt_h)) {
      enzo::graph::clock_detail::clock_mark_numeric_bailout(*d_state, level);
      return;
    }
  }
  d_state->dt_so_far[level] = dt_so_far_next;
  d_state->dt[level] = dt_actual;
  d_state->a_cur[level] = a_c;
  d_state->dadt_cur[level] = dadt_c;
  d_state->a_half[level] = a_h;
  d_state->dadt_half[level] = dadt_h;
  d_state->rhs_scale_a_inv[level] =
      (a_h > Coord(0.0)) ? static_cast<Real>(Coord(1.0) / a_h) : Real(1.0);

  // Interpolation fraction within parent step for boundary prolongation.
  if (level > 0 && d_state->dt[level - 1] > Coord(0.0)) {
    const Coord t_p_old = d_state->old_time[level - 1];
    const Coord dt_p = d_state->dt[level - 1];
    d_state->interp_coef_baryon[level] = static_cast<Real>((t_now - t_p_old) / dt_p);
    d_state->interp_coef_accel[level] =
        static_cast<Real>((t_now + Coord(0.5) * dt_actual - t_p_old) / dt_p);
  } else {
    d_state->interp_coef_baryon[level] = Real(1.0);
    d_state->interp_coef_accel[level] = Real(1.0);
  }

  // Feed dynamic timestep directly into PPM's device control block (zero host H2D!).
  d_state->ppm_ctrl[level].dt_override = static_cast<Real>(dt_actual);
  d_state->ppm_ctrl[level].use_dt_override = 1;
  d_state->ppm_ctrl[level].err_flag = 0;
  d_state->ppm_ctrl[level].fb_flag = 0;
  d_state->ppm_ctrl[level].fb_used = 0;
}

// Stage C: Batched CopyBaryonFieldToOldBaryonField on level `level`.
ENZO_GRAPH_GLOBAL void enzo_graph_copy_baryon_to_old(
    ENZO_GRAPH_CPTR(enzo::graph::LevelGridDeviceDesc) d_grids,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceSubtreeState) d_state, std::int32_t ng) {
  const std::int32_t g = ENZO_GRAPH_BID_X();
  if (g >= ng || (d_state != nullptr && d_state->bailout_mask != enzo::graph::kBailoutNone)) {
    return;
  }
  const enzo::graph::LevelGridDeviceDesc gd = d_grids[g];
  if (gd.baryon_slab == nullptr || gd.old_baryon_slab == nullptr || gd.nfields <= 0) {
    return;
  }
  const std::size_t ncells = static_cast<std::size_t>(gd.dims[0]) *
                             static_cast<std::size_t>(gd.dims[1]) *
                             static_cast<std::size_t>(gd.dims[2]);
  const std::size_t lid = static_cast<std::size_t>(ENZO_GRAPH_LID_X());
  const std::size_t bdim = static_cast<std::size_t>(ENZO_GRAPH_BDIM_X());
  for (int f = 0; f < gd.nfields; ++f) {
    const Real *src = gd.baryon_slab + static_cast<std::size_t>(f) * gd.baryon_stride;
    Real *dst = gd.old_baryon_slab + static_cast<std::size_t>(f) * gd.old_baryon_stride;
    for (std::size_t c = lid; c < ncells; c += bdim) {
      dst[c] = src[c];
    }
  }
}

// Stage D: Batched 3D potential-gradient acceleration (`-grad(phi)`) on level `level`.
ENZO_GRAPH_GLOBAL void enzo_graph_compute_accel_level(
    ENZO_GRAPH_CPTR(enzo::graph::LevelGridDeviceDesc) d_grids,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceSubtreeState) d_state, std::int32_t ng) {
  const std::int32_t g = ENZO_GRAPH_BID_X();
  if (g >= ng || (d_state != nullptr && d_state->bailout_mask != enzo::graph::kBailoutNone)) {
    return;
  }
  const enzo::graph::LevelGridDeviceDesc gd = d_grids[g];
  if (gd.pot_slab == nullptr || gd.accel_slab == nullptr || gd.rank != 3) {
    return;
  }
#if defined(GRAVITY_6S)
  constexpr int kHalo = 3;
#elif defined(GRAVITY_4S)
  constexpr int kHalo = 2;
#else
  constexpr int kHalo = 1;
#endif
  const int nx = gd.dims[0];
  const int ny = gd.dims[1];
  const int nz = gd.dims[2];
  const std::size_t ncells =
      static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) * static_cast<std::size_t>(nz);
  const std::size_t p_sy = static_cast<std::size_t>(gd.pot_dims[0]);
  const std::size_t p_sz =
      static_cast<std::size_t>(gd.pot_dims[0]) * static_cast<std::size_t>(gd.pot_dims[1]);
  const std::size_t lid = static_cast<std::size_t>(ENZO_GRAPH_LID_X());
  const std::size_t bdim = static_cast<std::size_t>(ENZO_GRAPH_BDIM_X());
  for (std::size_t idx = lid; idx < ncells; idx += bdim) {
    const int k =
        static_cast<int>(idx / (static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny)));
    const std::size_t rem = idx - static_cast<std::size_t>(k) * static_cast<std::size_t>(nx) *
                                      static_cast<std::size_t>(ny);
    const int j = static_cast<int>(rem / static_cast<std::size_t>(nx));
    const int i =
        static_cast<int>(rem - static_cast<std::size_t>(j) * static_cast<std::size_t>(nx));
    const int pi = i + gd.pot_offset[0];
    const int pj = j + gd.pot_offset[1];
    const int pk = k + gd.pot_offset[2];
    if (pi >= kHalo && pi < gd.pot_dims[0] - kHalo && pj >= kHalo && pj < gd.pot_dims[1] - kHalo &&
        pk >= kHalo && pk < gd.pot_dims[2] - kHalo) {
      const std::size_t sidx = static_cast<std::size_t>(pk) * p_sz +
                               static_cast<std::size_t>(pj) * p_sy + static_cast<std::size_t>(pi);
      enzo::accel::compute_potential_gradient_cell(gd.pot_slab, gd.accel_slab, sidx, idx,
                                                   gd.accel_stride, p_sy, p_sz, gd.dx[0], gd.dx[1],
                                                   gd.dx[2], 1);
    } else {
      gd.accel_slab[idx] = Real(0.0);
      gd.accel_slab[gd.accel_stride + idx] = Real(0.0);
      gd.accel_slab[2 * gd.accel_stride + idx] = Real(0.0);
    }
  }
}

// Stage E: Batched comoving Hubble expansion update (PPM_DirectEuler) reading
// `a_half` / `dadt_half` / `dt` directly from DeviceSubtreeState (zero host sync).
// Matches Grid_ComovingExpansionTerms.C METHOD3 including non-5/3 gamma pressure work.
ENZO_GRAPH_GLOBAL void enzo_graph_comoving_expand_level(
    ENZO_GRAPH_CPTR(enzo::graph::LevelGridDeviceDesc) d_grids,
    ENZO_GRAPH_CPTR(enzo::graph::DeviceSubtreeState) d_state, std::int32_t ng, std::int32_t level) {
  const std::int32_t g = ENZO_GRAPH_BID_X();
  if (g >= ng || d_state->bailout_mask != enzo::graph::kBailoutNone) {
    return;
  }
  const Coord a_h = d_state->a_half[level];
  const Coord dadt_h = d_state->dadt_half[level];
  const Coord dt_l = d_state->dt[level];
  if (!(a_h > Coord(0.0)) || dadt_h == Coord(0.0)) {
    return;
  }
  const Real coef_full = static_cast<Real>(dt_l * dadt_h / a_h);
  const Real vfac = (Real(1.0) - Real(0.5) * coef_full) / (Real(1.0) + Real(0.5) * coef_full);
  const Real efac = (Real(1.0) - coef_full) / (Real(1.0) + coef_full);

  const enzo::graph::LevelGridDeviceDesc gd = d_grids[g];
  Real *bslab = gd.baryon_slab;
  const Real *obslab = gd.old_baryon_slab;
  const std::size_t fs = gd.baryon_stride;
  const std::size_t ofs = gd.old_baryon_stride;
  const std::size_t ncells = static_cast<std::size_t>(gd.dims[0]) *
                             static_cast<std::size_t>(gd.dims[1]) *
                             static_cast<std::size_t>(gd.dims[2]);
  const Real gamma = d_state->gamma;
  const Real gm1 = gamma - Real(1.0);
  const bool gamma_gt_one = enzo::abs(gm1) > Real(10.0) * enzo::real_epsilon;
  const Real gterm = gamma_gt_one ? (Real(3.0) - Real(2.0) / gm1) : Real(0.0);
  const bool need_p = (gamma_gt_one && enzo::abs(gterm) > Real(10.0) * enzo::real_epsilon);
  const Real c_new = (obslab != nullptr) ? Real(0.5) : Real(1.0);
  const Real c_old = (obslab != nullptr) ? Real(0.5) : Real(0.0);

  const std::size_t lid = static_cast<std::size_t>(ENZO_GRAPH_LID_X());
  const std::size_t bdim = static_cast<std::size_t>(ENZO_GRAPH_BDIM_X());

  for (std::size_t c = lid; c < ncells; c += bdim) {
    Real p_mid = Real(0.0);
    Real d_now = Real(0.0);
    if (need_p && gd.fb.dens >= 0) {
      d_now = bslab[static_cast<std::size_t>(gd.fb.dens) * fs + c];
      const Real rho_m = enzo::graph::clock_detail::comoving_mid_field(bslab, obslab, fs, ofs,
                                                                       gd.fb.dens, c, c_new, c_old);
      const Real te_m = enzo::graph::clock_detail::comoving_mid_field(bslab, obslab, fs, ofs,
                                                                      gd.fb.te, c, c_new, c_old);
      const Real ge_m = (d_state->dual_energy != 0)
                            ? enzo::graph::clock_detail::comoving_mid_field(
                                  bslab, obslab, fs, ofs, gd.fb.ge, c, c_new, c_old)
                            : Real(0.0);
      const Real vx_m = enzo::graph::clock_detail::comoving_mid_field(bslab, obslab, fs, ofs,
                                                                      gd.fb.vel1, c, c_new, c_old);
      const Real vy_m = (gd.rank > 1) ? enzo::graph::clock_detail::comoving_mid_field(
                                            bslab, obslab, fs, ofs, gd.fb.vel2, c, c_new, c_old)
                                      : Real(0.0);
      const Real vz_m = (gd.rank > 2) ? enzo::graph::clock_detail::comoving_mid_field(
                                            bslab, obslab, fs, ofs, gd.fb.vel3, c, c_new, c_old)
                                      : Real(0.0);
      p_mid = enzo::eos::compute_cell_pressure(rho_m, te_m, ge_m, vx_m, vy_m, vz_m, Real(0.0),
                                               Real(0.0), Real(0.0), Real(0.0), Real(0.0),
                                               Real(0.0), gd.eos_p);
    }
    if (d_state->dual_energy != 0 && gd.fb.ge >= 0) {
      bslab[static_cast<std::size_t>(gd.fb.ge) * fs + c] *= efac;
    }
    if (gd.fb.te >= 0) {
      Real e_cur = bslab[static_cast<std::size_t>(gd.fb.te) * fs + c] * efac;
      if (need_p && d_now > Real(0.0)) {
        e_cur = enzo::max(e_cur - coef_full * gterm * p_mid / d_now, Real(0.5) * e_cur);
      }
      bslab[static_cast<std::size_t>(gd.fb.te) * fs + c] = e_cur;
    }
    if (gd.fb.vel1 >= 0) {
      bslab[static_cast<std::size_t>(gd.fb.vel1) * fs + c] *= vfac;
    }
    if (gd.rank > 1 && gd.fb.vel2 >= 0) {
      bslab[static_cast<std::size_t>(gd.fb.vel2) * fs + c] *= vfac;
    }
    if (gd.rank > 2 && gd.fb.vel3 >= 0) {
      bslab[static_cast<std::size_t>(gd.fb.vel3) * fs + c] *= vfac;
    }
  }
}

// Stage F: 1-thread clock advance at the end of a level step.
ENZO_GRAPH_GLOBAL void enzo_graph_advance_clock_level(
    ENZO_GRAPH_PTR(enzo::graph::DeviceSubtreeState) d_state, std::int32_t level) {
  if (ENZO_GRAPH_GID_X() != 0 || d_state->bailout_mask != enzo::graph::kBailoutNone) {
    return;
  }
  if (d_state->ppm_ctrl[level].err_flag != 0) {
    d_state->ppm_err = d_state->ppm_ctrl[level].err_flag;
    d_state->bailout_mask |= enzo::graph::kBailoutNumeric;
    d_state->bailout_level = level;
    return;
  }
  d_state->old_time[level] = d_state->time[level];
  d_state->time[level] += d_state->dt[level];
  d_state->level_cycle_count[level] += 1;
  d_state->ppm_ixyz[level] = d_state->level_cycle_count[level] % 3;
  d_state->subcycle_counter += 1;
}

// Stage G: Conservative 3D fine-to-coarse UFG projection (`L+1 -> L`).
// Volume-averages density and mass-weighted momenta/energies across each `rx*ry*rz`
// fine sub-block into parent cell `(ci, cj, ck)`.
ENZO_GRAPH_GLOBAL void enzo_graph_ufg_restrict_level(
    ENZO_GRAPH_CPTR(enzo::graph::UfgRestrictOverlapDesc) d_ovs, std::int32_t n_ov) {
  const std::int32_t ov_idx = ENZO_GRAPH_BID_X();
  if (ov_idx >= n_ov) {
    return;
  }
  const enzo::graph::UfgRestrictOverlapDesc ov = d_ovs[ov_idx];
  const int lx = ov.coarse_len[0];
  const int ly = ov.coarse_len[1];
  const int lz = ov.coarse_len[2];
  const int tot = lx * ly * lz;
  if (tot <= 0 || ov.fine_baryon == nullptr || ov.coarse_baryon == nullptr) {
    return;
  }
  const int rx = ov.refine[0];
  const int ry = ov.refine[1];
  const int rz = ov.refine[2];
  const Real inv_vol = Real(1.0) / static_cast<Real>(rx * ry * rz);
  const int lid = ENZO_GRAPH_LID_X();
  const int bdim = ENZO_GRAPH_BDIM_X();

  for (int idx = lid; idx < tot; idx += bdim) {
    const int ck_l = idx / (lx * ly);
    const int rem = idx - ck_l * (lx * ly);
    const int cj_l = rem / lx;
    const int ci_l = rem - cj_l * lx;
    const int ci = ov.coarse_start[0] + ci_l;
    const int cj = ov.coarse_start[1] + cj_l;
    const int ck = ov.coarse_start[2] + ck_l;
    const std::size_t ccell =
        (static_cast<std::size_t>(ck) * static_cast<std::size_t>(ov.coarse_dims[1]) +
         static_cast<std::size_t>(cj)) *
            static_cast<std::size_t>(ov.coarse_dims[0]) +
        static_cast<std::size_t>(ci);

    Real sum_d = Real(0.0);
    Real sum_de = Real(0.0);
    Real sum_dge = Real(0.0);
    Real sum_du = Real(0.0);
    Real sum_dv = Real(0.0);
    Real sum_dw = Real(0.0);
    for (int dk = 0; dk < rz; ++dk) {
      const int fk = ov.fine_start[2] + ck_l * rz + dk;
      for (int dj = 0; dj < ry; ++dj) {
        const int fj = ov.fine_start[1] + cj_l * ry + dj;
        for (int di = 0; di < rx; ++di) {
          const int fi = ov.fine_start[0] + ci_l * rx + di;
          const std::size_t fcell =
              (static_cast<std::size_t>(fk) * static_cast<std::size_t>(ov.fine_dims[1]) +
               static_cast<std::size_t>(fj)) *
                  static_cast<std::size_t>(ov.fine_dims[0]) +
              static_cast<std::size_t>(fi);
          const Real fd =
              ov.fine_baryon[static_cast<std::size_t>(ov.dens_idx) * ov.fine_stride + fcell];
          sum_d += fd;
          if (ov.te_idx >= 0) {
            sum_de +=
                fd * ov.fine_baryon[static_cast<std::size_t>(ov.te_idx) * ov.fine_stride + fcell];
          }
          if (ov.dual_energy != 0 && ov.ge_idx >= 0) {
            sum_dge +=
                fd * ov.fine_baryon[static_cast<std::size_t>(ov.ge_idx) * ov.fine_stride + fcell];
          }
          if (ov.vel_idx[0] >= 0) {
            sum_du +=
                fd *
                ov.fine_baryon[static_cast<std::size_t>(ov.vel_idx[0]) * ov.fine_stride + fcell];
          }
          if (ov.vel_idx[1] >= 0) {
            sum_dv +=
                fd *
                ov.fine_baryon[static_cast<std::size_t>(ov.vel_idx[1]) * ov.fine_stride + fcell];
          }
          if (ov.vel_idx[2] >= 0) {
            sum_dw +=
                fd *
                ov.fine_baryon[static_cast<std::size_t>(ov.vel_idx[2]) * ov.fine_stride + fcell];
          }
        }
      }
    }
    const Real d_avg = sum_d * inv_vol;
    ov.coarse_baryon[static_cast<std::size_t>(ov.dens_idx) * ov.coarse_stride + ccell] = d_avg;
    const Real inv_sd = (sum_d > Real(0.0)) ? (Real(1.0) / sum_d) : Real(0.0);
    if (ov.te_idx >= 0) {
      ov.coarse_baryon[static_cast<std::size_t>(ov.te_idx) * ov.coarse_stride + ccell] =
          sum_de * inv_sd;
    }
    if (ov.dual_energy != 0 && ov.ge_idx >= 0) {
      ov.coarse_baryon[static_cast<std::size_t>(ov.ge_idx) * ov.coarse_stride + ccell] =
          sum_dge * inv_sd;
    }
    if (ov.vel_idx[0] >= 0) {
      ov.coarse_baryon[static_cast<std::size_t>(ov.vel_idx[0]) * ov.coarse_stride + ccell] =
          sum_du * inv_sd;
    }
    if (ov.vel_idx[1] >= 0) {
      ov.coarse_baryon[static_cast<std::size_t>(ov.vel_idx[1]) * ov.coarse_stride + ccell] =
          sum_dv * inv_sd;
    }
    if (ov.vel_idx[2] >= 0) {
      ov.coarse_baryon[static_cast<std::size_t>(ov.vel_idx[2]) * ov.coarse_stride + ccell] =
          sum_dw * inv_sd;
    }

    // Volume-average passive colour / species density fields directly.
    for (int f = 0; f < ov.nfields; ++f) {
      if (f == ov.dens_idx || f == ov.te_idx || f == ov.ge_idx || f == ov.vel_idx[0] ||
          f == ov.vel_idx[1] || f == ov.vel_idx[2]) {
        continue;
      }
      Real sum_c = Real(0.0);
      for (int dk = 0; dk < rz; ++dk) {
        const int fk = ov.fine_start[2] + ck_l * rz + dk;
        for (int dj = 0; dj < ry; ++dj) {
          const int fj = ov.fine_start[1] + cj_l * ry + dj;
          for (int di = 0; di < rx; ++di) {
            const int fi = ov.fine_start[0] + ci_l * rx + di;
            const std::size_t fcell =
                (static_cast<std::size_t>(fk) * static_cast<std::size_t>(ov.fine_dims[1]) +
                 static_cast<std::size_t>(fj)) *
                    static_cast<std::size_t>(ov.fine_dims[0]) +
                static_cast<std::size_t>(fi);
            sum_c += ov.fine_baryon[static_cast<std::size_t>(f) * ov.fine_stride + fcell];
          }
        }
      }
      ov.coarse_baryon[static_cast<std::size_t>(f) * ov.coarse_stride + ccell] = sum_c * inv_vol;
    }
  }
}

// Stage H: 1-thread UFG counter update (`steps_since_rebuild[level]++`).
ENZO_GRAPH_GLOBAL void enzo_graph_ufg_finalize_level(ENZO_GRAPH_PTR(enzo::graph::DeviceSubtreeState)
                                                         d_state,
                                                     std::int32_t level) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  d_state->steps_since_rebuild[level] += 1;
}

#endif  // ENZO_GRAPH_KERNELS_CLOCK_IMPL_H_
