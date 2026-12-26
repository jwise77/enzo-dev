/***********************************************************************
/
/  HYBRID STAR FORMATION & FEEDBACK GPU/CPU DRIVERS
/
/  PURPOSE:
/    Implements single-source pure-SPMD OpenMP GPU & CPU kernels for:
/      - FilterStarCandidatesDevice (4-byte zero-candidate fast path)
/      - CountActiveNormalStarsDevice (4-byte active-star check)
/      - RunNormalStarFeedbackDevice (conserved star_feedback2 with
/        DualEnergyFormalism & fixed-B^2 MHD total-energy conservation)
/      - ApplyFeedbackSphereDevice (SUPERNOVA, CONT_SUPERNOVA,
/        MBH_THERMAL, STROEMGREN, FORMATION, COLOR_FIELD with MHD B^2)
/
************************************************************************/

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

#include "EnzoBatchExec.h"
#include "EnzoBoxGeometry.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoEOS.h"
#include "EnzoExec.h"
#include "EnzoSubgridKernels.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "macros_and_parameters.h"
#include "particles/RankParticleStore.h"
#include "phys_constants.h"
#include "star/StarFeedbackKernels.h"

namespace enzo::star {

namespace {

// Begin OpenMP device-target region for pure-SPMD star formation and feedback helpers.
ENZO_BEGIN_DECLARE_TARGET

inline enzo::Real sf_load_field(const enzo::Real *bslab, std::int64_t fs, std::int16_t fidx,
                                std::int32_t cell) noexcept {
  return (fidx >= 0) ? bslab[static_cast<std::int64_t>(fidx) * fs + cell] : enzo::Real(0);
}

// Tests if cell (i, j, k) lies inside any inclusive SubgridBox in subs[sub_start, sub_end).
// Host/GPU helper with no allocation; callers pass device pointers inside target regions.
inline bool sf_cell_in_subgrids(std::int32_t i, std::int32_t j, std::int32_t k,
                                const SubgridBox *subs, std::int32_t sub_start,
                                std::int32_t sub_end) noexcept {
  for (std::int32_t s = sub_start; s < sub_end; ++s) {
    const SubgridBox b = subs[s];
    if (i >= b.is0 && i <= b.ie0 && j >= b.is1 && j <= b.ie1 && k >= b.is2 && k <= b.ie2) {
      return true;
    }
  }
  return false;
}

// Computes unnormalized velocity differences (dvx, dvy, dvz) and sum div in code velocity units
// around flattened cell idx on a grid with stride dims (dim0, dim1) and field stride fs.
// Uses forward differences for face-centered ZEUS velocities and centered 2-cell diffs for
// collocated solvers; missing f_vy/f_vz (< 0) fall back to f_vx_p. Callable on host or GPU.
inline void sf_velocity_diffs(const enzo::Real *bslab, std::int64_t fs, std::int32_t idx,
                              std::int32_t dim0, std::int32_t dim1, std::int16_t f_vx,
                              std::int16_t f_vy, std::int16_t f_vz, bool is_zeus, enzo::Real &dvx,
                              enzo::Real &dvy, enzo::Real &dvz, enzo::Real &div) noexcept {
  const std::int32_t off_y = dim0;
  const std::int32_t off_z = dim0 * dim1;
  const enzo::Real *f_vx_p = bslab + static_cast<std::int64_t>(f_vx) * fs;
  const enzo::Real *f_vy_p = (f_vy >= 0) ? (bslab + static_cast<std::int64_t>(f_vy) * fs) : f_vx_p;
  const enzo::Real *f_vz_p = (f_vz >= 0) ? (bslab + static_cast<std::int64_t>(f_vz) * fs) : f_vx_p;
  if (is_zeus) {
    dvx = f_vx_p[idx + 1] - f_vx_p[idx];
    dvy = f_vy_p[idx + off_y] - f_vy_p[idx];
    dvz = f_vz_p[idx + off_z] - f_vz_p[idx];
  } else {
    dvx = f_vx_p[idx + 1] - f_vx_p[idx - 1];
    dvy = f_vy_p[idx + off_y] - f_vy_p[idx - off_y];
    dvz = f_vz_p[idx + off_z] - f_vz_p[idx - off_z];
  }
  div = dvx + dvy + dvz;
}

// Returns true when flattened cell idx has strictly negative velocity divergence (converging
// flow), or trivially true if any velocity component index is absent (< 0). Device-callable.
inline bool sf_cell_converging(const enzo::Real *bslab, std::int64_t fs, std::int32_t idx,
                               std::int32_t dim0, std::int32_t dim1, std::int16_t f_vx,
                               std::int16_t f_vy, std::int16_t f_vz, bool is_zeus) noexcept {
  if (f_vx < 0 || f_vy < 0 || f_vz < 0) {
    return true;
  }
  enzo::Real dvx = enzo::Real(0), dvy = enzo::Real(0), dvz = enzo::Real(0), div = enzo::Real(0);
  sf_velocity_diffs(bslab, fs, idx, dim0, dim1, f_vx, f_vy, f_vz, is_zeus, dvx, dvy, dvz, div);
  return div < enzo::Real(0);
}

// Screens cell (i, j, k) against star-candidate criteria and populates cell_out in code units.
// Inputs: SoA baryon slab bslab (field stride fs), filter parameters prm, and subgrid mask subs
// of length nsub. Rejects subgrid cells, low density, optional diverging flow,
// out-of-window metallicity, and sub-critical H2 fraction. Runs pure SPMD on host or GPU.
inline bool sf_eval_star_candidate(const enzo::Real *bslab, std::int64_t fs,
                                   const StarCandidateFilterParams &prm, const SubgridBox *subs,
                                   std::int32_t nsub, std::int32_t i, std::int32_t j,
                                   std::int32_t k, StarCandidateCell &cell_out) noexcept {
  // Reject subgrid-covered, low-density, or optionally non-converging cells first.
  if (sf_cell_in_subgrids(i, j, k, subs, 0, nsub)) {
    return false;
  }
  const std::int32_t idx = (k * prm.dim1 + j) * prm.dim0 + i;
  const enzo::Real rho = bslab[static_cast<std::int64_t>(prm.f_dens) * fs + idx];
  if (rho < prm.rho_thresh) {
    return false;
  }
  if (prm.check_div && !sf_cell_converging(bslab, fs, idx, prm.dim0, prm.dim1, prm.f_vx, prm.f_vy,
                                           prm.f_vz, prm.is_zeus != 0)) {
    return false;
  }
  // Screen metallicity window and optional critical H2 mass fraction (both normalized by rho).
  const enzo::Real mf = (prm.f_metal >= 0 && rho > enzo::Real(0))
                            ? (bslab[static_cast<std::int64_t>(prm.f_metal) * fs + idx] / rho)
                            : enzo::Real(0);
  if (mf > prm.metal_max || mf < prm.metal_min) {
    return false;
  }
  const enzo::Real h2f = (prm.f_h2i >= 0 && rho > enzo::Real(0))
                             ? (bslab[static_cast<std::int64_t>(prm.f_h2i) * fs + idx] / rho)
                             : enzo::Real(0);
  if (prm.h2_crit > enzo::Real(0) && h2f < prm.h2_crit) {
    return false;
  }

  // Copy primitive state and compute specific internal energy (subtracting KE and B^2/(2*rho)
  // when dual energy is off or f_ge is unavailable).
  cell_out.i = i;
  cell_out.j = j;
  cell_out.k = k;
  cell_out.rho = rho;
  cell_out.vx = sf_load_field(bslab, fs, prm.f_vx, idx);
  cell_out.vy = sf_load_field(bslab, fs, prm.f_vy, idx);
  cell_out.vz = sf_load_field(bslab, fs, prm.f_vz, idx);
  if (prm.dual_energy && prm.f_ge >= 0) {
    cell_out.ge = bslab[static_cast<std::int64_t>(prm.f_ge) * fs + idx];
  } else if (prm.f_te >= 0) {
    enzo::Real b2_term = enzo::Real(0);
    if (prm.use_mhd && prm.f_bx >= 0 && prm.f_by >= 0 && prm.f_bz >= 0 && rho > enzo::Real(0)) {
      const enzo::Real bx = bslab[static_cast<std::int64_t>(prm.f_bx) * fs + idx];
      const enzo::Real by = bslab[static_cast<std::int64_t>(prm.f_by) * fs + idx];
      const enzo::Real bz = bslab[static_cast<std::int64_t>(prm.f_bz) * fs + idx];
      b2_term = enzo::eos::magnetic_specific(rho, bx, by, bz, true);
    }
    cell_out.ge = bslab[static_cast<std::int64_t>(prm.f_te) * fs + idx] -
                  enzo::Real(0.5) * (cell_out.vx * cell_out.vx + cell_out.vy * cell_out.vy +
                                     cell_out.vz * cell_out.vz) -
                  b2_term;
  }
  cell_out.metal_frac = mf;
  cell_out.h2_frac = h2f;
  return true;
}

inline bool sf_is_active_normal_star(int ptype, enzo::Real pmass, enzo::Real pattr0,
                                     enzo::Real pattr1, enzo::Coord time,
                                     std::int32_t star_type) noexcept {
  return ptype == star_type && pmass > enzo::Real(0) && pattr0 > enzo::Real(0) &&
         (time - static_cast<enzo::Coord>(pattr0)) <=
             enzo::Coord(12.0) * static_cast<enzo::Coord>(pattr1);
}

// Accumulates val into delta slot dst using OpenMP atomic update when UseAtomic is true (GPU
// and threaded scatter pass) or a plain addition on serial CPU. Device-callable.
template <bool UseAtomic>
inline void sf_accum_delta(enzo::Real &dst, enzo::Real val) noexcept {
  if constexpr (UseAtomic) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
    dst += val;
  } else {
    dst += val;
  }
}

// Pass 1 scatter kernel for one normal star particle matching star_feedback2 in code units.
// Evaluates Cen & Ostriker (1992) exponential star-formation mass over [time, time + dt] using
// creation time tcp, dynamical time tdp, and surviving density-mass mp_ref (decremented in
// place by mform * prm.m_eject). Scatters conserved increments into 7-component delta slab
// (stride ds: [0]=drho, [1]=deth, [2..4]=dp, [5]=dz, [6]=dcr) over a Manhattan sphere; returns
// justburn proxy mform * dt * dx^3. UseAtomic=true protects concurrent GPU/OpenMP scatter.
template <bool UseAtomic>
inline double sf_deposit_normal_star_values(enzo::Coord px, enzo::Coord py, enzo::Coord pz,
                                            enzo::Real vx, enzo::Real vy, enzo::Real vz,
                                            enzo::Real &mp_ref, int ptype_val, enzo::Real tcp,
                                            enzo::Real tdp, enzo::Real metalf_p, enzo::Real *delta,
                                            std::int64_t ds, const enzo::Real *f_dens,
                                            const NormalStarFeedbackParams &prm,
                                            enzo::Real inv_distcells, enzo::Real energy_coeff,
                                            enzo::Real dx3) noexcept {
  // Skip non-star, zero-mass, unformed (tcp <= 0), or expired (> 12 dynamical times) particles.
  if (ptype_val != prm.star_type || mp_ref <= enzo::Real(0) || tcp <= enzo::Real(0)) {
    return 0.0;
  }
  const enzo::Real xv1 = static_cast<enzo::Real>(prm.time - static_cast<enzo::Coord>(tcp)) / tdp;
  if (xv1 > enzo::Real(12.0)) {
    return 0.0;
  }
  // Recover initial mass from mp_ref under prm.m_eject, then integrate mform across dt.
  const enzo::Real xv2 = static_cast<enzo::Real>(prm.time + static_cast<enzo::Coord>(prm.dt) -
                                                 static_cast<enzo::Coord>(tcp)) /
                         tdp;
  const enzo::Real e1 = std::exp(-xv1);
  const enzo::Real e2 = std::exp(-xv2);
  const enzo::Real mp_val = mp_ref;
  const enzo::Real minitial =
      mp_val / (enzo::Real(1.0) - prm.m_eject * (enzo::Real(1.0) - (enzo::Real(1.0) + xv1) * e1));
  enzo::Real mform = minitial * ((enzo::Real(1.0) + xv1) * e1 - (enzo::Real(1.0) + xv2) * e2);
  mform = enzo::max(enzo::min(mform, mp_val), enzo::Real(0.0));

  // Locate host cell and clamp feedback stencil center inside active region plus ghost margin
  // so the Manhattan sphere never indexes out of bounds.
  const std::int32_t nx = prm.dim0;
  const std::int32_t ny = prm.dim1;
  const std::int32_t nz = prm.dim2;
  std::int32_t i = static_cast<std::int32_t>((px - prm.xstart) / prm.dx);
  std::int32_t j = static_cast<std::int32_t>((py - prm.ystart) / prm.dx);
  std::int32_t k = static_cast<std::int32_t>((pz - prm.zstart) / prm.dx);
  if (i < 0 || i >= nx || j < 0 || j >= ny || k < 0 || k >= nz) {
    return 0.0;
  }

  const std::int32_t cidx = (k * ny + j) * nx + i;
  if (mform / f_dens[cidx] < enzo::Real(1.0e-10)) {
    return 0.0;
  }

  const enzo::Real distmass = (mform * prm.m_eject) * inv_distcells;
  const std::int32_t ibuff = prm.ghost_zones;
  const std::int32_t drad = prm.distrad;
  if (drad > 0) {
    i = enzo::max(ibuff + drad, enzo::min(nx - 1 - ibuff - drad, i));
    j = enzo::max(ibuff + drad, enzo::min(ny - 1 - ibuff - drad, j));
    k = enzo::max(ibuff + drad, enzo::min(nz - 1 - ibuff - drad, k));
  }

  // Update particle mass in place and compute thermal/CR, metal, and momentum deposits.
  // Metal yield sums newly made metals (1 - Z_p) * yield plus recycled ejecta Z_p * m_ej.
  mp_ref = mp_val - mform * prm.m_eject;
  const double jb = static_cast<double>(mform * prm.dt * dx3);

  const enzo::Real energy = energy_coeff * mform;
  const enzo::Real e_th =
      (prm.crmodel > 0) ? (energy * (enzo::Real(1.0) - prm.cr_feedback)) : energy;
  const enzo::Real e_cr = (prm.crmodel > 0) ? (energy * prm.cr_feedback) : enzo::Real(0.0);
  const enzo::Real z_add =
      (prm.imetal == 1) ? ((mform * inv_distcells) *
                           (prm.yield * (enzo::Real(1.0) - metalf_p) + prm.m_eject * metalf_p))
                        : enzo::Real(0.0);
  const enzo::Real px_add = distmass * vx;
  const enzo::Real py_add = distmass * vy;
  const enzo::Real pz_add = distmass * vz;

  // Scatter into the 3D Manhattan-distance diamond (|ic-i| + |jc-j| + |kc-k| <= prm.diststep).
  for (std::int32_t kc = k - drad; kc <= k + drad; kc++) {
    const std::int32_t sk = (kc >= k) ? (kc - k) : (k - kc);
    for (std::int32_t jc = j - drad; jc <= j + drad; jc++) {
      const std::int32_t sj = sk + ((jc >= j) ? (jc - j) : (j - jc));
      for (std::int32_t ic = i - drad; ic <= i + drad; ic++) {
        const std::int32_t cs = sj + ((ic >= i) ? (ic - i) : (i - ic));
        if (cs <= prm.diststep) {
          const std::int32_t idx = (kc * ny + jc) * nx + ic;
          sf_accum_delta<UseAtomic>(delta[idx], distmass);
          sf_accum_delta<UseAtomic>(delta[ds + idx], e_th);
          sf_accum_delta<UseAtomic>(delta[2 * ds + idx], px_add);
          sf_accum_delta<UseAtomic>(delta[3 * ds + idx], py_add);
          sf_accum_delta<UseAtomic>(delta[4 * ds + idx], pz_add);
          if (prm.imetal == 1) {
            sf_accum_delta<UseAtomic>(delta[5 * ds + idx], z_add);
          }
          if (prm.crmodel > 0) {
            sf_accum_delta<UseAtomic>(delta[6 * ds + idx], e_cr);
          }
        }
      }
    }
  }
  return jb;
}

// Forwards SoA particle arrays at index p to sf_deposit_normal_star_values<UseAtomic>,
// defaulting stellar metallicity pattr2[p] to zero when pattr2 is null. Device-callable.
template <bool UseAtomic>
inline double sf_deposit_normal_star_particle(
    std::int32_t p, enzo::Real *delta, std::int64_t ds, const enzo::Coord *ppos0,
    const enzo::Coord *ppos1, const enzo::Coord *ppos2, const enzo::Real *pvel0,
    const enzo::Real *pvel1, const enzo::Real *pvel2, enzo::Real *pmass, const int *ptype,
    const enzo::Real *pattr0, const enzo::Real *pattr1, const enzo::Real *pattr2,
    const enzo::Real *f_dens, const NormalStarFeedbackParams &prm, enzo::Real inv_distcells,
    enzo::Real energy_coeff, enzo::Real dx3) noexcept {
  const enzo::Real metalf_p = (pattr2 != nullptr) ? pattr2[p] : enzo::Real(0.0);
  return sf_deposit_normal_star_values<UseAtomic>(
      ppos0[p], ppos1[p], ppos2[p], pvel0[p], pvel1[p], pvel2[p], pmass[p], ptype[p], pattr0[p],
      pattr1[p], metalf_p, delta, ds, f_dens, prm, inv_distcells, energy_coeff, dx3);
}

// Evaluates normal star formation for one cell (i, j, k), appending new stars and draining gas.
//
// Purpose & Pipeline Role:
//   Device/CPU per-cell kernel invoked by RunNormalStarFormationDevice. Evaluates Cen &
//   Ostriker star-formation criteria on a single non-subgrid cell, claims an append slot in
//   global memory, writes a DeviceAppendRecordPOD, and drains gas and passive species fields.
//
// Governing Physics & Discretization:
//   - Overdensity rho >= prm.odthresh and optional converging flow (div v < 0).
//   - Free-fall time tdyn = sqrt(3*pi / (32*G*(rho + rho_dm)*d1)) / t1 in double precision to
//     prevent float overflow under ENZO_PRECISION=32.
//   - Jeans mass M_J = (pi/6) * rho_cgs^(-1/2) * (pi*c_s^2 / G)^(3/2) / Msun if use_jeans==1.
//   - Hopkins et al. (2013) eq. 3 virial parameter alpha = 0.5*(div^2+curl^2)/(G*rho_cgs) < 1.
//   - Star fraction min(masseff * dt / tdyn, 0.9) (or fixed masseff when tindsf==1), gated by
//     minimum star mass prm.smthresh [Msun].
//
// Algorithm Steps:
//   Step 1: Exclude subgrid cells, screen overdensity and velocity divergence, and read DM rho.
//   Step 2: Compute cell pressure and ideal-gas temperature matching ComputeTemperatureField.
//   Step 3: Evaluate tdyn, Jeans criterion, and Hopkins self-bound virial parameter alpha.
//   Step 4: Compute star fraction, enforce minimum mass prm.smthresh, and claim an append slot.
//   Step 5: Populate DeviceAppendRecordPOD directly in global memory (ZEUS face-averaged vel).
//   Step 6: Drain gas/species densities by (1 - starfraction) while keeping 0.5*B^2 constant.
//
// Residency & Conservation Invariants:
//   Pure SPMD (maxLOCAL = 0 scalar layout) with no thread-local struct copies; slot claims use
//   enzo::batch::atomic_claim_slot. Non-ZEUS MHD shifts specific TotalEnergy by
//   0.5*B^2 * (1/rho_new - 1/rho) so magnetic energy density stays invariant under mass drain.
inline void sf_eval_normal_star_formation_cell(
    enzo::Real *bslab, std::int64_t fs, const enzo::Real *dm_grav_slab,
    const NormalStarFormationParams &prm, const SubgridBox *subs, std::int32_t nsub,
    const std::int16_t *drain_fields, std::int32_t i, std::int32_t j, std::int32_t k,
    enzo::particles::DeviceAppendRecordPOD *d_out, std::int32_t *d_count,
    std::int32_t append_capacity) noexcept {
  // Step 1: Exclude subgrid cells, check density threshold, velocity convergence, and DM rho.
  if (sf_cell_in_subgrids(i, j, k, subs, 0, nsub)) {
    return;
  }
  const std::int32_t idx = (k * prm.dim1 + j) * prm.dim0 + i;
  enzo::Real *const f_d = bslab + static_cast<std::int64_t>(prm.f_dens) * fs;
  const enzo::Real rho = f_d[idx];
  if (rho < prm.odthresh) {
    return;
  }

  const bool is_zeus = (prm.hydro_method == static_cast<std::int32_t>(Zeus_Hydro));
  const enzo::Real *const f_u = bslab + static_cast<std::int64_t>(prm.f_vx) * fs;
  const enzo::Real *const f_v =
      (prm.f_vy >= 0) ? (bslab + static_cast<std::int64_t>(prm.f_vy) * fs) : f_u;
  const enzo::Real *const f_w =
      (prm.f_vz >= 0) ? (bslab + static_cast<std::int64_t>(prm.f_vz) * fs) : f_u;

  enzo::Real dvx = enzo::Real(0);
  enzo::Real dvy = enzo::Real(0);
  enzo::Real dvz = enzo::Real(0);
  enzo::Real div = enzo::Real(0);
  if (prm.vel_div_crit == 1 || prm.self_bound_crit == 1) {
    sf_velocity_diffs(bslab, fs, idx, prm.dim0, prm.dim1, prm.f_vx, prm.f_vy, prm.f_vz, is_zeus,
                      dvx, dvy, dvz, div);
    if (prm.vel_div_crit == 1 && div >= enzo::Real(0)) {
      return;
    }
  }

  enzo::Real rho_dm = enzo::Real(0);
  if (dm_grav_slab != nullptr && prm.dm_dim0 > 0 && prm.dm_dim1 > 0 && prm.dm_dim2 > 0) {
    const std::int32_t idm = i + prm.dm_off0;
    const std::int32_t jdm = j + prm.dm_off1;
    const std::int32_t kdm = k + prm.dm_off2;
    if (idm >= 0 && idm < prm.dm_dim0 && jdm >= 0 && jdm < prm.dm_dim1 && kdm >= 0 &&
        kdm < prm.dm_dim2) {
      rho_dm = dm_grav_slab[(kdm * prm.dm_dim1 + jdm) * prm.dm_dim0 + idm];
    }
  }

  // Step 2: Pointwise ideal-gas temperature matching Grid::ComputeTemperatureField.
  const enzo::Real te_val = sf_load_field(bslab, fs, prm.f_te, idx);
  const enzo::Real ge_in = sf_load_field(bslab, fs, prm.f_ge, idx);
  const enzo::Real bx =
      (prm.use_mhd != 0) ? sf_load_field(bslab, fs, prm.f_bx, idx) : enzo::Real(0);
  const enzo::Real by =
      (prm.use_mhd != 0) ? sf_load_field(bslab, fs, prm.f_by, idx) : enzo::Real(0);
  const enzo::Real bz =
      (prm.use_mhd != 0) ? sf_load_field(bslab, fs, prm.f_bz, idx) : enzo::Real(0);
  const enzo::Real ge_val =
      enzo::eos::extract_internal_energy(te_val, ge_in, rho, f_u[idx], f_v[idx], f_w[idx], bx, by,
                                         bz, prm.dual_energy != 0, prm.use_mhd != 0, is_zeus);
  const enzo::Real pressure =
      enzo::eos::apply_floor((prm.gamma - enzo::Real(1.0)) * rho * ge_val, prm.tiny_val);
  const enzo::Real metal_dens = (prm.imetal == 1 && prm.f_metal >= 0)
                                    ? sf_load_field(bslab, fs, prm.f_metal, idx)
                                    : enzo::Real(0);

  enzo::Real temp_cell = enzo::Real(1.0);
  if (prm.multi_species == 0) {
    temp_cell = enzo::eos::apply_floor(
        prm.temp_units * pressure * prm.mu / enzo::eos::apply_floor(rho, prm.tiny_val),
        prm.min_temp);
  } else {
    enzo::Real num_dens = enzo::Real(0.25) * (sf_load_field(bslab, fs, prm.f_hei, idx) +
                                              sf_load_field(bslab, fs, prm.f_heii, idx) +
                                              sf_load_field(bslab, fs, prm.f_heiii, idx)) +
                          sf_load_field(bslab, fs, prm.f_hi, idx) +
                          sf_load_field(bslab, fs, prm.f_hii, idx) +
                          sf_load_field(bslab, fs, prm.f_de, idx);
    if (prm.f_metal >= 0) {
      num_dens += sf_load_field(bslab, fs, prm.f_metal, idx) * (enzo::Real(1.0) / enzo::Real(16.0));
    }
    temp_cell = enzo::eos::apply_floor(
        pressure * prm.temp_units / enzo::eos::apply_floor(num_dens, prm.tiny_val),
        enzo::Real(1.0));
  }

  // Step 3: sm_tdyn_and_jeans (star_maker_common.F90): evaluate intermediate quotient in double
  // so low-density high-z cells never overflow FLT_MAX under ENZO_PRECISION=32.
  const double dtot =
      (static_cast<double>(rho) + static_cast<double>(rho_dm)) * static_cast<double>(prm.d1);
  if (!(dtot > 0.0)) {
    return;
  }
  enzo::Real tdyn = static_cast<enzo::Real>(
      std::sqrt((3.0 * enzo::phys::pi) / (32.0 * enzo::phys::GravConst * dtot)) /
      static_cast<double>(prm.t1));
  const double dx_cgs = static_cast<double>(prm.x1 * prm.dx);
  const enzo::Real bmass =
      static_cast<enzo::Real>(static_cast<double>(rho) * static_cast<double>(prm.d1) *
                              (dx_cgs * dx_cgs * dx_cgs) / enzo::phys::SolarMass);
  if (prm.use_jeans == 1) {
    const double isosndsp2 =
        enzo::phys::isothermal_sound_speed_const * static_cast<double>(temp_cell);
    const double cs_term = enzo::phys::pi * isosndsp2 / enzo::phys::GravConst;
    const enzo::Real jeanmass = static_cast<enzo::Real>(
        enzo::phys::pi / (6.0 * std::sqrt(static_cast<double>(rho) * static_cast<double>(prm.d1))) *
        (cs_term * std::sqrt(cs_term)) / enzo::phys::SolarMass);
    if (bmass < jeanmass) {
      return;
    }
  }

  // sm_hopkins_selfbound (Hopkins et al. 2013 eq. 3)
  if (prm.self_bound_crit == 1) {
    const enzo::Real v_dx = prm.v1 / (prm.x1 * prm.dx);
    const enzo::Real gradscale = is_zeus ? (v_dx * v_dx) : (enzo::Real(0.25) * v_dx * v_dx);
    const enzo::Real divvel2 = div * div * gradscale;
    const enzo::Real curlvel2 =
        enzo::Real(2.0) * gradscale *
        (dvx * dvx + dvy * dvy + dvz * dvz - dvy * dvz - dvx * dvz - dvy * dvx);
    const enzo::Real alpha = static_cast<enzo::Real>(
        0.5 * (static_cast<double>(divvel2) + static_cast<double>(curlvel2)) /
        (enzo::phys::GravConst * static_cast<double>(rho) * static_cast<double>(prm.d1)));
    if (alpha >= enzo::Real(1.0)) {
      return;
    }
  }

  // Step 4: Evaluate star fraction, enforce minimum mass, and claim an append slot atomically.
  enzo::Real starfraction = enzo::Real(0);
  const enzo::Real tdyn_min = prm.mintdyn * static_cast<enzo::Real>(enzo::phys::yr_s) / prm.t1;
  if (prm.tindsf == 1) {
    starfraction = prm.masseff;
    tdyn = tdyn_min;
  } else {
    starfraction = enzo::min(prm.masseff * prm.dt / tdyn, enzo::Real(0.9));
    tdyn = enzo::max(tdyn, tdyn_min);
  }
  if (starfraction * bmass < prm.smthresh) {
    return;
  }

  const std::int32_t slot = enzo::batch::atomic_claim_slot(d_count);
  if (slot >= append_capacity) {
    return;
  }

  // Step 5: Write directly to global device memory slot (zero thread-local stack/local spill).
  enzo::particles::DeviceAppendRecordPOD &out = d_out[slot];
  const enzo::Coord fdx = static_cast<enzo::Coord>(prm.dx);
  out.pos[0] = prm.xstart + (static_cast<enzo::Coord>(i) + enzo::Coord(0.5)) * fdx;
  out.pos[1] = prm.ystart + (static_cast<enzo::Coord>(j) + enzo::Coord(0.5)) * fdx;
  out.pos[2] = prm.zstart + (static_cast<enzo::Coord>(k) + enzo::Coord(0.5)) * fdx;
  if (is_zeus) {
    out.vel[0] = enzo::Real(0.5) * (f_u[idx] + f_u[idx + 1]);
    out.vel[1] = enzo::Real(0.5) * (f_v[idx] + f_v[idx + prm.dim0]);
    out.vel[2] = enzo::Real(0.5) * (f_w[idx] + f_w[idx + prm.dim0 * prm.dim1]);
  } else {
    out.vel[0] = f_u[idx];
    out.vel[1] = f_v[idx];
    out.vel[2] = f_w[idx];
  }
  out.mass = starfraction * rho;
  out.id = INT_UNDEFINED;
  out.type = prm.star_type;
  out.level = prm.level;
  out.local_grid_idx = prm.local_grid_idx;
  out.attr[0] = static_cast<enzo::Real>(prm.time);
  out.attr[1] = tdyn;
  out.attr[2] = (prm.imetal == 1 && rho > enzo::Real(0)) ? (metal_dens / rho) : enzo::Real(0);
  for (int a = 3; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    out.attr[a] = enzo::Real(0);
  }

  // Step 6: Drain cell gas & species/color densities at fixed fractions and fixed 0.5*B^2.
  const enzo::Real keep_frac = enzo::Real(1.0) - starfraction;
  const enzo::Real rho_new = keep_frac * rho;
  f_d[idx] = rho_new;
  for (std::int32_t s = 0; s < prm.n_drain_fields; ++s) {
    const std::int16_t df = drain_fields[s];
    if (df >= 0) {
      bslab[static_cast<std::int64_t>(df) * fs + idx] *= keep_frac;
    }
  }
  if (prm.use_mhd != 0 && !is_zeus && prm.f_te >= 0 && prm.f_bx >= 0 && prm.f_by >= 0 &&
      prm.f_bz >= 0 && rho_new > enzo::Real(0)) {
    const enzo::Real b2_half = enzo::Real(0.5) * (bx * bx + by * by + bz * bz);
    bslab[static_cast<std::int64_t>(prm.f_te) * fs + idx] +=
        b2_half * (enzo::Real(1.0) / rho_new - enzo::Real(1.0) / rho);
  }
}

// Pass 2 conservative apply kernel for normal star feedback at cell idx in code units.
// Reads the 7-component delta slab (stride ds) and updates density, thermal/total energy,
// momenta, optional CR and metal densities, and scales passive fields in scale_fields by
// dnew / d0. Preserves fixed magnetic energy density 0.5*B^2 and keeps TotalEnergy consistent
// with GasEnergy under DualEnergyFormalism for non-ZEUS solvers. Lock-free, one cell/thread.
inline void sf_apply_normal_feedback_cell(enzo::Real *bslab, std::int64_t fs, std::int64_t ds,
                                          const enzo::Real *delta,
                                          const NormalStarFeedbackParams &prm,
                                          const std::int16_t *scale_fields,
                                          std::int32_t idx) noexcept {
  // Skip untouched cells or non-positive post-update density; extract fixed 0.5*B^2.
  const enzo::Real drho = delta[idx];
  if (drho <= enzo::Real(0)) {
    return;
  }
  enzo::Real *const f_d = bslab + static_cast<std::int64_t>(prm.f_dens) * fs;
  enzo::Real *const f_te = bslab + static_cast<std::int64_t>(prm.f_te) * fs;
  enzo::Real *const f_vx = bslab + static_cast<std::int64_t>(prm.f_vx) * fs;

  const enzo::Real d0 = f_d[idx];
  const enzo::Real dnew = d0 + drho;
  if (!(dnew > enzo::Real(0))) {
    return;
  }
  const enzo::Real inv_dnew = enzo::Real(1.0) / dnew;
  const enzo::Real e_th = delta[ds + idx];

  enzo::Real b2_half = enzo::Real(0);
  if (prm.use_mhd && prm.f_bx >= 0 && prm.f_by >= 0 && prm.f_bz >= 0) {
    const enzo::Real bx = bslab[static_cast<std::int64_t>(prm.f_bx) * fs + idx];
    const enzo::Real by = bslab[static_cast<std::int64_t>(prm.f_by) * fs + idx];
    const enzo::Real bz = bslab[static_cast<std::int64_t>(prm.f_bz) * fs + idx];
    b2_half = enzo::Real(0.5) * (bx * bx + by * by + bz * bz);
  }
  // Conserve hydrodynamic energy density (f_te*d0 - b2_half) while leaving 0.5*B^2 unchanged.
  const enzo::Real hydro_edens_old =
      (d0 > enzo::Real(0)) ? (f_te[idx] * d0 - b2_half) : enzo::Real(0);
  enzo::Real te_new = (hydro_edens_old + e_th + b2_half) * inv_dnew;

  enzo::Real ge_new = enzo::Real(0);
  if (prm.dual_energy == 1 && prm.f_ge >= 0) {
    enzo::Real *const f_ge = bslab + static_cast<std::int64_t>(prm.f_ge) * fs;
    ge_new = (f_ge[idx] * d0 + e_th) * inv_dnew;
    f_ge[idx] = ge_new;
  }

  // Conservatively mix momenta and recompute TotalEnergy from GasEnergy+KE+B^2/(2*rho) when
  // DualEnergyFormalism is active on non-ZEUS solvers.
  const enzo::Real vx_new = (f_vx[idx] * d0 + delta[2 * ds + idx]) * inv_dnew;
  f_vx[idx] = vx_new;
  enzo::Real vy_new = enzo::Real(0);
  if (prm.f_vy >= 0 && prm.f_vy != prm.f_dens) {
    enzo::Real *const f_vy = bslab + static_cast<std::int64_t>(prm.f_vy) * fs;
    vy_new = (f_vy[idx] * d0 + delta[3 * ds + idx]) * inv_dnew;
    f_vy[idx] = vy_new;
  }
  enzo::Real vz_new = enzo::Real(0);
  if (prm.f_vz >= 0 && prm.f_vz != prm.f_dens) {
    enzo::Real *const f_vz = bslab + static_cast<std::int64_t>(prm.f_vz) * fs;
    vz_new = (f_vz[idx] * d0 + delta[4 * ds + idx]) * inv_dnew;
    f_vz[idx] = vz_new;
  }
  f_d[idx] = dnew;

  if (prm.hydro_method != Zeus_Hydro && prm.dual_energy == 1 && prm.f_ge >= 0) {
    te_new = enzo::Real(0.5) * (vx_new * vx_new + vy_new * vy_new + vz_new * vz_new) + ge_new +
             b2_half * inv_dnew;
  }
  f_te[idx] = te_new;

  // Deposit CR and metal densities, then scale passive species/color densities by dnew / d0.
  if (prm.crmodel > 0 && prm.f_cr >= 0) {
    bslab[static_cast<std::int64_t>(prm.f_cr) * fs + idx] += delta[6 * ds + idx];
  }
  if (prm.imetal == 1 && prm.f_metal >= 0) {
    bslab[static_cast<std::int64_t>(prm.f_metal) * fs + idx] += delta[5 * ds + idx];
  }
  if (d0 > enzo::Real(0)) {
    const enzo::Real rho_ratio = dnew / d0;
    for (std::int32_t s = 0; s < prm.n_scale_fields; s++) {
      const std::int16_t sf = scale_fields[s];
      if (sf >= 0) {
        bslab[static_cast<std::int64_t>(sf) * fs + idx] *= rho_ratio;
      }
    }
  }
}

// Computes minimum-image distance magnitudes (delx, dely, delz), star-to-cell sign flags
// (sx, sy, sz in {-1, +1}), and squared radius r^2 in code units for cell idx relative to
// prm.star_pos, wrapping axes where prm.periodic_axis != 0. Device-callable pure helper.
inline enzo::Coord sf_periodic_sphere_offset(std::int32_t idx, std::int32_t dim01,
                                             const FeedbackSphereParams &prm, enzo::Coord &delx,
                                             enzo::Coord &dely, enzo::Coord &delz, enzo::Real &sx,
                                             enzo::Real &sy, enzo::Real &sz) noexcept {
  std::int32_t i, j, k;
  enzo::geo::unflatten_3d_plane(idx, prm.dim0, dim01, i, j, k);
  delx = prm.grid_left[0] +
         (static_cast<enzo::Coord>(i - prm.gs[0]) + enzo::Coord(0.5)) * prm.dx[0] - prm.star_pos[0];
  dely = prm.grid_left[1] +
         (static_cast<enzo::Coord>(j - prm.gs[1]) + enzo::Coord(0.5)) * prm.dx[1] - prm.star_pos[1];
  delz = prm.grid_left[2] +
         (static_cast<enzo::Coord>(k - prm.gs[2]) + enzo::Coord(0.5)) * prm.dx[2] - prm.star_pos[2];
  sx = (delx >= enzo::Coord(0)) ? enzo::Real(1) : enzo::Real(-1);
  sy = (dely >= enzo::Coord(0)) ? enzo::Real(1) : enzo::Real(-1);
  sz = (delz >= enzo::Coord(0)) ? enzo::Real(1) : enzo::Real(-1);
  delx = std::fabs(delx);
  dely = std::fabs(dely);
  delz = std::fabs(delz);
  if (prm.periodic_axis[0] != 0 && prm.domain_width[0] - delx < delx) {
    delx = prm.domain_width[0] - delx;
    sx = -sx;
  }
  if (prm.periodic_axis[1] != 0 && prm.domain_width[1] - dely < dely) {
    dely = prm.domain_width[1] - dely;
    sy = -sy;
  }
  if (prm.periodic_axis[2] != 0 && prm.domain_width[2] - delz < delz) {
    delz = prm.domain_width[2] - delz;
    sz = -sz;
  }
  return delx * delx + dely * dely + delz * delz;
}

// Applies one spherical feedback mode to cell idx on SoA baryon slab bslab (code units).
//
// Purpose & Pipeline Role:
//   Device/CPU per-cell kernel invoked by ApplyFeedbackSphereDevice. Supports five modes in
//   SphereFeedbackMode: kSupernova, kMbhThermal, kStroemgren, kFormation, and kColorField.
//   Returns 1 when cell idx lies inside the sphere and is updated, otherwise 0.
//
// Governing Physics & Discretization:
//   - kSupernova / kMbhThermal: dilutes ejecta density and thermal energy using
//     FeedbackSphereRampDouble(r / R) capped at prm.max_ge; scales species by
//     max(new_rho / old_rho - delta_fz, 0) for injected metals while preserving 0.5*B^2.
//   - kStroemgren: imposes ramped density, thermal energy, and radial outflow speed
//     stroem_coef * (r1^2 + 2*r1) * ramp relative to prm.star_vel.
//   - kFormation: resets cell to ionized H II region state (ion_frac = 0.999) with optional
//     homogenized legacy colour densities fcoldens and fixed-B^2 TotalEnergy shift.
//   - kColorField: tags prm.f_color_forbid with cell density inside strict r < outer_r.
//
// Algorithm Steps:
//   Step 1: Compute minimum-image offset and reject cells outside outer_r2.
//   Step 2: kSupernova / kMbhThermal mass, thermal energy (fixed B^2), species, and metals.
//   Step 3: kStroemgren radial density, velocity, thermal energy, and MHD TotalEnergy update.
//   Step 4: kFormation ionized reset, colour scaling/homogenization, and MHD energy shift.
//   Step 5: kColorField density tagging inside the forbidden-formation sphere.
//
// Residency & Conservation Invariants:
//   Pure SPMD (one cell per thread, no cross-cell writes). Device callers supply pre-uploaded
//   lfields, cfields, and fcoldens pointers to avoid dynamically indexed local arrays on NVPTX.
inline std::int32_t sf_apply_feedback_sphere_cell(
    enzo::Real *bslab, std::int64_t fs, const FeedbackSphereParams &prm,
    const std::int16_t *lfields, const std::int16_t *cfields, const double *fcoldens,
    std::int32_t idx, std::int32_t dim01, enzo::Real outer_r2, enzo::Real metal_r2,
    enzo::Real stroem_coef) noexcept {
  // Step 1: Compute minimum-image offset and cull cells outside outer_r2.
  enzo::Coord delx, dely, delz;
  enzo::Real sx, sy, sz;
  const enzo::Coord r2 = sf_periodic_sphere_offset(idx, dim01, prm, delx, dely, delz, sx, sy, sz);
  const bool is_strict_r =
      (prm.mode == SphereFeedbackMode::kFormation || prm.mode == SphereFeedbackMode::kColorField);
  if (is_strict_r) {
    if (r2 >= static_cast<enzo::Coord>(outer_r2)) {
      return std::int32_t(0);
    }
  } else {
    if (r2 > static_cast<enzo::Coord>(outer_r2)) {
      return std::int32_t(0);
    }
  }

  enzo::Real *const f_d = bslab + static_cast<std::int64_t>(prm.f_dens) * fs;

  // Step 2: kSupernova / kMbhThermal mass, thermal energy (fixed 0.5*B^2), and species update.
  if (prm.mode == SphereFeedbackMode::kSupernova || prm.mode == SphereFeedbackMode::kMbhThermal) {
    const double r1 = std::sqrt(static_cast<double>(r2)) / static_cast<double>(prm.radius);
    const double ramp = enzo::subgrid::FeedbackSphereRampDouble(r1);
    const double mass_scale = (prm.mass_volume_scale > 0.0)
                                  ? prm.mass_volume_scale
                                  : enzo::subgrid::kFeedbackSphereDilution;
    const double energy_scale = (prm.energy_volume_scale > 0.0)
                                    ? prm.energy_volume_scale
                                    : enzo::subgrid::kFeedbackSphereDilution;

    const enzo::Real old_rho = f_d[idx];
    const enzo::Real drho = static_cast<enzo::Real>(mass_scale * prm.ejecta_density);
    const enzo::Real new_rho = old_rho + drho;
    f_d[idx] = new_rho;

    enzo::Real b2_half = enzo::Real(0);
    if (prm.use_mhd && prm.f_bx >= 0 && prm.f_by >= 0 && prm.f_bz >= 0) {
      const enzo::Real bx = bslab[static_cast<std::int64_t>(prm.f_bx) * fs + idx];
      const enzo::Real by = bslab[static_cast<std::int64_t>(prm.f_by) * fs + idx];
      const enzo::Real bz = bslab[static_cast<std::int64_t>(prm.f_bz) * fs + idx];
      b2_half = enzo::Real(0.5) * (bx * bx + by * by + bz * bz);
    }

    // Supernova stores specific thermal energy in ejecta_thermal_energy; MBH stores volumetric.
    const enzo::Real dE_vol =
        (prm.mode == SphereFeedbackMode::kSupernova)
            ? static_cast<enzo::Real>(ramp * energy_scale * prm.ejecta_density *
                                      prm.ejecta_thermal_energy)
            : static_cast<enzo::Real>(ramp * energy_scale * prm.ejecta_thermal_energy);

    enzo::Real *const f_te = bslab + static_cast<std::int64_t>(prm.f_te) * fs;
    enzo::Real ke = enzo::Real(0.0);
    if (prm.hydro_method != static_cast<int>(Zeus_Hydro)) {
      const enzo::Real vx = bslab[static_cast<std::int64_t>(prm.f_vx) * fs + idx];
      const enzo::Real vy = (prm.f_vy >= 0 && prm.f_vy != prm.f_dens)
                                ? bslab[static_cast<std::int64_t>(prm.f_vy) * fs + idx]
                                : enzo::Real(0.0);
      const enzo::Real vz = (prm.f_vz >= 0 && prm.f_vz != prm.f_dens)
                                ? bslab[static_cast<std::int64_t>(prm.f_vz) * fs + idx]
                                : enzo::Real(0.0);
      ke = enzo::Real(0.5) * (vx * vx + vy * vy + vz * vz);
    }
    if (prm.f_ge >= 0 && prm.dual_energy) {
      enzo::Real *const f_ge = bslab + static_cast<std::int64_t>(prm.f_ge) * fs;
      const enzo::Real new_ge = enzo::min((old_rho * f_ge[idx] + dE_vol) / new_rho, prm.max_ge);
      f_ge[idx] = new_ge;
      if (prm.hydro_method != static_cast<int>(Zeus_Hydro)) {
        f_te[idx] = new_ge + ke + b2_half / new_rho;
      } else {
        f_te[idx] = new_ge;
      }
    } else {
      const enzo::Real ge_old = f_te[idx] - ke - b2_half / old_rho;
      const enzo::Real new_ge = enzo::min((old_rho * ge_old + dE_vol) / new_rho, prm.max_ge);
      f_te[idx] = new_ge + ke + b2_half / new_rho;
    }

    // Scale primordial species by non-metal density increment factor inc_r and add metals.
    const std::int16_t target_metal_f = static_cast<std::int16_t>(
        enzo::subgrid::ResolveStarMetalField(prm.f_metal, prm.f_sn_colour, prm.star_type));
    const double added_metals = (prm.metallicity_field && target_metal_f >= 0)
                                    ? (mass_scale * prm.ejecta_metal_density)
                                    : 0.0;
    const double delta_fz = added_metals / static_cast<double>(old_rho);
    const enzo::Real inc_r = static_cast<enzo::Real>(
        enzo::max(static_cast<double>(new_rho) / static_cast<double>(old_rho) - delta_fz, 0.0));
    if (prm.multi_species > 0) {
      bslab[static_cast<std::int64_t>(prm.f_de) * fs + idx] *= inc_r;
      bslab[static_cast<std::int64_t>(prm.f_hi) * fs + idx] *= inc_r;
      bslab[static_cast<std::int64_t>(prm.f_hii) * fs + idx] *= inc_r;
      bslab[static_cast<std::int64_t>(prm.f_hei) * fs + idx] *= inc_r;
      bslab[static_cast<std::int64_t>(prm.f_heii) * fs + idx] *= inc_r;
      bslab[static_cast<std::int64_t>(prm.f_heiii) * fs + idx] *= inc_r;
    }
    if (prm.multi_species > 1) {
      bslab[static_cast<std::int64_t>(prm.f_hm) * fs + idx] *= inc_r;
      bslab[static_cast<std::int64_t>(prm.f_h2i) * fs + idx] *= inc_r;
      bslab[static_cast<std::int64_t>(prm.f_h2ii) * fs + idx] *= inc_r;
    }
    if (prm.multi_species > 2) {
      bslab[static_cast<std::int64_t>(prm.f_di) * fs + idx] *= inc_r;
      bslab[static_cast<std::int64_t>(prm.f_dii) * fs + idx] *= inc_r;
      bslab[static_cast<std::int64_t>(prm.f_hdi) * fs + idx] *= inc_r;
    }
    if (prm.metallicity_field && target_metal_f >= 0) {
      bslab[static_cast<std::int64_t>(target_metal_f) * fs + idx] +=
          static_cast<enzo::Real>(added_metals);
    }
    if (prm.mode == SphereFeedbackMode::kMbhThermal && prm.f_mbh_col >= 0 &&
        prm.f_mbh_col != prm.f_dens) {
      bslab[static_cast<std::int64_t>(prm.f_mbh_col) * fs + idx] += drho;
    }
    return std::int32_t(1);
    // Step 3: kStroemgren radial density, velocity outflow, thermal energy, and MHD energy.
  } else if (prm.mode == SphereFeedbackMode::kStroemgren) {
    const enzo::Coord R_rad = std::sqrt(r2);
    const enzo::Real r1 = static_cast<enzo::Real>(R_rad) / prm.radius;
    const enzo::Real ramp = enzo::min(
        enzo::max(enzo::Real(1.0) - (r1 - enzo::Real(0.8)) / enzo::Real(0.4), enzo::Real(0.01)),
        enzo::Real(1.0));
    const enzo::Real new_rho = static_cast<enzo::Real>(prm.ejecta_density) * ramp;
    f_d[idx] = new_rho;

    const enzo::Real speed = stroem_coef * (r1 * r1 + enzo::Real(2.0) * r1) * ramp;
    enzo::Real vx = prm.star_vel[0];
    enzo::Real vy = prm.star_vel[1];
    enzo::Real vz = prm.star_vel[2];
    if (R_rad > enzo::Coord(1.0e-6)) {
      vx += sx * speed * static_cast<enzo::Real>(delx / R_rad);
      vy += sy * speed * static_cast<enzo::Real>(dely / R_rad);
      vz += sz * speed * static_cast<enzo::Real>(delz / R_rad);
    }
    bslab[static_cast<std::int64_t>(prm.f_vx) * fs + idx] = vx;
    bslab[static_cast<std::int64_t>(prm.f_vy) * fs + idx] = vy;
    bslab[static_cast<std::int64_t>(prm.f_vz) * fs + idx] = vz;

    const enzo::Real eth = static_cast<enzo::Real>(prm.ejecta_thermal_energy) * ramp;
    if (prm.f_ge >= 0 && prm.dual_energy) {
      bslab[static_cast<std::int64_t>(prm.f_ge) * fs + idx] = eth;
    }
    enzo::Real te_val = eth;
    if (prm.hydro_method != Zeus_Hydro) {
      te_val += enzo::Real(0.5) * (vx * vx + vy * vy + vz * vz);
      if (prm.use_mhd && prm.f_bx >= 0 && prm.f_by >= 0 && prm.f_bz >= 0 &&
          new_rho > enzo::Real(0)) {
        const enzo::Real bx = bslab[static_cast<std::int64_t>(prm.f_bx) * fs + idx];
        const enzo::Real by = bslab[static_cast<std::int64_t>(prm.f_by) * fs + idx];
        const enzo::Real bz = bslab[static_cast<std::int64_t>(prm.f_bz) * fs + idx];
        te_val += enzo::eos::magnetic_specific(new_rho, bx, by, bz, true);
      }
    }
    bslab[static_cast<std::int64_t>(prm.f_te) * fs + idx] = te_val;
    return std::int32_t(1);
    // Step 4: kFormation computes metallicity (homogenized or local) before ionized reset.
  } else if (prm.mode == SphereFeedbackMode::kFormation) {
    const enzo::Real old_rho = f_d[idx];
    const enzo::Real new_rho = static_cast<enzo::Real>(prm.ejecta_density);
    enzo::Real metallicity = enzo::Real(0);
    if (prm.metallicity_field) {
      if (prm.use_homogenized_formation_metals != 0) {
        double z_dens_sum = 0.0;
        if (lfields[0] >= 0 && lfields[0] != prm.f_dens) {
          z_dens_sum += fcoldens[0];
        }
        if (lfields[1] >= 0 && lfields[1] != prm.f_dens && lfields[1] != lfields[0]) {
          z_dens_sum += fcoldens[1];
        }
        if (new_rho > enzo::Real(0)) {
          metallicity = static_cast<enzo::Real>(z_dens_sum / static_cast<double>(new_rho));
        }
      } else if (old_rho > enzo::Real(0)) {
        double z_dens_sum = 0.0;
        if (prm.f_sn_colour >= 0 && prm.f_sn_colour != prm.f_dens) {
          z_dens_sum +=
              static_cast<double>(bslab[static_cast<std::int64_t>(prm.f_sn_colour) * fs + idx]);
        }
        if (prm.f_metal >= 0 && prm.f_metal != prm.f_dens && prm.f_metal != prm.f_sn_colour) {
          z_dens_sum +=
              static_cast<double>(bslab[static_cast<std::int64_t>(prm.f_metal) * fs + idx]);
        }
        metallicity = static_cast<enzo::Real>(z_dens_sum / static_cast<double>(old_rho));
      }
      if (metallicity < enzo::Real(0)) {
        metallicity = enzo::Real(0);
      } else if (metallicity > enzo::Real(1)) {
        metallicity = enzo::Real(1);
      }
    }
    // Reset H/He/D species to ionized fraction 0.999 and set electrons by charge neutrality.
    const enzo::Real fhz = prm.fh * (enzo::Real(1.0) - metallicity);
    const enzo::Real fhez = (enzo::Real(1.0) - prm.fh) * (enzo::Real(1.0) - metallicity);
    const enzo::Real rho_change = (old_rho > enzo::Real(0)) ? (new_rho / old_rho) : enzo::Real(0);
    f_d[idx] = new_rho;

    const enzo::Real ion_frac = enzo::Real(0.999);
    if (prm.multi_species > 0) {
      const enzo::Real hi_val = new_rho * (enzo::Real(1.0) - ion_frac) * fhz;
      const enzo::Real hii_val = new_rho * ion_frac * fhz;
      const enzo::Real hei_val = new_rho * (enzo::Real(1.0) - ion_frac) * fhez;
      const enzo::Real heii_val = new_rho * ion_frac * fhez;
      const enzo::Real heiii_val = enzo::Real(1.0e-10) * new_rho;
      bslab[static_cast<std::int64_t>(prm.f_hi) * fs + idx] = hi_val;
      bslab[static_cast<std::int64_t>(prm.f_hii) * fs + idx] = hii_val;
      bslab[static_cast<std::int64_t>(prm.f_hei) * fs + idx] = hei_val;
      bslab[static_cast<std::int64_t>(prm.f_heii) * fs + idx] = heii_val;
      bslab[static_cast<std::int64_t>(prm.f_heiii) * fs + idx] = heiii_val;
      bslab[static_cast<std::int64_t>(prm.f_de) * fs + idx] =
          hii_val + enzo::Real(0.25) * heii_val + enzo::Real(0.5) * heiii_val;
    }
    if (prm.multi_species > 1) {
      bslab[static_cast<std::int64_t>(prm.f_hm) * fs + idx] = enzo::Real(1.0e-20);
      bslab[static_cast<std::int64_t>(prm.f_h2i) * fs + idx] = enzo::Real(1.0e-20);
      bslab[static_cast<std::int64_t>(prm.f_h2ii) * fs + idx] = enzo::Real(1.0e-20);
    }
    if (prm.multi_species > 2) {
      bslab[static_cast<std::int64_t>(prm.f_di) * fs + idx] =
          new_rho * prm.fh * prm.d_to_h * (enzo::Real(1.0) - ion_frac);
      bslab[static_cast<std::int64_t>(prm.f_dii) * fs + idx] =
          new_rho * prm.fh * prm.d_to_h * ion_frac;
      bslab[static_cast<std::int64_t>(prm.f_hdi) * fs + idx] = enzo::Real(1.0e-20) * new_rho;
    }
    // Scale color tracers, overwrite homogenized legacy channels, and keep 0.5*B^2 invariant.
    for (std::int32_t nc = 0; nc < prm.n_color_fields; nc++) {
      const std::int16_t cf = cfields[nc];
      if (cf >= 0 && cf != prm.f_dens) {
        bslab[static_cast<std::int64_t>(cf) * fs + idx] *= rho_change;
      }
    }
    if (prm.use_homogenized_formation_metals != 0) {
      for (std::int32_t lc = 0; lc < enzo::subgrid::kNumColourChannels; lc++) {
        const std::int16_t lf = lfields[lc];
        if (lf >= 0 && lf != prm.f_dens) {
          bslab[static_cast<std::int64_t>(lf) * fs + idx] = static_cast<enzo::Real>(fcoldens[lc]);
        }
      }
    }
    if (prm.use_mhd && prm.f_bx >= 0 && prm.f_by >= 0 && prm.f_bz >= 0 && prm.f_te >= 0 &&
        new_rho > enzo::Real(0) && old_rho > enzo::Real(0)) {
      const enzo::Real bx = bslab[static_cast<std::int64_t>(prm.f_bx) * fs + idx];
      const enzo::Real by = bslab[static_cast<std::int64_t>(prm.f_by) * fs + idx];
      const enzo::Real bz = bslab[static_cast<std::int64_t>(prm.f_bz) * fs + idx];
      const enzo::Real b2_half = enzo::Real(0.5) * (bx * bx + by * by + bz * bz);
      bslab[static_cast<std::int64_t>(prm.f_te) * fs + idx] +=
          b2_half * (enzo::Real(1.0) / new_rho - enzo::Real(1.0) / old_rho);
    }
    return std::int32_t(1);
    // Step 5: kColorField tags forbidden-formation mask with current baryon density.
  } else if (prm.mode == SphereFeedbackMode::kColorField && prm.f_color_forbid >= 0) {
    bslab[static_cast<std::int64_t>(prm.f_color_forbid) * fs + idx] = f_d[idx];
    return std::int32_t(1);
  }
  return std::int32_t(0);
}

// End OpenMP device-target region for pure-SPMD star formation and feedback helpers.
ENZO_END_DECLARE_TARGET

}  // namespace

// Filters active grid cells matching prm on CPU or GPU and returns the total candidate count.
// Inputs: SoA baryon slab bslab (stride fstride, residency matching on_device), filter prm, and
// subgrid exclusion boxes subgrids. Output: candidates_out holds compacted records only when
// 0 < count <= max_c (GPU path downloads only the 4-byte count when count == 0 or overflows).
std::int32_t FilterStarCandidatesDevice(const enzo::Real *bslab, std::size_t fstride,
                                        const StarCandidateFilterParams &prm,
                                        const std::vector<SubgridBox> &subgrids,
                                        std::vector<StarCandidateCell> &candidates_out,
                                        bool on_device) {
  candidates_out.clear();
  const std::int32_t nx = prm.ge0 - prm.gs0 + 1;
  const std::int32_t ny = prm.ge1 - prm.gs1 + 1;
  const std::int32_t nz = prm.ge2 - prm.gs2 + 1;
  const std::int32_t nact = nx * ny * nz;
  if (nact <= 0 || bslab == nullptr || prm.f_dens < 0)
    return 0;

  const std::int32_t nsub = static_cast<std::int32_t>(subgrids.size());
  const std::int32_t max_c = (prm.max_candidates > 0) ? prm.max_candidates : kMaxCompactCandidates;
  const std::int64_t fs = static_cast<std::int64_t>(fstride);

  if (!on_device) {
    std::int32_t total = 0;
    const SubgridBox *subs = subgrids.empty() ? nullptr : subgrids.data();
    for (std::int32_t k = prm.gs2; k <= prm.ge2; k++) {
      for (std::int32_t j = prm.gs1; j <= prm.ge1; j++) {
        for (std::int32_t i = prm.gs0; i <= prm.ge0; i++) {
          StarCandidateCell cell;
          if (!sf_eval_star_candidate(bslab, fs, prm, subs, nsub, i, j, k, cell)) {
            continue;
          }
          if (total < max_c) {
            candidates_out.push_back(cell);
          }
          total++;
        }
      }
    }
    return total;
  }

  // GPU path: 4-byte count D2H; compact candidate buffer D2H only when 0 < count <= max_c.
  const std::size_t cnt_bytes = sizeof(std::int32_t);
  const std::size_t cand_bytes = static_cast<std::size_t>(max_c) * sizeof(StarCandidateCell);
  const std::size_t sub_bytes =
      (nsub > 0) ? (static_cast<std::size_t>(nsub) * sizeof(SubgridBox)) : sizeof(SubgridBox);

  auto *d_count = static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(cnt_bytes));
  auto *d_cands =
      static_cast<StarCandidateCell *>(enzo::device_pool::alloc_device_slab(cand_bytes));
  auto *d_subs = static_cast<SubgridBox *>(enzo::device_pool::alloc_device_slab(sub_bytes));

  const std::int32_t h_zero = 0;
  enzo::device_pool::memcpy_h2d(d_count, &h_zero, cnt_bytes, 0,
                                enzo::target::FieldGroupIndex::kCount);
  if (nsub > 0) {
    enzo::device_pool::memcpy_h2d(d_subs, subgrids.data(), sub_bytes, 0,
                                  enzo::target::FieldGroupIndex::kCount);
  }

  // Launch active-cell compaction kernel using atomic global-slot claims on device/OpenMP.
  const std::int32_t nxy = nx * ny;

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(bslab, d_subs, d_count, d_cands)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
  for (std::int32_t c = 0; c < nact; c++) {
    std::int32_t ii, jj, kk;
    enzo::geo::unflatten_3d_plane(c, nx, nxy, ii, jj, kk);
    StarCandidateCell cell;
    if (!sf_eval_star_candidate(bslab, fs, prm, d_subs, nsub, ii + prm.gs0, jj + prm.gs1,
                                kk + prm.gs2, cell)) {
      continue;
    }
    const std::int32_t pos = enzo::batch::atomic_claim_slot(d_count);
    if (pos < max_c) {
      d_cands[pos] = cell;
    }
  }

  // Copy back 4-byte count; transfer candidate payload only when it fits within max_c.
  std::int32_t h_count = 0;
  enzo::device_pool::memcpy_d2h(&h_count, d_count, cnt_bytes, 0,
                                enzo::target::FieldGroupIndex::kCount);

  if (h_count > 0 && h_count <= max_c) {
    candidates_out.resize(static_cast<std::size_t>(h_count));
    enzo::device_pool::memcpy_d2h(candidates_out.data(), d_cands,
                                  static_cast<std::size_t>(h_count) * sizeof(StarCandidateCell), 0,
                                  enzo::target::FieldGroupIndex::kCount);
  }

  enzo::device_pool::free_device_slab(d_subs, sub_bytes);
  enzo::device_pool::free_device_slab(d_cands, cand_bytes);
  enzo::device_pool::free_device_slab(d_count, cnt_bytes);
  return h_count;
}

// Counts active normal star particles matching sf_is_active_normal_star (age <= 12 * tdp).
// Inputs: particle SoA arrays of length npart (device-resident when on_device is true), current
// code time, and star_type. Returns active particle count via parallel_reduce_sum on device.
std::int32_t CountActiveNormalStarsDevice(const enzo::Real *d_pmass, const int *d_ptype,
                                          const enzo::Real *d_pattr0, const enzo::Real *d_pattr1,
                                          std::int32_t npart, enzo::Coord time,
                                          std::int32_t star_type, bool on_device) {
  if (npart <= 0 || d_pmass == nullptr || d_ptype == nullptr || d_pattr0 == nullptr ||
      d_pattr1 == nullptr) {
    return 0;
  }

  if (!on_device) {
    std::int32_t cnt = 0;
    for (std::int32_t p = 0; p < npart; p++) {
      if (sf_is_active_normal_star(d_ptype[p], d_pmass[p], d_pattr0[p], d_pattr1[p], time,
                                   star_type)) {
        cnt++;
      }
    }
    return cnt;
  }

  constexpr enzo::exec::ExecPolicy kPolicy{true, 4096, 0};
  return enzo::exec::parallel_reduce_sum(
      static_cast<int>(npart), std::int32_t(0), kPolicy,
      [d_pmass, d_ptype, d_pattr0, d_pattr1, time, star_type](int p_in) noexcept {
        const std::int32_t p = static_cast<std::int32_t>(p_in);
        return sf_is_active_normal_star(d_ptype[p], d_pmass[p], d_pattr0[p], d_pattr1[p], time,
                                        star_type)
                   ? std::int32_t(1)
                   : std::int32_t(0);
      });
}

// Two-pass conserved normal-star feedback driver matching star_feedback2 on CPU or GPU.
// Inputs: SoA baryon slab bslab (stride fstride), particle SoA arrays of length npart, and prm
// (pointers must match on_device residency); updates pmass in place and returns justburn sum
// in code units. Uses a 32-element-padded 7-component delta slab from EnzoDevicePool on GPU.
enzo::Real RunNormalStarFeedbackDevice(enzo::Real *bslab, std::size_t fstride,
                                       const enzo::Coord *ppos0, const enzo::Coord *ppos1,
                                       const enzo::Coord *ppos2, const enzo::Real *pvel0,
                                       const enzo::Real *pvel1, const enzo::Real *pvel2,
                                       enzo::Real *pmass, const int *ptype,
                                       const enzo::Real *pattr0, const enzo::Real *pattr1,
                                       const enzo::Real *pattr2, std::int32_t npart,
                                       const NormalStarFeedbackParams &prm, bool on_device) {
  const std::int32_t size = prm.dim0 * prm.dim1 * prm.dim2;
  if (npart <= 0 || size <= 0 || bslab == nullptr || pmass == nullptr || ptype == nullptr ||
      pattr0 == nullptr || pattr1 == nullptr) {
    return enzo::Real(0);
  }

  // Conserved 7-component delta slab: [0]=drho, [1]=deth, [2..4]=dp, [5]=dz, [6]=dcr
  const std::size_t dstride = (static_cast<std::size_t>(size) + 31u) & ~std::size_t(31u);
  const std::size_t ncomp = 7;
  const std::size_t delta_elems = ncomp * dstride;
  const std::size_t delta_bytes = delta_elems * sizeof(enzo::Real);
  const std::int64_t fs = static_cast<std::int64_t>(fstride);
  const std::int64_t ds = static_cast<std::int64_t>(dstride);

  std::vector<enzo::Real> h_delta_vec;
  enzo::Real *delta = nullptr;
  if (on_device) {
    delta = static_cast<enzo::Real *>(enzo::device_pool::alloc_device_slab(delta_bytes));
    enzo::device_pool::zero_device_slab(delta, delta_bytes);
  } else {
    h_delta_vec.assign(delta_elems, enzo::Real(0));
    delta = h_delta_vec.data();
  }

  // Upload scale_fields array if needed (avoid dynamically-indexed by-value array in NVPTX!)
  const std::int32_t nsc = prm.n_scale_fields;
  const std::size_t sc_bytes = static_cast<std::size_t>((nsc > 0) ? nsc : 1) * sizeof(std::int16_t);
  std::int16_t *d_scale_fields = nullptr;
  if (on_device) {
    d_scale_fields = static_cast<std::int16_t *>(enzo::device_pool::alloc_device_slab(sc_bytes));
    if (nsc > 0) {
      enzo::device_pool::memcpy_h2d(d_scale_fields, prm.scale_fields, sc_bytes, 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }
  }

  const enzo::Real inv_distcells = enzo::Real(1.0) / static_cast<enzo::Real>(prm.distcells);
  const enzo::Real c_over_v1 = enzo::Real(clight) / prm.velocity_units;
  const enzo::Real energy_coeff = prm.sn_param * (c_over_v1 * c_over_v1) * inv_distcells;
  const enzo::Real dx3 = static_cast<enzo::Real>(prm.dx * prm.dx * prm.dx);

  // Pass 1: Particle -> conserved delta buffer (hardware atomicAdd on GPU, direct on CPU)
  double justburn_sum = 0.0;
  const enzo::Real *const f_dens = bslab + static_cast<std::int64_t>(prm.f_dens) * fs;
  if (on_device) {
    constexpr enzo::exec::ExecPolicy kPolicy{true, 4096, 0};
    justburn_sum = enzo::exec::parallel_reduce_sum(
        static_cast<int>(npart), 0.0, kPolicy,
        [delta, ppos0, ppos1, ppos2, pvel0, pvel1, pvel2, pmass, ptype, pattr0, pattr1, pattr2,
         f_dens, prm, inv_distcells, energy_coeff, dx3, ds](int p_in) noexcept {
          return sf_deposit_normal_star_particle<true>(
              static_cast<std::int32_t>(p_in), delta, ds, ppos0, ppos1, ppos2, pvel0, pvel1, pvel2,
              pmass, ptype, pattr0, pattr1, pattr2, f_dens, prm, inv_distcells, energy_coeff, dx3);
        });
  } else {
    for (std::int32_t p = 0; p < npart; p++) {
      justburn_sum += sf_deposit_normal_star_particle<false>(
          p, delta, ds, ppos0, ppos1, ppos2, pvel0, pvel1, pvel2, pmass, ptype, pattr0, pattr1,
          pattr2, f_dens, prm, inv_distcells, energy_coeff, dx3);
    }
  }

  // Pass 2: Conserved apply from delta -> baryon slab (preserving DualEnergy & MHD 0.5*B^2)
  if (on_device) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(bslab, delta, d_scale_fields)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
    for (std::int32_t idx = 0; idx < size; idx++) {
      sf_apply_normal_feedback_cell(bslab, fs, ds, delta, prm, d_scale_fields, idx);
    }
  } else {
    for (std::int32_t idx = 0; idx < size; idx++) {
      sf_apply_normal_feedback_cell(bslab, fs, ds, delta, prm, prm.scale_fields, idx);
    }
  }

  if (on_device) {
    enzo::device_pool::free_device_slab(d_scale_fields, sc_bytes);
    enzo::device_pool::free_device_slab(delta, delta_bytes);
  }
  return static_cast<enzo::Real>(justburn_sum);
}

// Executes spherical feedback mode prm.mode across all cells of bslab (stride fstride) on CPU
// or GPU and returns the count of modified cells. Uploads small index/density tables to device
// memory when on_device is true to avoid dynamically indexed local arrays in NVPTX kernels.
std::int32_t ApplyFeedbackSphereDevice(enzo::Real *bslab, std::size_t fstride,
                                       const FeedbackSphereParams &prm, bool on_device) {
  const std::int32_t size = prm.dim0 * prm.dim1 * prm.dim2;
  if (size <= 0 || bslab == nullptr)
    return 0;

  const std::int64_t fs = static_cast<std::int64_t>(fstride);
  const enzo::Real metal_r2 = prm.radius * prm.radius * prm.metal_radius * prm.metal_radius;
  const enzo::Real outer_r2 =
      (prm.mode == SphereFeedbackMode::kFormation || prm.mode == SphereFeedbackMode::kColorField)
          ? (prm.radius * prm.radius)
          : (enzo::Real(1.2 * 1.2) * prm.radius * prm.radius);
  const enzo::Real max_vel = enzo::Real(km_cm) * prm.whalen_max_vel / prm.velocity_units;
  const enzo::Real stroem_coef = max_vel / enzo::Real(0.8 * 0.8 + 2.0 * 0.8);
  const std::int32_t dim01 = prm.dim0 * prm.dim1;

  // Stage small index and density metadata arrays to device memory (NVPTX-safe flat pointers).
  std::int16_t *d_lfields = nullptr;
  std::int16_t *d_cfields = nullptr;
  double *d_fcoldens = nullptr;
  const std::int32_t ncf = prm.n_color_fields;
  const std::size_t lf_bytes = enzo::subgrid::kNumColourChannels * sizeof(std::int16_t);
  const std::size_t cf_bytes = static_cast<std::size_t>((ncf > 0) ? ncf : 1) * sizeof(std::int16_t);
  const std::size_t fcd_bytes = enzo::subgrid::kNumColourChannels * sizeof(double);
  if (on_device) {
    d_lfields = static_cast<std::int16_t *>(enzo::device_pool::alloc_device_slab(lf_bytes));
    d_cfields = static_cast<std::int16_t *>(enzo::device_pool::alloc_device_slab(cf_bytes));
    d_fcoldens = static_cast<double *>(enzo::device_pool::alloc_device_slab(fcd_bytes));
    enzo::device_pool::memcpy_h2d(d_lfields, prm.legacy_colour_fields, lf_bytes, 0,
                                  enzo::target::FieldGroupIndex::kCount);
    if (ncf > 0) {
      enzo::device_pool::memcpy_h2d(d_cfields, prm.color_fields, cf_bytes, 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }
    enzo::device_pool::memcpy_h2d(d_fcoldens, prm.formation_colour_dens, fcd_bytes, 0,
                                  enzo::target::FieldGroupIndex::kCount);
  }

  // Execute per-cell feedback reduction on device or host, then release device staging buffers.
  std::int32_t cells_modified = 0;

  if (on_device) {
    constexpr enzo::exec::ExecPolicy kPolicy{true, 4096, 0};
    cells_modified = enzo::exec::parallel_reduce_sum(
        static_cast<int>(size), std::int32_t(0), kPolicy,
        [bslab, d_lfields, d_cfields, d_fcoldens, prm, fs, dim01, outer_r2, metal_r2,
         stroem_coef](int idx_in) noexcept -> std::int32_t {
          return sf_apply_feedback_sphere_cell(bslab, fs, prm, d_lfields, d_cfields, d_fcoldens,
                                               static_cast<std::int32_t>(idx_in), dim01, outer_r2,
                                               metal_r2, stroem_coef);
        });
  } else {
    for (std::int32_t idx = 0; idx < size; idx++) {
      cells_modified += sf_apply_feedback_sphere_cell(bslab, fs, prm, prm.legacy_colour_fields,
                                                      prm.color_fields, prm.formation_colour_dens,
                                                      idx, dim01, outer_r2, metal_r2, stroem_coef);
    }
  }

  if (on_device) {
    enzo::device_pool::free_device_slab(d_fcoldens, fcd_bytes);
    enzo::device_pool::free_device_slab(d_cfields, cf_bytes);
    enzo::device_pool::free_device_slab(d_lfields, lf_bytes);
  }
  return cells_modified;
}

// Tiled multi-grid coarse pre-filter setting has_candidate_out[gi] = 1 when any non-subgrid
// active cell in grids[gi] meets rho >= rho_thresh and optional converging velocity (skips
// metallicity and H2 criteria for fast screening). Packs descriptors, tiles, subgrids, and byte
// flags via StagingPack and launches one 256-cell tiled batch kernel across all valid grids.
void FilterStarCandidatesBatchDevice(const std::vector<StarCandidateBatchGrid> &grids,
                                     const std::vector<SubgridBox> &all_subgrids,
                                     std::vector<std::uint8_t> &has_candidate_out) {
  // Build 256-cell work tiles across grids with valid density slabs and positive active volume.
  const std::size_t ng = grids.size();
  has_candidate_out.assign(ng, 0);
  if (ng == 0)
    return;

  constexpr std::int32_t kTile = 256;
  const std::vector<enzo::batch::BatchTile> h_tiles = enzo::batch::build_batch_tiles(
      ng,
      [&](std::size_t gi) -> std::int32_t {
        const StarCandidateBatchGrid &g = grids[gi];
        if (g.bslab == nullptr || g.f_dens < 0)
          return 0;
        const std::int32_t nx = g.ge0 - g.gs0 + 1;
        const std::int32_t ny = g.ge1 - g.gs1 + 1;
        const std::int32_t nz = g.ge2 - g.gs2 + 1;
        const std::int32_t nact = nx * ny * nz;
        return (nact > 0) ? nact : 0;
      },
      kTile);
  if (h_tiles.empty())
    return;

  // Stage grid descriptors, tiles, subgrid boxes, and zeroed output flags in one packed upload.
  const std::size_t ntiles = h_tiles.size();
  enzo::staging::StagingPack pack;
  const auto sl_grids = pack.reserve(grids);
  const auto sl_tiles = pack.reserve(h_tiles);
  const auto sl_subs = pack.reserve<SubgridBox>(all_subgrids.empty() ? 1 : all_subgrids.size());
  const auto sl_flags = pack.reserve<std::uint8_t>(ng);
  pack.allocate();
  pack.copy_in(sl_grids, grids);
  pack.copy_in(sl_tiles, h_tiles);
  if (!all_subgrids.empty()) {
    pack.copy_in(sl_subs, all_subgrids);
  } else {
    pack.zero_in(sl_subs);
  }
  pack.zero_in(sl_flags);
  pack.upload(0, enzo::target::FieldGroupIndex::kCount);

  const StarCandidateBatchGrid *d_grids = pack.device_ptr(sl_grids);
  const enzo::batch::BatchTile *d_tiles = pack.device_ptr(sl_tiles);
  const SubgridBox *d_subs = pack.device_ptr(sl_subs);
  std::uint8_t *d_flags = pack.device_ptr(sl_flags);

  // Set byte flag d_flags[gi] = 1 for any eligible cell (idempotent write, no atomic needed).
  enzo::batch::for_each_tiled_batch<kTile>(
      d_tiles, ntiles, [d_grids, d_subs, d_flags](std::int32_t gi, std::int32_t c) noexcept {
        const StarCandidateBatchGrid gd = d_grids[gi];
        const std::int32_t nx = gd.ge0 - gd.gs0 + 1;
        const std::int32_t ny = gd.ge1 - gd.gs1 + 1;
        const std::int32_t nz = gd.ge2 - gd.gs2 + 1;
        const std::int32_t nact = nx * ny * nz;
        if (c >= nact) {
          return;
        }
        std::int32_t ii, jj, kk;
        enzo::geo::unflatten_3d_plane(c, nx, nx * ny, ii, jj, kk);
        const std::int32_t i = ii + gd.gs0;
        const std::int32_t j = jj + gd.gs1;
        const std::int32_t k = kk + gd.gs2;

        const std::int64_t fs = static_cast<std::int64_t>(gd.fstride);
        const std::int32_t idx = (k * gd.dim1 + j) * gd.dim0 + i;
        const enzo::Real rho = gd.bslab[static_cast<std::int64_t>(gd.f_dens) * fs + idx];
        if (rho >= gd.rho_thresh &&
            !sf_cell_in_subgrids(i, j, k, d_subs, gd.sub_start, gd.sub_start + gd.sub_count)) {
          const bool pass =
              !gd.check_div || sf_cell_converging(gd.bslab, fs, idx, gd.dim0, gd.dim1, gd.f_vx,
                                                  gd.f_vy, gd.f_vz, gd.is_zeus != 0);
          if (pass) {
            d_flags[gi] = 1;
          }
        }
      });

  pack.download_into(sl_flags, has_candidate_out.data(), ng, 0,
                     enzo::target::FieldGroupIndex::kCount);
}

// Launches normal star formation across one grid's active region and appends new star records.
//
// Purpose & Pipeline Role:
//   Host orchestration wrapper for sf_eval_normal_star_formation_cell on CPU or GPU. Appends
//   newly formed stars into d_append_records[app_begin_out, app_begin_out + returned) using the
//   shared atomic counter d_append_count bounded by append_capacity.
//
// Governing Physics & Discretization:
//   Delegates pointwise overdensity, Jeans, Hopkins virial, dynamical time, slot-claim, and
//   fixed-0.5*B^2 gas-drain logic to sf_eval_normal_star_formation_cell (all in code units
//   except M_J and smthresh in Msun).
//
// Algorithm Steps:
//   Step 1: Validate inputs and snapshot starting append index app_begin_out (D2H on discrete).
//   Step 2: CPU path runs triple-nested active-cell loop and fails on append-buffer overflow.
//   Step 3: GPU/OpenMP path stages subgrid masks and drain IDs via StagingPack and launches
//           a flat active-cell loop (splitting dm_grav_slab != nullptr for is_device_ptr).
//   Step 4: Read back raw_end, clamp and fail on overflow, or return newly formed count.
//
// Residency & Overflow Invariants:
//   All baryon, DM, and append pointers must match on_device residency. Discrete GPUs sync the
//   4-byte counter only; overflows clamp the device counter to append_capacity before failing.
std::int32_t RunNormalStarFormationDevice(
    enzo::Real *bslab, std::size_t fstride, const enzo::Real *dm_grav_slab,
    const NormalStarFormationParams &prm, const std::vector<SubgridBox> &subgrids,
    enzo::particles::DeviceAppendRecordPOD *d_append_records, std::int32_t *d_append_count,
    std::int32_t append_capacity, std::int32_t &app_begin_out, bool on_device) {
  // Step 1: Validate active volume and pointers, then read initial app_begin_out counter.
  app_begin_out = 0;
  const std::int32_t nx = prm.ge0 - prm.gs0 + 1;
  const std::int32_t ny = prm.ge1 - prm.gs1 + 1;
  const std::int32_t nz = prm.ge2 - prm.gs2 + 1;
  const std::int32_t nact = nx * ny * nz;
  if (nact <= 0 || bslab == nullptr || prm.f_dens < 0 || d_append_records == nullptr ||
      d_append_count == nullptr || append_capacity <= 0) {
    return 0;
  }

  const std::int32_t nsub = static_cast<std::int32_t>(subgrids.size());
  const std::int64_t fs = static_cast<std::int64_t>(fstride);
  const bool discrete_gpu =
      on_device && enzo::target::gpu_active() && !enzo::target::unified_memory_compiled();

  if (discrete_gpu) {
    enzo::device_pool::memcpy_d2h(&app_begin_out, d_append_count, sizeof(std::int32_t), prm.level,
                                  enzo::target::FieldGroupIndex::kParticles);
  } else {
    app_begin_out = *d_append_count;
  }

  // Step 2: Host-serial fallback evaluating active cells and checking append capacity overflow.
  if (!on_device) {
    const SubgridBox *subs = subgrids.empty() ? nullptr : subgrids.data();
    for (std::int32_t k = prm.gs2; k <= prm.ge2; ++k) {
      for (std::int32_t j = prm.gs1; j <= prm.ge1; ++j) {
        for (std::int32_t i = prm.gs0; i <= prm.ge0; ++i) {
          sf_eval_normal_star_formation_cell(bslab, fs, dm_grav_slab, prm, subs, nsub,
                                             prm.drain_fields, i, j, k, d_append_records,
                                             d_append_count, append_capacity);
        }
      }
    }
    if (*d_append_count > append_capacity) {
      const std::int32_t overflow_cnt = *d_append_count;
      *d_append_count = append_capacity;
      ENZO_VFAIL("RunNormalStarFormationDevice: append buffer overflow ({} > capacity {}).\n",
                 overflow_cnt, append_capacity);
    }
    return std::max<std::int32_t>(0, *d_append_count - app_begin_out);
  }

  // Step 3: Stage subgrid masks and drain-field indices via StagingPack, then launch kernel.
  enzo::staging::StagingPack pack;
  const auto sl_subs = pack.reserve<SubgridBox>(subgrids.empty() ? 1 : subgrids.size());
  const std::size_t ndrain =
      static_cast<std::size_t>(prm.n_drain_fields > 0 ? prm.n_drain_fields : 1);
  const auto sl_drain = pack.reserve<std::int16_t>(ndrain);
  pack.allocate();
  if (!subgrids.empty()) {
    pack.copy_in(sl_subs, subgrids);
  } else {
    pack.zero_in(sl_subs);
  }
  if (prm.n_drain_fields > 0) {
    pack.copy_in(sl_drain, prm.drain_fields, static_cast<std::size_t>(prm.n_drain_fields));
  } else {
    pack.zero_in(sl_drain);
  }
  pack.upload(prm.level, enzo::target::FieldGroupIndex::kCount);

  const SubgridBox *d_subs = pack.device_ptr(sl_subs);
  const std::int16_t *d_drain = pack.device_ptr(sl_drain);
  const std::int32_t nxy = nx * ny;

  // Separate dm_grav_slab != nullptr branch avoids passing null into OpenMP is_device_ptr.
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (dm_grav_slab != nullptr) {
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(bslab, dm_grav_slab, d_subs, d_drain, d_append_records, d_append_count)
    for (std::int32_t c = 0; c < nact; ++c) {
      std::int32_t ii, jj, kk;
      enzo::geo::unflatten_3d_plane(c, nx, nxy, ii, jj, kk);
      sf_eval_normal_star_formation_cell(bslab, fs, dm_grav_slab, prm, d_subs, nsub, d_drain,
                                         ii + prm.gs0, jj + prm.gs1, kk + prm.gs2, d_append_records,
                                         d_append_count, append_capacity);
    }
  } else {
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(bslab, d_subs, d_drain, d_append_records, d_append_count)
    for (std::int32_t c = 0; c < nact; ++c) {
      std::int32_t ii, jj, kk;
      enzo::geo::unflatten_3d_plane(c, nx, nxy, ii, jj, kk);
      sf_eval_normal_star_formation_cell(bslab, fs, nullptr, prm, d_subs, nsub, d_drain,
                                         ii + prm.gs0, jj + prm.gs1, kk + prm.gs2, d_append_records,
                                         d_append_count, append_capacity);
    }
  }
#else
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (std::int32_t c = 0; c < nact; ++c) {
    std::int32_t ii, jj, kk;
    enzo::geo::unflatten_3d_plane(c, nx, nxy, ii, jj, kk);
    sf_eval_normal_star_formation_cell(bslab, fs, dm_grav_slab, prm, d_subs, nsub, d_drain,
                                       ii + prm.gs0, jj + prm.gs1, kk + prm.gs2, d_append_records,
                                       d_append_count, append_capacity);
  }
#endif

  // Step 4: Read back raw_end, clamp/abort on append overflow, or return newly formed count.
  std::int32_t raw_end = 0;
  if (discrete_gpu) {
    enzo::device_pool::memcpy_d2h(&raw_end, d_append_count, sizeof(std::int32_t), prm.level,
                                  enzo::target::FieldGroupIndex::kParticles);
  } else {
    raw_end = *d_append_count;
  }
  if (raw_end > append_capacity) {
    const std::int32_t clamped = append_capacity;
    if (discrete_gpu) {
      enzo::device_pool::memcpy_h2d(d_append_count, &clamped, sizeof(std::int32_t), prm.level,
                                    enzo::target::FieldGroupIndex::kParticles);
    } else {
      *d_append_count = clamped;
    }
    ENZO_VFAIL("RunNormalStarFormationDevice: device append buffer overflow ({} > capacity {}).\n",
               raw_end, append_capacity);
  }
  return std::max<std::int32_t>(0, raw_end - app_begin_out);
}

// Two-pass conserved feedback driver over newly formed stars in
// d_append_records[app_begin, app_end), updating rec.mass in place and returning justburn in
// code units. Shares the same 32-element-padded 7-component delta slab and fixed-B^2 apply pass
// as RunNormalStarFeedbackDevice; all pointers must match on_device residency.
enzo::Real RunNormalStarFeedbackAppendedDevice(
    enzo::Real *bslab, std::size_t fstride,
    enzo::particles::DeviceAppendRecordPOD *d_append_records, std::int32_t app_begin,
    std::int32_t app_end, const NormalStarFeedbackParams &prm, bool on_device) {
  // Allocate zeroed 32-element-padded 7-component delta slab and stage scale_fields on device.
  const std::int32_t npart = app_end - app_begin;
  const std::int32_t size = prm.dim0 * prm.dim1 * prm.dim2;
  if (npart <= 0 || app_begin < 0 || size <= 0 || bslab == nullptr || d_append_records == nullptr) {
    return enzo::Real(0);
  }

  const std::size_t dstride = (static_cast<std::size_t>(size) + 31u) & ~std::size_t(31u);
  const std::size_t delta_elems = 7u * dstride;
  const std::size_t delta_bytes = delta_elems * sizeof(enzo::Real);
  const std::int64_t fs = static_cast<std::int64_t>(fstride);
  const std::int64_t ds = static_cast<std::int64_t>(dstride);

  std::vector<enzo::Real> h_delta_vec;
  enzo::Real *delta = nullptr;
  if (on_device) {
    delta = static_cast<enzo::Real *>(enzo::device_pool::alloc_device_slab(delta_bytes));
    enzo::device_pool::zero_device_slab(delta, delta_bytes);
  } else {
    h_delta_vec.assign(delta_elems, enzo::Real(0));
    delta = h_delta_vec.data();
  }

  const std::int32_t nsc = prm.n_scale_fields;
  const std::size_t sc_bytes = static_cast<std::size_t>((nsc > 0) ? nsc : 1) * sizeof(std::int16_t);
  std::int16_t *d_scale_fields = nullptr;
  if (on_device) {
    d_scale_fields = static_cast<std::int16_t *>(enzo::device_pool::alloc_device_slab(sc_bytes));
    if (nsc > 0) {
      enzo::device_pool::memcpy_h2d(d_scale_fields, prm.scale_fields, sc_bytes, 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }
  }

  // Pass 1: Scatter appended star deposits into delta slab (atomic on GPU, serial on CPU).
  const enzo::Real inv_distcells = enzo::Real(1.0) / static_cast<enzo::Real>(prm.distcells);
  const enzo::Real c_over_v1 = enzo::Real(clight) / prm.velocity_units;
  const enzo::Real energy_coeff = prm.sn_param * (c_over_v1 * c_over_v1) * inv_distcells;
  const enzo::Real dx3 = static_cast<enzo::Real>(prm.dx * prm.dx * prm.dx);
  const enzo::Real *const f_dens = bslab + static_cast<std::int64_t>(prm.f_dens) * fs;

  double justburn_sum = 0.0;
  if (on_device) {
    constexpr enzo::exec::ExecPolicy kPolicy{true, 4096, 0};
    justburn_sum = enzo::exec::parallel_reduce_sum(
        static_cast<int>(npart), 0.0, kPolicy,
        [delta, d_append_records, app_begin, f_dens, prm, inv_distcells, energy_coeff, dx3,
         ds](int idx_in) noexcept {
          enzo::particles::DeviceAppendRecordPOD &rec =
              d_append_records[app_begin + static_cast<std::int32_t>(idx_in)];
          return sf_deposit_normal_star_values<true>(
              rec.pos[0], rec.pos[1], rec.pos[2], rec.vel[0], rec.vel[1], rec.vel[2], rec.mass,
              rec.type, rec.attr[0], rec.attr[1], rec.attr[2], delta, ds, f_dens, prm,
              inv_distcells, energy_coeff, dx3);
        });
  } else {
    for (std::int32_t idx = 0; idx < npart; ++idx) {
      enzo::particles::DeviceAppendRecordPOD &rec = d_append_records[app_begin + idx];
      justburn_sum += sf_deposit_normal_star_values<false>(
          rec.pos[0], rec.pos[1], rec.pos[2], rec.vel[0], rec.vel[1], rec.vel[2], rec.mass,
          rec.type, rec.attr[0], rec.attr[1], rec.attr[2], delta, ds, f_dens, prm, inv_distcells,
          energy_coeff, dx3);
    }
  }

  // Pass 2: Apply delta slab conservatively to baryon fields, then release device temporaries.
  if (on_device) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(bslab, delta, d_scale_fields)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
    for (std::int32_t idx = 0; idx < size; ++idx) {
      sf_apply_normal_feedback_cell(bslab, fs, ds, delta, prm, d_scale_fields, idx);
    }
  } else {
    for (std::int32_t idx = 0; idx < size; ++idx) {
      sf_apply_normal_feedback_cell(bslab, fs, ds, delta, prm, prm.scale_fields, idx);
    }
  }

  if (on_device) {
    enzo::device_pool::free_device_slab(d_scale_fields, sc_bytes);
    enzo::device_pool::free_device_slab(delta, delta_bytes);
  }
  return static_cast<enzo::Real>(justburn_sum);
}

}  // namespace enzo::star
