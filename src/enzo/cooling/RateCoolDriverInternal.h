/***********************************************************************
/
/  INTERNAL SHARED CELL RUNNERS FOR RATE/COOLING CPU & GPU DRIVERS
/
/  PURPOSE:
/    Private header shared only by RateCoolDeviceTables.C, RateCoolCpu.C,
/    and RateCoolBatchDevice.C so CPU-only loops, single-grid GPU regimes,
/    and batched GPU regimes compile in parallel across separate TUs.
/
************************************************************************/

#ifndef ENZO_RATE_COOL_DRIVER_INTERNAL_H_
#define ENZO_RATE_COOL_DRIVER_INTERNAL_H_

#include <cmath>
#include <cstddef>
#include <cstdint>

#include "EnzoTarget.h"
#include "cooling/CoupledDust.h"
#include "cooling/PhotoelectricHeating.h"
#include "cooling/RateCoolKernels.h"
#include "cooling/RosenbrockSolver.h"
#include "macros_and_parameters.h"
#include "typedefs.h"

namespace enzo::cooling::detail {

ENZO_BEGIN_DECLARE_TARGET

struct RateCoolDeviceArgs {
  RateCoolTableView tv;
  RateCoolParams params;
  RateCoolFieldIdx fidx;
};

inline Real rc_load_field(const Real *bslab, std::size_t fstride, int fidx,
                          std::size_t cell) noexcept {
  return (fidx >= 0) ? bslab[static_cast<std::size_t>(fidx) * fstride + cell] : Real(0.0);
}

// Computes specific kinetic energy 0.5 * |v|^2 in code units along the
// active problem rank, treating missing velocity indices as zero.
// Device/host pure read of the SoA baryon slab bslab (stride fstride).
inline Real rc_compute_ke_spec(const Real *bslab, std::size_t fstride, const RateCoolFieldIdx &fidx,
                               int rank, std::size_t cell) noexcept {
  const Real vx = rc_load_field(bslab, fstride, fidx.vel1, cell);
  Real v2 = vx * vx;
  if (rank > 1 && fidx.vel2 >= 0) {
    const Real vy = rc_load_field(bslab, fstride, fidx.vel2, cell);
    v2 += vy * vy;
  }
  if (rank > 2 && fidx.vel3 >= 0) {
    const Real vz = rc_load_field(bslab, fstride, fidx.vel3, cell);
    v2 += vz * vz;
  }
  return Real(0.5) * v2;
}

// Computes specific magnetic energy 0.5 * |B|^2 / d_raw in code units when
// MHD is enabled and density is positive; returns 0 otherwise.
// Device/host pure read of the SoA baryon slab bslab (stride fstride).
inline Real rc_compute_mag_spec(const Real *bslab, std::size_t fstride,
                                const RateCoolFieldIdx &fidx, int use_mhd, Real d_raw,
                                std::size_t cell) noexcept {
  if (use_mhd == 0 || fidx.b1 < 0 || fidx.b2 < 0 || fidx.b3 < 0 || !(d_raw > Real(0.0))) {
    return Real(0.0);
  }
  const Real bx = bslab[static_cast<std::size_t>(fidx.b1) * fstride + cell];
  const Real by = bslab[static_cast<std::size_t>(fidx.b2) * fstride + cell];
  const Real bz = bslab[static_cast<std::size_t>(fidx.b3) * fstride + cell];
  return Real(0.5) * (bx * bx + by * by + bz * bz) / d_raw;
}

// Loads one cell's state from the SoA baryon slab bslab (stride fstride) into
// StiffCellWorkItem for device/host kernels. Scales density, metals, and
// species by inv_a3 (aye^-3) and strips specific magnetic energy from total
// energy te so kernels evolve hydrodynamic energy only. Sums metal and
// sn_colour when imetal == 1; when apply_ceiling is true, floors species at
// tiny_val (HeIII at 1e-5 * tiny_val) and caps metal at 0.9 * d.
inline void rc_load_cell_state(const Real *bslab, std::size_t fstride, const RateCoolFieldIdx &fidx,
                               const RateCoolParams &p, std::size_t cell, int ix, int iy, int iz,
                               bool apply_ceiling, StiffCellWorkItem &st) noexcept {
  st = StiffCellWorkItem{};
  st.cell = cell;
  st.ix = ix;
  st.iy = iy;
  st.iz = iz;
  const Real d_raw = bslab[static_cast<std::size_t>(fidx.dens) * fstride + cell];
  st.d = d_raw * p.inv_a3;
  const Real mag_e = rc_compute_mag_spec(bslab, fstride, fidx, p.use_mhd, d_raw, cell);
  st.e = (fidx.te >= 0) ? (bslab[static_cast<std::size_t>(fidx.te) * fstride + cell] - mag_e)
                        : Real(0.0);
  st.ge = (p.idual == 1 && fidx.ge >= 0) ? bslab[static_cast<std::size_t>(fidx.ge) * fstride + cell]
                                         : Real(0.0);
  if (p.imetal == 1) {
    Real m_raw = Real(0.0);
    if (fidx.metal >= 0)
      m_raw += bslab[static_cast<std::size_t>(fidx.metal) * fstride + cell];
    if (fidx.sn_colour >= 0) {
      m_raw += bslab[static_cast<std::size_t>(fidx.sn_colour) * fstride + cell];
    }
    st.metal = m_raw * p.inv_a3;
    if (apply_ceiling) {
      st.metal = enzo::min(enzo::max(st.metal, p.tiny_val), Real(0.9) * st.d);
    }
  }
  // Six-species H/He densities scaled by inv_a3 with optional tiny_val floor.
  if (p.ispecies >= 1) {
    st.de = rc_load_field(bslab, fstride, fidx.de, cell) * p.inv_a3;
    st.HI = rc_load_field(bslab, fstride, fidx.hi, cell) * p.inv_a3;
    st.HII = rc_load_field(bslab, fstride, fidx.hii, cell) * p.inv_a3;
    st.HeI = rc_load_field(bslab, fstride, fidx.hei, cell) * p.inv_a3;
    st.HeII = rc_load_field(bslab, fstride, fidx.heii, cell) * p.inv_a3;
    st.HeIII = rc_load_field(bslab, fstride, fidx.heiii, cell) * p.inv_a3;
    if (apply_ceiling) {
      st.de = enzo::max(st.de, p.tiny_val);
      st.HI = enzo::max(st.HI, p.tiny_val);
      st.HII = enzo::max(st.HII, p.tiny_val);
      st.HeI = enzo::max(st.HeI, p.tiny_val);
      st.HeII = enzo::max(st.HeII, p.tiny_val);
      st.HeIII = enzo::max(st.HeIII, Real(1.0e-5) * p.tiny_val);
    }
  }
  // Optional 9-species (H2/HM) and 12-species (D/HD) densities.
  if (p.ispecies > 1) {
    st.HM = rc_load_field(bslab, fstride, fidx.hm, cell) * p.inv_a3;
    st.H2I = rc_load_field(bslab, fstride, fidx.h2i, cell) * p.inv_a3;
    st.H2II = rc_load_field(bslab, fstride, fidx.h2ii, cell) * p.inv_a3;
    if (apply_ceiling) {
      st.HM = enzo::max(st.HM, p.tiny_val);
      st.H2I = enzo::max(st.H2I, p.tiny_val);
      st.H2II = enzo::max(st.H2II, p.tiny_val);
    }
  }
  if (p.ispecies > 2) {
    st.DI = rc_load_field(bslab, fstride, fidx.di, cell) * p.inv_a3;
    st.DII = rc_load_field(bslab, fstride, fidx.dii, cell) * p.inv_a3;
    st.HDI = rc_load_field(bslab, fstride, fidx.hdi, cell) * p.inv_a3;
    if (apply_ceiling) {
      st.DI = enzo::max(st.DI, p.tiny_val);
      st.DII = enzo::max(st.DII, p.tiny_val);
      st.HDI = enzo::max(st.HDI, p.tiny_val);
    }
  }
}

// Writes evolved species densities from StiffCellWorkItem back to the SoA
// baryon slab bslab (stride fstride). Multiplies by a3 (aye^3) when
// scale_by_a3 is true (solve_rate_cool path); writes unscaled values when
// false (solve_rate pre-scales in rc_finalize_solve_rate_cell).
// Device/host callable; requires valid indices for the active ispecies tier.
inline void rc_store_species_fields(Real *bslab, std::size_t fstride, const RateCoolFieldIdx &fidx,
                                    const RateCoolParams &p, const StiffCellWorkItem &st,
                                    bool scale_by_a3) noexcept {
  const std::size_t cell = st.cell;
  const Real s = scale_by_a3 ? p.a3 : Real(1.0);
  bslab[static_cast<std::size_t>(fidx.de) * fstride + cell] = scale_by_a3 ? (st.de * s) : st.de;
  bslab[static_cast<std::size_t>(fidx.hi) * fstride + cell] = scale_by_a3 ? (st.HI * s) : st.HI;
  bslab[static_cast<std::size_t>(fidx.hii) * fstride + cell] = scale_by_a3 ? (st.HII * s) : st.HII;
  bslab[static_cast<std::size_t>(fidx.hei) * fstride + cell] = scale_by_a3 ? (st.HeI * s) : st.HeI;
  bslab[static_cast<std::size_t>(fidx.heii) * fstride + cell] =
      scale_by_a3 ? (st.HeII * s) : st.HeII;
  bslab[static_cast<std::size_t>(fidx.heiii) * fstride + cell] =
      scale_by_a3 ? (st.HeIII * s) : st.HeIII;
  // Optional 9-species (H2/HM) and 12-species (D/HD) densities.
  if (p.ispecies > 1) {
    bslab[static_cast<std::size_t>(fidx.hm) * fstride + cell] = scale_by_a3 ? (st.HM * s) : st.HM;
    bslab[static_cast<std::size_t>(fidx.h2i) * fstride + cell] =
        scale_by_a3 ? (st.H2I * s) : st.H2I;
    bslab[static_cast<std::size_t>(fidx.h2ii) * fstride + cell] =
        scale_by_a3 ? (st.H2II * s) : st.H2II;
  }
  if (p.ispecies > 2) {
    bslab[static_cast<std::size_t>(fidx.di) * fstride + cell] = scale_by_a3 ? (st.DI * s) : st.DI;
    bslab[static_cast<std::size_t>(fidx.dii) * fstride + cell] =
        scale_by_a3 ? (st.DII * s) : st.DII;
    bslab[static_cast<std::size_t>(fidx.hdi) * fstride + cell] =
        scale_by_a3 ? (st.HDI * s) : st.HDI;
  }
}

// Writes updated energy back to bslab (stride fstride), re-adding specific
// magnetic energy to te. Under MHD with dual-energy (idual == 1), rebuilds
// te from ge + ke_spec + mag_e; writes ge when idual == 1 and ge >= 0.
inline void rc_store_energy_only(Real *bslab, std::size_t fstride, const RateCoolFieldIdx &fidx,
                                 const RateCoolParams &p, const StiffCellWorkItem &st) noexcept {
  const std::size_t cell = st.cell;
  const Real d_raw = bslab[static_cast<std::size_t>(fidx.dens) * fstride + cell];
  const Real mag_e = rc_compute_mag_spec(bslab, fstride, fidx, p.use_mhd, d_raw, cell);
  if (p.use_mhd != 0 && p.idual == 1) {
    const Real ke_spec = rc_compute_ke_spec(bslab, fstride, fidx, p.rank, cell);
    bslab[static_cast<std::size_t>(fidx.te) * fstride + cell] = st.ge + ke_spec + mag_e;
  } else {
    bslab[static_cast<std::size_t>(fidx.te) * fstride + cell] = st.e + mag_e;
  }
  if (p.idual == 1 && fidx.ge >= 0) {
    bslab[static_cast<std::size_t>(fidx.ge) * fstride + cell] = st.ge;
  }
}

inline void rc_store_rate_cool_state(Real *bslab, std::size_t fstride, const RateCoolFieldIdx &fidx,
                                     const RateCoolParams &p,
                                     const StiffCellWorkItem &st) noexcept {
  rc_store_energy_only(bslab, fstride, fidx, p, st);
  rc_store_species_fields(bslab, fstride, fidx, p, st, true);
}

inline void rc_store_species_only(Real *bslab, std::size_t fstride, const RateCoolFieldIdx &fidx,
                                  const RateCoolParams &p, const StiffCellWorkItem &st) noexcept {
  rc_store_species_fields(bslab, fstride, fidx, p, st, false);
}

// Computes inclusive active grid extents (ax, ay, az) from params.start/end
// and returns total active cell count, or 0 if any extent is non-positive.
inline std::size_t rc_active_dims(const RateCoolParams &p, int &ax, int &ay, int &az) noexcept {
  ax = p.end[0] - p.start[0] + 1;
  ay = p.end[1] - p.start[1] + 1;
  az = p.end[2] - p.start[2] + 1;
  if (ax <= 0 || ay <= 0 || az <= 0) {
    return 0;
  }
  return static_cast<std::size_t>(ax) * static_cast<std::size_t>(ay) * static_cast<std::size_t>(az);
}

// Maps linear active-region index aidx into full-grid coordinates (ix, iy, iz)
// using active extents (ax, ay) and returns the flattened SoA cell offset
// within params.dims. Device/host pure integer arithmetic.
inline std::size_t rc_active_cell_coords(std::size_t aidx, const RateCoolParams &p, int ax, int ay,
                                         int &ix, int &iy, int &iz) noexcept {
  const std::size_t uax = static_cast<std::size_t>(ax);
  const std::size_t uay = static_cast<std::size_t>(ay);
  const std::size_t rem_y = aidx / uax;
  ix = p.start[0] + static_cast<int>(aidx - rem_y * uax);
  const std::size_t uiz = rem_y / uay;
  iy = p.start[1] + static_cast<int>(rem_y - uiz * uay);
  iz = p.start[2] + static_cast<int>(uiz);
  return (static_cast<std::size_t>(iz) * static_cast<std::size_t>(p.dims[1]) +
          static_cast<std::size_t>(iy)) *
             static_cast<std::size_t>(p.dims[0]) +
         static_cast<std::size_t>(ix);
}

struct RcCellRTInput {
  Real kphHI = Real(0.0);
  Real kphHeI = Real(0.0);
  Real kphHeII = Real(0.0);
  Real kdissH2I = Real(0.0);
  Real photogamma_hi = Real(0.0);
  double edot_he = 0.0;
  bool skip = false;
};

// Loads positive photoelectric heating rate from bslab (stride fstride) and
// scales by inv_a3 into double precision; returns 0 when absent or <= 0.
inline double rc_load_pe_edot(const Real *bslab, std::size_t fstride, const RateCoolFieldIdx &fidx,
                              const RateCoolParams &p, std::size_t cell) noexcept {
  if (fidx.pe_heating < 0 || (p.dust_params.enabled != 0 && p.dust_params.couple_pe_heat != 0)) {
    return 0.0;
  }
  const Real pe_raw = rc_load_field(bslab, fstride, fidx.pe_heating, cell);
  return (pe_raw > Real(0.0)) ? (static_cast<double>(pe_raw) * static_cast<double>(p.inv_a3)) : 0.0;
}

// Evaluates cell gas temperature [K] and proper H nucleon density n_H [cm^-3] matching
// rc_eval_cool_multi_cell conventions (including H2 gamma_eff and depleted metal mu).
inline void rc_compute_cell_temp_nh(const RateCoolParams &p, const StiffCellWorkItem &st,
                                    Real ke_spec, Real dust_d_to_g, Real &tgas_out,
                                    Real &nh_out) noexcept {
  if (!(st.d > Real(0.0))) {
    tgas_out = p.temstart;
    nh_out = Real(0.0);
    return;
  }
  const Real p2d = rc_compute_gas_pressure(p, st.d, st.e, st.ge, ke_spec);
  const Real metal_cool = (p.dust_params.enabled != 0 && p.dust_params.couple_depletion != 0)
                              ? enzo::max(Real(0.0), st.metal - st.d * dust_d_to_g)
                              : st.metal;
  Real n_tot = Real(0.25) * (st.HeI + st.HeII + st.HeIII) + st.HI + st.HII + st.de;
  Real rhoH = st.HI + st.HII;
  if (p.ispecies > 1) {
    n_tot += st.HM + Real(0.5) * (st.H2I + st.H2II);
    rhoH += st.H2I + st.H2II;
  }
  if (p.imetal == 1) {
    n_tot += metal_cool / Real(16.0);
  }
  Real tgas = (n_tot > Real(0.0)) ? enzo::max(p2d * p.utem / n_tot, p.temstart) : p.temstart;
  if (p.ispecies > 1) {
    const Real nH2 = Real(0.5) * (st.H2I + st.H2II);
    const Real nother = Real(0.25) * (st.HeI + st.HeII + st.HeIII) + st.HI + st.HII + st.de;
    const Real gamma2 = enzo::eos::compute_h2_gamma_eff(tgas, nother, nH2, p.gamma);
    const Real gm1 = p.gamma - Real(1.0);
    if (enzo::abs(gm1) > Real(10.0) * enzo::real_epsilon) {
      tgas = tgas * (gamma2 - Real(1.0)) / gm1;
    }
  }
  tgas_out = tgas;
  nh_out = rhoH * p.dom;
}

// Evaluates the local Habing FUV intensity G0 [1.6e-3 erg cm^-2 s^-1] for cell from bslab.
// Converts code FUVRate via FP64 fuv_flux_to_g0 and applies optically thin proper-cell dust
// attenuation exp(-Q_abs,FUV * (n_d*sigma_d) * dx_proper_cgs) when dust_ot_fuv_shield != 0;
// falls back to p.dust_g0_bg when FUVRate is absent. Device/host callable; pure read.
inline Real rc_compute_dust_g0_cell(const Real *bslab, std::size_t fstride,
                                    const RateCoolFieldIdx &fidx, const RateCoolParams &p,
                                    std::size_t cell, Real dust_nd_sigma_d) noexcept {
  if (fidx.fuv_rate >= 0) {
    Real g0 =
        static_cast<Real>(static_cast<double>(enzo::max(
                              Real(0.0), rc_load_field(bslab, fstride, fidx.fuv_rate, cell))) *
                          p.fuv_flux_to_g0);
    if (p.dust_ot_fuv_shield != 0 && dust_nd_sigma_d > Real(0.0) && p.dx_proper_cgs > Real(0.0)) {
      g0 *= enzo::dust::SafeExpDust(-static_cast<Real>(enzo::dust::kQAbsFUV) * dust_nd_sigma_d *
                                    p.dx_proper_cgs);
    }
    return g0;
  }
  return p.dust_g0_bg;
}

// Evaluates live dust cross-section per volume out_nd_sigma_d [cm^-1] and total dust-to-gas mass
// ratio out_d_to_g from the 6 coupled dust fields in bslab (stride fstride) at cell without
// advancing dust kinetics. Outputs zero when CoupledDust is disabled or any dust field is absent.
// Device/host callable; pure read.
inline void rc_eval_dust_diagnostics_cell(const Real *bslab, std::size_t fstride,
                                          const RateCoolFieldIdx &fidx, const RateCoolParams &p,
                                          std::size_t cell, Real &out_nd_sigma_d,
                                          Real &out_d_to_g) noexcept {
  out_nd_sigma_d = Real(0.0);
  out_d_to_g = Real(0.0);
  if (p.dust_params.enabled == 0 || fidx.dust_c_s < 0 || fidx.dust_c_l < 0 ||
      fidx.dust_mgsil_s < 0 || fidx.dust_mgsil_l < 0 || fidx.dust_fesil_s < 0 ||
      fidx.dust_fesil_l < 0) {
    return;
  }
  const Real d_raw = rc_load_field(bslab, fstride, fidx.dens, cell);
  if (!(d_raw > Real(0.0))) {
    return;
  }
  const Real d_c_s = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_c_s, cell));
  const Real d_c_l = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_c_l, cell));
  const Real d_mg_s = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_mgsil_s, cell));
  const Real d_mg_l = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_mgsil_l, cell));
  const Real d_fe_s = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_fesil_s, cell));
  const Real d_fe_l = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_fesil_l, cell));
  Real m_raw = Real(0.0);
  if (fidx.metal >= 0) {
    m_raw += rc_load_field(bslab, fstride, fidx.metal, cell);
  }
  if (fidx.sn_colour >= 0) {
    m_raw += rc_load_field(bslab, fstride, fidx.sn_colour, cell);
  }
  const Real z_tot = enzo::max(Real(0.0), m_raw) / d_raw;
  const enzo::dust::DustDiagnostics diag = enzo::dust::ComputeDustDiagnostics(
      d_c_s, d_c_l, d_mg_s, d_mg_l, d_fe_s, d_fe_l, z_tot, d_raw, p.dens_units_cgs, p.dust_derived);
  out_nd_sigma_d = diag.n_d_sigma_d;
  out_d_to_g = diag.d_to_g;
}

// Advances the 6 coupled dust species and gas-phase C/O/Mg/(Si)/Fe densities in bslab (stride
// fstride) at st.cell over half-step dt_half_phys [s] via enzo::dust::StepCell, then returns
// post-step out_nd_sigma_d [cm^-1] and out_d_to_g. Uses implicit-Si budget from Metallicity +
// SNColour minus tracked gas metals and dust when Si_Density is absent. Device/host callable;
// mutates dust and element slots in-place at st.cell only.
inline void rc_step_coupled_dust_cell(Real *bslab, std::size_t fstride,
                                      const RateCoolFieldIdx &fidx, const RateCoolParams &p,
                                      const StiffCellWorkItem &st, Real ke_spec, Real dt_half_phys,
                                      Real &out_nd_sigma_d, Real &out_d_to_g) noexcept {
  out_nd_sigma_d = Real(0.0);
  out_d_to_g = Real(0.0);
  if (p.dust_params.enabled == 0 || fidx.dust_c_s < 0 || fidx.dust_c_l < 0 ||
      fidx.dust_mgsil_s < 0 || fidx.dust_mgsil_l < 0 || fidx.dust_fesil_s < 0 ||
      fidx.dust_fesil_l < 0) {
    return;
  }
  const std::size_t cell = st.cell;
  const Real d_raw = rc_load_field(bslab, fstride, fidx.dens, cell);
  if (!(d_raw > Real(0.0))) {
    return;
  }
  Real d_c_s = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_c_s, cell));
  Real d_c_l = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_c_l, cell));
  Real d_mg_s = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_mgsil_s, cell));
  Real d_mg_l = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_mgsil_l, cell));
  Real d_fe_s = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_fesil_s, cell));
  Real d_fe_l = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.dust_fesil_l, cell));

  Real m_raw = Real(0.0);
  if (fidx.metal >= 0) {
    m_raw += rc_load_field(bslab, fstride, fidx.metal, cell);
  }
  if (fidx.sn_colour >= 0) {
    m_raw += rc_load_field(bslab, fstride, fidx.sn_colour, cell);
  }
  const Real d_tot_pre = d_c_s + d_c_l + d_mg_s + d_mg_l + d_fe_s + d_fe_l;
  const Real pre_d_to_g = d_tot_pre / d_raw;

  if (dt_half_phys > Real(0.0) && fidx.elem_c >= 0 && fidx.elem_o >= 0 && fidx.elem_mg >= 0 &&
      fidx.elem_fe >= 0) {
    Real tgas = p.temstart;
    Real nh = Real(0.0);
    rc_compute_cell_temp_nh(p, st, ke_spec, pre_d_to_g, tgas, nh);

    Real rho_c = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.elem_c, cell));
    Real rho_o = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.elem_o, cell));
    Real rho_mg = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.elem_mg, cell));
    Real rho_fe = enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.elem_fe, cell));
    const bool explicit_si = (fidx.elem_si >= 0);
    Real rho_si = explicit_si
                      ? enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.elem_si, cell))
                      : Real(0.0);
    Real rho_si_implicit = Real(0.0);
    if (!explicit_si) {
      Real sum_gas = rho_c + rho_o + rho_mg + rho_fe;
      for (int em = 0; em < fidx.extra_metal_count; ++em) {
        sum_gas +=
            enzo::max(Real(0.0), rc_load_field(bslab, fstride, fidx.extra_metal_idx[em], cell));
      }
      rho_si_implicit = enzo::max(Real(0.0), m_raw - sum_gas - d_tot_pre);
    }

    enzo::dust::StepCell(d_raw, nh, tgas, dt_half_phys, p.dust_params, p.dust_derived, d_c_s, d_c_l,
                         d_mg_s, d_mg_l, d_fe_s, d_fe_l, rho_c, rho_o, rho_mg, rho_si, rho_fe,
                         explicit_si, rho_si_implicit);

    bslab[static_cast<std::size_t>(fidx.dust_c_s) * fstride + cell] = d_c_s;
    bslab[static_cast<std::size_t>(fidx.dust_c_l) * fstride + cell] = d_c_l;
    bslab[static_cast<std::size_t>(fidx.dust_mgsil_s) * fstride + cell] = d_mg_s;
    bslab[static_cast<std::size_t>(fidx.dust_mgsil_l) * fstride + cell] = d_mg_l;
    bslab[static_cast<std::size_t>(fidx.dust_fesil_s) * fstride + cell] = d_fe_s;
    bslab[static_cast<std::size_t>(fidx.dust_fesil_l) * fstride + cell] = d_fe_l;
    bslab[static_cast<std::size_t>(fidx.elem_c) * fstride + cell] = rho_c;
    bslab[static_cast<std::size_t>(fidx.elem_o) * fstride + cell] = rho_o;
    bslab[static_cast<std::size_t>(fidx.elem_mg) * fstride + cell] = rho_mg;
    bslab[static_cast<std::size_t>(fidx.elem_fe) * fstride + cell] = rho_fe;
    if (explicit_si) {
      bslab[static_cast<std::size_t>(fidx.elem_si) * fstride + cell] = rho_si;
    }
  }

  const Real z_tot = enzo::max(Real(0.0), m_raw) / d_raw;
  const enzo::dust::DustDiagnostics diag = enzo::dust::ComputeDustDiagnostics(
      d_c_s, d_c_l, d_mg_s, d_mg_l, d_fe_s, d_fe_l, z_tot, d_raw, p.dens_units_cgs, p.dust_derived);
  out_nd_sigma_d = diag.n_d_sigma_d;
  out_d_to_g = diag.d_to_g;
}

// Loads per-cell radiative-transfer photo-ionization, H2 dissociation, and
// optional heating rates from bslab (stride fstride). When iradtrans != 1,
// reads only kdissH2I and photoelectric heating. Under coupled RT
// (iradcoupled == 1) with heating, sets rt.skip so iradstep == 1 runs only
// illuminated cells (kphHI > 0) and iradstep == 0 runs only dark cells.
// When ipiht != 0, delegates photogamma partitioning to
// rc_split_rt_photoheating using inv_a3-scaled HI/HeI/HeII densities.
// Device/host callable; pure read with zero heap allocation.
inline RcCellRTInput rc_load_rt_rates(const Real *bslab, std::size_t fstride,
                                      const RateCoolFieldIdx &fidx, const RateCoolParams &p,
                                      std::size_t cell, bool with_heating) noexcept {
  RcCellRTInput rt{};
  if (p.iradtrans != 1) {
    if (p.ispecies > 1 && fidx.kdissH2I >= 0) {
      rt.kdissH2I = rc_load_field(bslab, fstride, fidx.kdissH2I, cell);
    }
    if (with_heating) {
      rt.edot_he = rc_load_pe_edot(bslab, fstride, fidx, p, cell);
    }
    return rt;
  }
  rt.kphHI = (fidx.kphHI >= 0) ? rc_load_field(bslab, fstride, fidx.kphHI, cell) : Real(0.0);
  if (with_heating && p.iradcoupled == 1) {
    if ((p.iradstep == 1 && !(rt.kphHI > Real(0.0))) ||
        (p.iradstep == 0 && (rt.kphHI > Real(0.0)))) {
      rt.skip = true;
      return rt;
    }
  }
  // He photo-ionization, H2 dissociation, and photogamma/PE heating split.
  if (p.irt_honly == 0) {
    rt.kphHeI = (fidx.kphHeI >= 0) ? rc_load_field(bslab, fstride, fidx.kphHeI, cell) : Real(0.0);
    rt.kphHeII =
        (fidx.kphHeII >= 0) ? rc_load_field(bslab, fstride, fidx.kphHeII, cell) : Real(0.0);
  }
  if (p.ispecies > 1 && fidx.kdissH2I >= 0) {
    rt.kdissH2I = rc_load_field(bslab, fstride, fidx.kdissH2I, cell);
  }
  if (with_heating) {
    if (p.ipiht != 0) {
      const Real photogamma_raw =
          (fidx.photogamma >= 0) ? rc_load_field(bslab, fstride, fidx.photogamma, cell) : Real(0.0);
      const Real hi_0 =
          (p.ispecies >= 1) ? (rc_load_field(bslab, fstride, fidx.hi, cell) * p.inv_a3) : Real(0.0);
      const Real hei_0 = (p.irt_honly == 0 && p.ispecies >= 1)
                             ? (rc_load_field(bslab, fstride, fidx.hei, cell) * p.inv_a3)
                             : Real(0.0);
      const Real heii_0 = (p.irt_honly == 0 && p.ispecies >= 1)
                              ? (rc_load_field(bslab, fstride, fidx.heii, cell) * p.inv_a3)
                              : Real(0.0);
      const RTPhotoHeatSplit split = rc_split_rt_photoheating(p, photogamma_raw, hi_0, rt.kphHI,
                                                              hei_0, rt.kphHeI, heii_0, rt.kphHeII);
      rt.photogamma_hi = split.photogamma_hi;
      rt.edot_he = split.edot_he;
    }
    rt.edot_he += rc_load_pe_edot(bslab, fstride, fidx, p, cell);
  }
  return rt;
}

// Finalizes one cell of the rate-only solver: multiplies evolved species
// densities in st by a3 (aye^3), enforces species consistency via
// rc_make_consistent_rate, and stores species fields back into bslab
// (stride fstride) without rescaling a second time. Device/host callable.
inline void rc_finalize_solve_rate_cell(Real *bslab, std::size_t fstride,
                                        const RateCoolFieldIdx &fidx, const RateCoolParams &p,
                                        StiffCellWorkItem &st) noexcept {
  st.de *= p.a3;
  st.HI *= p.a3;
  st.HII *= p.a3;
  st.HeI *= p.a3;
  st.HeII *= p.a3;
  st.HeIII *= p.a3;
  // Optional 9-species (H2/HM) and 12-species (D/HD) densities.
  if (p.ispecies > 1) {
    st.HM *= p.a3;
    st.H2I *= p.a3;
    st.H2II *= p.a3;
  }
  if (p.ispecies > 2) {
    st.DI *= p.a3;
    st.DII *= p.a3;
    st.HDI *= p.a3;
  }
  rc_make_consistent_rate(p, st);
  rc_store_species_only(bslab, fstride, fidx, p, st);
}

struct RosCellRef {
  std::size_t cell = 0;
  int ix = 0;
  int iy = 0;
  int iz = 0;
};

struct RosBatchCellRef {
  std::int32_t item_idx = 0;
  std::size_t cell = 0;
  int ix = 0;
  int iy = 0;
  int iz = 0;
};

/* Per-cell iteration breakdown returned by value from Rosenbrock cell runners so
   LoadBalancing == 5 telemetry weights ROS2 substeps separately from BDF fallback tail
   iterations without pointer escapes on NVPTX. */
struct RosCellRunResult {
  bool converged = false;
  int ros_iters = 0;
  int bdf_iters = 0;
};

// Returns true iff all active species densities in st (for p.ispecies in 1..3)
// are finite and non-negative, guarding partial Rosenbrock -> BDF handoffs.
inline bool rc_species_state_finite(const RateCoolParams &p, const StiffCellWorkItem &st) noexcept {
  const auto ok_species = [](Real v) noexcept {
    const double dv = static_cast<double>(v);
    return std::isfinite(dv) && dv >= 0.0;
  };
  bool ok = ok_species(st.de) && ok_species(st.HI) && ok_species(st.HII) && ok_species(st.HeI) &&
            ok_species(st.HeII) && ok_species(st.HeIII);
  if (p.ispecies > 1) {
    ok = ok && ok_species(st.HM) && ok_species(st.H2I) && ok_species(st.H2II);
  }
  if (p.ispecies > 2) {
    ok = ok && ok_species(st.DI) && ok_species(st.DII) && ok_species(st.HDI);
  }
  return ok;
}

// Scales Rosenbrock substeps by per-substep RHS evaluation cost (kM + 2 = 3*ispecies + 6)
// while adding any unweighted BDF fallback tail iterations for LoadBalancing == 5 telemetry.
inline std::uint32_t rc_ros_weighted_substeps(const RateCoolParams &p,
                                              const RosCellRunResult &res) noexcept {
  const std::uint32_t ros_weight = static_cast<std::uint32_t>(3 * p.ispecies + 6);
  const std::uint32_t weighted =
      static_cast<std::uint32_t>((res.ros_iters > 0) ? res.ros_iters : 0) * ros_weight +
      static_cast<std::uint32_t>((res.bdf_iters > 0) ? res.bdf_iters : 0);
  return (weighted > 0u) ? weighted : 1u;
}

#if defined(ENZO_OMP_OFFLOAD)
#define ENZO_RC_DRIVER_CELL_ATTR ENZO_RC_ALWAYS_INLINE
#else
#define ENZO_RC_DRIVER_CELL_ATTR ENZO_NOINLINE
#endif

// Advances one cell of solve_rate_cool across subcycles [iter_start, iter_end].
// Specializes kSpecCloudyRank in {0, 3, 4, 5}: nonzero ranks enable the
// Cloudy 9-species path (Sobolev divrho enabled, ke_spec skipped under idual).
// Loads initial state from bslab only when load_initial is true (Regime 1 /
// CPU); writes consistent energy and species back on convergence or final cap
// (unless store_on_fail is false, keeping bslab pristine for Rosenbrock rollback).
template <int kSpecCloudyRank = 0>
ENZO_RC_DRIVER_CELL_ATTR bool rc_run_rate_cool_cell(
    const RateCoolTableView &tv, const RateCoolParams &p, const RateCoolFieldIdx &fidx, Real *bslab,
    std::size_t fstride, StiffCellWorkItem &st, bool load_initial, int iter_start, int iter_end,
    const CloudyGridCache *gc = nullptr, bool store_on_fail = true) noexcept {
  static_assert(kSpecCloudyRank == 0 || (kSpecCloudyRank >= 3 && kSpecCloudyRank <= 5),
                "kSpecCloudyRank must be 0 (general) or 3, 4, 5");
  constexpr bool kCloudy9Species = (kSpecCloudyRank != 0);
  const RcCellRTInput rt = rc_load_rt_rates(bslab, fstride, fidx, p, st.cell, true);
  if (rt.skip) {
    return true;
  }
  if (load_initial) {
    rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, true, st);
  }
  const Real ke_spec =
      kCloudy9Species ? Real(0.0) : rc_compute_ke_spec(bslab, fstride, fidx, p.rank, st.cell);
  if constexpr (!kCloudy9Species) {
    if (p.dust_params.enabled != 0 && load_initial) {
      rc_step_coupled_dust_cell(bslab, fstride, fidx, p, st, ke_spec,
                                Real(0.5) * p.dt * p.time_units_s, st.dust_nd_sigma_d,
                                st.dust_d_to_g);
    }
  }
  const Real dust_g0_cell =
      (!kCloudy9Species && p.dust_params.enabled != 0 && p.dust_params.couple_pe_heat != 0)
          ? rc_compute_dust_g0_cell(bslab, fstride, fidx, p, st.cell, st.dust_nd_sigma_d)
          : Real(0.0);
  const Real *d_arr = bslab + static_cast<std::size_t>(fidx.dens) * fstride;
  const Real k31_raw = (p.iradtrans == 0) ? p.k31 : (p.k31 + rt.kdissH2I);
  const Real divrho =
      (k31_raw > Real(0.0) &&
       (kCloudy9Species || (p.ispecies > 1 && (p.iradshield == 2 || p.iradshield == 3))))
          ? rc_sobolev_divrho(d_arr, p, st.ix, st.iy, st.iz, st.d)
          : p.tiny_val;
  const bool conv = rc_advance_rate_cool_cell<kSpecCloudyRank>(
      tv, p, st, ke_spec, rt.kphHI, rt.kphHeI, rt.kphHeII, rt.kdissH2I, rt.photogamma_hi,
      rt.edot_he, divrho, iter_start, iter_end, gc, dust_g0_cell);
  if (conv || (store_on_fail && iter_end >= kMaxSubcycleIters)) {
    rc_make_consistent(p, st);
    rc_store_rate_cool_state(bslab, fstride, fidx, p, st);
    if constexpr (!kCloudy9Species) {
      if (p.dust_params.enabled != 0) {
        Real post_nd = Real(0.0);
        Real post_dg = Real(0.0);
        rc_step_coupled_dust_cell(bslab, fstride, fidx, p, st, ke_spec,
                                  Real(0.5) * p.dt * p.time_units_s, post_nd, post_dg);
      }
    }
  }
  return conv;
}

// Solves one cell of solve_rate_cool from its clean initial bslab state using the
// Jacobian-based L-stable Rosenbrock-23 (ROS2) solver over full p.dt, falling back
// cleanly to BDF if ROS2 exhausts rosenbrock_max_subcycles or produces invalid state.
// Marked ENZO_NOINLINE so hybrid CPU fast paths keep minimal register pressure.
template <int kSpecCloudyRank = 0>
ENZO_NOINLINE
#if defined(ENZO_OMP_OFFLOAD)
    inline
#endif
    RosCellRunResult rc_run_rate_cool_rosenbrock_cell(const RateCoolTableView &tv,
                                                      const RateCoolParams &p,
                                                      const RateCoolFieldIdx &fidx, Real *bslab,
                                                      std::size_t fstride, StiffCellWorkItem &st,
                                                      const CloudyGridCache *gc = nullptr,
                                                      bool dust_pre_stepped = false) noexcept {
  static_assert(kSpecCloudyRank == 0 || (kSpecCloudyRank >= 3 && kSpecCloudyRank <= 5),
                "kSpecCloudyRank must be 0 (general) or 3, 4, 5");
  constexpr bool kCloudy9Species = (kSpecCloudyRank != 0);
  const RcCellRTInput rt = rc_load_rt_rates(bslab, fstride, fidx, p, st.cell, true);
  if (rt.skip) {
    return RosCellRunResult{true, 0, 0};
  }
  rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, true, st);
  const Real ke_spec =
      kCloudy9Species ? Real(0.0) : rc_compute_ke_spec(bslab, fstride, fidx, p.rank, st.cell);
  if constexpr (!kCloudy9Species) {
    if (p.dust_params.enabled != 0) {
      if (dust_pre_stepped) {
        rc_eval_dust_diagnostics_cell(bslab, fstride, fidx, p, st.cell, st.dust_nd_sigma_d,
                                      st.dust_d_to_g);
      } else {
        rc_step_coupled_dust_cell(bslab, fstride, fidx, p, st, ke_spec,
                                  Real(0.5) * p.dt * p.time_units_s, st.dust_nd_sigma_d,
                                  st.dust_d_to_g);
      }
    }
  }
  const Real dust_g0_cell =
      (!kCloudy9Species && p.dust_params.enabled != 0 && p.dust_params.couple_pe_heat != 0)
          ? rc_compute_dust_g0_cell(bslab, fstride, fidx, p, st.cell, st.dust_nd_sigma_d)
          : Real(0.0);
  const Real *d_arr = bslab + static_cast<std::size_t>(fidx.dens) * fstride;
  const Real k31_raw = (p.iradtrans == 0) ? p.k31 : (p.k31 + rt.kdissH2I);
  const Real divrho =
      (k31_raw > Real(0.0) &&
       (kCloudy9Species || (p.ispecies > 1 && (p.iradshield == 2 || p.iradshield == 3))))
          ? rc_sobolev_divrho(d_arr, p, st.ix, st.iy, st.iz, st.d)
          : p.tiny_val;

  const Real saved_nd_sigma_d = st.dust_nd_sigma_d;
  const Real saved_d_to_g = st.dust_d_to_g;
  const bool conv = rc_dispatch_rosenbrock_rate_cool<kSpecCloudyRank>(
      tv, p, st, ke_spec, rt.kphHI, rt.kphHeI, rt.kphHeII, rt.kdissH2I, rt.photogamma_hi,
      rt.edot_he, divrho, gc, dust_g0_cell);
  const int ros_iters = st.iter;
  int bdf_iters = 0;
  if (!conv) {
    const bool partial_ok =
        (st.ttot > Real(0.0)) && (st.ttot < p.dt) && std::isfinite(static_cast<double>(st.e)) &&
        std::isfinite(static_cast<double>(st.ge)) && rc_species_state_finite(p, st);
    if (!partial_ok) {
      rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, true, st);
      st.dust_nd_sigma_d = saved_nd_sigma_d;
      st.dust_d_to_g = saved_d_to_g;
    }
    rc_advance_rate_cool_cell<kSpecCloudyRank>(tv, p, st, ke_spec, rt.kphHI, rt.kphHeI, rt.kphHeII,
                                               rt.kdissH2I, rt.photogamma_hi, rt.edot_he, divrho, 1,
                                               kMaxSubcycleIters, gc, dust_g0_cell);
    bdf_iters = st.iter;
    st.iter = ros_iters + bdf_iters;
  }
  rc_make_consistent(p, st);
  rc_store_rate_cool_state(bslab, fstride, fidx, p, st);
  if constexpr (!kCloudy9Species) {
    if (p.dust_params.enabled != 0) {
      Real post_nd = Real(0.0);
      Real post_dg = Real(0.0);
      rc_step_coupled_dust_cell(bslab, fstride, fidx, p, st, ke_spec,
                                Real(0.5) * p.dt * p.time_units_s, post_nd, post_dg);
    }
  }
  return RosCellRunResult{conv, ros_iters, bdf_iters};
}

// Advances one cell of multi_cool (fixed species, energy-only update) over
// subcycles [iter_start, iter_end], loading optional RT photogamma and PE
// heating from bslab (stride fstride). Stores energy only on convergence or
// when iter_end reaches kMaxSubcycleIters. Device/host callable.
inline bool rc_run_multi_cool_cell(const RateCoolTableView &tv, const RateCoolParams &p,
                                   const RateCoolFieldIdx &fidx, Real *bslab, std::size_t fstride,
                                   StiffCellWorkItem &st, bool load_initial, int iter_start,
                                   int iter_end) noexcept {
  const Real photogamma_v = (p.iradtrans == 1 && fidx.photogamma >= 0)
                                ? rc_load_field(bslab, fstride, fidx.photogamma, st.cell)
                                : Real(0.0);
  const double edot_pe = rc_load_pe_edot(bslab, fstride, fidx, p, st.cell);
  if (load_initial) {
    rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, false, st);
  }
  const Real ke_spec = rc_compute_ke_spec(bslab, fstride, fidx, p.rank, st.cell);
  const bool conv =
      rc_advance_multi_cool_cell(tv, p, st, ke_spec, photogamma_v, edot_pe, iter_start, iter_end);
  if (conv || iter_end >= kMaxSubcycleIters) {
    rc_store_energy_only(bslab, fstride, fidx, p, st);
  }
  return conv;
}

// Advances one cell of equilibrium solve_cool over subcycles
// [iter_start, iter_end] using photoelectric heating from bslab (stride
// fstride). Stores energy only on convergence or at kMaxSubcycleIters.
inline bool rc_run_solve_cool_cell(const RateCoolTableView &tv, const RateCoolParams &p,
                                   const RateCoolFieldIdx &fidx, Real *bslab, std::size_t fstride,
                                   StiffCellWorkItem &st, bool load_initial, int iter_start,
                                   int iter_end) noexcept {
  if (load_initial) {
    rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, false, st);
  }
  const Real ke_spec = rc_compute_ke_spec(bslab, fstride, fidx, p.rank, st.cell);
  const Real edot_pe = static_cast<Real>(rc_load_pe_edot(bslab, fstride, fidx, p, st.cell));
  const bool conv = rc_advance_solve_cool_cell(tv, p, st, ke_spec, edot_pe, iter_start, iter_end);
  if (conv || iter_end >= kMaxSubcycleIters) {
    rc_store_energy_only(bslab, fstride, fidx, p, st);
  }
  return conv;
}

// Advances one cell of fixed-temperature solve_rate over subcycles
// [iter_start, iter_end] using host/device tgas_field and RT photo-rates
// (no heating). Finalizes and writes species at convergence or cap (unless
// store_on_fail is false to keep bslab pristine for Rosenbrock rollback).
inline bool rc_run_solve_rate_cell(const RateCoolTableView &tv, const RateCoolParams &p,
                                   const RateCoolFieldIdx &fidx, Real *bslab, std::size_t fstride,
                                   const Real *tgas_field, StiffCellWorkItem &st, bool load_initial,
                                   int iter_start, int iter_end,
                                   bool store_on_fail = true) noexcept {
  const RcCellRTInput rt = rc_load_rt_rates(bslab, fstride, fidx, p, st.cell, false);
  if (load_initial) {
    rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, false, st);
  }
  const bool conv = rc_advance_solve_rate_cell(tv, p, st, tgas_field[st.cell], rt.kphHI, rt.kphHeI,
                                               rt.kphHeII, rt.kdissH2I, iter_start, iter_end);
  if (conv || (store_on_fail && iter_end >= kMaxSubcycleIters)) {
    rc_finalize_solve_rate_cell(bslab, fstride, fidx, p, st);
  }
  return conv;
}

// Solves one cell of fixed-temperature solve_rate from its clean initial bslab state
// using the Jacobian-based L-stable Rosenbrock-23 (ROS2) solver over full p.dt, with
// defensive BDF fallback if ROS2 exhausts rosenbrock_max_subcycles.
ENZO_NOINLINE inline RosCellRunResult rc_run_solve_rate_rosenbrock_cell(
    const RateCoolTableView &tv, const RateCoolParams &p, const RateCoolFieldIdx &fidx, Real *bslab,
    std::size_t fstride, const Real *tgas_field, StiffCellWorkItem &st) noexcept {
  const RcCellRTInput rt = rc_load_rt_rates(bslab, fstride, fidx, p, st.cell, false);
  rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, false, st);
  const Real tgas_fixed = tgas_field[st.cell];
  const bool conv = rc_dispatch_rosenbrock_solve_rate(tv, p, st, tgas_fixed, rt.kphHI, rt.kphHeI,
                                                      rt.kphHeII, rt.kdissH2I);
  const int ros_iters = st.iter;
  int bdf_iters = 0;
  if (!conv) {
    const bool partial_ok =
        (st.ttot > Real(0.0)) && (st.ttot < p.dt) && rc_species_state_finite(p, st);
    if (!partial_ok) {
      rc_load_cell_state(bslab, fstride, fidx, p, st.cell, st.ix, st.iy, st.iz, false, st);
    }
    rc_advance_solve_rate_cell(tv, p, st, tgas_fixed, rt.kphHI, rt.kphHeI, rt.kphHeII, rt.kdissH2I,
                               1, kMaxSubcycleIters);
    bdf_iters = st.iter;
    st.iter = ros_iters + bdf_iters;
  }
  rc_finalize_solve_rate_cell(bslab, fstride, fidx, p, st);
  return RosCellRunResult{conv, ros_iters, bdf_iters};
}

// Single-source BDF cell dispatcher shared by single-grid GPU solve_rate_cool and solve_rate.
template <bool kSolveRateOnly, int kSpecCloudyRank>
ENZO_RC_ALWAYS_INLINE bool rc_run_single_grid_bdf_cell(
    const RateCoolTableView &tv, const RateCoolParams &p, const RateCoolFieldIdx &fidx, Real *bslab,
    std::size_t fstride, [[maybe_unused]] const Real *tgas_field, StiffCellWorkItem &st,
    bool load_initial, int iter_start, int iter_end, bool store_on_fail) noexcept {
  if constexpr (kSolveRateOnly) {
    return rc_run_solve_rate_cell(tv, p, fidx, bslab, fstride, tgas_field, st, load_initial,
                                  iter_start, iter_end, store_on_fail);
  } else {
    return rc_run_rate_cool_cell<kSpecCloudyRank>(tv, p, fidx, bslab, fstride, st, load_initial,
                                                  iter_start, iter_end, nullptr, store_on_fail);
  }
}

// Single-source Rosenbrock-23 cell dispatcher shared by single-grid GPU solve_rate_cool and
// solve_rate so both paths share one queue-compaction implementation.
template <bool kSolveRateOnly, int kSpecCloudyRank>
ENZO_RC_ALWAYS_INLINE RosCellRunResult rc_run_single_grid_ros_cell(
    const RateCoolTableView &tv, const RateCoolParams &p, const RateCoolFieldIdx &fidx, Real *bslab,
    std::size_t fstride, [[maybe_unused]] const Real *tgas_field, StiffCellWorkItem &st,
    bool dust_pre_stepped = false) noexcept {
  if constexpr (kSolveRateOnly) {
    return rc_run_solve_rate_rosenbrock_cell(tv, p, fidx, bslab, fstride, tgas_field, st);
  } else {
    return rc_run_rate_cool_rosenbrock_cell<kSpecCloudyRank>(tv, p, fidx, bslab, fstride, st,
                                                             nullptr, dust_pre_stepped);
  }
}

ENZO_END_DECLARE_TARGET

#if !defined(ENZO_OMP_OFFLOAD)
extern template bool rc_run_rate_cool_cell<0>(const RateCoolTableView &, const RateCoolParams &,
                                              const RateCoolFieldIdx &, Real *, std::size_t,
                                              StiffCellWorkItem &, bool, int, int,
                                              const CloudyGridCache *, bool) noexcept;
extern template bool rc_run_rate_cool_cell<3>(const RateCoolTableView &, const RateCoolParams &,
                                              const RateCoolFieldIdx &, Real *, std::size_t,
                                              StiffCellWorkItem &, bool, int, int,
                                              const CloudyGridCache *, bool) noexcept;
extern template bool rc_run_rate_cool_cell<4>(const RateCoolTableView &, const RateCoolParams &,
                                              const RateCoolFieldIdx &, Real *, std::size_t,
                                              StiffCellWorkItem &, bool, int, int,
                                              const CloudyGridCache *, bool) noexcept;
extern template bool rc_run_rate_cool_cell<5>(const RateCoolTableView &, const RateCoolParams &,
                                              const RateCoolFieldIdx &, Real *, std::size_t,
                                              StiffCellWorkItem &, bool, int, int,
                                              const CloudyGridCache *, bool) noexcept;

extern template RosCellRunResult rc_run_rate_cool_rosenbrock_cell<0>(
    const RateCoolTableView &, const RateCoolParams &, const RateCoolFieldIdx &, Real *,
    std::size_t, StiffCellWorkItem &, const CloudyGridCache *, bool) noexcept;
extern template RosCellRunResult rc_run_rate_cool_rosenbrock_cell<3>(
    const RateCoolTableView &, const RateCoolParams &, const RateCoolFieldIdx &, Real *,
    std::size_t, StiffCellWorkItem &, const CloudyGridCache *, bool) noexcept;
extern template RosCellRunResult rc_run_rate_cool_rosenbrock_cell<4>(
    const RateCoolTableView &, const RateCoolParams &, const RateCoolFieldIdx &, Real *,
    std::size_t, StiffCellWorkItem &, const CloudyGridCache *, bool) noexcept;
extern template RosCellRunResult rc_run_rate_cool_rosenbrock_cell<5>(
    const RateCoolTableView &, const RateCoolParams &, const RateCoolFieldIdx &, Real *,
    std::size_t, StiffCellWorkItem &, const CloudyGridCache *, bool) noexcept;
#endif

inline bool is_cloudy_9species_eligible_params(const RateCoolParams &cp) noexcept {
  const bool rt_ok = (cp.iradtrans == 0) || (cp.iradtrans == 1 && cp.irt_honly == 0);
  return (cp.dust_params.enabled == 0 && cp.ispecies == 2 && cp.imcool == 3 && cp.imetal == 1 &&
          cp.idust == 0 && cp.idual == 1 && cp.imethod != static_cast<int>(Zeus_Hydro) &&
          cp.use_mhd == 0 && cp.iradtype != 8 && cp.iradshield == 2 && rt_ok && cp.ithreebody == 0);
}

inline int select_cloudy_9species_rank(const RateCoolTableView &tv,
                                       const RateCoolParams &cp) noexcept {
  if (tv.cl_cooling == nullptr || tv.cl_rank < 3 || tv.cl_rank > 5) {
    return 0;
  }
  return is_cloudy_9species_eligible_params(cp) ? tv.cl_rank : 0;
}

// Returns Cloudy rank (3, 4, or 5) only when the table is valid and every
// item in the batch satisfies is_cloudy_9species_eligible_params; else 0.
inline int select_cloudy_9species_rank_batch(const RateCoolTableView &tv,
                                             const RateCoolBatchItem *items,
                                             std::size_t n_items) noexcept {
  if (tv.cl_cooling == nullptr || tv.cl_rank < 3 || tv.cl_rank > 5 || n_items == 0) {
    return 0;
  }
  for (std::size_t li = 0; li < n_items; ++li) {
    if (!is_cloudy_9species_eligible_params(items[li].params)) {
      return 0;
    }
  }
  return tv.cl_rank;
}

const RateCoolTableView *get_cached_device_table_view_ptr() noexcept;

int run_solve_rate_cool_cpu_dispatch(const RateCoolTableView &tv, Real *bslab, std::size_t fstride,
                                     const RateCoolFieldIdx &fidx, const RateCoolParams &params,
                                     std::size_t n_active, int ax, int ay);

void run_solve_rate_cool_batch_cpu_dispatch(const RateCoolTableView &tv,
                                            const RateCoolBatchItem *items, std::size_t n_items);

}  // namespace enzo::cooling::detail

#endif  // ENZO_RATE_COOL_DRIVER_INTERNAL_H_
