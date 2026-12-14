/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU EOS, DUAL-ENERGY, & MHD ENERGY PRIMITIVES
/
/  PURPOSE:
/    Centralizes kinetic/magnetic energy extraction, DualEnergyFormalism
/    total-energy restoration, and EOS pressure / sound-speed evaluation
/    in target-offloadable inline C++ helpers shared by Serial CPU,
/    OpenMP CPU, and OpenMP GPU Target kernels.
/
************************************************************************/

#ifndef ENZO_EOS_PRIMITIVES_H_
#define ENZO_EOS_PRIMITIVES_H_

#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"

namespace enzo::eos {

struct FieldIndexBundle {
  Eint dens = -1;
  Eint ge = -1;
  Eint te = -1;
  Eint vel1 = -1;
  Eint vel2 = -1;
  Eint vel3 = -1;
  Eint b1 = -1;
  Eint b2 = -1;
  Eint b3 = -1;
  Eint cr = -1;
  Eint de = -1;
  Eint hi = -1;
  Eint hii = -1;
  Eint hei = -1;
  Eint heii = -1;
  Eint heiii = -1;
  Eint h2i = -1;
  Eint h2ii = -1;
};

struct EOSParams {
  Eint rank = 3;
  Eint max_vel_index = 3;
  Eint hydro_method = 0;
  Eint equation_of_state = 0;
  Eint eos_type = 0;
  Eint dual_energy = 0;
  Eint use_mhd = 0;
  Eint use_mhd_ct = 0;
  Eint pressure_free = 0;
  Eint multi_species = 0;
  Eint cr_model = 0;
  Eint include_crs = 0;
  Real gamma = Real(5.0 / 3.0);
  Real cr_gamma = Real(4.0 / 3.0);
  Real iso_cs = Real(1.0);
  Real eos_cs = Real(1.0);
  Real eos_gamma = Real(1.4);
  Real eos_rho_cr = Real(1.0);
  Real eos_pmin_coeff = Real(0.0);
  Real min_support_coeff = Real(0.0);
  Real temp_units = Real(1.0);
  Real tiny_val = Real(1.0e-20);
};

ENZO_BEGIN_DECLARE_TARGET

inline Real kinetic_energy_spec(Real vx, Real vy, Real vz, Eint max_vel_idx,
                                bool zeus_hydro) noexcept {
  if (zeus_hydro) {
    return Real(0.0);
  }
  Real v2 = vx * vx;
  if (max_vel_idx > 1) {
    v2 += vy * vy;
  }
  if (max_vel_idx > 2) {
    v2 += vz * vz;
  }
  return Real(0.5) * v2;
}

inline Real magnetic_energy_spec(Real bx, Real by, Real bz, Real rho) noexcept {
  const Real b2 = bx * bx + by * by + bz * bz;
  return Real(0.5) * b2 / rho;
}

inline Real extract_gas_energy(Real etot, Real ge, Real rho, Real vx, Real vy, Real vz, Real bx,
                               Real by, Real bz, EOSParams p) noexcept {
  if (p.dual_energy != 0) {
    return ge;
  }
  const bool is_zeus = (p.hydro_method == Zeus_Hydro);
  Real eint = etot - kinetic_energy_spec(vx, vy, vz, p.max_vel_index, is_zeus);
  if (p.use_mhd != 0 || p.hydro_method == MHD_RK || p.use_mhd_ct != 0) {
    eint -= magnetic_energy_spec(bx, by, bz, rho);
  }
  return eint;
}

inline Real restore_total_energy(Real ge, Real rho, Real vx, Real vy, Real vz, Real bx, Real by,
                                 Real bz, Eint rank, bool include_mhd) noexcept {
  Real etot = ge + Real(0.5) * vx * vx;
  if (rank > 1) {
    etot += Real(0.5) * vy * vy;
  }
  if (rank > 2) {
    etot += Real(0.5) * vz * vz;
  }
  if (include_mhd) {
    etot += magnetic_energy_spec(bx, by, bz, rho);
  }
  return etot;
}

struct RKEOSResult {
  Real pressure;
  Real cs;
};

inline RKEOSResult compute_rk_eos_mode2(Real rho, Real eint, EOSParams p) noexcept {
  RKEOSResult res{Real(0.0), Real(0.0)};
  const Real gm1 = enzo::max(p.gamma - Real(1.0), p.tiny_val);
  if (p.eos_type == 0) {
    res.pressure = gm1 * rho * eint;
    const Real poverrho = enzo::max(res.pressure / rho, p.tiny_val);
    res.cs = enzo::sqrt(p.gamma * poverrho);
    return res;
  }
  if (p.eos_type == 1) {
    const Real ratio = enzo::max(rho / p.eos_rho_cr, p.tiny_val);
    const Real term = enzo::pow(ratio, p.eos_gamma - Real(1.0));
    res.cs = p.eos_cs * enzo::sqrt(Real(1.0) + p.eos_gamma * term);
    res.pressure = rho * p.eos_cs * p.eos_cs * (Real(1.0) + term);
    return res;
  }
  if (p.eos_type == 2) {
    const Real ratio = enzo::max(rho / p.eos_rho_cr, p.tiny_val);
    const Real expnt = (rho <= p.eos_rho_cr) ? Real(-0.125) : Real(0.05);
    res.cs = p.eos_cs * enzo::pow(ratio, expnt);
    res.pressure = rho * res.cs * res.cs;
    return res;
  }
  if (p.eos_type == 3) {
    res.cs = p.eos_cs;
    res.pressure = rho * res.cs * res.cs;
    return res;
  }
  if (p.eos_type == 4) {
    res.cs = p.eos_cs *
             enzo::sqrt(p.eos_rho_cr +
                        Real(1.0) / (Real(1.0) + rho * enzo::sqrt(enzo::max(rho, Real(0.0)))));
    res.pressure = rho * res.cs * res.cs;
    return res;
  }
  if (p.eos_type == 5) {
    res.cs =
        (rho > Real(1.0))
            ? p.eos_cs * enzo::sqrt(enzo::max(Real(1.0) / (rho * enzo::sqrt(rho)), Real(1.0e-3)))
            : p.eos_cs;
    res.pressure = rho * res.cs * res.cs;
    return res;
  }
  if (p.eos_type == 6) {
    const Real ratio = rho / p.eos_rho_cr;
    const Real pmin = p.eos_pmin_coeff * ratio * ratio;
    res.pressure = gm1 * rho * eint + pmin;
    const Real poverrho = enzo::max(res.pressure / rho, p.tiny_val);
    res.cs = enzo::sqrt(p.gamma * poverrho);
    return res;
  }
  // Fallback ideal gas
  res.pressure = gm1 * rho * eint;
  res.cs = enzo::sqrt(p.gamma * enzo::max(res.pressure / rho, p.tiny_val));
  return res;
}

inline void eval_rk_eos_mode2(Real rho, Real eint, const EOSParams &p, Real &pressure,
                              Real &cs) noexcept {
  const RKEOSResult res = compute_rk_eos_mode2(rho, eint, p);
  pressure = res.pressure;
  cs = res.cs;
}

inline Real compute_cell_pressure(Real rho, Real etot, Real ge, Real vx, Real vy, Real vz, Real bx,
                                  Real by, Real bz, Real cr_dens, Real num_dens, Real n_h2,
                                  EOSParams p) noexcept {
  Real pres = p.tiny_val;
  if (p.equation_of_state == 1) {
    pres = p.iso_cs * p.iso_cs * rho;
  } else if (p.eos_type > 0) {
    const Real eint = extract_gas_energy(etot, ge, rho, vx, vy, vz, bx, by, bz, p);
    pres = compute_rk_eos_mode2(rho, eint, p).pressure;
  } else {
    const Real eint = extract_gas_energy(etot, ge, rho, vx, vy, vz, bx, by, bz, p);
    const Real gm1 = p.gamma - Real(1.0);
    pres = gm1 * rho * eint;
    if (!(pres >= p.tiny_val)) {
      pres = p.tiny_val;
    }
    const Real min_p = p.min_support_coeff * gm1 * rho * rho;
    if (pres < min_p) {
      pres = min_p;
    }
  }

  if (p.multi_species > 1) {
    const Real nd = (num_dens == Real(0.0)) ? p.tiny_val : num_dens;
    const Real temp = enzo::max(p.temp_units * pres / (nd + n_h2), Real(1.0));
    Real gamma_h2_inv = Real(2.5);
    if (n_h2 / nd > Real(1.0e-3)) {
      const Real x = Real(6100.0) / temp;
      if (x < Real(10.0)) {
        const Real ex = enzo::exp(x);
        const Real exm1 = ex - Real(1.0);
        gamma_h2_inv = Real(0.5) * (Real(5.0) + Real(2.0) * x * x * ex / (exm1 * exm1));
      }
    }
    const Real gamma_inv = Real(1.0) / (p.gamma - Real(1.0));
    const Real gamma1 = Real(1.0) + (n_h2 + nd) / (n_h2 * gamma_h2_inv + nd * gamma_inv);
    pres *= (gamma1 - Real(1.0)) / (p.gamma - Real(1.0));
  }

  if (p.cr_model != 0 && p.include_crs != 0) {
    pres += enzo::max((p.cr_gamma - Real(1.0)) * cr_dens, Real(0.0));
  }
  return pres;
}

inline Real compute_cell_sound_speed(Real rho, Real pres, EOSParams p) noexcept {
  if (p.pressure_free != 0) {
    return p.tiny_val;
  }
  return enzo::max(enzo::sqrt(enzo::max(p.gamma * pres / rho, Real(0.0))), p.tiny_val);
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::eos

#endif  // ENZO_EOS_PRIMITIVES_H_
