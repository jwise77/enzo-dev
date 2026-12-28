/***********************************************************************
/
/  SINGLE-SOURCE DEVICE-CALLABLE COSMOLOGY EXPANSION & UNITS HELPERS
/
/  PURPOSE:
/    Pure-value `ENZO_HD` port of Enzo's CosmologyTable lookup,
/    CosmologyComputeExpansionFactor (Peebles 1993 eq. 13.3),
/    CosmologyGetUnits, and CosmologyComputeExpansionTimestep so
/    GPU command graphs update a(t), da/dt, CGS units, and expansion
/    timestep bounds directly on device with zero host round-trips.
/
************************************************************************/

#ifndef ENZO_COSMOLOGY_DEVICE_H_
#define ENZO_COSMOLOGY_DEVICE_H_

#include "EnzoPhysConstants.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"

namespace enzo::cosmo {

struct CosmologyDeviceTable {
  const Coord *d_loga = nullptr;
  const Coord *d_logt = nullptr;
  int num_bins = 0;
  int comoving_coordinates = 0;
  Coord loga_initial = Coord(0);
  Coord loga_final = Coord(0);
  Real omega_matter = Real(1.0);
  Real omega_lambda = Real(0.0);
  Real omega_radiation = Real(0.0);
  Real hubble_now = Real(0.7);
  Real initial_redshift = Real(0.0);
  Real box_size = Real(1.0);
  Real max_expansion_rate = Real(0.015);
};

struct CosmologyUnitsOut {
  Real density_units = Real(1.0);
  Real length_units = Real(1.0);
  Real temperature_units = Real(1.0);
  Real time_units = Real(1.0);
  Real velocity_units = Real(1.0);
};

ENZO_BEGIN_DECLARE_TARGET

// Computes physical expansion factor a = 1/(1+z) from dimensionless time t*H0
// by binary searching `tbl.d_logt[0..num_bins-1]` and linearly interpolating log10(a),
// matching CosmologyTableComputeExpansionFactor bit-for-bit.
ENZO_HD inline bool cosmo_table_expansion_factor(const CosmologyDeviceTable &tbl, Coord time_h0,
                                                 Coord &a_phys_out) noexcept {
  if (tbl.num_bins < 2 || tbl.d_loga == nullptr || tbl.d_logt == nullptr || !(time_h0 > Coord(0))) {
    return false;
  }
  const Coord logt = enzo::log10(time_h0);
  const Coord dloga = (tbl.loga_final - tbl.loga_initial) / static_cast<Coord>(tbl.num_bins - 1);
  int i = 0;
  if (logt <= tbl.d_logt[1]) {
    i = 0;
  } else if (logt >= tbl.d_logt[tbl.num_bins - 2]) {
    i = tbl.num_bins - 2;
  } else {
    i = 1;
    int bhigh = tbl.num_bins - 2;
    while ((bhigh - i) > 1) {
      const int bmid = (i + bhigh) / 2;
      if (logt >= tbl.d_logt[bmid]) {
        i = bmid;
      } else {
        bhigh = bmid;
      }
    }
  }
  const Coord denom = tbl.d_logt[i + 1] - tbl.d_logt[i];
  const Coord frac = (denom != Coord(0)) ? ((logt - tbl.d_logt[i]) / denom) : Coord(0);
  a_phys_out = enzo::pow(Coord(10), dloga * frac + tbl.d_loga[i]);
  return true;
}

// Computes code-unit expansion factor `a` (normalized so a(z_init) = 1) and
// `dadt = da/dt_code` at code time `time`, matching CosmologyComputeExpansionFactor.
ENZO_HD inline bool cosmo_compute_expansion_factor(const CosmologyDeviceTable &tbl, Coord time,
                                                   Coord &a_out, Coord &dadt_out) noexcept {
  if (tbl.comoving_coordinates == 0) {
    a_out = Coord(1.0);
    dadt_out = Coord(0.0);
    return true;
  }
  const Real omega_curv = Real(1.0) - tbl.omega_matter - tbl.omega_lambda - tbl.omega_radiation;
  const Real one_p_zi = Real(1.0) + tbl.initial_redshift;
  const Real time_units = Real(2.52e17) / enzo::sqrt(tbl.omega_matter) / tbl.hubble_now /
                          enzo::pow(one_p_zi, Real(1.5));
  const Coord time_h0 =
      time * static_cast<Coord>(time_units) * static_cast<Coord>(tbl.hubble_now * Real(3.24e-18));

  Coord a_phys = Coord(1.0);
  if (!cosmo_table_expansion_factor(tbl, time_h0, a_phys)) {
    return false;
  }
  const Coord a_code = a_phys * static_cast<Coord>(one_p_zi);
  const Coord temp_val = a_code / static_cast<Coord>(one_p_zi);
  const Coord om = static_cast<Coord>(tbl.omega_matter);
  const Coord oc = static_cast<Coord>(omega_curv);
  const Coord ol = static_cast<Coord>(tbl.omega_lambda);
  const Coord orad = static_cast<Coord>(tbl.omega_radiation);
  const Coord inside = Coord(2.0) / (Coord(3.0) * om * a_code) *
                       (om + oc * temp_val + ol * temp_val * temp_val * temp_val + orad / temp_val);
  a_out = a_code;
  dadt_out = (inside > Coord(0)) ? enzo::sqrt(inside) : Coord(0);
  return true;
}

// Computes maximum allowed cosmological expansion timestep `MaxExpansionRate * a / dadt`.
ENZO_HD inline bool cosmo_compute_expansion_dt(const CosmologyDeviceTable &tbl, Coord time,
                                               Real &dt_exp_out) noexcept {
  if (tbl.comoving_coordinates == 0) {
    dt_exp_out = Real(1.0e20);
    return true;
  }
  Coord a = Coord(1.0);
  Coord dadt = Coord(0.0);
  if (!cosmo_compute_expansion_factor(tbl, time, a, dadt) || !(dadt > Coord(0))) {
    return false;
  }
  dt_exp_out = static_cast<Real>(static_cast<Coord>(tbl.max_expansion_rate) * a / dadt);
  return true;
}

// Evaluates CGS cosmology conversion factors at code time `time`, matching CosmologyGetUnits.
ENZO_HD inline bool cosmo_compute_units(const CosmologyDeviceTable &tbl, Coord time,
                                        CosmologyUnitsOut &out) noexcept {
  if (tbl.comoving_coordinates == 0) {
    out = CosmologyUnitsOut{};
    return true;
  }
  Coord a = Coord(1.0);
  Coord dadt = Coord(0.0);
  if (!cosmo_compute_expansion_factor(tbl, time, a, dadt)) {
    return false;
  }
  const Real one_p_zi = Real(1.0) + tbl.initial_redshift;
  const Real one_p_z = static_cast<Real>(static_cast<Coord>(one_p_zi) / a);
  const Real mpc_cm = static_cast<Real>(enzo::phys::Mpc_cm);
  out.density_units = Real(1.8788e-29) * tbl.omega_matter * tbl.hubble_now * tbl.hubble_now *
                      one_p_z * one_p_z * one_p_z;
  out.length_units = mpc_cm * tbl.box_size / tbl.hubble_now / one_p_z;
  out.temperature_units =
      Real(1.81723e6) * tbl.box_size * tbl.box_size * tbl.omega_matter * one_p_zi;
  out.time_units = Real(2.519445e17) / enzo::sqrt(tbl.omega_matter) / tbl.hubble_now /
                   enzo::pow(one_p_zi, Real(1.5));
  out.velocity_units =
      Real(1.22475e7) * tbl.box_size * enzo::sqrt(tbl.omega_matter) * enzo::sqrt(one_p_zi);
  return true;
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::cosmo

#endif  // ENZO_COSMOLOGY_DEVICE_H_
