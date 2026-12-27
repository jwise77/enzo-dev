/***********************************************************************
/
/  A POSTERIORI FIRST-ORDER FLUX CORRECTION (FOFC) HELPERS
/
/  PURPOSE:
/    Provides positivity/finiteness detection on provisional Runge-Kutta
/    updates so troubled cell faces can be replaced with 1st-order LLF
/    fluxes before applying the conservative update and recording subgrid
/    fluxes.
/
/  REFERENCES:
/    Clain et al. (2011), JCP 230, 4028
/    Dumbser et al. (2014), JCP 278, 47
/
************************************************************************/

#ifndef ENZO_RK_FOFC_H_
#define ENZO_RK_FOFC_H_

#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"

namespace enzo::rk::hp {

/* GPU target-resident scalar helper region (device/host callable, no local storage). */
ENZO_BEGIN_DECLARE_TARGET

/* Returns true if a provisional conservative RK state violates positivity or finiteness,
   triggering a posteriori first-order LLF flux correction (FOFC) on adjacent faces.
   Inputs (code units): mass density D_prov, momentum S1..S3_prov, total energy Tau_prov,
   magnetic field B1..B3_prov, Dedner Phi_prov, CR energy Ecr_prov, volumetric internal
   energy Eint_prov, floors rho_floor/p_floor, and adiabatic index gamma; flags is_mhd,
   cr_model, dual_energy, eos_type. Pure device/host scalar check; no MPI/shared state. */
template <typename T>
inline bool is_provisional_state_troubled(T D_prov, T S1_prov, T S2_prov, T S3_prov, T Tau_prov,
                                          T B1_prov, T B2_prov, T B3_prov, T Phi_prov, T Ecr_prov,
                                          int is_mhd, int cr_model, int dual_energy, int eos_type,
                                          T Eint_prov, T rho_floor, T p_floor, T gamma) noexcept {
  if (!enzo::is_finite_bits(D_prov) || !enzo::is_finite_bits(Tau_prov) ||
      !enzo::is_finite_bits(S1_prov) || !enzo::is_finite_bits(S2_prov) ||
      !enzo::is_finite_bits(S3_prov) || !(D_prov > rho_floor)) {
    return true;
  }
  if (is_mhd) {
    if (!enzo::is_finite_bits(B1_prov) || !enzo::is_finite_bits(B2_prov) ||
        !enzo::is_finite_bits(B3_prov) || !enzo::is_finite_bits(Phi_prov)) {
      return true;
    }
    if (cr_model && (!enzo::is_finite_bits(Ecr_prov) || !(Ecr_prov >= T(0.0)))) {
      return true;
    }
  }
  /* Barotropic EOS modes (1..5, 7) overwrite internal energy from density; skip ideal-gas check. */
  if (eos_type > 0 && eos_type != 6) {
    return false;
  }
  const T gm1 = gamma - T(1.0);
  const T inv_D = T(1.0) / D_prov;
  const T ke = T(0.5) * (S1_prov * S1_prov + S2_prov * S2_prov + S3_prov * S3_prov) * inv_D;
  const T me =
      is_mhd ? (T(0.5) * (B1_prov * B1_prov + B2_prov * B2_prov + B3_prov * B3_prov)) : T(0.0);
  const T e_int_vol = Tau_prov - ke - me;
  if (!enzo::is_finite_bits(e_int_vol)) {
    return true;
  }
  if (dual_energy) {
    if (!enzo::is_finite_bits(Eint_prov) || !(Eint_prov > T(0.0))) {
      return true;
    }
    if (gm1 > T(0.0) && gm1 * Eint_prov <= p_floor) {
      return true;
    }
  } else {
    if (!(e_int_vol > T(0.0))) {
      return true;
    }
    if (gm1 > T(0.0) && !(gm1 * e_int_vol > p_floor)) {
      return true;
    }
  }
  return false;
}

/* End GPU target-resident FOFC scalar helper region. */
ENZO_END_DECLARE_TARGET

}  // namespace enzo::rk::hp

#endif  // ENZO_RK_FOFC_H_
