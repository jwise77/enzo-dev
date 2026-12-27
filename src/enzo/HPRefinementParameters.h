/***********************************************************************
/
/  HYBRID hp-REFINEMENT & HIGHER-ORDER FV CONFIGURATION PARAMETERS
/
/  PURPOSE:
/    Defines the lightweight POD parameter struct enzo::hp::HPRefinementParams
/    for variable-order finite-volume reconstruction (ZERO, PLM, PPM/WENO3,
/    WENO5-Z/PPM5/MP5), characteristic projection, 4th-order transverse FV
/    quadrature, and a posteriori First-Order Flux Correction (FOFC).
/
/  REFERENCES:
/    Colella & Woodward (1984), JCP 54, 174
/    Lohner (1987), CMAME 61, 323
/    Shu & Osher (1988), JCP 77, 439
/    Borges et al. (2008), JCP 227, 3191
/    Stone et al. (2008), ApJS 178, 137
/    Yamaleev & Carpenter (2009), JCP 228, 4248
/    Clain et al. (2011), JCP 230, 4028
/    Buchmuller & Helzel (2014), J. Sci. Comput. 61, 343
/    Dumbser et al. (2014), JCP 278, 47
/    Mignone (2014), JCP 270, 784
/    Felker & Stone (2018), JCP 375, 1365
/
************************************************************************/

#ifndef ENZO_HP_REFINEMENT_PARAMETERS_H_
#define ENZO_HP_REFINEMENT_PARAMETERS_H_

#include <cstdio>

#include "EnzoTarget.h"
#include "macros_and_parameters.h"
#include "typedefs.h"

namespace enzo::hp {

ENZO_BEGIN_DECLARE_TARGET

inline constexpr int kOrderPC = 0;   /* 1st-order piecewise constant (ZERO) */
inline constexpr int kOrderPLM = 1;  /* 2nd-order PLM */
inline constexpr int kOrderMid = 2;  /* 3rd-order PPM or WENO3 */
inline constexpr int kOrderHigh = 4; /* 5th-order WENO5-Z, PPM5, or MP5 */

struct HPRefinementParams {
  int enabled = 0;                   /* UseHPRefinement (0 or 1) */
  int min_order = kOrderPLM;         /* HPMinOrder (0, 1, 2) */
  int max_order = kOrderHigh;        /* HPMaxOrder (1, 2, 4) */
  int mid_scheme = PPM;              /* HPMidOrderScheme: PPM (1) or WENO3 (3) */
  int high_scheme = WENO5;           /* HPHighOrderScheme: WENO5 (4), PPM5 (8), or MP5 (9) */
  int use_transverse_laplacian = 0;  /* HPUseTransverseLaplacian (0=1D sweep, 1=4th-ord FV) */
  int use_char_projection = -1;      /* HPCharacteristicProjection (-1=auto, 0=prim, 1=5/7-wave) */
  int use_fofc = 0;                  /* HPUseFOFC (a posteriori first-order flux correction) */
  int use_species_fofc = 0;          /* HPUseSpeciesFOFC (0/1): FOFC on negative/NaN species */
  int use_ppm_flattening = 0;        /* HPUseShockFlattening (CW84 in WENO3/5, PPM5, MP5) */
  int use_high_order_prolong = 1;    /* HPUseHighOrderProlongation (PR 6B) */
  int trim_active_ghosts = 1;        /* HPTrimActiveGhostZones (PR 6B) */
  int impedance_buffer_layers = 1;   /* HPImpedanceBufferLayers (PR 6C) */
  int suppress_h_min_level = 0;      /* HPSuppressHMinLevel (PR 6C) */
  int shock_h_refine_max_level = -1; /* HPShockHRefineMaxLevel (<0 = max level; PR 6C) */
  int shock_h_refine_hot_max_level = -1; /* HPShockHRefineHotMaxLevel (<0 = disabled) */
  int cell_shock_fallback = 0;           /* HPCellShockFallback (0/1): PLM on shocked faces */
  int shock_hot_require_metals = 0;      /* HPShockHotRequireMetals (0/1): Z/rho > enriched */
  Real shock_threshold = Real(0.45);
  Real smooth_threshold = Real(0.18);
  Real smooth_quantile = Real(1.0);        /* HPSmoothQuantile in (0.5, 1.0]; 1.0 = max */
  Real shock_hot_min_temp = Real(3.0e4);   /* HPShockHotMinTemp [K] for deep hot shocks */
  Real shock_hot_min_vel_jump = Real(0.0); /* HPShockHotMinVelJump [km/s], 0 = disabled */
  Real trunc_high_threshold = Real(1.0e-3);
  Real trunc_low_threshold = Real(1.0e-4);
  Real hydro_cost_fraction = Real(-1.0); /* <0: auto 1.0 pure hydro, 0.35 w/ chemistry */
};

inline constexpr Real effective_hydro_cost_fraction(const HPRefinementParams &p, int multi_species,
                                                    int use_grackle) noexcept {
  return (p.hydro_cost_fraction >= Real(0.0))
             ? p.hydro_cost_fraction
             : ((multi_species > 0 || use_grackle > 0) ? Real(0.35) : Real(1.0));
}

// Resolve HPCharacteristicProjection (-1 auto, 0 primitive, 1 5/7-wave characteristic).
// Forces primitive reconstruction for piecewise-constant ZERO, non-ideal EOS, or MHD in auto
// mode; returns 0 or 1. Host/device constexpr helper.
inline constexpr int effective_char_projection(const HPRefinementParams &p, bool is_mhd,
                                               int eos_type, Real gamma, int eff_recon) noexcept {
  if (eff_recon == ZERO || eos_type != 0 || !(gamma > Real(1.0))) {
    return 0;
  }
  if (p.use_char_projection == 0 || p.use_char_projection == 1) {
    return p.use_char_projection;
  }
  return (!is_mhd && (eff_recon == PLM || eff_recon == PPM || eff_recon == WENO3 ||
                      eff_recon == WENO5 || eff_recon == PPM5 || eff_recon == MP5))
             ? 1
             : 0;
}

// Return the minimum ghost-zone depth required for reconstruction method recon (1=ZERO,
// 2=PLM, 3=PPM/WENO3/1D WENO5/PPM5/MP5), plus 1 extra layer when FOFC, 4th-order transverse
// Laplacians, or CW84 neighbor-max shock flattening (for WENO5/PPM5/MP5) are active.
inline constexpr int required_ghosts_for_recon(int recon, int use_transverse, int use_fofc,
                                               int use_ppm5_flat) noexcept {
  const int fofc_pad = (use_fofc != 0) ? 1 : 0;
  if (recon == ZERO) {
    return 1 + fofc_pad;
  }
  if (recon == PLM) {
    return 2 + fofc_pad;
  }
  if (recon == PPM || recon == WENO3) {
    return 3 + fofc_pad;
  }
  /* WENO5 (4) / PPM5 (8) / MP5 (9): 3 ghosts for 1D sweep; 4 with FOFC, transverse
     Laplacians, or CW84 neighbor-max shock flattening. */
  const int extra = (use_fofc != 0 || use_transverse != 0 ||
                     ((recon == WENO5 || recon == PPM5 || recon == MP5) && use_ppm5_flat != 0))
                        ? 1
                        : 0;
  return 3 + extra;
}

// Return the active ghost-zone depth required by a patch at polynomial order p_order.
// Enforces at least 2 ghost layers at kOrderPC when hp-refinement is enabled so the 5-point
// Lohner discontinuity sensor (i +- 2) has valid neighbors, and enforces CT_FourthOrder's
// 4-zone (or 5-zone with FOFC) halo floor when ct_method == CT_FourthOrder.
inline constexpr int required_active_ghosts(int p_order, const HPRefinementParams &hp,
                                            int ct_method = CT_None) noexcept {
  int req = 0;
  if (p_order <= kOrderPC) {
    /* Sensor reads i +- 2 when adaptive hp-refinement is enabled. */
    const int base = required_ghosts_for_recon(ZERO, 0, hp.use_fofc, 0);
    req = (hp.enabled != 0 && base < 2) ? 2 : base;
  } else if (p_order == kOrderPLM) {
    req = required_ghosts_for_recon(PLM, 0, hp.use_fofc, 0);
  } else if (p_order == kOrderMid) {
    req = required_ghosts_for_recon(hp.mid_scheme, 0, hp.use_fofc, 0);
  } else {
    req = required_ghosts_for_recon(hp.high_scheme, hp.use_transverse_laplacian, hp.use_fofc,
                                    hp.use_ppm_flattening);
  }
  if (ct_method == CT_FourthOrder) {
    const int ct_req = (hp.use_fofc != 0) ? 5 : 4;
    if (req < ct_req) {
      req = ct_req;
    }
  }
  return req;
}

// Map an hp polynomial order level (kOrderPC..kOrderHigh) to the corresponding Enzo
// reconstruction enum (ZERO, PLM, hp.mid_scheme, hp.high_scheme), or global_recon if < 0.
inline constexpr int recon_method_for_order(int p_order, int global_recon,
                                            const HPRefinementParams &hp) noexcept {
  if (p_order < 0) {
    return global_recon;
  }
  if (p_order <= kOrderPC) {
    return ZERO;
  }
  if (p_order == kOrderPLM) {
    return PLM;
  }
  if (p_order == kOrderMid) {
    return hp.mid_scheme;
  }
  return hp.high_scheme;
}

// Inverse mapping from an Enzo reconstruction enum (ZERO, PLM, PPM/WENO3, WENO5/PPM5/MP5) to
// its hp order level (kOrderPC..kOrderHigh); defaults unrecognized values to kOrderPLM.
inline constexpr int order_for_recon_method(int recon) noexcept {
  if (recon == ZERO) {
    return kOrderPC;
  }
  if (recon == PLM) {
    return kOrderPLM;
  }
  if (recon == PPM || recon == WENO3) {
    return kOrderMid;
  }
  if (recon == WENO5 || recon == PPM5 || recon == MP5) {
    return kOrderHigh;
  }
  return kOrderPLM;
}

/* Bottom-up EffectiveGhostZones enforcing the G >= 4 parent-stencil lemma:
   g_eff(parent) = min(max_ghosts, max(g_active(parent), ceil(g_eff(child)/r) + s_prolong)). */
inline constexpr int compute_effective_ghosts(int max_ghosts, int active_ghosts,
                                              int max_child_eff_ghosts, int max_child_refinement,
                                              int child_prolong_halfwidth) noexcept {
  int req = active_ghosts;
  if (max_child_eff_ghosts > 0 && max_child_refinement >= 1) {
    const int child_span =
        (max_child_eff_ghosts + max_child_refinement - 1) / max_child_refinement +
        child_prolong_halfwidth;
    if (child_span > req) {
      req = child_span;
    }
  }
  if (req > max_ghosts) {
    req = max_ghosts;
  }
  return req;
}

/* Extremum-preserving 5-point Lohner discontinuity indicator in [0, 1].
   At resolved smooth local peaks/troughs (same-sign curvature across i-1, i, i+1),
   measures relative curvature variation instead of raw 3-point |d2| / (|dL| + |dR|),
   preventing smooth cosmological density/pressure extrema from locking patches at p=1
   while still returning O(1) at step shocks, contacts, and grid-scale spikes. */
inline Real lohner_indicator_5pt(Real qm2, Real qm1, Real q0, Real qp1, Real qp2,
                                 Real q_floor) noexcept {
  if (!enzo::is_finite_bits(qm2) || !enzo::is_finite_bits(qm1) || !enzo::is_finite_bits(q0) ||
      !enzo::is_finite_bits(qp1) || !enzo::is_finite_bits(qp2)) {
    return Real(1.0);
  }
  constexpr Real kEpsL = Real(0.10);
  const Real d2_m = q0 - Real(2.0) * qm1 + qm2;
  const Real d2_0 = qp1 - Real(2.0) * q0 + qm1;
  const Real d2_p = qp2 - Real(2.0) * qp1 + q0;

  const Real den3 = enzo::abs(qp1 - q0) + enzo::abs(q0 - qm1) +
                    kEpsL * (enzo::abs(qp1) + Real(2.0) * enzo::abs(q0) + enzo::abs(qm1) + q_floor);
  Real l3 = (den3 > Real(0.0)) ? (enzo::abs(d2_0) / den3) : Real(0.0);
  if (!enzo::is_finite_bits(l3)) {
    return Real(1.0);
  }
  if (l3 > Real(1.0)) {
    l3 = Real(1.0);
  }

  if (d2_m * d2_0 > Real(0.0) && d2_0 * d2_p > Real(0.0)) {
    const Real num_ext = enzo::max(enzo::abs(d2_0 - d2_m), enzo::abs(d2_p - d2_0));
    const Real den_ext =
        enzo::abs(d2_m) + enzo::abs(d2_0) + enzo::abs(d2_p) +
        kEpsL * (enzo::abs(qm2) + Real(2.0) * enzo::abs(q0) + enzo::abs(qp2) + q_floor);
    Real l_ext = (den_ext > Real(0.0)) ? (num_ext / den_ext) : Real(0.0);
    if (!enzo::is_finite_bits(l_ext)) {
      return Real(1.0);
    }
    if (l_ext > Real(1.0)) {
      l_ext = Real(1.0);
    }
    return enzo::min(l3, l_ext);
  }
  return l3;
}

/* Patch-level compressive shock indicator in [0, 1] for hp order classification.
   Uses the Colella & Woodward (1984) pressure-steepness ramp with a shock-scale
   jump threshold (dp/p_min > 1.0, i.e., Mach >= ~1.35) so gentle adiabatic
   cosmological compressions do not demote smooth patches from WENO5-Z to PLM. */
inline Real patch_shock_indicator(Real pm2, Real pm1, Real pp1, Real pp2, Real vm1,
                                  Real vp1) noexcept {
  if (!enzo::is_finite_bits(pm2) || !enzo::is_finite_bits(pm1) || !enzo::is_finite_bits(pp1) ||
      !enzo::is_finite_bits(pp2) || !enzo::is_finite_bits(vm1) || !enzo::is_finite_bits(vp1)) {
    return Real(1.0);
  }
  if (!(vm1 > vp1)) {
    return Real(0.0);
  }
  const Real p_min = enzo::min(pm1, pp1);
  const Real dp1 = enzo::abs(pp1 - pm1);
  const Real dp2 = enzo::abs(pp2 - pm2);
  if (!(dp1 > Real(1.0) * p_min) || !(dp2 > Real(1.0e-30))) {
    return Real(0.0);
  }
  const Real f = (dp1 / dp2 - Real(0.75)) * Real(10.0);
  if (!enzo::is_finite_bits(f)) {
    return Real(1.0);
  }
  return (f <= Real(0.0)) ? Real(0.0) : ((f >= Real(1.0)) ? Real(1.0) : f);
}

/* 3-regime hysteretic hp-order classifier:
   - Shock / front (S_patch > shock_threshold) -> kOrderPLM (p=1)
   - Smooth & feature-rich (S_patch < smooth_threshold && E_trunc > trunc_high) -> max_order
   - Smooth & quiescent (S_patch < smooth_threshold && E_trunc <= trunc_low) -> min_order
   - Otherwise hold previous order (hysteresis band; defaults to min_order if unset). */
inline constexpr int classify_hp_order(Real s_patch, Real e_trunc, int prev_order,
                                       const HPRefinementParams &hp) noexcept {
  if (s_patch > hp.shock_threshold) {
    return kOrderPLM;
  }
  if (s_patch < hp.smooth_threshold) {
    if (e_trunc > hp.trunc_high_threshold) {
      return hp.max_order;
    }
    if (e_trunc <= hp.trunc_low_threshold) {
      return hp.min_order;
    }
  }
  if (prev_order >= kOrderPC && prev_order <= hp.max_order) {
    return prev_order;
  }
  return hp.min_order;
}

/* Pure hydro arithmetic cost weight C_order(p) relative to PLM (1.0). */
inline constexpr Real compute_hp_hydro_order_cost(int p_order, const HPRefinementParams &hp,
                                                  int time_stepping) noexcept {
  Real w = Real(1.0);
  if (p_order <= kOrderPC) {
    w = Real(0.70);
  } else if (p_order == kOrderPLM) {
    w = Real(1.00);
  } else if (p_order == kOrderMid) {
    w = Real(1.45);
  } else {
    w = (hp.use_transverse_laplacian != 0) ? Real(3.10) : Real(2.40);
  }
  if (time_stepping == 3) {
    w *= Real(1.5);
  } else if (time_stepping == 4) {
    w *= Real(2.5);
  }
  return w;
}

/* Chemistry-aware blended full-step work multiplier: 1 + f_hydro * (C_order(p) - 1). */
inline constexpr Real compute_hp_grid_work_factor(int p_order, const HPRefinementParams &hp,
                                                  int time_stepping, int multi_species,
                                                  int use_grackle) noexcept {
  const Real f_hydro = effective_hydro_cost_fraction(hp, multi_species, use_grackle);
  const Real c_ord = compute_hp_hydro_order_cost(p_order, hp, time_stepping);
  return Real(1.0) + f_hydro * (c_ord - Real(1.0));
}

ENZO_END_DECLARE_TARGET

void SetDefaultHPParams(HPRefinementParams &p) noexcept;
bool HasNonDefaultHPParams(const HPRefinementParams &p) noexcept;
bool ReadHPParamLine(const char *line, HPRefinementParams &p);
void ValidateAndNormalizeHPParams(HPRefinementParams &p, int &number_of_ghost_zones,
                                  int hydro_method, int recon_method, int ct_method = CT_None);
void WriteHPParams(FILE *fp, const HPRefinementParams &p);

}  // namespace enzo::hp

inline enzo::hp::HPRefinementParams HPParams;

#endif  // ENZO_HP_REFINEMENT_PARAMETERS_H_
