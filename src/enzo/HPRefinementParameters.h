/***********************************************************************
/
/  HYBRID hp-REFINEMENT & HIGHER-ORDER FV CONFIGURATION PARAMETERS
/
/  PURPOSE:
/    Defines the lightweight POD parameter struct enzo::hp::HPRefinementParams
/    for variable-order finite-volume reconstruction (ZERO, PLM, PPM/WENO3,
/    WENO5-Z/PPM5), characteristic projection, 4th-order transverse FV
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
inline constexpr int kOrderHigh = 4; /* 5th-order WENO5-Z or PPM5 */

struct HPRefinementParams {
  int enabled = 0;                   /* UseHPRefinement (0 or 1) */
  int min_order = kOrderPLM;         /* HPMinOrder (0, 1, 2) */
  int max_order = kOrderHigh;        /* HPMaxOrder (1, 2, 4) */
  int mid_scheme = PPM;              /* HPMidOrderScheme: PPM (1) or WENO3 (3) */
  int high_scheme = WENO5;           /* HPHighOrderScheme: WENO5 (4) or PPM5 (8) */
  int use_transverse_laplacian = 0;  /* HPUseTransverseLaplacian (0=1D sweep, 1=4th-ord FV) */
  int use_char_projection = 0;       /* HPCharacteristicProjection (0=prim, 1=5/7-wave) */
  int use_fofc = 0;                  /* HPUseFOFC (a posteriori first-order flux correction) */
  int use_ppm_flattening = 1;        /* HPUseShockFlattening (CW84 flattening in PPM5) */
  int use_high_order_prolong = 1;    /* HPUseHighOrderProlongation (PR 6B) */
  int trim_active_ghosts = 1;        /* HPTrimActiveGhostZones (PR 6B) */
  int impedance_buffer_layers = 1;   /* HPImpedanceBufferLayers (PR 6C) */
  int suppress_h_min_level = 0;      /* HPSuppressHMinLevel (PR 6C) */
  int shock_h_refine_max_level = -1; /* HPShockHRefineMaxLevel (<0 = max level; PR 6C) */
  Real shock_threshold = Real(0.45);
  Real smooth_threshold = Real(0.18);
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
  /* WENO5 (4) / PPM5 (8): 3 ghosts for 1D sweep; 4 with FOFC, transverse Laplacians,
     or CW84 shock flattening in PPM5. */
  const int extra =
      (use_fofc != 0 || use_transverse != 0 || (recon == PPM5 && use_ppm5_flat != 0)) ? 1 : 0;
  return 3 + extra;
}

inline constexpr int required_active_ghosts(int p_order, const HPRefinementParams &hp) noexcept {
  if (p_order <= kOrderPC) {
    return required_ghosts_for_recon(ZERO, 0, hp.use_fofc, 0);
  }
  if (p_order == kOrderPLM) {
    return required_ghosts_for_recon(PLM, 0, hp.use_fofc, 0);
  }
  if (p_order == kOrderMid) {
    return required_ghosts_for_recon(hp.mid_scheme, 0, hp.use_fofc, 0);
  }
  return required_ghosts_for_recon(hp.high_scheme, hp.use_transverse_laplacian, hp.use_fofc,
                                   hp.use_ppm_flattening);
}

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
  if (recon == WENO5 || recon == PPM5) {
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

ENZO_END_DECLARE_TARGET

void SetDefaultHPParams(HPRefinementParams &p) noexcept;
bool HasNonDefaultHPParams(const HPRefinementParams &p) noexcept;
bool ReadHPParamLine(const char *line, HPRefinementParams &p);
void ValidateAndNormalizeHPParams(HPRefinementParams &p, int &number_of_ghost_zones,
                                  int hydro_method, int recon_method);
void WriteHPParams(FILE *fp, const HPRefinementParams &p);

}  // namespace enzo::hp

#endif  // ENZO_HP_REFINEMENT_PARAMETERS_H_
