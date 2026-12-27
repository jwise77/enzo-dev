/***********************************************************************
/
/  HYBRID hp-REFINEMENT PARAMETER DEFAULTS, I/O, & VALIDATION
/
************************************************************************/

#include "HPRefinementParameters.h"

#include <cstdio>

#include "EnzoHydroConfig.h"
#include "EnzoParamIO.h"
#include "ErrorExceptions.h"

namespace enzo::hp {

void SetDefaultHPParams(HPRefinementParams &p) noexcept {
  p = HPRefinementParams{};
}

// Return true if any field in p differs from default HPRefinementParams values;
// used by WriteHPParams to omit the hp-refinement section when all defaults hold.
bool HasNonDefaultHPParams(const HPRefinementParams &p) noexcept {
  const HPRefinementParams d{};
  return p.enabled != d.enabled || p.min_order != d.min_order || p.max_order != d.max_order ||
         p.mid_scheme != d.mid_scheme || p.high_scheme != d.high_scheme ||
         p.use_transverse_laplacian != d.use_transverse_laplacian ||
         p.use_char_projection != d.use_char_projection || p.use_fofc != d.use_fofc ||
         p.use_species_fofc != d.use_species_fofc || p.use_ppm_flattening != d.use_ppm_flattening ||
         p.use_high_order_prolong != d.use_high_order_prolong ||
         p.trim_active_ghosts != d.trim_active_ghosts ||
         p.impedance_buffer_layers != d.impedance_buffer_layers ||
         p.suppress_h_min_level != d.suppress_h_min_level ||
         p.shock_h_refine_max_level != d.shock_h_refine_max_level ||
         p.shock_h_refine_hot_max_level != d.shock_h_refine_hot_max_level ||
         p.cell_shock_fallback != d.cell_shock_fallback ||
         p.shock_hot_require_metals != d.shock_hot_require_metals ||
         p.shock_threshold != d.shock_threshold || p.smooth_threshold != d.smooth_threshold ||
         p.smooth_quantile != d.smooth_quantile || p.shock_hot_min_temp != d.shock_hot_min_temp ||
         p.shock_hot_min_vel_jump != d.shock_hot_min_vel_jump ||
         p.trunc_high_threshold != d.trunc_high_threshold ||
         p.trunc_low_threshold != d.trunc_low_threshold ||
         p.hydro_cost_fraction != d.hydro_cost_fraction;
}

// Parse a single parameter-file line for UseHPRefinement / HP* keys into p.
// Returns true if at least one parameter key matched; host-only startup/restart I/O.
bool ReadHPParamLine(const char *line, HPRefinementParams &p) {
  int ret = 0;
  ret += enzo::read_param(line, "UseHPRefinement", p.enabled);
  ret += enzo::read_param(line, "HPMinOrder", p.min_order);
  ret += enzo::read_param(line, "HPMaxOrder", p.max_order);
  ret += enzo::read_param(line, "HPMidOrderScheme", p.mid_scheme);
  ret += enzo::read_param(line, "HPHighOrderScheme", p.high_scheme);
  ret += enzo::read_param(line, "HPUseTransverseLaplacian", p.use_transverse_laplacian);
  ret += enzo::read_param(line, "HPCharacteristicProjection", p.use_char_projection);
  ret += enzo::read_param(line, "HPUseFOFC", p.use_fofc);
  ret += enzo::read_param(line, "HPUseSpeciesFOFC", p.use_species_fofc);
  ret += enzo::read_param(line, "HPUseShockFlattening", p.use_ppm_flattening);
  ret += enzo::read_param(line, "HPUseHighOrderProlongation", p.use_high_order_prolong);
  ret += enzo::read_param(line, "HPTrimActiveGhostZones", p.trim_active_ghosts);
  ret += enzo::read_param(line, "HPImpedanceBufferLayers", p.impedance_buffer_layers);
  ret += enzo::read_param(line, "HPSuppressHMinLevel", p.suppress_h_min_level);
  ret += enzo::read_param(line, "HPShockHRefineMaxLevel", p.shock_h_refine_max_level);
  ret += enzo::read_param(line, "HPShockHRefineHotMaxLevel", p.shock_h_refine_hot_max_level);
  ret += enzo::read_param(line, "HPCellShockFallback", p.cell_shock_fallback);
  ret += enzo::read_param(line, "HPShockHotMinTemp", p.shock_hot_min_temp);
  ret += enzo::read_param(line, "HPShockHotMinVelJump", p.shock_hot_min_vel_jump);
  ret += enzo::read_param(line, "HPShockHotRequireMetals", p.shock_hot_require_metals);
  ret += enzo::read_param(line, "HPShockThreshold", p.shock_threshold);
  ret += enzo::read_param(line, "HPSmoothThreshold", p.smooth_threshold);
  ret += enzo::read_param(line, "HPSmoothQuantile", p.smooth_quantile);
  ret += enzo::read_param(line, "HPTruncationHighThreshold", p.trunc_high_threshold);
  ret += enzo::read_param(line, "HPTruncationLowThreshold", p.trunc_low_threshold);
  ret += enzo::read_param(line, "HPHydroCostFraction", p.hydro_cost_fraction);
  return ret > 0;
}

// Validate all HPRefinementParams flags, order bounds, scheme IDs, and dimensionless
// smoothness/truncation thresholds, raising number_of_ghost_zones when active hp-refinement
// or standalone high-order RK options (WENO3/5, PPM5, MP5, 4th-order transverse FV, FOFC) need
// deeper ghost halos. Leaves hydro_cost_fraction untouched at its -1.0 auto sentinel.
// Preconditions: host-only startup/restart setup; aborts via ENZO_VFAIL on invalid input.
void ValidateAndNormalizeHPParams(HPRefinementParams &p, int &number_of_ghost_zones,
                                  int hydro_method, int recon_method, int ct_method) {
  const bool is_rk_uct = enzo::hydro::is_rk_uct_mhd(hydro_method, ct_method);
  const bool is_rk = (hydro_method == HD_RK || hydro_method == MHD_RK || is_rk_uct);
  const bool high_order_recon = is_rk && (recon_method == WENO3 || recon_method == WENO5 ||
                                          recon_method == PPM5 || recon_method == MP5);

  if (p.use_transverse_laplacian != 0 && p.use_transverse_laplacian != 1) {
    ENZO_VFAIL("HPUseTransverseLaplacian must be 0 or 1 (got {}).\n", p.use_transverse_laplacian);
  }
  if (p.use_char_projection != -1 && p.use_char_projection != 0 && p.use_char_projection != 1) {
    ENZO_VFAIL("HPCharacteristicProjection must be -1 (auto), 0, or 1 (got {}).\n",
               p.use_char_projection);
  }
  if (p.use_fofc != 0 && p.use_fofc != 1) {
    ENZO_VFAIL("HPUseFOFC must be 0 or 1 (got {}).\n", p.use_fofc);
  }
  if (p.use_species_fofc != 0 && p.use_species_fofc != 1) {
    ENZO_VFAIL("HPUseSpeciesFOFC must be 0 or 1 (got {}).\n", p.use_species_fofc);
  }
  if (p.use_species_fofc != 0 && p.use_fofc == 0) {
    ENZO_FAIL("HPUseSpeciesFOFC = 1 requires HPUseFOFC = 1.\n");
  }
  if (p.use_ppm_flattening != 0 && p.use_ppm_flattening != 1) {
    ENZO_VFAIL("HPUseShockFlattening must be 0 or 1 (got {}).\n", p.use_ppm_flattening);
  }
  if (p.use_high_order_prolong != 0 && p.use_high_order_prolong != 1) {
    ENZO_VFAIL("HPUseHighOrderProlongation must be 0 or 1 (got {}).\n", p.use_high_order_prolong);
  }
  if (p.trim_active_ghosts != 0 && p.trim_active_ghosts != 1) {
    ENZO_VFAIL("HPTrimActiveGhostZones must be 0 or 1 (got {}).\n", p.trim_active_ghosts);
  }
  // Validate cell-local shock fallback and hot-shock refinement gating parameters.
  if (p.cell_shock_fallback != 0 && p.cell_shock_fallback != 1) {
    ENZO_VFAIL("HPCellShockFallback must be 0 or 1 (got {}).\n", p.cell_shock_fallback);
  }
  if (p.shock_hot_require_metals != 0 && p.shock_hot_require_metals != 1) {
    ENZO_VFAIL("HPShockHotRequireMetals must be 0 or 1 (got {}).\n", p.shock_hot_require_metals);
  }
  if (!(p.smooth_quantile > Real(0.5) && p.smooth_quantile <= Real(1.0))) {
    ENZO_VFAIL("HPSmoothQuantile must be in (0.5, 1.0] (got {}).\n", p.smooth_quantile);
  }
  if (!(p.shock_hot_min_temp >= Real(0.0))) {
    ENZO_VFAIL("HPShockHotMinTemp must be >= 0 (got {}).\n", p.shock_hot_min_temp);
  }
  if (!(p.shock_hot_min_vel_jump >= Real(0.0))) {
    ENZO_VFAIL("HPShockHotMinVelJump must be >= 0 (got {}).\n", p.shock_hot_min_vel_jump);
  }
  if (p.shock_h_refine_max_level < -1) {
    ENZO_VFAIL("HPShockHRefineMaxLevel must be >= -1 (got {}).\n", p.shock_h_refine_max_level);
  }
  if (p.shock_h_refine_hot_max_level < -1) {
    ENZO_VFAIL("HPShockHRefineHotMaxLevel must be >= -1 (got {}).\n",
               p.shock_h_refine_hot_max_level);
  }
  if (p.shock_h_refine_hot_max_level >= 0 && p.shock_h_refine_max_level < 0) {
    ENZO_VFAIL("HPShockHRefineHotMaxLevel ({}) requires HPShockHRefineMaxLevel >= 0 (got {}).\n",
               p.shock_h_refine_hot_max_level, p.shock_h_refine_max_level);
  }
  if (p.shock_h_refine_hot_max_level >= 0 && p.shock_h_refine_max_level >= 0 &&
      p.shock_h_refine_hot_max_level < p.shock_h_refine_max_level) {
    ENZO_VFAIL(
        "HPShockHRefineHotMaxLevel ({}) must be >= HPShockHRefineMaxLevel ({}) when both >= 0.\n",
        p.shock_h_refine_hot_max_level, p.shock_h_refine_max_level);
  }
  if (p.enabled != 0 && p.enabled != 1) {
    ENZO_VFAIL("UseHPRefinement must be 0 or 1 (got {}).\n", p.enabled);
  }
  if (p.hydro_cost_fraction > Real(1.0)) {
    ENZO_VFAIL("HPHydroCostFraction must be <= 1.0 (got {}).\n", p.hydro_cost_fraction);
  }
  // Transverse 4th-order Laplacian requires 5th-order WENO5, PPM5, or MP5 when hp is off.
  if (p.use_transverse_laplacian != 0 && is_rk && recon_method != WENO5 && recon_method != PPM5 &&
      recon_method != MP5 && !p.enabled) {
    ENZO_VFAIL(
        "HPUseTransverseLaplacian = 1 requires ReconstructionMethod = 4 (WENO5), 8 (PPM5), or "
        "9 (MP5); got {}.\n",
        recon_method);
  }
  /* Keep p.hydro_cost_fraction unmodified so HasNonDefaultHPParams stays false for defaults. */

  if (p.enabled) {
    if (!is_rk) {
      ENZO_VFAIL(
          "UseHPRefinement = 1 requires HydroMethod = 3 (HD_RK), 4 (MHD_RK), or 6 (MHD_Li) with "
          "MHD_CT_Method in {{6, 7, 8}}; got {} (MHD_CT_Method = {}).\n",
          hydro_method, ct_method);
    }
    if (p.min_order != kOrderPC && p.min_order != kOrderPLM && p.min_order != kOrderMid) {
      ENZO_VFAIL("HPMinOrder must be 0, 1, or 2 (got {}).\n", p.min_order);
    }
    if (p.max_order != kOrderPLM && p.max_order != kOrderMid && p.max_order != kOrderHigh) {
      ENZO_VFAIL("HPMaxOrder must be 1, 2, or 4 (got {}).\n", p.max_order);
    }
    if (p.min_order > p.max_order) {
      ENZO_VFAIL("HPMinOrder ({}) cannot exceed HPMaxOrder ({}).\n", p.min_order, p.max_order);
    }
    if (p.mid_scheme != PPM && p.mid_scheme != WENO3) {
      ENZO_VFAIL("HPMidOrderScheme must be 1 (PPM) or 3 (WENO3); got {}.\n", p.mid_scheme);
    }
    if (p.high_scheme != WENO5 && p.high_scheme != PPM5 && p.high_scheme != MP5) {
      ENZO_VFAIL("HPHighOrderScheme must be 4 (WENO5), 8 (PPM5), or 9 (MP5); got {}.\n",
                 p.high_scheme);
    }
    // Enforce ordered smoothness [0, 1] and strictly positive truncation hysteresis bounds.
    if (p.smooth_threshold < Real(0.0) || p.smooth_threshold >= p.shock_threshold ||
        p.shock_threshold > Real(1.0)) {
      ENZO_VFAIL(
          "Invalid HP smoothness thresholds: require 0 <= HPSmoothThreshold ({}) < "
          "HPShockThreshold ({}) <= 1.\n",
          p.smooth_threshold, p.shock_threshold);
    }
    if (p.trunc_low_threshold <= Real(0.0) || p.trunc_low_threshold > p.trunc_high_threshold) {
      ENZO_VFAIL(
          "Invalid HP truncation thresholds: require 0 < HPTruncationLowThreshold ({}) <= "
          "HPTruncationHighThreshold ({}).\n",
          p.trunc_low_threshold, p.trunc_high_threshold);
    }
    if (p.suppress_h_min_level < 0) {
      ENZO_VFAIL("HPSuppressHMinLevel must be >= 0 (got {}).\n", p.suppress_h_min_level);
    }
    if (p.impedance_buffer_layers < 0) {
      ENZO_VFAIL("HPImpedanceBufferLayers must be >= 0 (got {}).\n", p.impedance_buffer_layers);
    }
    // Expand grid ghost depth to satisfy the highest active hp reconstruction stencil.
    const int req = required_active_ghosts(p.max_order, p, is_rk_uct ? ct_method : CT_None);
    if (number_of_ghost_zones < req) {
      number_of_ghost_zones = req;
    }
    // Promote ghost depth for standalone high-order RK reconstruction, transverse FV, or FOFC.
  } else if (high_order_recon || (is_rk && (p.use_transverse_laplacian || p.use_fofc))) {
    const int req = required_ghosts_for_recon(recon_method, p.use_transverse_laplacian, p.use_fofc,
                                              p.use_ppm_flattening);
    if (number_of_ghost_zones < req) {
      number_of_ghost_zones = req;
    }
  }
  if (is_rk_uct && ct_method == CT_FourthOrder) {
    const int ct_req = (p.use_fofc != 0) ? 5 : 4;
    if (number_of_ghost_zones < ct_req) {
      number_of_ghost_zones = ct_req;
    }
  }
}

// Write the [Hybrid hp-Refinement] parameter block to fp when HasNonDefaultHPParams(p)
// holds; no-op for default configurations. Host-only checkpoint/parameter output.
void WriteHPParams(FILE *fp, const HPRefinementParams &p) {
  if (!HasNonDefaultHPParams(p)) {
    return;
  }
  enzo::ParamSection sec(fp, "Hybrid hp-Refinement");
  sec.write("UseHPRefinement", p.enabled);
  sec.write("HPMinOrder", p.min_order);
  sec.write("HPMaxOrder", p.max_order);
  sec.write("HPMidOrderScheme", p.mid_scheme);
  sec.write("HPHighOrderScheme", p.high_scheme);
  sec.write("HPUseTransverseLaplacian", p.use_transverse_laplacian);
  sec.write("HPCharacteristicProjection", p.use_char_projection);
  sec.write("HPUseFOFC", p.use_fofc);
  sec.write("HPUseSpeciesFOFC", p.use_species_fofc);
  sec.write("HPUseShockFlattening", p.use_ppm_flattening);
  sec.write("HPUseHighOrderProlongation", p.use_high_order_prolong);
  sec.write("HPTrimActiveGhostZones", p.trim_active_ghosts);
  sec.write("HPImpedanceBufferLayers", p.impedance_buffer_layers);
  sec.write("HPSuppressHMinLevel", p.suppress_h_min_level);
  sec.write("HPShockHRefineMaxLevel", p.shock_h_refine_max_level);
  sec.write("HPShockHRefineHotMaxLevel", p.shock_h_refine_hot_max_level);
  sec.write("HPCellShockFallback", p.cell_shock_fallback);
  sec.write("HPShockHotMinTemp", p.shock_hot_min_temp);
  sec.write("HPShockHotMinVelJump", p.shock_hot_min_vel_jump);
  sec.write("HPShockHotRequireMetals", p.shock_hot_require_metals);
  sec.write("HPShockThreshold", p.shock_threshold);
  sec.write("HPSmoothThreshold", p.smooth_threshold);
  sec.write("HPSmoothQuantile", p.smooth_quantile);
  sec.write("HPTruncationHighThreshold", p.trunc_high_threshold);
  sec.write("HPTruncationLowThreshold", p.trunc_low_threshold);
  sec.write("HPHydroCostFraction", p.hydro_cost_fraction);
}

}  // namespace enzo::hp
