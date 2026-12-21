/***********************************************************************
/
/  HYBRID hp-REFINEMENT PARAMETER DEFAULTS, I/O, & VALIDATION
/
************************************************************************/

#include "HPRefinementParameters.h"

#include <cstdio>

#include "EnzoParamIO.h"
#include "ErrorExceptions.h"

namespace enzo::hp {

void SetDefaultHPParams(HPRefinementParams &p) noexcept {
  p = HPRefinementParams{};
}

bool HasNonDefaultHPParams(const HPRefinementParams &p) noexcept {
  const HPRefinementParams d{};
  return p.enabled != d.enabled || p.min_order != d.min_order || p.max_order != d.max_order ||
         p.mid_scheme != d.mid_scheme || p.high_scheme != d.high_scheme ||
         p.use_transverse_laplacian != d.use_transverse_laplacian ||
         p.use_char_projection != d.use_char_projection || p.use_fofc != d.use_fofc ||
         p.use_ppm_flattening != d.use_ppm_flattening ||
         p.use_high_order_prolong != d.use_high_order_prolong ||
         p.trim_active_ghosts != d.trim_active_ghosts ||
         p.impedance_buffer_layers != d.impedance_buffer_layers ||
         p.suppress_h_min_level != d.suppress_h_min_level ||
         p.shock_h_refine_max_level != d.shock_h_refine_max_level ||
         p.shock_threshold != d.shock_threshold || p.smooth_threshold != d.smooth_threshold ||
         p.trunc_high_threshold != d.trunc_high_threshold ||
         p.trunc_low_threshold != d.trunc_low_threshold ||
         p.hydro_cost_fraction != d.hydro_cost_fraction;
}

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
  ret += enzo::read_param(line, "HPUseShockFlattening", p.use_ppm_flattening);
  ret += enzo::read_param(line, "HPUseHighOrderProlongation", p.use_high_order_prolong);
  ret += enzo::read_param(line, "HPTrimActiveGhostZones", p.trim_active_ghosts);
  ret += enzo::read_param(line, "HPImpedanceBufferLayers", p.impedance_buffer_layers);
  ret += enzo::read_param(line, "HPSuppressHMinLevel", p.suppress_h_min_level);
  ret += enzo::read_param(line, "HPShockHRefineMaxLevel", p.shock_h_refine_max_level);
  ret += enzo::read_param(line, "HPShockThreshold", p.shock_threshold);
  ret += enzo::read_param(line, "HPSmoothThreshold", p.smooth_threshold);
  ret += enzo::read_param(line, "HPTruncationHighThreshold", p.trunc_high_threshold);
  ret += enzo::read_param(line, "HPTruncationLowThreshold", p.trunc_low_threshold);
  ret += enzo::read_param(line, "HPHydroCostFraction", p.hydro_cost_fraction);
  return ret > 0;
}

void ValidateAndNormalizeHPParams(HPRefinementParams &p, int &number_of_ghost_zones,
                                  int hydro_method, int recon_method) {
  const bool is_rk = (hydro_method == HD_RK || hydro_method == MHD_RK);
  const bool high_order_recon =
      is_rk && (recon_method == WENO3 || recon_method == WENO5 || recon_method == PPM5);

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
  if (p.use_ppm_flattening != 0 && p.use_ppm_flattening != 1) {
    ENZO_VFAIL("HPUseShockFlattening must be 0 or 1 (got {}).\n", p.use_ppm_flattening);
  }
  if (p.use_high_order_prolong != 0 && p.use_high_order_prolong != 1) {
    ENZO_VFAIL("HPUseHighOrderProlongation must be 0 or 1 (got {}).\n", p.use_high_order_prolong);
  }
  if (p.trim_active_ghosts != 0 && p.trim_active_ghosts != 1) {
    ENZO_VFAIL("HPTrimActiveGhostZones must be 0 or 1 (got {}).\n", p.trim_active_ghosts);
  }
  if (p.enabled != 0 && p.enabled != 1) {
    ENZO_VFAIL("UseHPRefinement must be 0 or 1 (got {}).\n", p.enabled);
  }
  if (p.hydro_cost_fraction > Real(1.0)) {
    ENZO_VFAIL("HPHydroCostFraction must be <= 1.0 (got {}).\n", p.hydro_cost_fraction);
  }
  if (p.use_transverse_laplacian != 0 && is_rk && recon_method != WENO5 && recon_method != PPM5 &&
      !p.enabled) {
    ENZO_VFAIL(
        "HPUseTransverseLaplacian = 1 requires ReconstructionMethod = 4 (WENO5) or 8 (PPM5); "
        "got {}.\n",
        recon_method);
  }
  /* Keep p.hydro_cost_fraction unmodified so HasNonDefaultHPParams stays false for defaults. */

  if (p.enabled) {
    if (!is_rk) {
      ENZO_VFAIL("UseHPRefinement = 1 requires HydroMethod = 3 (HD_RK) or 4 (MHD_RK); got {}.\n",
                 hydro_method);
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
    if (p.high_scheme != WENO5 && p.high_scheme != PPM5) {
      ENZO_VFAIL("HPHighOrderScheme must be 4 (WENO5) or 8 (PPM5); got {}.\n", p.high_scheme);
    }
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
    const int req = required_active_ghosts(p.max_order, p);
    if (number_of_ghost_zones < req) {
      number_of_ghost_zones = req;
    }
  } else if (high_order_recon || (is_rk && (p.use_transverse_laplacian || p.use_fofc))) {
    const int req = required_ghosts_for_recon(recon_method, p.use_transverse_laplacian, p.use_fofc,
                                              p.use_ppm_flattening);
    if (number_of_ghost_zones < req) {
      number_of_ghost_zones = req;
    }
  }
}

void WriteHPParams(FILE *fp, const HPRefinementParams &p) {
  if (!HasNonDefaultHPParams(p)) {
    return;
  }
  enzo::write_param(fp, "UseHPRefinement", p.enabled);
  enzo::write_param(fp, "HPMinOrder", p.min_order);
  enzo::write_param(fp, "HPMaxOrder", p.max_order);
  enzo::write_param(fp, "HPMidOrderScheme", p.mid_scheme);
  enzo::write_param(fp, "HPHighOrderScheme", p.high_scheme);
  enzo::write_param(fp, "HPUseTransverseLaplacian", p.use_transverse_laplacian);
  enzo::write_param(fp, "HPCharacteristicProjection", p.use_char_projection);
  enzo::write_param(fp, "HPUseFOFC", p.use_fofc);
  enzo::write_param(fp, "HPUseShockFlattening", p.use_ppm_flattening);
  enzo::write_param(fp, "HPUseHighOrderProlongation", p.use_high_order_prolong);
  enzo::write_param(fp, "HPTrimActiveGhostZones", p.trim_active_ghosts);
  enzo::write_param(fp, "HPImpedanceBufferLayers", p.impedance_buffer_layers);
  enzo::write_param(fp, "HPSuppressHMinLevel", p.suppress_h_min_level);
  enzo::write_param(fp, "HPShockHRefineMaxLevel", p.shock_h_refine_max_level);
  enzo::write_param(fp, "HPShockThreshold", p.shock_threshold);
  enzo::write_param(fp, "HPSmoothThreshold", p.smooth_threshold);
  enzo::write_param(fp, "HPTruncationHighThreshold", p.trunc_high_threshold);
  enzo::write_param(fp, "HPTruncationLowThreshold", p.trunc_low_threshold);
  enzo::write_param(fp, "HPHydroCostFraction", p.hydro_cost_fraction);
}

}  // namespace enzo::hp
