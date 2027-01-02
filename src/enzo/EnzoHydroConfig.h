/***********************************************************************
/
/  CANONICAL HYDRO/MHD SOLVER PREDICATES, VALIDATOR, & DEPRECATIONS
/
/  PURPOSE:
/    Centralizes Enzo 4.0 hydro/MHD predicates, stateless core equation
/    counts, table-driven solver-capability validation, and version-gated
/    deprecated-parameter tracking without pulling global_data.h.
/
************************************************************************/

#ifndef ENZO_HYDRO_CONFIG_H_
#define ENZO_HYDRO_CONFIG_H_

#include <cstdio>
#include <string>
#include <vector>

#include "macros_and_parameters.h"
#include "EnzoFormat.h"
#include "EnzoParamIO.h"
#include "EnzoTarget.h"
#include "ErrorExceptions.h"
#include "typedefs.h"

namespace enzo::hydro {

ENZO_BEGIN_DECLARE_TARGET

inline constexpr bool is_active(hydro_method hm) noexcept {
  return hm != NoHydro && hm != HydroMethodUndefined;
}

inline constexpr bool is_rk(hydro_method hm) noexcept {
  return hm == HD_RK || hm == MHD_RK;
}

inline constexpr bool is_mhd(hydro_method hm) noexcept {
  return hm == MHD_RK || hm == MHD_Li;
}

inline constexpr bool is_mhd_ct(hydro_method hm) noexcept {
  return hm == MHD_Li;
}

inline constexpr bool is_rk_uct_ct_method(int ct_method) noexcept {
  return ct_method == CT_UCT_HLL || ct_method == CT_UCT_HLLD || ct_method == CT_FourthOrder;
}

inline constexpr bool is_rk_uct_mhd(int hm, int ct_method) noexcept {
  return is_mhd_ct(static_cast<hydro_method>(hm)) && is_rk_uct_ct_method(ct_method);
}

inline constexpr bool is_zeus(hydro_method hm) noexcept {
  return hm == Zeus_Hydro;
}

inline constexpr bool is_ppm_de(hydro_method hm) noexcept {
  return hm == PPM_DirectEuler;
}

/* Stateless replacement for retired NEQ_HYDRO (5) / NEQ_MHD (9) globals. */
inline constexpr int core_conserved_field_count(hydro_method hm, bool dual_energy = false,
                                                bool cr_model = false) noexcept {
  const int base = is_mhd(hm) ? 9 : 5;
  return base + (dual_energy ? 1 : 0) + (cr_model ? 1 : 0);
}

inline constexpr int expected_velocity_count(hydro_method hm, int top_grid_rank,
                                             bool force_3_vel = false) noexcept {
  return (is_mhd(hm) || force_3_vel) ? 3 : top_grid_rank;
}

ENZO_END_DECLARE_TARGET

struct SolverConfigInput {
  hydro_method hydro = PPM_DirectEuler;
  enum_type recon = PPM;
  enum_type riemann = TwoShock;
  enum_type coordinate = Cartesian;
  int time_stepping = 2;
  interpolation_type interp = SecondOrderA;
  int cr_model = 0;
  int dual_energy = 0;
  int ct_method = CT_Athena_LF;
  int mhd_ct_use_specific_energy = 1;
  int use_adaptive_boris = 0;
  Real adaptive_boris_speed_floor_kms = Real(1000.0);
};

struct SolverValidationResult {
  bool ok = true;
  std::string message;
};

/* Table-driven startup validator distinguishing Implemented, ReservedHigherOrder,
   and Incompatible solver configurations instead of silent fallthroughs. */
inline SolverValidationResult ValidateSolverConfig(const SolverConfigInput &cfg) {
  auto fail = [](const std::string &msg) {
    SolverValidationResult r;
    r.ok = false;
    r.message = msg;
    return r;
  };

  if (cfg.hydro < PPM_DirectEuler || cfg.hydro > MHD_Li) {
    return fail(enzo::format("Invalid HydroMethod = {} (valid range: 0..6).\n", cfg.hydro));
  }

  /* Reserved higher-order Riemann solver ID (future). */
  if (cfg.riemann == Roe) {
    return fail(
        "RiemannSolver = 7 (Roe) is reserved for upcoming higher-order solvers and is not yet "
        "implemented.\n");
  }
  /* FourthOrderPPM5 (6) and FifthOrderWENOZ (7) are unlocked in PR 6B. */

  if (!is_active(cfg.hydro)) {
    return {};
  }

  // PPM_DirectEuler supports Cartesian coordinates with PPM recon and HLL/HLLC/TwoShock.
  if (is_ppm_de(cfg.hydro)) {
    if (cfg.time_stepping < 1 || cfg.time_stepping > 3) {
      return fail(
          enzo::format("Invalid TimeStepping = {} for PPM_DirectEuler (HydroMethod = 0); "
                       "TimeStepping = 4 (SSP-RK(5,4)) requires an RK hydro/MHD solver.\n",
                       cfg.time_stepping));
    }
    if (cfg.coordinate != Cartesian) {
      return fail(
          enzo::format("Coordinate = {} is not supported by PPM_DirectEuler (HydroMethod = 0); "
                       "use Coordinate = 0 (Cartesian) or switch to HD_RK/MHD_RK.\n",
                       cfg.coordinate));
    }
    if (cfg.recon != PPM) {
      return fail(
          enzo::format("ReconstructionMethod = {} is not supported by PPM_DirectEuler "
                       "(HydroMethod = 0); use ReconstructionMethod = 1 (PPM).\n",
                       cfg.recon));
    }
    if (cfg.riemann != HLL && cfg.riemann != HLLC && cfg.riemann != TwoShock) {
      return fail(
          enzo::format("RiemannSolver = {} is not supported by PPM_DirectEuler "
                       "(HydroMethod = 0); valid values: 1 (HLL), 4 (HLLC), 5 (TwoShock).\n",
                       cfg.riemann));
    }
  } else if (is_zeus(cfg.hydro)) {
    if (cfg.time_stepping < 1 || cfg.time_stepping > 3) {
      return fail(
          enzo::format("Invalid TimeStepping = {} for Zeus_Hydro (HydroMethod = 2); "
                       "TimeStepping = 4 (SSP-RK(5,4)) requires an RK hydro/MHD solver.\n",
                       cfg.time_stepping));
    }
    // HD_RK supports 1-5 stage RK stepping (TimeStepping 1..4) with HLL/LLF/HLLC and
    // PLM/PPM/WENO3/WENO5/ZERO/PPM5/MP5.
  } else if (cfg.hydro == HD_RK) {
    if (cfg.time_stepping != 1 && cfg.time_stepping != 2 && cfg.time_stepping != 3 &&
        cfg.time_stepping != 4) {
      return fail(enzo::format("Invalid TimeStepping = {} for HD_RK (valid: 1, 2, 3, or 4).\n",
                               cfg.time_stepping));
    }
    if (cfg.recon != PLM && cfg.recon != PPM && cfg.recon != WENO3 && cfg.recon != WENO5 &&
        cfg.recon != ZERO && cfg.recon != PPM5 && cfg.recon != MP5) {
      return fail(
          enzo::format("ReconstructionMethod = {} is not supported by HD_RK (HydroMethod = 3); "
                       "valid values: 0 (PLM), 1 (PPM), 3 (WENO3), 4 (WENO5), 5 (ZERO), "
                       "8 (PPM5), 9 (MP5).\n",
                       cfg.recon));
    }
    if (cfg.riemann != HLL && cfg.riemann != LLF && cfg.riemann != HLLC) {
      return fail(
          enzo::format("RiemannSolver = {} is not supported by HD_RK (HydroMethod = 3); "
                       "valid values: 1 (HLL), 3 (LLF), 4 (HLLC).\n",
                       cfg.riemann));
    }
    // MHD_RK replaces HLLC with HLLD and requires DualEnergyFormalism when CRModel is enabled.
  } else if (cfg.hydro == MHD_RK) {
    if (cfg.time_stepping != 1 && cfg.time_stepping != 2 && cfg.time_stepping != 3 &&
        cfg.time_stepping != 4) {
      return fail(enzo::format("Invalid TimeStepping = {} for MHD_RK (valid: 1, 2, 3, or 4).\n",
                               cfg.time_stepping));
    }
    if (cfg.recon != PLM && cfg.recon != PPM && cfg.recon != WENO3 && cfg.recon != WENO5 &&
        cfg.recon != ZERO && cfg.recon != PPM5 && cfg.recon != MP5) {
      return fail(
          enzo::format("ReconstructionMethod = {} is not supported by MHD_RK (HydroMethod = 4); "
                       "valid values: 0 (PLM), 1 (PPM), 3 (WENO3), 4 (WENO5), 5 (ZERO), "
                       "8 (PPM5), 9 (MP5).\n",
                       cfg.recon));
    }
    if (cfg.riemann != HLL && cfg.riemann != LLF && cfg.riemann != HLLD) {
      return fail(
          enzo::format("RiemannSolver = {} is not supported by MHD_RK (HydroMethod = 4); "
                       "valid values: 1 (HLL), 3 (LLF), 6 (HLLD).\n",
                       cfg.riemann));
    }
    if (cfg.cr_model == 1 && cfg.dual_energy == 0) {
      return fail(
          "CR physics can only be used with HydroMethod = 4 (MHD_RK) if "
          "DualEnergyFormalism is turned on!\n");
    }
    // MHD_Li (constrained transport) requires Cartesian coordinates. Legacy CT methods (0..4)
    // accept PLM/ZERO/Hancock; RK UCT CT methods (6..8) accept the full RK reconstruction set.
  } else if (is_mhd_ct(cfg.hydro)) {
    if (cfg.coordinate != Cartesian) {
      return fail(
          enzo::format("Coordinate = {} is not supported by MHD_Li (HydroMethod = 6); "
                       "use Coordinate = 0 (Cartesian).\n",
                       cfg.coordinate));
    }
    if (cfg.ct_method == CT_SG07) {
      return fail("MHD_CT_Method = 5 (CT_SG07) is reserved and not yet implemented.\n");
    }
    if (is_rk_uct_ct_method(cfg.ct_method)) {
      if (cfg.mhd_ct_use_specific_energy == 0) {
        return fail(enzo::format("MHD_CT_Method = {} requires MHDCTUseSpecificEnergy = 1.\n",
                                 cfg.ct_method));
      }
      if (cfg.time_stepping != 1 && cfg.time_stepping != 2 && cfg.time_stepping != 3 &&
          cfg.time_stepping != 4) {
        return fail(
            enzo::format("Invalid TimeStepping = {} for MHD_Li with MHD_CT_Method = {} "
                         "(valid: 1, 2, 3, or 4).\n",
                         cfg.time_stepping, cfg.ct_method));
      }
      if (cfg.recon != ZERO && cfg.recon != PLM && cfg.recon != PPM && cfg.recon != WENO3 &&
          cfg.recon != WENO5 && cfg.recon != PPM5 && cfg.recon != MP5) {
        return fail(
            enzo::format("ReconstructionMethod = {} is not supported by MHD_Li with "
                         "MHD_CT_Method = {}; valid values: 0 (PLM), 1 (PPM), 3 (WENO3), "
                         "4 (WENO5), 5 (ZERO), 8 (PPM5), 9 (MP5).\n",
                         cfg.recon, cfg.ct_method));
      }
      // Validate Riemann solver compatibility with the selected RK-UCT CT method.
      if (cfg.ct_method == CT_UCT_HLL && cfg.riemann != HLL && cfg.riemann != LLF) {
        return fail(
            enzo::format("RiemannSolver = {} is not supported by MHD_Li with MHD_CT_Method = 6 "
                         "(CT_UCT_HLL); valid values: 1 (HLL), 3 (LLF).\n",
                         cfg.riemann));
      }
      if (cfg.ct_method == CT_UCT_HLLD && cfg.riemann != HLLD) {
        return fail(
            enzo::format("RiemannSolver = {} is not supported by MHD_Li with MHD_CT_Method = 7 "
                         "(CT_UCT_HLLD); valid value: 6 (HLLD).\n",
                         cfg.riemann));
      }
      if (cfg.ct_method == CT_FourthOrder && cfg.riemann != HLL && cfg.riemann != LLF &&
          cfg.riemann != HLLD) {
        return fail(
            enzo::format("RiemannSolver = {} is not supported by MHD_Li with MHD_CT_Method = 8 "
                         "(CT_FourthOrder); valid values: 1 (HLL), 3 (LLF), 6 (HLLD).\n",
                         cfg.riemann));
      }
      // Legacy CT methods (0..4) accept only PLM/ZERO/Hancock reconstructions.
    } else if (cfg.ct_method < CT_None || cfg.ct_method > CT_Biermann) {
      return fail(
          enzo::format("Invalid MHD_CT_Method = {} (valid: 0..4 or 6..8).\n", cfg.ct_method));
    } else {
      if (cfg.time_stepping < 1 || cfg.time_stepping > 3) {
        return fail(
            enzo::format("Invalid TimeStepping = {} for legacy MHD_Li (HydroMethod = 6, "
                         "MHD_CT_Method = {}); TimeStepping = 4 (SSP-RK(5,4)) requires "
                         "MHD_CT_Method in {{6, 7, 8}}.\n",
                         cfg.time_stepping, cfg.ct_method));
      }
      if (cfg.recon != PLM && cfg.recon != ZERO && cfg.recon != Hancock) {
        return fail(
            enzo::format("ReconstructionMethod = {} is not supported by legacy MHD_Li "
                         "(HydroMethod = 6, MHD_CT_Method = {}); valid values: 0 (PLM), 5 (ZERO), "
                         "6 (Hancock).\n",
                         cfg.recon, cfg.ct_method));
      }
      if (cfg.riemann != HLL && cfg.riemann != LLF && cfg.riemann != HLLC &&
          cfg.riemann != TwoShock && cfg.riemann != HLLD) {
        return fail(
            enzo::format("RiemannSolver = {} is not supported by MHD_Li (HydroMethod = 6); "
                         "valid values: 1 (HLL), 3 (LLF), 4 (HLLC), 5 (TwoShock), 6 (HLLD).\n",
                         cfg.riemann));
      }
    }
  }

  if (cfg.use_adaptive_boris != 0 && cfg.use_adaptive_boris != 1) {
    return fail(enzo::format("UseAdaptiveBoris must be 0 or 1; got {}.\n", cfg.use_adaptive_boris));
  }
  if (cfg.use_adaptive_boris == 1) {
    if (cfg.hydro != MHD_RK && !is_rk_uct_mhd(cfg.hydro, cfg.ct_method)) {
      return fail(enzo::format(
          "UseAdaptiveBoris = 1 requires HydroMethod = 4 (MHD_RK) or HydroMethod = 6 (MHD_Li) "
          "with MHD_CT_Method in {{6, 7, 8}} (RK-UCT); got HydroMethod = {}, MHD_CT_Method = {}.\n",
          cfg.hydro, cfg.ct_method));
    }
    if (!(cfg.adaptive_boris_speed_floor_kms > Real(0.0) &&
          enzo::is_finite_bits(cfg.adaptive_boris_speed_floor_kms))) {
      return fail(enzo::format(
          "AdaptiveBorisSpeedFloorKmS must be finite and > 0 when UseAdaptiveBoris = 1; got {}.\n",
          cfg.adaptive_boris_speed_floor_kms));
    }
  }

  return {};
}

enum class DeprecatedParamId : int {
  kUseHydro = 0,
  kUseMHD,
  kUseMHDCT,
  kSmallRho,
  kSmallT,
  kEquationOfState,
  kEOSSoundSpeed,
  kUseConstantAcceleration,
  kConstantAcceleration,
  kUseFloor,
  kMaximumAlvenSpeed,
  kSmallP,
  kSmallEint,
  kTinyPressure,
  kPositiveReconstruction,
  kMixSpeciesAndColors,
  kReconstructionMethod7,
  kHydroMethodLegacyNoHydro,
  kMHDCTLegacyProblemType100,
  kPopIIISupernovaMustRefine,
  kPopIIISupernovaMustRefineResolution,
  kDtHistoryDump,
  kTimeLastHistoryDump,
  kCycleSkipHistoryDump,
  kCycleLastHistoryDump,
  kHistoryDumpNumber,
  kHistoryDumpName,
  kHistoryDumpDir,
  kClusterSMBHJetVelocity,
  kClusterSMBHFastJetRadius,
  kClusterSMBHFastJetVelocity,
  kStageInput,
  kLocalPath,
  kGlobalPath,
  kEvolveCoolingRefineRegion,
  kExternalBoundaryIO,
  kExternalGravityOrientation,
  kMBHMinimumMass,
  kMoveParticlesBetweenSiblings,
  kRadiativeTransferPropagationDistance,
  kSmartStarFeedbackEnergyCoupling,
  kSmartStarFeedbackJetsThresholdMass,
  kStartDensityOutputs,
  kStopSteps,
  kTracerParticleDumpDir,
  kDatabaseLocation,
  kMemoryLimit,
  kAngularVelocity,
  kVelocityGradient,
  kExtractFieldsOnly,
  kOutputGriddedStarParticle,
  kCount
};

struct DeprecatedParamInfo {
  DeprecatedParamId id;
  const char *name;
  const char *reason;
};

inline constexpr DeprecatedParamInfo kDeprecatedParamTable[] = {
    {DeprecatedParamId::kUseHydro, "UseHydro",
     "Redundant with HydroMethod (use HydroMethod = 5 [NoHydro] to disable hydrodynamics)."},
    {DeprecatedParamId::kUseMHD, "UseMHD",
     "Redundant with HydroMethod (magnetic-field evolution is selected directly by "
     "HydroMethod = 4 [MHD_RK] or 6 [MHD_Li])."},
    {DeprecatedParamId::kUseMHDCT, "UseMHDCT",
     "Redundant with HydroMethod (constrained transport is selected directly by "
     "HydroMethod = 6 [MHD_Li])."},
    {DeprecatedParamId::kSmallRho, "SmallRho",
     "Renamed to DensityFloor for clearer, self-describing floor configuration across all "
     "hydro/MHD solvers."},
    {DeprecatedParamId::kSmallT, "SmallT",
     "Renamed to TemperatureFloor for clearer, self-describing thermal-floor configuration "
     "across all hydro/MHD solvers."},
    {DeprecatedParamId::kEquationOfState, "EquationOfState",
     "Consolidated into EOSType (use EOSType = 3 for isothermal gas across all hydro/MHD "
     "solvers)."},
    {DeprecatedParamId::kEOSSoundSpeed, "EOSSoundSpeed",
     "Consolidated into IsothermalSoundSpeed as the single canonical sound-speed parameter "
     "for isothermal and barotropic EOSType models."},
    {DeprecatedParamId::kUseConstantAcceleration, "UseConstantAcceleration",
     "Consolidated into UniformGravity, which now supports 3D constant acceleration across "
     "all solvers and particles."},
    {DeprecatedParamId::kConstantAcceleration, "ConstantAcceleration",
     "Consolidated into 3-vector UniformGravityConstant = gx gy gz (fixing duplicate RK/PPM "
     "gravity specification)."},
    {DeprecatedParamId::kUseFloor, "UseFloor",
     "Removed because capping Alfven speed via artificial mass injection (Grid_SetFloor.C) "
     "violates mass and momentum conservation and suppresses physical MHD dynamics."},
    {DeprecatedParamId::kMaximumAlvenSpeed, "MaximumAlvenSpeed",
     "Removed alongside UseFloor because artificially injecting density to suppress "
     "Alfven-speed spikes corrupts conservation and physical MHD evolution."},
    {DeprecatedParamId::kSmallP, "SmallP",
     "Removed because pressure flooring is uniquely and consistently determined by "
     "DensityFloor and TemperatureFloor through the equation of state."},
    {DeprecatedParamId::kSmallEint, "SmallEint",
     "Removed because it was an unused internal floor cache redundant with TemperatureFloor."},
    {DeprecatedParamId::kTinyPressure, "tiny_pressure",
     "Removed because it was a dead MHD-CT parameter with zero active solver references "
     "(superseded by DensityFloor / TemperatureFloor)."},
    {DeprecatedParamId::kPositiveReconstruction, "PositiveReconstruction",
     "Removed because positive-definite MUSCL reconstruction was never completed in Enzo's "
     "RK solvers (superseded by RiemannSolverFallback)."},
    {DeprecatedParamId::kMixSpeciesAndColors, "MixSpeciesAndColors",
     "Removed because species and passive color advection/renormalization is handled "
     "automatically without a user toggle (0 active call sites)."},
    {DeprecatedParamId::kReconstructionMethod7, "ReconstructionMethod = 7",
     "Undocumented MHD_Li integer value 7 was redundant with typedefs.h ZERO = 5 "
     "(piecewise-constant reconstruction)."},
    {DeprecatedParamId::kHydroMethodLegacyNoHydro, "HydroMethod = -1",
     "Legacy sentinel replaced by HydroMethod = 5 (NoHydro) to disable hydrodynamics."},
    {DeprecatedParamId::kMHDCTLegacyProblemType100, "ProblemType = 100 (MHD-CT)",
     "Legacy MHD-CT blast problem number collided with StarMakerTestInitialize; remapped to "
     "ProblemType = 500."},
    {DeprecatedParamId::kPopIIISupernovaMustRefine, "PopIIISupernovaMustRefine",
     "Removed because pre-supernova particle-type juggling and global metallicity floor "
     "refinement are superseded by slope refinement (CellFlaggingMethod = 1) and hp-refinement."},
    {DeprecatedParamId::kPopIIISupernovaMustRefineResolution, "PopIIISupernovaMustRefineResolution",
     "Removed alongside PopIIISupernovaMustRefine (superseded by slope refinement and "
     "hp-refinement)."},
    {DeprecatedParamId::kDtHistoryDump, "dtHistoryDump",
     "Removed because time-interval history dumps were never implemented in Enzo."},
    {DeprecatedParamId::kTimeLastHistoryDump, "TimeLastHistoryDump",
     "Removed because the history-dump timestamp tracker was never implemented in Enzo."},
    {DeprecatedParamId::kCycleSkipHistoryDump, "CycleSkipHistoryDump",
     "Removed because cycle-interval history dumps were never implemented in Enzo."},
    {DeprecatedParamId::kCycleLastHistoryDump, "CycleLastHistoryDump",
     "Removed because the history-dump cycle tracker was never implemented in Enzo."},
    {DeprecatedParamId::kHistoryDumpNumber, "HistoryDumpNumber",
     "Removed because the history-dump sequence counter was never implemented in Enzo."},
    {DeprecatedParamId::kHistoryDumpName, "HistoryDumpName",
     "Removed because the history-dump file basename was never implemented in Enzo."},
    {DeprecatedParamId::kHistoryDumpDir, "HistoryDumpDir",
     "Removed because the history-dump directory prefix was never implemented in Enzo."},
    {DeprecatedParamId::kClusterSMBHJetVelocity, "ClusterSMBHJetVelocity",
     "Removed because Grid::ClusterSMBHFeedback computes jet velocity dynamically from "
     "ClusterSMBHJetEdot and ClusterSMBHKineticFraction (0 active references)."},
    {DeprecatedParamId::kClusterSMBHFastJetRadius, "ClusterSMBHFastJetRadius",
     "Removed because ClusterSMBHFastJetRadius had 0 active references in ClusterSMBH feedback."},
    {DeprecatedParamId::kClusterSMBHFastJetVelocity, "ClusterSMBHFastJetVelocity",
     "Removed because ClusterSMBHFastJetVelocity had 0 active references in ClusterSMBH feedback."},
    {DeprecatedParamId::kStageInput, "StageInput",
     "Removed because legacy HPC input staging was never wired into Enzo (0 active references)."},
    {DeprecatedParamId::kLocalPath, "LocalPath",
     "Removed because legacy local-disk staging path LocalPath had 0 active references."},
    {DeprecatedParamId::kGlobalPath, "GlobalPath",
     "Removed because legacy global-disk staging path GlobalPath had 0 active references."},
    {DeprecatedParamId::kEvolveCoolingRefineRegion, "EvolveCoolingRefineRegion",
     "Removed because evolving cooling refine regions are activated directly by setting "
     "CoolingRefineRegionFile (0 active references)."},
    {DeprecatedParamId::kExternalBoundaryIO, "ExternalBoundaryIO",
     "Removed because out-of-core external boundary I/O is controlled by ExternalBoundaryTypeIO, "
     "ExternalBoundaryValueIO, and SimpleConstantBoundary (0 active reads)."},
    {DeprecatedParamId::kExternalGravityOrientation, "ExternalGravityOrientation",
     "Removed because it was never defaulted or read by any external gravity potential."},
    {DeprecatedParamId::kMBHMinimumMass, "MBHMinimumMass",
     "Removed because mbh_maker does not reference it (0 active references)."},
    {DeprecatedParamId::kMoveParticlesBetweenSiblings, "MoveParticlesBetweenSiblings",
     "Removed because Enzo 4.0 rank-particle rebinning manages particle migration unconditionally "
     "(0 active references)."},
    {DeprecatedParamId::kRadiativeTransferPropagationDistance,
     "RadiativeTransferPropagationDistance",
     "Removed because photon propagation is controlled by "
     "RadiativeTransferPropagationSpeedFraction "
     "and RadiativeTransferRayMaximumLength (0 active references)."},
    {DeprecatedParamId::kSmartStarFeedbackEnergyCoupling, "SmartStarFeedbackEnergyCoupling",
     "Removed because SmartStar feedback routines do not reference it (0 active references)."},
    {DeprecatedParamId::kSmartStarFeedbackJetsThresholdMass, "SmartStarFeedbackJetsThresholdMass",
     "Removed because SmartStar jet feedback routines do not reference it (0 active references)."},
    {DeprecatedParamId::kStartDensityOutputs, "StartDensityOutputs",
     "Removed because density-triggered outputs use CurrentDensityOutput and "
     "IncrementDensityOutput (0 active references)."},
    {DeprecatedParamId::kStopSteps, "StopSteps",
     "Removed because legacy heap-fragmentation step stopping had 0 active references "
     "(use StopCycle instead)."},
    {DeprecatedParamId::kTracerParticleDumpDir, "TracerParticleDumpDir",
     "Removed because WriteTracerParticleData uses TracerParticleDumpName directly "
     "(0 active references)."},
    {DeprecatedParamId::kDatabaseLocation, "DatabaseLocation",
     "Removed because legacy SQLite output database support (USE_SQLITE) is retired in Enzo 4.0."},
    {DeprecatedParamId::kMemoryLimit, "MemoryLimit",
     "Removed because legacy MEM_TRACE memory-limit halting is retired in Enzo 4.0."},
    {DeprecatedParamId::kAngularVelocity, "AngularVelocity",
     "Renamed to ShearingBoxAngularVelocity to scope shearing-box rotation parameters explicitly."},
    {DeprecatedParamId::kVelocityGradient, "VelocityGradient",
     "Renamed to ShearingBoxVelocityGradient to scope shearing-box shear parameters explicitly."},
    {DeprecatedParamId::kExtractFieldsOnly, "ExtractFieldsOnly",
     "Removed alongside legacy CLI extraction mode ('enzo -x' / ExtractSection)."},
    {DeprecatedParamId::kOutputGriddedStarParticle, "OutputGriddedStarParticle",
     "Removed alongside legacy unpacked Grid_WriteGrid paths "
     "(InterpolateStarParticlesToGrid retired in Enzo 4.0)."},
};

inline constexpr const DeprecatedParamInfo &deprecated_param_info(DeprecatedParamId id) noexcept {
  return kDeprecatedParamTable[static_cast<int>(id)];
}

// Word-wraps body into newline-terminated lines prefixed by indent, keeping each output line
// within width columns (splitting overlong single tokens forward only when no space fits).
inline std::string wrap_indented(const std::string &body, std::size_t width = 100,
                                 const char *indent = "  ") {
  const std::string ind(indent != nullptr ? indent : "");
  const std::size_t max_chars = (width > ind.size()) ? (width - ind.size()) : 1;
  std::string out;
  std::size_t pos = 0;
  const std::size_t n = body.size();
  while (pos < n) {
    while (pos < n && body[pos] == ' ') {
      ++pos;
    }
    if (pos >= n) {
      break;
    }
    if (body[pos] == '\n') {
      out += '\n';
      ++pos;
      continue;
    }
    std::size_t line_end = body.find('\n', pos);
    if (line_end == std::string::npos) {
      line_end = n;
    }
    if (line_end - pos <= max_chars) {
      out += ind;
      out.append(body, pos, line_end - pos);
      out += '\n';
      pos = (line_end < n) ? line_end + 1 : n;
      continue;
    }
    // Prefer the last space within max_chars; if none precedes it, break at the next space.
    std::size_t brk = body.rfind(' ', pos + max_chars);
    if (brk == std::string::npos || brk <= pos) {
      brk = body.find(' ', pos + max_chars);
      if (brk == std::string::npos || brk > line_end) {
        brk = line_end;
      }
    }
    out += ind;
    out.append(body, pos, brk - pos);
    out += '\n';
    pos = (brk == line_end && line_end < n) ? (line_end + 1) : brk;
  }
  return out;
}

class DeprecationTracker {
 public:
  void record(DeprecatedParamId id) {
    const int idx = static_cast<int>(id);
    if (idx >= 0 && idx < static_cast<int>(DeprecatedParamId::kCount) && !seen_[idx]) {
      seen_[idx] = true;
      order_.push_back(id);
    }
  }

  bool empty() const noexcept { return order_.empty(); }
  std::size_t count() const noexcept { return order_.size(); }

  /* Evaluates collected deprecated parameters once FileVersionNumber is known at EOF:
     - <= 2.6 (or omitted): accepts and prints unique per-parameter warning (removed in 4.1).
     - >= 4.1: fails with ENZO_VFAIL listing the unsupported parameters. */
  void finalize(double file_version, bool print_warnings, FILE *out = stderr) const {
    if (order_.empty()) {
      return;
    }
    if (file_version >= 4.099) {
      std::string msg = enzo::format(
          "Unsupported deprecated parameter(s) for VersionNumber = {:.1f} "
          "(removed in Enzo 4.1):\n",
          file_version);
      for (DeprecatedParamId id : order_) {
        const auto &info = deprecated_param_info(id);
        msg += enzo::format("  - {}: {}\n", info.name, info.reason);
      }
      ENZO_VFAIL("{}", msg);
    }
    if (print_warnings && out != nullptr) {
      for (DeprecatedParamId id : order_) {
        const auto &info = deprecated_param_info(id);
        enzo::print(out, "Warning: Deprecated parameter '{}' (file VersionNumber = {:.1f}):\n",
                    info.name, file_version);
        const std::string body = std::string(info.reason) +
                                 " This parameter will not be supported starting with Enzo "
                                 "version 4.1.";
        enzo::print(out, "{}", wrap_indented(body));
      }
    }
  }

 private:
  bool seen_[static_cast<int>(DeprecatedParamId::kCount)] = {};
  std::vector<DeprecatedParamId> order_;
};

/* ---------- High-Order Riemann & Accuracy Solver Parameters ---------- */

/* Single-point POD configuration for opt-in all-speed / carbuncle-guarded RK Riemann
   solvers (PR 2), conservative / well-balanced RK gravity (PR 4), and SSP-RK(5,4) gravity /
   high-order AMR subcycle temporal interpolation (PR 6). All fields default to off so legacy
   decks remain bit-exact. */
struct HighOrderSolverParams {
  int riemann_low_mach_fix = 0;              /* RiemannLowMachFix: 0=off, 1=Galilean, 2=lab-frame */
  Real riemann_low_mach_ceiling = Real(0.3); /* RiemannLowMachCeiling in (0, 1] */
  int riemann_carbuncle_fix = 0;             /* RiemannCarbuncleFix: 0=off, 1=multidim HLL blend */
  int conservative_grav_energy = 0;          /* ConservativeGravityEnergyFlux: 0=off, 1=Mullen+21 */
  int well_balanced_gravity = 0; /* WellBalancedGravity: 0=off, 1=Kappeli & Mishra 2016 */
  int rk4_gravity_per_stage = 0; /* RK4GravityPerStage: 0=2-solve predictor/interp, 1=per-stage */
  int amr_high_order_time_interp = 0; /* AMRHighOrderTimeInterp: 0=linear, 1=dense Hermite */
};

// Return true if any field in p differs from default HighOrderSolverParams values; used by
// WriteHighOrderSolverParams to omit the parameter section when all defaults hold.
inline bool HasNonDefaultHighOrderParams(const HighOrderSolverParams &p) noexcept {
  const HighOrderSolverParams d{};
  return p.riemann_low_mach_fix != d.riemann_low_mach_fix ||
         p.riemann_low_mach_ceiling != d.riemann_low_mach_ceiling ||
         p.riemann_carbuncle_fix != d.riemann_carbuncle_fix ||
         p.conservative_grav_energy != d.conservative_grav_energy ||
         p.well_balanced_gravity != d.well_balanced_gravity ||
         p.rk4_gravity_per_stage != d.rk4_gravity_per_stage ||
         p.amr_high_order_time_interp != d.amr_high_order_time_interp;
}

// Parse a single parameter-file line for RiemannLowMach*, RiemannCarbuncleFix,
// Conservative/WellBalanced gravity, RK4GravityPerStage, and AMRHighOrderTimeInterp keys into p.
// Returns true if at least one key matched.
inline bool ReadHighOrderSolverParamLine(const char *line, HighOrderSolverParams &p) {
  int ret = 0;
  ret += enzo::read_param(line, "RiemannLowMachFix", p.riemann_low_mach_fix);
  ret += enzo::read_param(line, "RiemannLowMachCeiling", p.riemann_low_mach_ceiling);
  ret += enzo::read_param(line, "RiemannCarbuncleFix", p.riemann_carbuncle_fix);
  ret += enzo::read_param(line, "ConservativeGravityEnergyFlux", p.conservative_grav_energy);
  ret += enzo::read_param(line, "WellBalancedGravity", p.well_balanced_gravity);
  ret += enzo::read_param(line, "RK4GravityPerStage", p.rk4_gravity_per_stage);
  ret += enzo::read_param(line, "AMRHighOrderTimeInterp", p.amr_high_order_time_interp);
  return ret > 0;
}

// Validate HighOrderSolverParams value ranges and optional solver compatibility
// (hydro_method/riemann_solver >= 0). Aborts via ENZO_VFAIL on invalid or NaN inputs.
// Host-only startup/restart setup.
inline void ValidateHighOrderSolverParams(const HighOrderSolverParams &p, int hydro_method = -1,
                                          int riemann_solver = -1, int ct_method = CT_None) {
  if (p.riemann_low_mach_fix < 0 || p.riemann_low_mach_fix > 2) {
    ENZO_VFAIL("RiemannLowMachFix must be 0 (off), 1 (Galilean), or 2 (lab-frame); got {}.\n",
               p.riemann_low_mach_fix);
  }
  if (!(p.riemann_low_mach_ceiling > Real(0.0) && p.riemann_low_mach_ceiling <= Real(1.0))) {
    ENZO_VFAIL("RiemannLowMachCeiling must lie in (0, 1]; got {}.\n", p.riemann_low_mach_ceiling);
  }
  if (p.riemann_carbuncle_fix != 0 && p.riemann_carbuncle_fix != 1) {
    ENZO_VFAIL("RiemannCarbuncleFix must be 0 or 1; got {}.\n", p.riemann_carbuncle_fix);
  }
  if (p.conservative_grav_energy != 0 && p.conservative_grav_energy != 1) {
    ENZO_VFAIL("ConservativeGravityEnergyFlux must be 0 or 1; got {}.\n",
               p.conservative_grav_energy);
  }
  if (p.well_balanced_gravity != 0 && p.well_balanced_gravity != 1) {
    ENZO_VFAIL("WellBalancedGravity must be 0 or 1; got {}.\n", p.well_balanced_gravity);
  }
  if (p.rk4_gravity_per_stage != 0 && p.rk4_gravity_per_stage != 1) {
    ENZO_VFAIL("RK4GravityPerStage must be 0 or 1; got {}.\n", p.rk4_gravity_per_stage);
  }
  if (p.amr_high_order_time_interp != 0 && p.amr_high_order_time_interp != 1) {
    ENZO_VFAIL("AMRHighOrderTimeInterp must be 0 or 1; got {}.\n", p.amr_high_order_time_interp);
  }
  // Check solver-family compatibility when hydro_method and/or riemann_solver are supplied.
  if (hydro_method >= 0) {
    const bool is_rk_fam =
        is_rk(static_cast<::hydro_method>(hydro_method)) || is_rk_uct_mhd(hydro_method, ct_method);
    if (p.conservative_grav_energy != 0 && !is_rk_fam) {
      ENZO_VFAIL(
          "ConservativeGravityEnergyFlux = {} requires HydroMethod = 3 (HD_RK), 4 (MHD_RK), or "
          "6 (MHD_Li) with MHD_CT_Method in {{6, 7, 8}}; got HydroMethod = {} "
          "(MHD_CT_Method = {}).\n",
          p.conservative_grav_energy, hydro_method, ct_method);
    }
    if (p.well_balanced_gravity != 0 && !is_rk_fam) {
      ENZO_VFAIL(
          "WellBalancedGravity = {} requires HydroMethod = 3 (HD_RK), 4 (MHD_RK), or 6 (MHD_Li) "
          "with MHD_CT_Method in {{6, 7, 8}}; got HydroMethod = {} (MHD_CT_Method = {}).\n",
          p.well_balanced_gravity, hydro_method, ct_method);
    }
    if (p.rk4_gravity_per_stage != 0 && !is_rk_fam) {
      ENZO_VFAIL(
          "RK4GravityPerStage = {} requires HydroMethod = 3 (HD_RK), 4 (MHD_RK), or 6 (MHD_Li) "
          "with MHD_CT_Method in {{6, 7, 8}}; got HydroMethod = {} (MHD_CT_Method = {}).\n",
          p.rk4_gravity_per_stage, hydro_method, ct_method);
    }
    if (p.amr_high_order_time_interp != 0 && !is_rk_fam) {
      ENZO_VFAIL(
          "AMRHighOrderTimeInterp = {} requires HydroMethod = 3 (HD_RK), 4 (MHD_RK), or "
          "6 (MHD_Li) with MHD_CT_Method in {{6, 7, 8}}; got HydroMethod = {} "
          "(MHD_CT_Method = {}).\n",
          p.amr_high_order_time_interp, hydro_method, ct_method);
    }
  }
  // Validate low-Mach and carbuncle Riemann fixes against supported HLLC/HLLD solvers.
  if (hydro_method >= 0 && riemann_solver >= 0) {
    const bool valid_hllc = (hydro_method == HD_RK && riemann_solver == HLLC);
    const bool valid_hlld = ((hydro_method == MHD_RK || is_rk_uct_mhd(hydro_method, ct_method)) &&
                             riemann_solver == HLLD);
    if (p.riemann_low_mach_fix != 0 && !valid_hllc && !valid_hlld) {
      ENZO_VFAIL(
          "RiemannLowMachFix = {} requires HydroMethod = 3 (HD_RK) with RiemannSolver = 4 "
          "(HLLC), or HydroMethod = 4 (MHD_RK) / 6 (MHD_Li with MHD_CT_Method in {{6, 7, 8}}) "
          "with RiemannSolver = 6 (HLLD); got HydroMethod = {}, RiemannSolver = {}, "
          "MHD_CT_Method = {}.\n",
          p.riemann_low_mach_fix, hydro_method, riemann_solver, ct_method);
    }
    if (p.riemann_carbuncle_fix != 0 && !valid_hllc && !valid_hlld) {
      ENZO_VFAIL(
          "RiemannCarbuncleFix = {} requires HydroMethod = 3 (HD_RK) with RiemannSolver = 4 "
          "(HLLC), or HydroMethod = 4 (MHD_RK) / 6 (MHD_Li with MHD_CT_Method in {{6, 7, 8}}) "
          "with RiemannSolver = 6 (HLLD); got HydroMethod = {}, RiemannSolver = {}, "
          "MHD_CT_Method = {}.\n",
          p.riemann_carbuncle_fix, hydro_method, riemann_solver, ct_method);
    }
  }
}

// Write the [High-Order Riemann Solvers] parameter block to fp when
// HasNonDefaultHighOrderParams(p) holds; no-op for defaults. Host-only checkpoint I/O.
inline void WriteHighOrderSolverParams(FILE *fp, const HighOrderSolverParams &p) {
  if (!HasNonDefaultHighOrderParams(p)) {
    return;
  }
  enzo::ParamSection sec(fp, "High-Order Riemann Solvers");
  sec.write("RiemannLowMachFix", p.riemann_low_mach_fix);
  sec.write("RiemannLowMachCeiling", p.riemann_low_mach_ceiling);
  sec.write("RiemannCarbuncleFix", p.riemann_carbuncle_fix);
  sec.write("ConservativeGravityEnergyFlux", p.conservative_grav_energy);
  sec.write("WellBalancedGravity", p.well_balanced_gravity);
  sec.write("RK4GravityPerStage", p.rk4_gravity_per_stage);
  sec.write("AMRHighOrderTimeInterp", p.amr_high_order_time_interp);
}

}  // namespace enzo::hydro

inline enzo::hydro::HighOrderSolverParams HighOrderParams;

#endif  // ENZO_HYDRO_CONFIG_H_
