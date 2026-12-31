/***********************************************************************
/
/  READS RADIATIVE TRANSFER PARAMETERS FROM INPUT FILE
/
/  written by: Tom Abel
/  date:       April, 2004
/  modified1:
/
/  PURPOSE:
/
/  NOTE: modeled after CosmologyReadParameters
/
************************************************************************/

#ifdef USE_GRACKLE
extern "C" {
#include <grackle.h>
}  // USE_GRACKLE
#endif
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "rt/DistributedSourceLET.h"
#include "star/IndividualStarParams.h"
#include "typedefs.h"
#include "global_data.h"
#include "RadiationSource.h"

// Initialize default ray-tracing radiative transfer parameters, parse overrides
// from the open parameter file fptr, validate physical and mode invariants,
// and propagate coupled-solver flags to Grackle when enabled.
//
// Configuration rules:
//   Defaults assume MultiSpecies chemistry (disabling optically thin H2 when
//   MultiSpecies == 0). ENZO_LW_OPENING_ANGLE overrides both the default and
//   file value of RadiativeTransferLWOpeningAngle. Legacy parameters
//   RadiativeTransferPropagationDistance and RadiativeTransferPhotonEscapeRadius
//   are accepted and ignored (with a root-rank warning for positive escape
//   radius). FLD > 1 disables ray tracing and clears RadiationFieldType, and
//   requires ImplicitProblem > 0.
//
// Algorithm:
//   Step 1: Initialize global RT defaults and empty GlobalRadiationSources.
//   Step 2: Read parameter lines via enzo::read_param/read_param_str and warn
//           on unrecognized RadiativeTransfer* assignments.
//   Step 3: Validate bounds and mutual exclusions across RT, FLD, H2 cooling,
//           source clustering, and load-balancing options.
//   Step 4: Mirror coupled/hydrogen-only flags to grackle_data and free dummy.
//
// Concurrency and residency:
//   Host-only serial startup routine; every MPI rank reads fptr identically.
//   No MPI collectives or GPU calls; most warnings are gated to ROOT_PROCESSOR.
int RadiativeTransferReadParameters(FILE *fptr) {
  char line[MAX_LINE_LENGTH], *dummy = new char[MAX_LINE_LENGTH];
  dummy[0] = 0;

  // Step 1: Set global defaults for RT transport, sources, and timing.
  /* Set defaults. */

  RadiationPressure = FALSE;  // off
  RadiationPressureScale = 1.0;
  PhotonTime = FLOAT_UNDEFINED;
  dtPhoton = FLOAT_UNDEFINED;
  if (GlobalRadiationSources == NULL) {
    GlobalRadiationSources = new RadiationSourceEntry;
  }
  GlobalRadiationSources->NextSource = NULL;
  GlobalRadiationSources->PreviousSource = NULL;
  SourceClusteringTree = NULL;
  OldSourceClusteringTree = NULL;

  RadiativeTransferSourceRadius = 0;
  RadiativeTransferPropagationSpeedFraction = 1.0;
  RadiativeTransferCoupledRateSolver = TRUE;
  RadiativeTransferOpticallyThinH2 = TRUE;
  RadiativeTransferOpticallyThinH2CharLength = 0.25;
  RadiativeTransferNoIonisingRadiation = FALSE;
  RadiativeTransferFluxBackgroundLimit = 0.01;
  RadiativeTransferSplitPhotonRadius = FLOAT_UNDEFINED;  // kpc
  RadiativeTransferRaysPerCell = 5.1;
  // HEALPix angular resolution, source clustering, and timestep controls.
  RadiativeTransferInitialHEALPixLevel = 3;
  RadiativeTransferSourceClustering = FALSE;
  RadiativeTransferOpticallyThinSourceClustering = FALSE;
  RadiativeTransferPhotonMergeRadius = 3.0;
  RadiativeTransferTimestepVelocityLimit = 100.0;  // km/s
  RadiativeTransferTimestepVelocityLevel = INT_UNDEFINED;
  RadiativeTransferPeriodicBoundary = FALSE;
  RadiativeTransferFLDCallOnLevel = 0;
  RadiativeTransferHIIRestrictedTimestep = FALSE;
  RadiativeTransferAdaptiveTimestep = FALSE;
  RadiativeTransferHydrogenOnly = FALSE;
  RadiativeTransferTraceSpectrum = FALSE;
  RadiativeTransferTraceSpectrumTable = (char *)"spectrum_table.dat";
  RadiativeTransferSourceBeamAngle = 30.0;
  // Load-balancing, ray-length, H2 shielding, and LW opening-angle defaults.
  RadiativeTransferLoadBalance = FALSE;
  RadiativeTransferLoadBalanceMaxReplicas = 0;
  RadiativeTransferLoadBalanceHysteresis = static_cast<Real>(0.10);
  RadiativeTransferLoadBalanceCostModel = 1;
  RadiativeTransferSubCellSourceClustering = TRUE;
  RadiativeTransferGlobalClusterLeafThreshold = 16384;
  RadiativeTransferOutputRaySegments = FALSE;
  RadiativeTransferRayMaximumLength = 1.7320508;  //sqrt(3.0)
  RadiativeTransferUseH2Shielding = TRUE;
  RadiativeTransferH2ShieldType = 0;
  RadiativeTransferH2IIDiss = TRUE;
  RadiativeTransferHubbleTimeFraction = 0.1;
  RadiativeTransferLWOpeningAngle = enzo::rt::ResolveLWOpeningAngleFromEnv(static_cast<Real>(0.25));

  if (MultiSpecies == 0)
    RadiativeTransferOpticallyThinH2 = FALSE;

  // Step 2: Scan input file lines and parse RT parameter key/value pairs.

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    int ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "RadiativeTransferRadiationPressure", RadiationPressure);
    ret +=
        enzo::read_param(line, "RadiativeTransferRadiationPressureScale", RadiationPressureScale);
    ret += enzo::read_param(line, "RadiativeTransferSourceRadius", RadiativeTransferSourceRadius);
    ret += enzo::read_param(line, "RadiativeTransferPropagationSpeedFraction",
                            RadiativeTransferPropagationSpeedFraction);
    {
      FLOAT legacy_prop_dist = FLOAT(0.0);
      ret += enzo::read_param(line, "RadiativeTransferPropagationDistance", legacy_prop_dist);
    }
    ret += enzo::read_param(line, "RadiativeTransferCoupledRateSolver",
                            RadiativeTransferCoupledRateSolver);
    // Optically thin species switches and photon-propagation boundary options.
    ret += enzo::read_param(line, "RadiativeTransferOpticallyThinH2",
                            RadiativeTransferOpticallyThinH2);
    ret += enzo::read_param(line, "RadiativeTransferOpticallyThinFUV",
                            enzo::star::GlobalIndividualStarParams().rt_optically_thin_fuv);
    ret += enzo::read_param(line, "RadiativeTransferOpticallyThinIR",
                            enzo::star::GlobalIndividualStarParams().rt_optically_thin_ir);
    ret += enzo::read_param(line, "RadiativeTransferOpticallyThinH2CharLength",
                            RadiativeTransferOpticallyThinH2CharLength);
    ret += enzo::read_param(line, "RadiativeTransferNoIonisingRadiation",
                            RadiativeTransferNoIonisingRadiation);
    ret += enzo::read_param(line, "RadiativeTransferPeriodicBoundary",
                            RadiativeTransferPeriodicBoundary);
    ret += enzo::read_param(line, "RadiativeTransferSplitPhotonRadius",
                            RadiativeTransferSplitPhotonRadius);
    ret += enzo::read_param(line, "RadiativeTransferFluxBackgroundLimit",
                            RadiativeTransferFluxBackgroundLimit);
    ret += enzo::read_param(line, "RadiativeTransferRaysPerCell", RadiativeTransferRaysPerCell);
    ret += enzo::read_param(line, "RadiativeTransferTimestepVelocityLimit",
                            RadiativeTransferTimestepVelocityLimit);
    ret += enzo::read_param(line, "RadiativeTransferTimestepVelocityLevel",
                            RadiativeTransferTimestepVelocityLevel);
    ret += enzo::read_param(line, "RadiativeTransferInitialHEALPixLevel",
                            RadiativeTransferInitialHEALPixLevel);
    // Ignore removed PhotonEscapeRadius parameter while keeping input decks valid.
    Real legacy_escape_radius = Real(0.0);
    if (enzo::read_param(line, "RadiativeTransferPhotonEscapeRadius", legacy_escape_radius)) {
      ret++;
      if (legacy_escape_radius > Real(0.0) && MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print(stderr,
                    "Warning: RadiativeTransferPhotonEscapeRadius = {:g} has been removed "
                    "(compute photon escape fractions in post-processing); ignoring.\n",
                    legacy_escape_radius);
      }
    }
    ret += enzo::read_param(line, "RadiativeTransferSourceClustering",
                            RadiativeTransferSourceClustering);
    ret += enzo::read_param(line, "RadiativeTransferOpticallyThinSourceClustering",
                            RadiativeTransferOpticallyThinSourceClustering);
    ret += enzo::read_param(line, "RadiativeTransferPhotonMergeRadius",
                            RadiativeTransferPhotonMergeRadius);
    ret +=
        enzo::read_param(line, "RadiativeTransferFLDCallOnLevel", RadiativeTransferFLDCallOnLevel);
    ret += enzo::read_param(line, "RadiativeTransferSourceBeamAngle",
                            RadiativeTransferSourceBeamAngle);
    // Timestepping, H2 shielding, spectrum tracing, and load-balance controls.
    ret += enzo::read_param(line, "RadiativeTransferHIIRestrictedTimestep",
                            RadiativeTransferHIIRestrictedTimestep);
    ret += enzo::read_param(line, "RadiativeTransferAdaptiveTimestep",
                            RadiativeTransferAdaptiveTimestep);
    ret += enzo::read_param(line, "RadiativeTransferHydrogenOnly", RadiativeTransferHydrogenOnly);
    ret += enzo::read_param(line, "RadiativeTransferH2ShieldType", RadiativeTransferH2ShieldType);
    ret += enzo::read_param(line, "RadiativeTransferH2IIDiss", RadiativeTransferH2IIDiss);
    ret +=
        enzo::read_param(line, "RadiativeTransferUseH2Shielding", RadiativeTransferUseH2Shielding);
    ret += enzo::read_param(line, "RadiativeTransferTraceSpectrum", RadiativeTransferTraceSpectrum);
    ret += enzo::read_param(line, "RadiativeTransferLoadBalance", RadiativeTransferLoadBalance);
    ret += enzo::read_param(line, "RadiativeTransferLoadBalanceMaxReplicas",
                            RadiativeTransferLoadBalanceMaxReplicas);
    ret += enzo::read_param(line, "RadiativeTransferLoadBalanceHysteresis",
                            RadiativeTransferLoadBalanceHysteresis);
    ret += enzo::read_param(line, "RadiativeTransferLoadBalanceCostModel",
                            RadiativeTransferLoadBalanceCostModel);
    ret += enzo::read_param(line, "RadiativeTransferSubCellSourceClustering",
                            RadiativeTransferSubCellSourceClustering);
    ret += enzo::read_param(line, "RadiativeTransferGlobalClusterLeafThreshold",
                            RadiativeTransferGlobalClusterLeafThreshold);
    ret += enzo::read_param(line, "RadiativeTransferOutputRaySegments",
                            RadiativeTransferOutputRaySegments);
    ret += enzo::read_param(line, "RadiativeTransferRayMaximumLength",
                            RadiativeTransferRayMaximumLength);
    ret += enzo::read_param(line, "RadiativeTransferHubbleTimeFraction",
                            RadiativeTransferHubbleTimeFraction);
    // Allow ENZO_LW_OPENING_ANGLE env var to override the file parameter value.
    if (enzo::read_param(line, "RadiativeTransferLWOpeningAngle",
                         RadiativeTransferLWOpeningAngle)) {
      ret++;
      if (const char *env_lw = std::getenv("ENZO_LW_OPENING_ANGLE")) {
        if (env_lw[0] != '\0') {
          RadiativeTransferLWOpeningAngle = static_cast<Real>(std::atof(env_lw));
        }
      }
    }
    if (enzo::read_param_str(line, "RadiativeTransferTraceSpectrumTable", dummy, MAX_LINE_LENGTH) ==
        1)
      RadiativeTransferTraceSpectrumTable = dummy;
    ret += enzo::read_param(line, "dtPhoton", dtPhoton);
    ret += enzo::read_param(line, "PhotonTime", PhotonTime);

    /* If the dummy char space was used, then make another. */

    if (*dummy != 0) {
      dummy = new char[MAX_LINE_LENGTH];
      dummy[0] = 0;
      ret++;
    }

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") != NULL && line[0] != '#' &&
        MyProcessorNumber == ROOT_PROCESSOR && strstr(line, "RadiativeTransfer") &&
        !strstr(line, "RadiativeTransfer ") && !strstr(line, "RadiativeTransferFLD "))
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);
  }

  // Step 3: Validate parameter bounds and cross-module RT/FLD constraints.
  /* Error check */

  if (RadiativeTransfer && RadiativeTransferPropagationSpeedFraction <= 0.0) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr,
                  "Warning: RadiativeTransferPropagationSpeedFraction = {:g} <= 0; "
                  "resetting to 1.0.\n",
                  RadiativeTransferPropagationSpeedFraction);
    RadiativeTransferPropagationSpeedFraction = 1.0;
  }

  if (RadiativeTransferTraceSpectrumTable != NULL &&
      strcmp(RadiativeTransferTraceSpectrumTable, "(null)") == 0) {
    RadiativeTransferTraceSpectrumTable = (char *)"spectrum_table.dat";
  }

  /* Check if H2 cooling is turned on for Lyman-Werner radiation. */

  if (RadiativeTransferOpticallyThinH2 && MultiSpecies < 2) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr,
                  "Warning: optically thin Lyman-Werner radiation turned on without H2 cooling.  "
                  "Setting LW radiation OFF.\n");
    RadiativeTransferOpticallyThinH2 = FALSE;
  }

  /* Check if we're simultaneously using FLD and 1/r^2 Lyman-Werner radiation */

  if (RadiativeTransferOpticallyThinH2 && RadiativeTransferFLD) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr,
                  "Warning: optically thin Lyman-Werner radiation and FLD turned on.  Turning the "
                  "optically thin radiation OFF.\n");
    RadiativeTransferOpticallyThinH2 = FALSE;
  }

  if (RadiativeTransferFLDCallOnLevel < 0) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(
          stderr,
          "Warning: RadiativeTransferFLDCallOnLevel = {} cannot be negative!  Setting to 0.\n",
          RadiativeTransferFLDCallOnLevel);
    RadiativeTransferFLDCallOnLevel = 0;
  }

  // If RadiativeTransferFLD > 1, turn off RadiativeTransfer
  if (RadiativeTransferFLD > 1 && RadiativeTransfer) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr,
                  "Warning: RadiativeTransferFLD > 1 cannot be used with RadiativeTransfer.  "
                  "Turning ray-tracing solver OFF.\n");
    RadiativeTransfer = FALSE;
  }

  //   // If RadiativeTransferFLD > 1, turn off RadiativeCooling
  //   if (RadiativeTransferFLD > 1  &&  RadiativeCooling) {
  //     if (MyProcessorNumber == ROOT_PROCESSOR)
  //       fprintf(stderr, "Warning: RadiativeTransferFLD > 1 cannot be used with "
  //        "RadiativeCooling solver.  Turning RadiativeCooling OFF.\n");
  //     RadiativeCooling = 0;
  //   }

  // If RadiativeTransferFLD > 1, reset RadiationFieldType (if necessary)
  if (RadiativeTransferFLD > 1 && (RadiationFieldType != 0)) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr,
                  "Warning: RadiativeTransferFLD > 1 cannot be used with RadiationFieldType != 0.  "
                  "Resetting RadiationFieldType.\n");
    RadiationFieldType = 0;
  }

  // If RadiativeTransferFLD > 1, ensure that ImplicitProblem > 0
  if (RadiativeTransferFLD > 1 && (ImplicitProblem == 0))
    ENZO_FAIL("Error: RadiativeTransferFLD > 1 requires ImplicitProblem > 0!");

  if (RadiativeTransferLWOpeningAngle < Real(0.0)) {
    ENZO_VFAIL("Error: RadiativeTransferLWOpeningAngle = {:g} must be >= 0.0!",
               RadiativeTransferLWOpeningAngle);
  }

  if (RadiativeTransferLoadBalance < 0 || RadiativeTransferLoadBalance > 2) {
    ENZO_VFAIL("Error: RadiativeTransferLoadBalance = {} must be 0, 1, or 2!",
               RadiativeTransferLoadBalance);
  }
  if (RadiativeTransferLoadBalanceMaxReplicas < 0) {
    ENZO_VFAIL("Error: RadiativeTransferLoadBalanceMaxReplicas = {} must be >= 0!",
               RadiativeTransferLoadBalanceMaxReplicas);
  }
  if (RadiativeTransferLoadBalanceCostModel < 0 || RadiativeTransferLoadBalanceCostModel > 1) {
    ENZO_VFAIL("Error: RadiativeTransferLoadBalanceCostModel = {} must be 0 or 1!",
               RadiativeTransferLoadBalanceCostModel);
  }
  if (RadiativeTransferGlobalClusterLeafThreshold < 2) {
    ENZO_VFAIL("Error: RadiativeTransferGlobalClusterLeafThreshold = {} must be >= 2!",
               RadiativeTransferGlobalClusterLeafThreshold);
  }

  // Make sure source clustering is turned on if optically thin source clustering
  // is to be used. Throw an error just in case.
  if (!RadiativeTransferSourceClustering && RadiativeTransferOpticallyThinSourceClustering)
    ENZO_FAIL(
        "Error: RadiativeTransferSourceClustering must be turned on to use optically thin source "
        "clustering");

  if (RadiativeTransferOpticallyThinSourceClustering &&
      (RadiativeTransferPhotonMergeRadius > 5.0)) {
    enzo::print(stderr,
                "Warning: Caution when using optically thin source clustering and values for "
                "RadiativeTransferPhotonMergeRadius > 5. This may result in missing radiation near "
                "sources.\n");
  }

// Step 4: Mirror RT flags into Grackle configuration and release scratch buffer.
#ifdef USE_GRACKLE
  // Set some radiative transfer grackle parameters.
  if (grackle_data != NULL && grackle_data->use_grackle == TRUE) {
    grackle_data->radiative_transfer_coupled_rate_solver =
        (std::int32_t)RadiativeTransferCoupledRateSolver;
    grackle_data->radiative_transfer_hydrogen_only = (std::int32_t)RadiativeTransferHydrogenOnly;
  }
#endif  // USE_GRACKLE

  delete[] dummy;

  return SUCCESS;
}
