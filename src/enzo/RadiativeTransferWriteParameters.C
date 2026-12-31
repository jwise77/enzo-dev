/***********************************************************************
/
/  WRITES RADIATIVE TRANSFER PARAMETERS TO AN OUTPUT FILE
/
/  written by: Tom Abel
/  date:       April, 2004
/  modified1:
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "star/IndividualStarParams.h"
#include "typedefs.h"
#include "global_data.h"

/* function prototypes */

// Serialize all ray-tracing radiative transfer parameters and dtPhoton (code
// time units) to the open output parameter file fptr using EnzoParamIO
// ParamSection formatting. Host-only write invoked from WriteParameterFile.
int RadiativeTransferWriteParameters(FILE *fptr) {
  enzo::ParamSection sec(fptr, "Radiative Transfer (Ray Tracing)");
  sec.write_full("dtPhoton", dtPhoton);
  if (CheckpointRestart == TRUE) {
    sec.write_full("PhotonTime", PhotonTime);
  }
  // Load-balancing, sub-cell clustering, pressure, and optically thin options.
  sec.write("RadiativeTransferLoadBalance", RadiativeTransferLoadBalance);
  sec.write("RadiativeTransferLoadBalanceMaxReplicas", RadiativeTransferLoadBalanceMaxReplicas);
  sec.write("RadiativeTransferLoadBalanceHysteresis", RadiativeTransferLoadBalanceHysteresis);
  sec.write("RadiativeTransferLoadBalanceCostModel", RadiativeTransferLoadBalanceCostModel);
  sec.write("RadiativeTransferSubCellSourceClustering", RadiativeTransferSubCellSourceClustering);
  sec.write("RadiativeTransferGlobalClusterLeafThreshold",
            RadiativeTransferGlobalClusterLeafThreshold);
  sec.write("RadiativeTransferOutputRaySegments", RadiativeTransferOutputRaySegments);
  sec.write("RadiativeTransferRadiationPressure", RadiationPressure);
  sec.write("RadiativeTransferRadiationPressureScale", RadiationPressureScale);
  sec.write("RadiativeTransferSourceRadius", RadiativeTransferSourceRadius);
  sec.write("RadiativeTransferPropagationSpeedFraction", RadiativeTransferPropagationSpeedFraction);
  sec.write("RadiativeTransferCoupledRateSolver", RadiativeTransferCoupledRateSolver);
  sec.write("RadiativeTransferOpticallyThinH2", RadiativeTransferOpticallyThinH2);
  sec.write("RadiativeTransferOpticallyThinFUV",
            enzo::star::GlobalIndividualStarParams().rt_optically_thin_fuv);
  sec.write("RadiativeTransferOpticallyThinIR",
            enzo::star::GlobalIndividualStarParams().rt_optically_thin_ir);
  sec.write_full("RadiativeTransferOpticallyThinH2CharLength",
                 RadiativeTransferOpticallyThinH2CharLength);
  sec.write("RadiativeTransferNoIonisingRadiation", RadiativeTransferNoIonisingRadiation);
  sec.write("RadiativeTransferFLDCallOnLevel", RadiativeTransferFLDCallOnLevel);
  // Geometry, ray-splitting, HEALPix level, and source-clustering parameters.
  sec.write("RadiativeTransferPeriodicBoundary", RadiativeTransferPeriodicBoundary);
  sec.write("RadiativeTransferSplitPhotonRadius", RadiativeTransferSplitPhotonRadius);
  sec.write("RadiativeTransferFluxBackgroundLimit", RadiativeTransferFluxBackgroundLimit);
  sec.write("RadiativeTransferHubbleTimeFraction", RadiativeTransferHubbleTimeFraction);
  sec.write("RadiativeTransferLWOpeningAngle", RadiativeTransferLWOpeningAngle);
  sec.write("RadiativeTransferRaysPerCell", RadiativeTransferRaysPerCell);
  sec.write("RadiativeTransferTimestepVelocityLimit", RadiativeTransferTimestepVelocityLimit);
  sec.write("RadiativeTransferTimestepVelocityLevel", RadiativeTransferTimestepVelocityLevel);
  sec.write("RadiativeTransferInitialHEALPixLevel", RadiativeTransferInitialHEALPixLevel);
  sec.write("RadiativeTransferSourceClustering", RadiativeTransferSourceClustering);
  sec.write("RadiativeTransferOpticallyThinSourceClustering",
            RadiativeTransferOpticallyThinSourceClustering);
  sec.write("RadiativeTransferPhotonMergeRadius", RadiativeTransferPhotonMergeRadius);
  sec.write("RadiativeTransferSourceBeamAngle", RadiativeTransferSourceBeamAngle);
  // Timestepping, chemistry/H2 shielding, and spectrum-table path.
  sec.write("RadiativeTransferHIIRestrictedTimestep", RadiativeTransferHIIRestrictedTimestep);
  sec.write("RadiativeTransferAdaptiveTimestep", RadiativeTransferAdaptiveTimestep);
  sec.write("RadiativeTransferHydrogenOnly", RadiativeTransferHydrogenOnly);
  sec.write("RadiativeTransferTraceSpectrum", RadiativeTransferTraceSpectrum);
  sec.write("RadiativeTransferRayMaximumLength", RadiativeTransferRayMaximumLength);
  sec.write("RadiativeTransferH2ShieldType", RadiativeTransferH2ShieldType);
  sec.write("RadiativeTransferUseH2Shielding", RadiativeTransferUseH2Shielding);
  sec.write("RadiativeTransferH2IIDiss", RadiativeTransferH2IIDiss);
  sec.write("RadiativeTransferTraceSpectrumTable", RadiativeTransferTraceSpectrumTable != NULL
                                                       ? RadiativeTransferTraceSpectrumTable
                                                       : "spectrum_table.dat");

  return SUCCESS;
}
