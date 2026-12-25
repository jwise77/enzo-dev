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

int RadiativeTransferWriteParameters(FILE *fptr) {
  enzo::write_param_full(fptr, "dtPhoton", dtPhoton);
  enzo::write_param(fptr, "RadiativeTransferLoadBalance", RadiativeTransferLoadBalance);
  enzo::write_param(fptr, "RadiativeTransferLoadBalanceMaxReplicas",
                    RadiativeTransferLoadBalanceMaxReplicas);
  enzo::write_param(fptr, "RadiativeTransferLoadBalanceHysteresis",
                    RadiativeTransferLoadBalanceHysteresis);
  enzo::write_param(fptr, "RadiativeTransferLoadBalanceCostModel",
                    RadiativeTransferLoadBalanceCostModel);
  enzo::write_param(fptr, "RadiativeTransferSubCellSourceClustering",
                    RadiativeTransferSubCellSourceClustering);
  enzo::write_param(fptr, "RadiativeTransferGlobalClusterLeafThreshold",
                    RadiativeTransferGlobalClusterLeafThreshold);
  enzo::write_param(fptr, "RadiativeTransferOutputRaySegments", RadiativeTransferOutputRaySegments);
  enzo::write_param(fptr, "RadiativeTransferRadiationPressure", RadiationPressure);
  enzo::write_param(fptr, "RadiativeTransferRadiationPressureScale", RadiationPressureScale);
  enzo::write_param(fptr, "RadiativeTransferSourceRadius", RadiativeTransferSourceRadius);
  enzo::write_param(fptr, "RadiativeTransferPropagationSpeedFraction",
                    RadiativeTransferPropagationSpeedFraction);
  enzo::write_param_full(fptr, "RadiativeTransferPropagationDistance",
                         RadiativeTransferPropagationDistance);
  enzo::write_param(fptr, "RadiativeTransferCoupledRateSolver", RadiativeTransferCoupledRateSolver);
  enzo::write_param(fptr, "RadiativeTransferOpticallyThinH2", RadiativeTransferOpticallyThinH2);
  enzo::write_param(fptr, "RadiativeTransferOpticallyThinFUV",
                    enzo::star::GlobalIndividualStarParams().rt_optically_thin_fuv);
  enzo::write_param(fptr, "RadiativeTransferOpticallyThinIR",
                    enzo::star::GlobalIndividualStarParams().rt_optically_thin_ir);
  enzo::write_param_full(fptr, "RadiativeTransferOpticallyThinH2CharLength",
                         RadiativeTransferOpticallyThinH2CharLength);
  enzo::write_param(fptr, "RadiativeTransferNoIonisingRadiation",
                    RadiativeTransferNoIonisingRadiation);
  enzo::write_param(fptr, "RadiativeTransferFLDCallOnLevel", RadiativeTransferFLDCallOnLevel);
  enzo::write_param(fptr, "RadiativeTransferPeriodicBoundary", RadiativeTransferPeriodicBoundary);
  enzo::write_param(fptr, "RadiativeTransferSplitPhotonRadius", RadiativeTransferSplitPhotonRadius);
  enzo::write_param(fptr, "RadiativeTransferFluxBackgroundLimit",
                    RadiativeTransferFluxBackgroundLimit);
  enzo::write_param(fptr, "RadiativeTransferHubbleTimeFraction",
                    RadiativeTransferHubbleTimeFraction);
  enzo::write_param(fptr, "RadiativeTransferLWOpeningAngle", RadiativeTransferLWOpeningAngle);
  enzo::write_param(fptr, "RadiativeTransferRaysPerCell", RadiativeTransferRaysPerCell);
  enzo::write_param(fptr, "RadiativeTransferTimestepVelocityLimit",
                    RadiativeTransferTimestepVelocityLimit);
  enzo::write_param(fptr, "RadiativeTransferTimestepVelocityLevel",
                    RadiativeTransferTimestepVelocityLevel);
  enzo::write_param(fptr, "RadiativeTransferInitialHEALPixLevel",
                    RadiativeTransferInitialHEALPixLevel);
  enzo::write_param(fptr, "RadiativeTransferInterpolateField", RadiativeTransferInterpolateField);
  enzo::write_param(fptr, "RadiativeTransferSourceClustering", RadiativeTransferSourceClustering);
  enzo::write_param(fptr, "RadiativeTransferOpticallyThinSourceClustering",
                    RadiativeTransferOpticallyThinSourceClustering);
  enzo::write_param(fptr, "RadiativeTransferPhotonMergeRadius", RadiativeTransferPhotonMergeRadius);
  enzo::write_param(fptr, "RadiativeTransferSourceBeamAngle", RadiativeTransferSourceBeamAngle);
  enzo::write_param(fptr, "RadiativeTransferHIIRestrictedTimestep",
                    RadiativeTransferHIIRestrictedTimestep);
  enzo::write_param(fptr, "RadiativeTransferAdaptiveTimestep", RadiativeTransferAdaptiveTimestep);
  enzo::write_param(fptr, "RadiativeTransferHydrogenOnly", RadiativeTransferHydrogenOnly);
  enzo::write_param(fptr, "RadiativeTransferTraceSpectrum", RadiativeTransferTraceSpectrum);
  enzo::write_param(fptr, "RadiativeTransferRayMaximumLength", RadiativeTransferRayMaximumLength);
  enzo::write_param(fptr, "RadiativeTransferH2ShieldType", RadiativeTransferH2ShieldType);
  enzo::write_param(fptr, "RadiativeTransferUseH2Shielding", RadiativeTransferUseH2Shielding);
  enzo::write_param(fptr, "RadiativeTransferH2IIDiss", RadiativeTransferH2IIDiss);
  enzo::write_param(fptr, "RadiativeTransferTraceSpectrumTable",
                    RadiativeTransferTraceSpectrumTable != NULL
                        ? RadiativeTransferTraceSpectrumTable
                        : "spectrum_table.dat");
  std::fputc('\n', fptr);

  return SUCCESS;
}
