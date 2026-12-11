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
#include "typedefs.h"
#include "global_data.h"

/* function prototypes */

Eint RadiativeTransferWriteParameters(FILE *fptr) {
  enzo::print(fptr, "dtPhoton                                  = {}\n", enzo::full_prec(dtPhoton));
  enzo::print(fptr, "RadiativeTransferLoadBalance              = {}\n",
              RadiativeTransferLoadBalance);
  enzo::print(fptr, "RadiativeTransferRadiationPressure        = {}\n", RadiationPressure);
  enzo::print(fptr, "RadiativeTransferRadiationPressureScale   = {:f}\n", RadiationPressureScale);
  enzo::print(fptr, "RadiativeTransferSourceRadius             = {:g}\n",
              RadiativeTransferSourceRadius);
  enzo::print(fptr, "RadiativeTransferPropagationSpeedFraction = {:g}\n",
              RadiativeTransferPropagationSpeedFraction);
  enzo::print(fptr, "RadiativeTransferPropagationDistance      = {}\n",
              enzo::full_prec(RadiativeTransferPropagationDistance));
  enzo::print(fptr, "RadiativeTransferCoupledRateSolver        = {}\n",
              RadiativeTransferCoupledRateSolver);
  enzo::print(fptr, "RadiativeTransferOpticallyThinH2          = {}\n",
              RadiativeTransferOpticallyThinH2);
  enzo::print(fptr, "RadiativeTransferOpticallyThinH2CharLength = {}\n",
              enzo::full_prec(RadiativeTransferOpticallyThinH2CharLength));
  enzo::print(fptr, "RadiativeTransferFLDCallOnLevel           = {}\n",
              RadiativeTransferFLDCallOnLevel);
  enzo::print(fptr, "RadiativeTransferPeriodicBoundary         = {}\n",
              RadiativeTransferPeriodicBoundary);
  enzo::print(fptr, "RadiativeTransferSplitPhotonRadius        = {:f}\n",
              RadiativeTransferSplitPhotonRadius);
  enzo::print(fptr, "RadiativeTransferFluxBackgroundLimit      = {:f}\n",
              RadiativeTransferFluxBackgroundLimit);
  enzo::print(fptr, "RadiativeTransferHubbleTimeFraction       = {:f}\n",
              RadiativeTransferHubbleTimeFraction);
  enzo::print(fptr, "RadiativeTransferRaysPerCell              = {:f}\n",
              RadiativeTransferRaysPerCell);
  enzo::print(fptr, "RadiativeTransferTimestepVelocityLimit    = {:f}\n",
              RadiativeTransferTimestepVelocityLimit);
  enzo::print(fptr, "RadiativeTransferTimestepVelocityLevel    = {}\n",
              RadiativeTransferTimestepVelocityLevel);
  enzo::print(fptr, "RadiativeTransferInitialHEALPixLevel      = {}\n",
              RadiativeTransferInitialHEALPixLevel);
  enzo::print(fptr, "RadiativeTransferPhotonEscapeRadius       = {:f}\n",
              RadiativeTransferPhotonEscapeRadius);
  enzo::print(fptr, "RadiativeTransferInterpolateField         = {}\n",
              RadiativeTransferInterpolateField);
  enzo::print(fptr, "RadiativeTransferSourceClustering         = {}\n",
              RadiativeTransferSourceClustering);
  enzo::print(fptr, "RadiativeTransferPhotonMergeRadius        = {:f}\n",
              RadiativeTransferPhotonMergeRadius);
  enzo::print(fptr, "RadiativeTransferSourceBeamAngle          = {:f}\n",
              RadiativeTransferSourceBeamAngle);
  enzo::print(fptr, "RadiativeTransferHIIRestrictedTimestep    = {}\n",
              RadiativeTransferHIIRestrictedTimestep);
  enzo::print(fptr, "RadiativeTransferAdaptiveTimestep         = {}\n",
              RadiativeTransferAdaptiveTimestep);
  enzo::print(fptr, "RadiativeTransferHydrogenOnly             = {}\n",
              RadiativeTransferHydrogenOnly);
  enzo::print(fptr, "RadiativeTransferTraceSpectrum            = {}\n",
              RadiativeTransferTraceSpectrum);
  enzo::print(fptr, "RadiativeTransferRayMaximumLength         = {:f}\n",
              RadiativeTransferRayMaximumLength);
  enzo::print(fptr, "RadiativeTransferH2ShieldType             = {}\n",
              RadiativeTransferH2ShieldType);
  enzo::print(fptr, "RadiativeTransferUseH2Shielding           = {}\n",
              RadiativeTransferUseH2Shielding);
  enzo::print(fptr, "RadiativeTransferH2IIDiss                 = {}\n", RadiativeTransferH2IIDiss);
  enzo::print(fptr, "RadiativeTransferTraceSpectrumTable       = {}\n\n",
              RadiativeTransferTraceSpectrumTable);

  return SUCCESS;
}
