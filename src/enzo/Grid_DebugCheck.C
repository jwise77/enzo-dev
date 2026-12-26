/***********************************************************************
/
/  GRID CLASS (CHECKS FOR NANS)
/
/  written by: Greg Bryan
/  date:       1999
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "fortran.def"
#include "Grid.h"

// Turn the first on to check the gas and dark matter data for nan's.
// Turn the second on just to print the message (i.e. which routine
//     has called it.

#define DEBUG_CHECK_OFF
#define TRACE_OFF

// Diagnostic hook (enabled via TRACE_ON / DEBUG_CHECK_ON) that prints message on the owning
// rank and scans BaryonField and particle positions/velocities for NaNs, calling exit on hit.
// Preconditions: No-op under default DEBUG_CHECK_OFF/TRACE_OFF. When DEBUG_CHECK_ON is set,
// host-stages kBaryons | kParticles kReadOnly on the owning rank.
int grid::DebugCheck(const char *message) {
#ifdef TRACE_ON

  if (ProcessorNumber == MyProcessorNumber)
    enzo::print(stderr, "P({}): {}\n", MyProcessorNumber, message);

#endif /* TRACE_ON */

#ifdef DEBUG_CHECK_ON

  // Return if this doesn't concern us

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(
      enzo::target::kBaryons | enzo::target::kParticles,
      enzo::target::AccessMode::
          kReadOnly);  // Set this to zero so the compiler doesn't optimize everything away

  int ThisIsZero = GridStartIndex[0] - NumberOfGhostZones, size = 1, dim, k1, k2;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  for (k1 = 0; k1 < NumberOfBaryonFields; k1++)
    for (k2 = 0; k2 < size; k2++)
      if (BaryonField[k1][k2 + ThisIsZero] != BaryonField[k1][k2]) {
        enzo::print(stderr, "DebugCheck[{}](Proc {}): gas {} {} {:g}\n", message, MyProcessorNumber,
                    k1, k2, BaryonField[k1][k2]);
        exit(EXIT_FAILURE);
      }

  for (k1 = 0; k1 < GridRank; k1++)
    for (k2 = 0; k2 < NumberOfParticles; k2++)
      if (ParticlePosition[k1][k2] != ParticlePosition[k1][k2 + ThisIsZero] ||
          ParticleVelocity[k1][k2] != ParticleVelocity[k1][k2 + ThisIsZero]) {
        enzo::print(stderr, "DebugCheck[{}](Proc {}): dm {} ({}/{}) {:g} {:g}\n", message,
                    MyProcessorNumber, k1, k2, NumberOfParticles, ParticlePosition[k1][k2],
                    ParticleVelocity[k1][k2]);
        exit(EXIT_FAILURE);
      }

#if 0		
  if (NumberOfBaryonFields > 0)
    for (k1 = 0; k1 < 2+DualEnergyFormalism; k1++)
      for (k2 = 0; k2 < size; k2++)
	if (BaryonField[k1][k2+ThisIsZero] <= 0) {
	  enzo::print(stderr, "DebugCheck[{}](Proc {}): <0 {} {} {:g}\n", message, MyProcessorNumber, k1, k2, BaryonField[k1][k2]);
	  exit(EXIT_FAILURE);
	}
#endif

#endif /* DEBUG_CHECK_ON */

  return SUCCESS;
}
