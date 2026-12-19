/***********************************************************************
/
/  GRID CLASS (INTERPOLATE AND OUTPUT GRID TO ARBITRARY TIME)
/
/  written by: Greg Bryan
/  date:       April, 2000
/  modified1:
/
/  PURPOSE:  This routine interpolates grid data to the time passed
/            in and then call the regular grid i/o routine.  It is
/            intended for outputs at arbitrary times, rather than just
/            at the end of a step, as the regular write grid routine
/            assumes.
/
/  RETURNS:
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Grid_WriteGridCommon.h"

/* function prototypes */

/* This macro converts a float and writes it to the local buffer, which,
   when full is written to the file pointed to by fptr. */

Eint grid::WriteCubeInterpolate(FLOAT WriteTime, char *base_name, Eint grid_id, Eint TGdims[],
                                Eint TotalParticlesOnLevel, Eint ParticleOffsetOnLevel) {
  Eint size = 1;

  for (Eint dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* Compute coefficient factors for linear interpolation in time.
     Note: interp = coef1*Old + coef2*New. */

  Real coef1 = 0, coef2 = 1;
  enzo::io::ComputeTimeInterpolationCoeffs(Time, OldTime, WriteTime, coef1, coef2);

  /* Interpolate grid in-place into existing slab-owned BaryonField[] pointers. */

  enzo::io::ScopedTimeInterpolatedFields scoped_interp;
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kAllFields, enzo::target::AccessMode::kReadOnly);
    scoped_interp.apply(BaryonField, OldBaryonField, NumberOfBaryonFields, size, coef1, coef2);
  }

  /* Move particles to given time. */

  Real TimeDifference = WriteTime - Time;
  if (this->UpdateParticlePosition(TimeDifference) == FAIL) {
    ENZO_FAIL("Error in grid->UpdateParticlePosition.\n");
  }

  /* Write grid (temporarily replace Time with WriteTime). */

  FLOAT SavedTime = Time;
  Time = WriteTime;

  if (this->WriteCube(base_name, grid_id, TGdims, TotalParticlesOnLevel, ParticleOffsetOnLevel) ==
      FAIL) {
    ENZO_FAIL("Error in grid->WriteCube.\n");
  }

  Time = SavedTime;

  /* Move particles back. */

  this->UpdateParticlePosition(-TimeDifference);

  /* Restore saved baryon fields. */

  scoped_interp.restore();

  return SUCCESS;
}
