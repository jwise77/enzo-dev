/***********************************************************************
/
/  EXTERNAL BOUNDARY CLASS (IDENTIFY COMMONLY USED VARIABLES FROM THE LIST)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "MHD2DTestGlobalData.h"

// Resolves indices of core hydro fields (`Density`, `TotalEnergy`, optional
// `InternalEnergy` under `DualEnergyFormalism`, and `Velocity1..BoundaryRank`)
// inside `BoundaryFieldType`, zeroing outputs first and aborting via `ENZO_FAIL`
// if any required field is absent.
int ExternalBoundary::IdentifyPhysicalQuantities(int &DensNum, int &GENum, int &Vel1Num,
                                                 int &Vel2Num, int &Vel3Num, int &TENum) {
  DensNum = GENum = Vel1Num = Vel2Num = Vel3Num = TENum = 0;

  /* Find Density, if possible. */

  if ((DensNum = FindField(Density, BoundaryFieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("EBIPQ: Cannot find density.\n");
  }

  /* Find Total energy, if possible. */

  if ((TENum = FindField(TotalEnergy, BoundaryFieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find total energy.\n");
  }

  /* Find gas energy, if possible. */

  if (DualEnergyFormalism == TRUE)
    if ((GENum = FindField(InternalEnergy, BoundaryFieldType, NumberOfBaryonFields)) < 0) {
      ENZO_FAIL("Cannot find gas energy.\n");
    }

  /* Find Velocity1, if possible. */

  if ((Vel1Num = FindField(Velocity1, BoundaryFieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find Velocity1.\n");
  }

  /* Find Velocity2, if possible. */

  if (BoundaryRank > 1)
    if ((Vel2Num = FindField(Velocity2, BoundaryFieldType, NumberOfBaryonFields)) < 0) {
      ENZO_FAIL("Cannot find Velocity2.\n");
    }

  /* Find Velocity3, if possible. */

  if (BoundaryRank > 2)
    if ((Vel3Num = FindField(Velocity3, BoundaryFieldType, NumberOfBaryonFields)) < 0) {
      ENZO_FAIL("Cannot find Velocity3.\n");
    }

  return SUCCESS;
}

// Cosmic-ray overload: delegates to the 6-argument hydro lookup and additionally
// resolves `CRDensity` into `CRNum` when `CRModel` is enabled (0 otherwise),
// aborting via `ENZO_FAIL` if the field is missing.
int ExternalBoundary::IdentifyPhysicalQuantities(int &DensNum, int &GENum, int &Vel1Num,
                                                 int &Vel2Num, int &Vel3Num, int &TENum,
                                                 int &CRNum) {
  this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum);

  CRNum = 0;

  /* Find Cosmic Rays, if possible */

  if (CRModel)
    if ((CRNum = FindField(CRDensity, BoundaryFieldType, NumberOfBaryonFields)) < 0) {
      ENZO_FAIL("Cannot Find Cosmic Rays");
    }

  return SUCCESS;
}

// MHD overload: resolves core hydro indices (requiring `Velocity2`/`Velocity3`
// even in 1D/2D for `MHD_RK`), plus `Bfield1..3` whenever `is_mhd(HydroMethod)`
// holds and Dedner `PhiField` for `MHD_RK`. Initializes all output indices to 0
// and aborts via `ENZO_FAIL` if any required field is absent.
int ExternalBoundary::IdentifyPhysicalQuantities(int &DensNum, int &GENum, int &Vel1Num,
                                                 int &Vel2Num, int &Vel3Num, int &TENum, int &B1Num,
                                                 int &B2Num, int &B3Num, int &PhiNum) {
  DensNum = GENum = Vel1Num = Vel2Num = Vel3Num = TENum = B1Num = B2Num = B3Num = PhiNum = 0;

  /* Find Density, if possible. */

  if ((DensNum = FindField(Density, BoundaryFieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find density.");
  }

  /* Find Total energy, if possible. */

  if ((TENum = FindField(TotalEnergy, BoundaryFieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find total energy.");
  }

  /* Find gas energy, if possible. */

  if (DualEnergyFormalism == TRUE) {
    if ((GENum = FindField(InternalEnergy, BoundaryFieldType, NumberOfBaryonFields)) < 0) {
      ENZO_FAIL("Cannot find gas energy.");
    }
  }

  /* Find Velocity1, if possible. */

  if ((Vel1Num = FindField(Velocity1, BoundaryFieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find Velocity1.");
  }

  /* Find Velocity2, if possible. */

  if (BoundaryRank > 1 || HydroMethod == MHD_RK)
    if ((Vel2Num = FindField(Velocity2, BoundaryFieldType, NumberOfBaryonFields)) < 0) {
      ENZO_FAIL("Cannot find Velocity2.");
    }

  /* Find Velocity3, if possible. */

  if (BoundaryRank > 2 || HydroMethod == MHD_RK)
    if ((Vel3Num = FindField(Velocity3, BoundaryFieldType, NumberOfBaryonFields)) < 0) {
      ENZO_FAIL("Cannot find Velocity3.");
    }

  if (!enzo::hydro::is_mhd(HydroMethod)) {
    return SUCCESS;
  }

  /* Find magnetic field components */

  if ((B1Num = FindField(Bfield1, BoundaryFieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find Bfield1.");
  }

  if ((B2Num = FindField(Bfield2, BoundaryFieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find Bfield2.");
  }

  if ((B3Num = FindField(Bfield3, BoundaryFieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find Bfield3.");
  }

  if (HydroMethod == MHD_RK) {
    if ((PhiNum = FindField(PhiField, BoundaryFieldType, NumberOfBaryonFields)) < 0) {
      ENZO_FAIL("Cannot find Phi field.");
    }
  }

  return SUCCESS;
}
