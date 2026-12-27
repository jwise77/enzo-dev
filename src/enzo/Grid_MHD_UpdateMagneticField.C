/***********************************************************************
/
/  GRID CLASS (UPDATE MAGNETIC FIELDS)
/
/  written by: David Collins
/  date:       2005?
/  modified1:
/
/  PURPOSE: Takes the curl a second time, after UpdateFromFinerGrids
/           replaces ElectricField with the fine grid data.
/  Behavior: In order to keep DivB=0 in a cosmological simulation,
/            the magnetic field that is advanced is
/            B_{half comoving} = B_{comoving}*sqrt(a).
/            The rest of enzo stores B_{comoving} in MagneticField and BaryonField[BiNum].
/            Thus in this routine, the following takes place:
/
/            B_{half comoving}^{N} = B_{comoving}^{N}*sqrt{a^{N}}
/            B_{half}^{N+1} = B_{half}^N - Curl(E_{half comoving})
/            B_{comoving}^{N+1} = B_{half}^{N+1}/sqrt{a^{N+1}}

/  Inputs:  level; if level > 0, the Average Electric field is updated.
/                  THis is unnecessary on the root grid.
/           TimeIsBeforeSetLevelTimestep: The second call to this
/                  routine is after SetLevelTimestep, so
/                  grid->Time = t^{N+1}
/                  but the update still needs t^{N}, t^{N+1},
/                  so t^{N} = grid->Time - grid->dtFixed.
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include "ErrorExceptions.h"
#include <stdio.h>
#include <math.h>
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "fortran.def"
#include "CosmologyParameters.h"

// Recomputes face-centered MagneticField via MHD_Curl (mode 2) after
// UpdateFromFinerGrids overwrites ElectricField with fine-grid values,
// re-centers B, and accumulates AvgElectricField on subgrids (level > 0,
// post-SetLevelTimestep). Under ComovingCoordinates, OldMagneticField is
// scaled by sqrt(a^N) before the curl and rescaled by 1/sqrt(a^N) while
// MagneticField is rescaled by 1/sqrt(a^{N+1}) so div(B) = 0 holds in
// half-comoving variables B_half = B_comoving * sqrt(a). When
// TimeIsBeforeSetLevelTimestep is false (after SetLevelTimestep), the
// interval is [Time - dtFixed, Time]; otherwise [Time, Time + dtFixed].
// Requires host residency for kMhdCt | kOldMhdCt (read-write) on the
// owning rank; no-op otherwise or when MHD_ProjectE != TRUE.
int grid::MHD_UpdateMagneticField(int level, LevelHierarchyEntry *NextLevel,
                                  int TimeIsBeforeSetLevelTimestep) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kMhdCt | enzo::target::kOldMhdCt,
                        enzo::target::AccessMode::kReadWrite);
  }
  if (MyProcessorNumber != ProcessorNumber || enzo::hydro::is_mhd_ct(HydroMethod) != TRUE)
    return SUCCESS;

  //if we're projecting the magnetic field, this routine isn't necessary.
  //Note that one should never project the magnetic field.
  if (MHD_ProjectE != TRUE)
    return SUCCESS;
  FLOAT aN = 1, dadtN = 0, aNp1 = 1, dadtNp1 = 0, sqrt_aN = 1.0, inv_sqrt_aN = 1.0,
        inv_sqrt_aNp1 = 1.0;
  FLOAT tN, tNp1;  //t^{N}, t^{N+1}
  const bool rk_uct = enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method);
  int CurlStart[3] = {rk_uct ? GridStartIndex[0] : 0, rk_uct ? GridStartIndex[1] : 0,
                      rk_uct ? GridStartIndex[2] : 0};
  int CurlEnd[3] = {rk_uct ? GridEndIndex[0] : (GridDimension[0] - 1),
                    rk_uct ? GridEndIndex[1] : (GridDimension[1] - 1),
                    rk_uct ? GridEndIndex[2] : (GridDimension[2] - 1)};
  int i, field;

  if (TimeIsBeforeSetLevelTimestep) {
    tN = Time;
    tNp1 = Time + dtFixed;
  } else {
    tN = Time - dtFixed;
    tNp1 = Time;
  }
  if (ComovingCoordinates) {
    CosmologyComputeExpansionFactor(tN, &aN, &dadtN);
    CosmologyComputeExpansionFactor(tNp1, &aNp1, &dadtNp1);
    sqrt_aN = sqrt(aN);
    inv_sqrt_aNp1 = 1. / sqrt(aNp1);
    inv_sqrt_aN = 1. / sqrt_aN;
    //Since MagneticField = OldMagneticField - Curl,
    //we only need to update OldMagneticField to half-comoving
    for (field = 0; field < 3; field++) {
      for (i = 0; i < MagneticSize[field]; i++) {
        OldMagneticField[field][i] *= sqrt_aN;
      }
    }
  }

  MHD_Curl(CurlStart, CurlEnd, 2);
  if (ComovingCoordinates) {
    if (rk_uct) {
      for (field = 0; field < 3; field++) {
        if (GridRank == 1 && field == 0) {
          continue;
        }
        const int md0 = MagneticDims[field][0];
        const int md1 = MagneticDims[field][1];
        for (int kk = CurlStart[2]; kk <= CurlEnd[2] + MHDAdd[2][field]; kk++) {
          for (int jj = CurlStart[1]; jj <= CurlEnd[1] + MHDAdd[1][field]; jj++) {
            for (int ii = CurlStart[0]; ii <= CurlEnd[0] + MHDAdd[0][field]; ii++) {
              MagneticField[field][ii + md0 * (jj + md1 * kk)] *= inv_sqrt_aNp1;
            }
          }
        }
      }
    } else {
      for (field = 0; field < 3; field++) {
        for (i = 0; i < MagneticSize[field]; i++) {
          MagneticField[field][i] *= inv_sqrt_aNp1;
        }
      }
    }
    for (field = 0; field < 3; field++) {
      for (i = 0; i < MagneticSize[field]; i++) {
        OldMagneticField[field][i] *= inv_sqrt_aN;
      }
    }
  }
  const bool preserve_te = (TimeIsBeforeSetLevelTimestep == FALSE) && (NextLevel != NULL) &&
                           (ProperNestingBufferZones != 0 || rk_uct) &&
                           (rk_uct || MHDCTUseSpecificEnergy != FALSE);
  CenterMagneticField(NULL, NULL, preserve_te);

  //Also update AvgElectricField, if this is a subgrid, and
  //after UpdateFromFinerGrids
  if (level > 0 && TimeIsBeforeSetLevelTimestep == FALSE) {
    for (field = 0; field < 3; field++) {
      if (AvgElectricField[field] == NULL)
        ENZO_FAIL("AvgElectricField is null!");

      for (int i = 0; i < ElectricSize[field]; i++) {
        AvgElectricField[field][i] += ElectricField[field][i];
      }
    }  //field
  }  //level>0

  return SUCCESS;
}
