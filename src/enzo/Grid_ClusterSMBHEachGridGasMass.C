/***********************************************************************
/
/  GRID: ADD RADIO-MODE JET-LIKE FEEDBACK BASED ON STATIC SMBH
/
/  written by: Yuan Li and Greg Bryan
/  date:       May, 2012
/  modified1: 
/
/  PURPOSE:
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <time.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"

//define global variable here
extern Real ClusterSMBHColdGasMass;

// Accumulate cold gas mass within the cubic SMBH accretion disk (half-width
// ClusterSMBHDiskRadius in kpc, centered on PointSourceGravityPosition) into global
// ClusterSMBHColdGasMass (code mass) for MaximumRefinementLevel grids on MyProcessorNumber.
// Brings kBaryons to host, computes temperature (K) to select cells below 3.0e4 K (or
// 3.0e8 K in Bondi mode 4), and sets ClusterSMBHAccretionTime = dtFixed * TimeUnits (s)
// when ClusterSMBHCalculateGasMass == 4.
int grid::ClusterSMBHEachGridGasMass(int level) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(
      enzo::target::kBaryons,
      enzo::target::AccessMode::kReadWrite); /* Return if not on most-refined level. */

  if (level != MaximumRefinementLevel)
    return SUCCESS;

  int DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) ==
      FAIL)  ///this or thisgrid
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");

  /* Compute the cold disk gas region
     (assume the center of the disk is PointSourceGravityPosition) */

  FLOAT DiskLeftCorner[MAX_DIMENSION], DiskRightCorner[MAX_DIMENSION];

  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1, TimeUnits = 1.0,
       VelocityUnits = 1.0;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }

  int dim = 0;
  Real DiskRadius;  //ClusterSMBHDiskRadius = 0.5;  ClusterSMBHDiskRadiu now a parameter.
  DiskRadius = ClusterSMBHDiskRadius * kpc_cm / LengthUnits;  //from kpc to codeunits
  for (dim = 0; dim < GridRank; dim++) {
    DiskLeftCorner[dim] = PointSourceGravityPosition[dim] - DiskRadius;
    DiskRightCorner[dim] = PointSourceGravityPosition[dim] + DiskRadius;
  }

  /* Compute indices of disk region. */

  int DiskStartIndex[MAX_DIMENSION], DiskEndIndex[MAX_DIMENSION];

  for (dim = 0; dim < GridRank; dim++) {
    /* Compute start and end indices of jet */

    DiskStartIndex[dim] = enzo::nint(
        (DiskLeftCorner[dim] - CellLeftEdge[dim][0] - 0.5 * CellWidth[dim][0]) / CellWidth[dim][0]);
    DiskEndIndex[dim] =
        enzo::nint((DiskRightCorner[dim] - CellLeftEdge[dim][0] - 0.5 * CellWidth[dim][0]) /
                   CellWidth[dim][0]);
    DiskStartIndex[dim] = enzo::max(DiskStartIndex[dim], GridStartIndex[dim]);
    DiskEndIndex[dim] = enzo::min(DiskEndIndex[dim], GridEndIndex[dim]);
    /* If Disk is not on this grid, return. */

    if (DiskStartIndex[dim] > GridEndIndex[dim] || DiskEndIndex[dim] < GridStartIndex[dim])
      return SUCCESS;

  }  // end: loop over dim

  int i, j, k, size = GridDimension[0] * GridDimension[1] * GridDimension[2];
  Real ColdGasTemperature = 3.0e4;  //in K--parameter?
  if (ClusterSMBHCalculateGasMass == 4) {
    ColdGasTemperature = 3.0e8;  //basically whatever--everything gets accreted
  }
  Real *BaryonFieldTemperature = new Real[size];  // i.e. temperature
  if (BaryonFieldTemperature == NULL)
    ENZO_FAIL("Unable to allocate Temperature field in Grid_ClusterSMBHEachGridGasMass.");
  this->ComputeTemperatureField(BaryonFieldTemperature);
  for (k = DiskStartIndex[2]; k <= DiskEndIndex[2]; k++) {
    for (j = DiskStartIndex[1]; j <= DiskEndIndex[1]; j++) {
      for (i = DiskStartIndex[0]; i <= DiskEndIndex[0]; i++) {
        if (BaryonFieldTemperature[GRIDINDEX_NOGHOST(i, j, k)] < ColdGasTemperature)
          ClusterSMBHColdGasMass +=
              BaryonField[DensNum][GRIDINDEX_NOGHOST(i, j, k)] *
              enzo::pow(
                  CellWidth[0][0],
                  3);  //Assuming it is refined to the highest refinement level (otherwise we should use the CellWidth at the exact position.)
      }
    }
  }
  if (ClusterSMBHCalculateGasMass == 4) {
    ClusterSMBHAccretionTime = dtFixed * TimeUnits; /*now in s*/
  }
  delete[] BaryonFieldTemperature;
  return SUCCESS;
}
