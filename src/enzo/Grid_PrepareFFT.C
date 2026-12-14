/***********************************************************************
/
/  PREPARE FOR A PARALLEL FFT
/
/  written by: Greg Bryan
/  date:       January, 1998
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

extern "C" void FORTRAN_NAME(copy3d)(Real *source, Real *dest, Eint *sdim1, Eint *sdim2,
                                     Eint *sdim3, Eint *ddim1, Eint *ddim2, Eint *ddim3,
                                     Eint *sstart1, Eint *sstart2, Eint *sstart3, Eint *dstart1,
                                     Eint *dstart2, Eint *dststart3);

Eint grid::PrepareFFT(region *InitialRegion, Eint Field, Eint DomainDim[]) {
  Eint dim, size;
  Real DomainCellSize[MAX_DIMENSION];

  /* Set Domain parameters. */

  for (dim = 0; dim < GridRank; dim++) {
    DomainCellSize[dim] = GravitatingMassFieldCellSize;
    DomainDim[dim] = enzo::nint((DomainRightEdge[dim] - DomainLeftEdge[dim]) / DomainCellSize[dim]);
  }
  for (dim = GridRank; dim < MAX_DIMENSION; dim++) {
    DomainCellSize[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
    DomainDim[dim] = 1;
  }

  /* -------------------------------------------------- */
  /* Generate a description of the initial data layout. */

  Eint GravDim[] = {1, 1, 1}, Zero[] = {0, 0, 0}, GravStart[] = {0, 0, 0};

  /* Set start index and dimension of region,
     and add 2 if we are on the right-hand side of the x-dimension,
     which is required for the real-to-complex FFT. */

  for (dim = 0, size = 1; dim < GridRank; dim++) {
    InitialRegion->StartIndex[dim] =
        enzo::nint((GridLeftEdge[dim] - DomainLeftEdge[dim]) / DomainCellSize[dim]);
    GravDim[dim] = GravitatingMassFieldDimension[dim];
    GravStart[dim] =
        enzo::nint((GridLeftEdge[dim] - GravitatingMassFieldLeftEdge[dim]) / DomainCellSize[dim]);
    InitialRegion->RegionDim[dim] = GridEndIndex[dim] - GridStartIndex[dim] + 1;
    if (InitialRegion->StartIndex[dim] + InitialRegion->RegionDim[dim] == DomainDim[dim] &&
        dim == 0) {
      InitialRegion->RegionDim[dim] += 2;
      //      InitialRegion->RegionDim[dim] += 0;
    }
    size *= InitialRegion->RegionDim[dim];
  }
  DomainDim[0] += 2;

  /* set start index and region for unused dims. */

  for (dim = GridRank; dim < MAX_DIMENSION; dim++) {
    InitialRegion->StartIndex[dim] = 0;
    InitialRegion->RegionDim[dim] = 1;
  }

  /* Set processor number where data lives. */

  InitialRegion->Processor = ProcessorNumber;
  InitialRegion->Data = NULL;

  /* If the data is on this processor then copy it to a new region. */

  if (MyProcessorNumber == InitialRegion->Processor) {
    /* Set FieldPointer to the appropriate field. */

    Real *FieldPointer = NULL;
    if (Field == GRAVITATING_MASS_FIELD) {
      this->RequireOnHost(enzo::target::kGravMass, enzo::target::AccessMode::kReadOnly);
      FieldPointer = GravitatingMassField;
    }
    if (Field == POTENTIAL_FIELD) {
      this->RequireOnHost(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
      FieldPointer = PotentialField;
    }
    if (FieldPointer == NULL) {
      ENZO_VFAIL("Field type {} not recognized.\n", Field)
    }

    InitialRegion->Data = new Real[size];

    FORTRAN_NAME(copy3d)(FieldPointer, InitialRegion->Data, GravDim, GravDim + 1, GravDim + 2,
                         InitialRegion->RegionDim, InitialRegion->RegionDim + 1,
                         InitialRegion->RegionDim + 2, Zero, Zero + 1, Zero + 2, GravStart,
                         GravStart + 1, GravStart + 2);

    /* Delete old field. */

    if (Field == GRAVITATING_MASS_FIELD) {
      //      delete FieldPointer;
      //      GravitatingMassField = NULL;
    }
    if (Field == POTENTIAL_FIELD) {
      this->ReleasePotentialSlab();
    }

  }  // end: if (MyProcessorNumber == ...)

  return SUCCESS;
}
