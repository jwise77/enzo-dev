/***********************************************************************
/
/  COMMONLY-USED FRACTION-CONVERSION FUNCTION
/
/  written by: Matthew Turk
/  date:       May, 2011
/
/  PURPOSE:
/   This is a very tiny function.  It has its own source file so it can
/   call ENZO_FAIL.
/
************************************************************************/

#include "preincludes.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "fortran.def"

extern "C" void FORTRAN_NAME(copy3d)(Real *source, Real *dest, int *sdim1, int *sdim2, int *sdim3,
                                     int *ddim1, int *ddim2, int *ddim3, int *sstart1, int *sstart2,
                                     int *sstart3, int *dstart1, int *dstart2, int *dststart3);

// Convert every passive mass-scalar color field (species/metals in code mass density) to a
// dimensionless mass fraction in-place by dividing by BaryonField[DensNum] across active cells
// (GridStartIndex..GridEndIndex). Brings kBaryons host-resident (kReadWrite) on owning rank;
// caller must ensure positive density in active cells.
void grid::ConvertColorFieldsToFractions() {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }
  int DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num, B1Num, B2Num, B3Num;
  int i, j, k, field, index;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }
  for (field = 0; field < NumberOfBaryonFields; field++) {
    if (enzo::chem::is_passive_mass_scalar(FieldType[field])) {
      for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
        for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
          index = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
          for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
            BaryonField[field][index] /= BaryonField[DensNum][index];
          }
        }
      }
    }
  }
}

// Inverse of ConvertColorFieldsToFractions: multiply every passive mass-scalar color field
// in-place by BaryonField[DensNum] across active cells to restore conserved code mass
// densities. Brings kBaryons host-resident (kReadWrite) on the owning MPI rank.
void grid::ConvertColorFieldsFromFractions() {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }
  int DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num, B1Num, B2Num, B3Num;
  int i, j, k, field, index;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }
  for (field = 0; field < NumberOfBaryonFields; field++) {
    if (enzo::chem::is_passive_mass_scalar(FieldType[field])) {
      for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
        for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
          index = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
          for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
            BaryonField[field][index] *= BaryonField[DensNum][index];
          }
        }
      }
    }
  }
}

// Copy GravitatingMassFieldParticles (code mass/density units) aligned at CellLeftEdge into
// caller-allocated dmfield (GridDimension size) via Fortran copy3d when
// level <= MaximumGravityRefinementLevel and the field is non-NULL; otherwise zero dmfield.
// Brings kGravMassParticles host-resident (kReadWrite) on the owning MPI rank.
void grid::CopyDarkMatterFieldForSubgrid(int level, Real *dmfield) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kGravMassParticles, enzo::target::AccessMode::kReadWrite);
  }
  const int size = this->GetGridSize();
  int StartIndex[MAX_DIMENSION];
  int Zero[3] = {0, 0, 0};
  if (level <= MaximumGravityRefinementLevel && GravitatingMassFieldParticles != NULL) {
    for (int dim = 0; dim < MAX_DIMENSION; dim++) {
      StartIndex[dim] =
          enzo::nint((CellLeftEdge[dim][0] - GravitatingMassFieldParticlesLeftEdge[dim]) /
                     GravitatingMassFieldParticlesCellSize);
    }
    FORTRAN_NAME(copy3d)(
        GravitatingMassFieldParticles, dmfield, GravitatingMassFieldParticlesDimension,
        GravitatingMassFieldParticlesDimension + 1, GravitatingMassFieldParticlesDimension + 2,
        GridDimension, GridDimension + 1, GridDimension + 2, Zero, Zero + 1, Zero + 2, StartIndex,
        StartIndex + 1, StartIndex + 2);
  } else {
    for (int i = 0; i < size; i++) {
      dmfield[i] = 0;
    }
  }
}
