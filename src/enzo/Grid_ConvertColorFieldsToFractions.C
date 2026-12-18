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

extern "C" void FORTRAN_NAME(copy3d)(Real *source, Real *dest, Eint *sdim1, Eint *sdim2,
                                     Eint *sdim3, Eint *ddim1, Eint *ddim2, Eint *ddim3,
                                     Eint *sstart1, Eint *sstart2, Eint *sstart3, Eint *dstart1,
                                     Eint *dstart2, Eint *dststart3);

void grid::ConvertColorFieldsToFractions() {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }
  /* Convert the species densities into fractional densities (i.e. divide
     by total baryonic density).  At the end we will multiply by the new
     density so that species fractions are maintained. */
  Eint DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num, B1Num, B2Num, B3Num;
  Eint i, j, k, field, index;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }
  for (field = 0; field < NumberOfBaryonFields; field++)
    /* Note how fragile this color field detection mechanism is */
    if ((FieldType[field] >= ElectronDensity && FieldType[field] <= ExtraType1) ||
        FieldType[field] == MetalSNIaDensity || FieldType[field] == MetalSNIIDensity)
      for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
        for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
          index = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
          for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++)
            BaryonField[field][index] /= BaryonField[DensNum][index];
        }
}

void grid::ConvertColorFieldsFromFractions() {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }
  /* Convert the species densities into fractional densities (i.e. divide
     by total baryonic density).  At the end we will multiply by the new
     density so that species fractions are maintained. */
  Eint DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num, B1Num, B2Num, B3Num;
  Eint i, j, k, field, index;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }
  for (field = 0; field < NumberOfBaryonFields; field++)
    /* Note how fragile this color field detection mechanism is */
    if ((FieldType[field] >= ElectronDensity && FieldType[field] <= ExtraType1) ||
        FieldType[field] == MetalSNIaDensity || FieldType[field] == MetalSNIIDensity)
      for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
        for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
          index = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
          for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++)
            BaryonField[field][index] *= BaryonField[DensNum][index];
        }
}

void grid::CopyDarkMatterFieldForSubgrid(Eint level, Real *dmfield) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kGravMassParticles, enzo::target::AccessMode::kReadWrite);
  }
  const Eint size = this->GetGridSize();
  Eint StartIndex[MAX_DIMENSION];
  Eint Zero[3] = {0, 0, 0};
  if (level <= MaximumGravityRefinementLevel && GravitatingMassFieldParticles != NULL) {
    for (Eint dim = 0; dim < MAX_DIMENSION; dim++) {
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
    for (Eint i = 0; i < size; i++) {
      dmfield[i] = 0;
    }
  }
}
