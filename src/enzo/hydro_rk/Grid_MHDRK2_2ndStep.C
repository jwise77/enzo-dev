/***********************************************************************
/
/  GRID CLASS (RUNGE-KUTTA SECOND STEP)
/
/  written by: Peng Wang
/  date:       June, 2007
/  modified1:
/
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "TopGridData.h"
#include "Grid.h"
#include "EnzoScratchPool.h"

double ReturnWallTime();
Eint MHDTimeUpdate_CUDA(Real **Prim, Eint GridDimension[], Eint GridStartIndex[],
                        Eint GridEndIndex[], Eint GridRank, Real dtdx, Real dt, Real C_h, Real C_p,
                        Real cTheta_Limiter);

Eint grid::MHDRK2_2ndStep(fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Eint level,
                          ExternalBoundary *Exterior)
/*
    NumberOfSubgrids: the actual number of subgrids + 1
    SubgridFluxes[NumberOfSubgrids]
  */
{
  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  if (NumberOfBaryonFields == 0) {
    return SUCCESS;
  }
  TIMER_START("MHDRK2");

#ifdef ECUDA
  if (UseCUDA) {
    this->CudaMHDRK2_2ndStep(SubgridFluxes, NumberOfSubgrids, level, Exterior);
    TIMER_STOP("MHDRK2");
    return SUCCESS;
  }
#endif

  Real *Prim[NEQ_MHD + NSpecies + NColor];
  Real *OldPrim[NEQ_MHD + NSpecies + NColor];

  this->ReturnHydroRKPointers(Prim, false);
  this->ReturnOldHydroRKPointers(OldPrim, false);

  if (StellarWindFeedback)
    this->ReduceWindBoundary();

  Real *dU[NEQ_MHD + NSpecies + NColor];
  Eint size = 1;
  for (Eint dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  Eint activesize = 1;
  for (Eint dim = 0; dim < GridRank; dim++)
    activesize *= (GridDimension[dim] - 2 * NumberOfGhostZones);

  for (Eint field = 0; field < NEQ_MHD + NSpecies + NColor; field++) {
    dU[field] = new Real[activesize];
  }

  auto free_dU = [&]() {
    for (Eint field = 0; field < NEQ_MHD + NSpecies + NColor; field++) {
      delete[] dU[field];
    }
  };

  this->ReturnHydroRKPointers(Prim,
                              true);  //##### added! because Hydro3D needs fractions for species

  Real MinimumSupportEnergyCoefficient = 0;
  if (UseMinimumPressureSupport && level == MaximumRefinementLevel)
    if (this->SetMinimumSupport(MinimumSupportEnergyCoefficient) == FAIL) {
      free_dU();
      TIMER_STOP("MHDRK2");
      ENZO_FAIL("Error in grid->SetMinimumSupport");
    }

  /* Compute dU */

  Eint fallback = 0;
  if (this->MHD3D(Prim, dU, dtFixed, SubgridFluxes, NumberOfSubgrids, 0.5,
                  MinimumSupportEnergyCoefficient, fallback) == FAIL) {
    free_dU();
    TIMER_STOP("MHDRK2");
    return FAIL;
  }

  /* Add source terms */

  this->MHDSourceTerms(dU, MinimumSupportEnergyCoefficient);

  /* Update primitive variables */

  if (this->UpdateMHDPrim(dU, 0.5, 0.5) == FAIL) {
    // fall back to zero order scheme
    enzo::print(stderr, "Grid_MHDRK2_2ndStep: Falling back to zero order at RK 2nd step\n");

    this->CopyOldBaryonFieldToBaryonField();
    // change species from density to mass fraction
    for (Eint ns = NEQ_MHD; ns < NEQ_MHD + NSpecies + NColor; ns++) {
      for (Eint n = 0; n < size; n++) {
        Prim[ns][n] /= Prim[iden][n];
      }
    }

    this->ZeroFluxes(SubgridFluxes, NumberOfSubgrids);
    fallback = 1;
    if (this->MHD3D(Prim, dU, dtFixed, SubgridFluxes, NumberOfSubgrids, 0.5,
                    MinimumSupportEnergyCoefficient, fallback) == FAIL) {
      free_dU();
      TIMER_STOP("MHDRK2");
      return FAIL;
    }
    this->MHDSourceTerms(dU, MinimumSupportEnergyCoefficient);
    if (this->UpdateMHDPrim(dU, 0.5, 0.5) == FAIL) {
      enzo::print(stderr, "Grid_MHDRK2_2ndStep: Fallback failed, give up...\n");
      free_dU();
      TIMER_STOP("MHDRK2");
      return FAIL;
    }
  }

  free_dU();

  TIMER_STOP("MHDRK2");

  /* If we're supposed to be outputting on Density, we need to update
  the current maximum value of that Density. */

  if (OutputOnDensity == 1 || StopFirstTimeAtDensity > 0. ||
      StopFirstTimeAtMetalEnrichedDensity > 0.) {
    Eint DensNum = FindField(Density, FieldType, NumberOfBaryonFields);
    Real *MetalPointer = NULL;
    enzo::ScratchScope diag_scratch;

    if (StopFirstTimeAtMetalEnrichedDensity > 0.) {
      enzo::ctx::ColourFieldIndices colours;
      colours.Metal = FindField(Metallicity, FieldType, NumberOfBaryonFields);
      colours.SNColour = FindField(SNColour, FieldType, NumberOfBaryonFields);
      Eint MetalFieldPresent = FALSE;
      MetalPointer = this->ResolveTotalMetalField(size, colours, diag_scratch, MetalFieldPresent);
      if (MetalFieldPresent == FALSE) {
        ENZO_FAIL("StopFirstTimeAtMetalEnrichedDensity is set, but no metal field is present.\n");
      }
    }

    for (Eint i = 0; i < size; i++) {
      CurrentMaximumDensity = enzo::max(BaryonField[DensNum][i], CurrentMaximumDensity);
      if (StopFirstTimeAtMetalEnrichedDensity > 0. &&
          (MetalPointer[i] / BaryonField[DensNum][i]) > EnrichedMetalFraction) {
        CurrentMaximumMetalEnrichedDensity =
            enzo::max(BaryonField[DensNum][i], CurrentMaximumMetalEnrichedDensity);
      }
    }
  }

  return SUCCESS;
}
