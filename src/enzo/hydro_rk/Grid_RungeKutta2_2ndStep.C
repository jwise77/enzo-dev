/***********************************************************************
/
/  GRID CLASS (SECOND STEP OF RUNGE-KUTTA INTEGRATION)
/
/  written by: Peng Wang
/  date:       May, 2007
/  modified1:
/
/
************************************************************************/

#include <stdio.h>
#include <math.h>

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
Eint HydroTimeUpdate_CUDA(Real **Prim, Eint GridDimension[], Eint GridStartIndex[],
                          Eint GridEndIndex[], Eint GridRank, Real dtdx, Real dt);

Eint grid::RungeKutta2_2ndStep(fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Eint level,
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

  Real *Prim[NEQ_HYDRO + NSpecies + NColor];
  Real *OldPrim[NEQ_HYDRO + NSpecies + NColor];
  this->ReturnHydroRKPointers(Prim, false);
  this->ReturnOldHydroRKPointers(OldPrim, false);

#ifdef ECUDA
  if (UseCUDA == 1) {
    FLOAT dtdx = dtFixed / CellWidth[0][0];
    double time3 = ReturnWallTime();
    if (HydroTimeUpdate_CUDA(Prim, GridDimension, GridStartIndex, GridEndIndex, GridRank, dtdx,
                             dtFixed) == FAIL) {
      enzo::print("RK2: MHDTimeUpdate_CUDA failed.\n");
      return FAIL;
    }

    double time2 = ReturnWallTime();

    for (Eint field = ivx; field <= ietot; field++) {
      for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
        for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
          for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
            Eint igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
            Prim[field][igrid] *= Prim[iden][igrid];
            OldPrim[field][igrid] *= OldPrim[iden][igrid];
          }
        }
      }
    }

    for (Eint field = 0; field < NEQ_HYDRO; field++) {
      for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
        for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
          for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
            Eint igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
            Prim[field][igrid] = 0.5 * (OldPrim[field][igrid] + Prim[field][igrid]);
          }
        }
      }
    }

    for (Eint field = ivx; field <= ietot; field++) {
      for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
        for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
          for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
            Eint igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
            Prim[field][igrid] /= Prim[iden][igrid];
            OldPrim[field][igrid] /= OldPrim[iden][igrid];
          }
        }
      }
    }

    return SUCCESS;

  }  // if UseCUDA == 1
#endif /* ECUDA */

  Eint size = 1;
  for (Eint dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  Eint activesize = 1;
  for (Eint dim = 0; dim < GridRank; dim++)
    activesize *= (GridDimension[dim] - 2 * NumberOfGhostZones);

  Real *dU[NEQ_HYDRO + NSpecies + NColor];
  for (Eint field = 0; field < NEQ_HYDRO + NSpecies + NColor; field++) {
    dU[field] = new Real[activesize];
    for (Eint i = 0; i < activesize; i++) {
      dU[field][i] = 0.0;
    }
  }

  auto free_dU = [&]() {
    for (Eint field = 0; field < NEQ_HYDRO + NSpecies + NColor; field++) {
      delete[] dU[field];
    }
  };

  this->ReturnHydroRKPointers(Prim,
                              true);  //##### added! because Hydro3D needs fractions for species

  Real MinimumSupportEnergyCoefficient = 0;
  if (UseMinimumPressureSupport == TRUE && level == MaximumRefinementLevel)
    if (this->SetMinimumSupport(MinimumSupportEnergyCoefficient) == FAIL) {
      free_dU();
      ENZO_FAIL("Error in grid->SetMinimumSupport");
    }

  // compute dU
  Eint fallback = 0;
  if (this->Hydro3D(Prim, dU, dtFixed, SubgridFluxes, NumberOfSubgrids, 0.5,
                    MinimumSupportEnergyCoefficient, fallback) == FAIL) {
    free_dU();
    return FAIL;
  }

  this->SourceTerms(dU, MinimumSupportEnergyCoefficient);

  if (this->UpdatePrim(dU, 0.5, 0.5) == FAIL) {
    // fall back to zero order scheme
    enzo::print("Falling back to zero order at RK 2nd step\n");

    this->CopyOldBaryonFieldToBaryonField();
    // change species from density to mass fraction
    for (Eint ns = NEQ_HYDRO; ns < NEQ_HYDRO + NSpecies + NColor; ns++) {
      for (Eint n = 0; n < size; n++) {
        Prim[ns][n] /= Prim[iden][n];
      }
    }

    this->ZeroFluxes(SubgridFluxes, NumberOfSubgrids);
    fallback = 1;
    if (this->Hydro3D(Prim, dU, dtFixed, SubgridFluxes, NumberOfSubgrids, 0.5,
                      MinimumSupportEnergyCoefficient, fallback) == FAIL) {
      free_dU();
      return FAIL;
    }
    this->SourceTerms(dU, MinimumSupportEnergyCoefficient);
    if (this->UpdatePrim(dU, 0.5, 0.5) == FAIL) {
      enzo::print("Fallback failed, give up...\n");
      free_dU();
      return FAIL;
    }
  }

  free_dU();

  //  PerformanceTimers[1] += ReturnWallTime() - time1;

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
