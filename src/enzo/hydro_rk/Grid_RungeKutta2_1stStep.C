/***********************************************************************
/
/  GRID CLASS (FIRST STEP OF RUNGE-KUTTA INTEGRATION)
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

double ReturnWallTime();
Eint HydroTimeUpdate_CUDA(Real **Prim, Eint GridDimension[], Eint GridStartIndex[],
                          Eint GridEndIndex[], Eint GridRank, Real dtdx, Real dt);

Eint grid::RungeKutta2_1stStep(fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Eint level,
                               ExternalBoundary *Exterior) {
  /*
    NumberOfSubgrids: the actual number of subgrids + 1
    SubgridFluxes[NumberOfSubgrids]
  */
  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  if (NumberOfBaryonFields == 0) {
    return SUCCESS;
  }

  this->RequireOnHost(enzo::target::kBaryons | enzo::target::kOldBaryons | enzo::target::kAccel,
                      enzo::target::AccessMode::kReadWrite);

  /* allocate space for fluxes */
  Eint fluxsize;
  for (Eint subgrid = 0; subgrid < NumberOfSubgrids; subgrid++) {
    for (Eint flux = 0; flux < GridRank; flux++) {
      fluxsize = 1;
      for (Eint j = 0; j < GridRank; j++) {
        fluxsize *= SubgridFluxes[subgrid]->LeftFluxEndGlobalIndex[flux][j] -
                    SubgridFluxes[subgrid]->LeftFluxStartGlobalIndex[flux][j] + 1;
      }

      for (Eint j = GridRank; j < 3; j++) {
        SubgridFluxes[subgrid]->LeftFluxStartGlobalIndex[flux][j] = 0;
        SubgridFluxes[subgrid]->LeftFluxEndGlobalIndex[flux][j] = 0;
        SubgridFluxes[subgrid]->RightFluxStartGlobalIndex[flux][j] = 0;
        SubgridFluxes[subgrid]->RightFluxEndGlobalIndex[flux][j] = 0;
      }

      for (Eint field = 0; field < NumberOfBaryonFields; field++) {
        if (SubgridFluxes[subgrid]->LeftFluxes[field][flux] == NULL) {
          SubgridFluxes[subgrid]->LeftFluxes[field][flux] = new Real[fluxsize];
        }
        if (SubgridFluxes[subgrid]->RightFluxes[field][flux] == NULL)
          SubgridFluxes[subgrid]->RightFluxes[field][flux] = new Real[fluxsize];
        for (Eint n = 0; n < fluxsize; n++) {
          SubgridFluxes[subgrid]->LeftFluxes[field][flux][n] = 0.0;
          SubgridFluxes[subgrid]->RightFluxes[field][flux][n] = 0.0;
        }
      }

      for (Eint field = NumberOfBaryonFields; field < MAX_NUMBER_OF_BARYON_FIELDS; field++) {
        SubgridFluxes[subgrid]->LeftFluxes[field][flux] = NULL;
        SubgridFluxes[subgrid]->RightFluxes[field][flux] = NULL;
      }

    }  // next flux

    for (Eint flux = GridRank; flux < 3; flux++) {
      for (Eint field = 0; field < MAX_NUMBER_OF_BARYON_FIELDS; field++) {
        SubgridFluxes[subgrid]->LeftFluxes[field][flux] = NULL;
        SubgridFluxes[subgrid]->RightFluxes[field][flux] = NULL;
      }
    }

  }  // end of loop over subgrids

  Real *Prim[NEQ_HYDRO + NSpecies + NColor];
  this->ReturnHydroRKPointers(Prim, false);

  // RK2 first step
#ifdef ECUDA
  if (UseCUDA == 1) {
    FLOAT dtdx = dtFixed / CellWidth[0][0];
    double time2 = ReturnWallTime();
    if (HydroTimeUpdate_CUDA(Prim, GridDimension, GridStartIndex, GridEndIndex, GridRank, dtdx,
                             dtFixed) == FAIL) {
      enzo::print("RK1: HydroTimeUpdate_CUDA failed.\n");
      return FAIL;
    }
    return SUCCESS;
  }
#endif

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

  this->ReturnHydroRKPointers(Prim,
                              true);  //##### added! because Hydro3D needs fractions for species

  Real MinimumSupportEnergyCoefficient = 0;
  if (UseMinimumPressureSupport == TRUE && level == MaximumRefinementLevel)
    if (this->SetMinimumSupport(MinimumSupportEnergyCoefficient) == FAIL) {
      ENZO_FAIL("Error in grid->SetMinimumSupport");
    }

  // compute dU
  Eint fallback = 0;
  if (this->Hydro3D(Prim, dU, dtFixed, SubgridFluxes, NumberOfSubgrids, 0.5,
                    MinimumSupportEnergyCoefficient, fallback) == FAIL) {
    return FAIL;
  }

  this->SourceTerms(dU, MinimumSupportEnergyCoefficient);

  if (this->UpdatePrim(dU, 1.0, 1.0) == FAIL) {
    enzo::print("Falling back to zero order at RK 1st step\n");
    // fall back to zero order scheme
    this->CopyOldBaryonFieldToBaryonField();
    for (Eint ns = NEQ_HYDRO; ns < NEQ_HYDRO + NSpecies + NColor; ns++) {
      // change species from density to mass fraction
      for (Eint n = 0; n < size; n++) {
        Prim[ns][n] /= Prim[iden][n];
      }
    }
    this->ZeroFluxes(SubgridFluxes, NumberOfSubgrids);
    fallback = 1;
    if (this->Hydro3D(Prim, dU, dtFixed, SubgridFluxes, NumberOfSubgrids, 0.5,
                      MinimumSupportEnergyCoefficient, fallback) == FAIL) {
      return FAIL;
    }
    this->SourceTerms(dU, MinimumSupportEnergyCoefficient);
    if (this->UpdatePrim(dU, 1.0, 1.0) == FAIL) {
      enzo::print("Fallback failed, give up...\n");
      return FAIL;
    }
  }

  for (Eint field = 0; field < NEQ_HYDRO + NSpecies + NColor; field++) {
    delete[] dU[field];
  }
  //  PerformanceTimers[1] += ReturnWallTime() - time1;
  return SUCCESS;
}
