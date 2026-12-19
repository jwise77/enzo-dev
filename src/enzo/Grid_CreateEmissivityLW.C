#define DEBUG 0
/***********************************************************************
/
/  GRID CLASS (COMPUTE EMISSIVITY FROM STARS)
/
/  written by: John Wise
/  date:       July, 2009
/  modified1:
/
/  PURPOSE: 
/
************************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "ExternalBoundary.h"
#include "Fluxes.h"
#include "GridList.h"
#include "Grid.h"
#include "Star.h"
#include "RadiationSource.h"
#include "phys_constants.h"

Eint grid::CreateEmissivityLW(Star *AllStars, FLOAT TimeFLD, Real dtFLD) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }
  if (RadiativeTransfer == FALSE || RadiativeTransferFLD == FALSE)
    return SUCCESS;

  Star *cstar;
  Eint i, j, k, index, dim, size, EtaNum, nbins;
  Real energies[MAX_ENERGY_BINS], E_LW, TimeFraction;
  double Luminosity[MAX_ENERGY_BINS], L_LW, CellVolume;

  /* Allocate and compute emissivity field */

  EtaNum = NumberOfBaryonFields;
  FieldType[NumberOfBaryonFields++] = Emissivity0;

  if (MyProcessorNumber == ProcessorNumber) {
    size = 1;
    CellVolume = 1.0;
    for (dim = 0; dim < GridRank; dim++) {
      size *= GridDimension[dim];
      CellVolume *= CellWidth[dim][0];
    }

    /* Get units */

    Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
    GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);

    CellVolume *= enzo::pow(LengthUnits, 3.0);

    this->EnsureBaryonSlabCapacity(NumberOfBaryonFields, size, EtaNum);
    for (i = 0; i < size; i++)
      BaryonField[EtaNum][i] = 0.0;

    /* Loop over all stars (because these may be contained in child
       subgrids) and fill in emissivity field */

    if (ProblemType != 50) {  // Photon test

      for (cstar = AllStars; cstar; cstar = cstar->NextStar) {
        if (this->PointInGrid(cstar->pos) == FALSE || cstar->IsActive() == FALSE)
          continue;

        /* Get if the star will die in the next timestep and calculate
	   factor to reduce the emissivity */

        if (cstar->BirthTime + cstar->LifeTime < TimeFLD + dtFLD)
          TimeFraction = (cstar->BirthTime + cstar->LifeTime - TimeFLD) / dtFLD;
        else
          TimeFraction = 1.0;

        cstar->ComputePhotonRates(TimeUnits, nbins, energies, Luminosity);
        E_LW = energies[3];
        L_LW = Luminosity[3];

        i = Eint((cstar->pos[0] - GridLeftEdge[0]) / CellWidth[0][0]);
        j = Eint((cstar->pos[1] - GridLeftEdge[1]) / CellWidth[1][0]);
        k = Eint((cstar->pos[2] - GridLeftEdge[2]) / CellWidth[2][0]);
        index = GRIDINDEX(i, j, k);

        BaryonField[EtaNum][index] += L_LW * E_LW * erg_eV / CellVolume * TimeFraction;

      }  // ENDFOR stars

    }  // ENDIF ProblemType != 50

    // Photon test problem
    else {
      RadiationSourceEntry *RS;

      // Convert from #/s to RT units
      double LConv = (double)TimeUnits / pow(LengthUnits, 3);

      for (RS = GlobalRadiationSources->NextSource; RS; RS = RS->NextSource) {
        if (this->PointInGrid(RS->Position) == FALSE)
          continue;

        /* Get if the star will die in the next timestep and calculate
	   factor to reduce the emissivity */

        if (RS->CreationTime + RS->LifeTime < TimeFLD + dtFLD)
          TimeFraction = (RS->CreationTime + RS->LifeTime - TimeFLD) / dtFLD;
        else
          TimeFraction = 1.0;

        Eint lw_bin = -1;
        for (Eint ebin = 0; ebin < RS->EnergyBins; ebin++) {
          if (RS->Energy[ebin] >= 11.2 && RS->Energy[ebin] < 13.6) {
            lw_bin = ebin;
            break;
          }
        }
        if (lw_bin >= 0) {
          E_LW = RS->Energy[lw_bin];
          L_LW = RS->Luminosity * RS->SED[lw_bin] / LConv;
        } else if (RS->EnergyBins > 3) {
          E_LW = RS->Energy[3];
          L_LW = RS->Luminosity * RS->SED[3] / LConv;
        } else {
          E_LW = 12.8;
          L_LW = RS->LWLuminosity / LConv;
        }

        i = Eint((RS->Position[0] - GridLeftEdge[0]) / CellWidth[0][0]);
        j = Eint((RS->Position[1] - GridLeftEdge[1]) / CellWidth[1][0]);
        k = Eint((RS->Position[2] - GridLeftEdge[2]) / CellWidth[2][0]);
        index = GRIDINDEX(i, j, k);

        BaryonField[EtaNum][index] += L_LW * E_LW * erg_eV / CellVolume * TimeFraction;

      }  // ENDFOR stars
    }

  }  // ENDIF MyProcessor == ProcessorNumber

  return SUCCESS;
}
