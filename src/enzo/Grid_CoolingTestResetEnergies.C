/***********************************************************************
/
/  GRID CLASS (Adjust internal energies for cooling test problem.)
/
/  written by: Britton Smith
/  date:       February, 2008
/  modified1:
/
/  PURPOSE: Adjust internal energies to keep temperature constant as mu changes.
/
/  RETURNS: FAIL or SUCCESS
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
#include "Grid.h"
#include "EnzoGridContext.h"
#include "phys_constants.h"

#define DEFAULT_MU 0.6

// For cooling test ProblemType == 62 with TestProblemData.ResetEnergies and MultiSpecies >= 1,
// recomputes specific total energy [code VelocityUnits^2] along a log-spaced temperature ramp
// over axis k from evolving species densities via e = T(k) / (TemperatureUnits * mu *
// (Gamma - 1)). Mirrors GasEnergy when DualEnergyFormalism is enabled. Host-only; requires
// kBaryons kReadWrite on the owning rank.
int grid::CoolingTestResetEnergies() {
  /* Return if this doesn't concern us. */

  if ((ProblemType != 62) || !(TestProblemData.ResetEnergies)) {
    return SUCCESS;
  }

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons,
                      enzo::target::AccessMode::
                          kReadWrite);  // Mu never varies for MultiSpecies = 0, so nothing to do.
  if (MultiSpecies < 1) {
    return SUCCESS;
  }

  /* declarations */

  int i, j, k, index;
  Real temperatureSlope;
  Real mu;

  enzo::ctx::PhysicsContextOptions opts;
  opts.include_hydro = true;
  opts.include_species = true;
  opts.include_units = true;
  const auto ctx = this->BuildPhysicsContext(opts);

  const Real TemperatureUnits = ctx.units.TemperatureUnits;
  const int DensNum = ctx.hydro.Dens;
  const int GENum = ctx.hydro.GE;
  const int TENum = ctx.hydro.TE;
  const int DeNum = ctx.species.De;
  const int HINum = ctx.species.HI;
  const int HIINum = ctx.species.HII;
  const int HeINum = ctx.species.HeI;
  const int HeIINum = ctx.species.HeII;
  const int HeIIINum = ctx.species.HeIII;
  const int HMNum = ctx.species.HM;
  const int H2INum = ctx.species.H2I;
  const int H2IINum = ctx.species.H2II;
  const int DINum = ctx.species.DI;
  const int DIINum = ctx.species.DII;
  const int HDINum = ctx.species.HDI;

  temperatureSlope =
      log10(TestProblemData.MaximumTemperature / TestProblemData.MinimumTemperature) /
      (GridEndIndex[2] - GridStartIndex[2]);

  // Reset internal energies from temperature.

  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {      // Temperature
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {    // Metallicity
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {  // H NumberDensity

        index = i + j * GridDimension[0] + k * GridDimension[0] * GridDimension[1];

        // calculate mu

        mu = BaryonField[DeNum][index] + BaryonField[HINum][index] + BaryonField[HIINum][index] +
             (BaryonField[HeINum][index] + BaryonField[HeIINum][index] +
              BaryonField[HeIIINum][index]) /
                 4.0;
        if (MultiSpecies > 1) {
          mu += BaryonField[HMNum][index] +
                (BaryonField[H2INum][index] + BaryonField[H2IINum][index]) / 2.0;
        }
        if (MultiSpecies > 2) {
          mu += (BaryonField[DINum][index] + BaryonField[DIINum][index]) / 2.0 +
                (BaryonField[HDINum][index] / 3.0);
        }
        mu = BaryonField[DensNum][index] / mu;

        BaryonField[TENum][index] = pow(10, ((temperatureSlope * (k - GridStartIndex[2])) +
                                             log10(TestProblemData.MinimumTemperature))) /
                                    TemperatureUnits / mu / (Gamma - 1.0);

        if (DualEnergyFormalism)
          BaryonField[GENum][index] = BaryonField[TENum][index];
      }
    }
  }

  return SUCCESS;
}
