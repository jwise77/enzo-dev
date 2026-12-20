/***********************************************************************
/
/  GRID CLASS (SOLVE THE ANALYTICAL SOLUTION FOR FREE-FALL COLLAPSE)
/
/  written by: Britton Smith
/  date:       October, 2010
/  modified1:  
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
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
#include "fortran.def"
#include "CosmologyParameters.h"
#include "phys_constants.h"
#include "EnzoScratchPool.h"

Eint grid::SolveOneZoneFreefall() {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  this->DebugCheck("SolveRadiativeCooling");

  const auto ctx = this->BuildPhysicsContext(enzo::ctx::PhysicsContextOptions::Cooling());
  const Eint size = ctx.size;
  const Eint DensNum = ctx.hydro.Dens;
  const Eint GENum = ctx.hydro.GE;
  const Eint TENum = ctx.hydro.TE;
  const Eint DeNum = ctx.species.De;
  const Eint HINum = ctx.species.HI;
  const Eint HIINum = ctx.species.HII;
  const Eint HeINum = ctx.species.HeI;
  const Eint HeIINum = ctx.species.HeII;
  const Eint HeIIINum = ctx.species.HeIII;
  const Eint HMNum = ctx.species.HM;
  const Eint H2INum = ctx.species.H2I;
  const Eint H2IINum = ctx.species.H2II;
  const Eint DINum = ctx.species.DI;
  const Eint DIINum = ctx.species.DII;
  const Eint HDINum = ctx.species.HDI;
  const Real DensityUnits = ctx.units.DensityUnits;

  Eint i, j, k, t, index;
  enzo::ScratchScope scratch;
  const std::size_t n_cells = static_cast<std::size_t>(size);

  /* Get gamma field for updating densities and energies. */

  Real *gamma_field = scratch.alloc<Real>(n_cells);
  if (this->ComputeGammaField(gamma_field) == FAIL) {
    ENZO_FAIL("Error in grid->ComputeGammaField.\n");
  }

  /* Compute pressure field. */
  Real *pressure = scratch.alloc<Real>(n_cells);
  if (this->ComputePressure(Time, pressure) == FAIL) {
    ENZO_FAIL("Error in grid->ComputePressure.\n");
  }

  /* Compute ratio of pressure gradient force to graviational force.
     Equation 9 of Omukai et al (2005). */

  Real *force_factor = scratch.alloc<Real>(n_cells);
  if (this->ComputeOneZoneCollapseFactor(force_factor) == FAIL) {
    ENZO_FAIL("Error in ComputeOneZoneCollapseFactor.\n");
  }

  /* Metal cooling codes. */

  const Eint MetalNum = ctx.colours.Metal;
  const Eint MetalFieldPresent = ctx.colours.has_metals() ? TRUE : FALSE;

  /* Calculate new density and energy. */

  Real NewDensity, DensityRatio;
  Real FreefallTimeConstant = enzo::pow(((32 * GravitationalConstant) / (3 * pi)), 0.5);

  /* Initialize pressure and density history. */
  for (t = 0; t < 3; t++) {
    if (freefall_density[t] == NULL) {
      freefall_density[t] = new Real[size];
      freefall_pressure[t] = new Real[size];
      break;
    }
  }

  for (t = enzo::min(2, t); t > 0; t--) {
    for (i = 0; i < size; i++) {
      freefall_density[t][i] = freefall_density[t - 1][i];
      freefall_pressure[t][i] = freefall_pressure[t - 1][i];
    }
  }

  // move current values into t-1
  for (i = 0; i < size; i++) {
    freefall_density[0][i] = BaryonField[DensNum][i];
    freefall_pressure[0][i] = pressure[i];
  }

  Eint max_rho_index = -1;
  Real max_rho = -1.0;
  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {      // nothing
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {    // metallicity
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {  // energy
        index = i + j * GridDimension[0] + k * GridDimension[0] * GridDimension[1];
        if (BaryonField[DensNum][index] > max_rho) {
          max_rho = BaryonField[DensNum][index];
          max_rho_index = index;
        }
      }
    }
  }

  /* Update all cells. */

  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {      // nothing
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {    // metallicity
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {  // energy

        index = i + j * GridDimension[0] + k * GridDimension[0] * GridDimension[1];

        /* Modify the equation for free-fall collapse with a factor 
	   taking into account the ratio of pressure gradient force 
	   to gravity following Equation 9 from Omukai et al. (2005). */

        NewDensity = enzo::pow(
            (enzo::pow(BaryonField[DensNum][index], -0.5) -
             (0.5 * FreefallTimeConstant * dtFixed * enzo::pow((1 - force_factor[index]), 0.5))),
            -2.);
        DensityRatio = NewDensity / BaryonField[DensNum][index];

        /* Update enegy. */

        BaryonField[TENum][index] += (Gamma - 1) * BaryonField[TENum][index] *
                                     FreefallTimeConstant *
                                     enzo::pow(BaryonField[DensNum][index], 0.5) * dtFixed;
        if (DualEnergyFormalism) {
          BaryonField[GENum][index] = BaryonField[TENum][index];
        }

        /* Update density. */

        BaryonField[DensNum][index] = NewDensity;

        if (index == max_rho_index) {
          enzo::print(stderr, "One-zone collapse: rho[{}, {}, {}] = {:e} g/cm^3, f = {:f}", i, j, k,
                      (BaryonField[DensNum][index] * DensityUnits), force_factor[index]);
        }

        /* Update species fields. */

        if (MultiSpecies) {
          BaryonField[DeNum][index] *= DensityRatio;
          BaryonField[HINum][index] *= DensityRatio;
          BaryonField[HIINum][index] *= DensityRatio;
          BaryonField[HeINum][index] *= DensityRatio;
          BaryonField[HeIINum][index] *= DensityRatio;
          BaryonField[HeIIINum][index] *= DensityRatio;
          if (MultiSpecies > 1) {
            BaryonField[HMNum][index] *= DensityRatio;
            BaryonField[H2INum][index] *= DensityRatio;
            BaryonField[H2IINum][index] *= DensityRatio;
            if (index == max_rho_index) {
              enzo::print(stderr, ", f_H2 = {:e}",
                          (BaryonField[H2INum][index] / BaryonField[DensNum][index]));
            }
          }
          if (MultiSpecies > 2) {
            BaryonField[DINum][index] *= DensityRatio;
            BaryonField[DIINum][index] *= DensityRatio;
            BaryonField[HDINum][index] *= DensityRatio;
          }
        }

        if (MetalFieldPresent) {
          BaryonField[MetalNum][index] *= DensityRatio;
          if (MultiMetals) {
            BaryonField[MetalNum + 1][index] *= DensityRatio;
            BaryonField[MetalNum + 2][index] *= DensityRatio;
          }
        }

        if (index == max_rho_index) {
          enzo::print(stderr, ".\n");
        }

      }  // i
    }  // j
  }  // k

  return SUCCESS;
}
