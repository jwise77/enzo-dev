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

// Purpose: Advances density, specific internal/total energy, and advected
// species/metal densities for the analytical one-zone free-fall collapse
// test model with pressure-gradient retardation (Omukai et al. 2005,
// ApJ 626, 627, Eq. 9).
//
// Governing Equations & Units:
//   C_ff = sqrt(32 * GravitationalConstant / (3 * pi)) in code units.
//   rho_new = (rho^-0.5 - 0.5 * C_ff * dt * sqrt(1 - f))^-2, where f is
//   the ratio of pressure-gradient force to gravity from
//   ComputeOneZoneCollapseFactor. Adiabatic compression heats TENum via
//   de = (Gamma - 1) * e * C_ff * sqrt(rho) * dt (copied to GENum under
//   DualEnergyFormalism); note gamma_field is evaluated into scratch while
//   the update uses scalar Gamma. Species and metal fields scale by
//   rho_new / rho_old to conserve mass fractions.
//
// Algorithm Steps:
//   Step 1: Build cooling context and compute pooled gamma_field,
//           pressure, and Omukai force_factor.
//   Step 2: Allocate (if null) and shift the 3-step persistent history
//           arrays freefall_density/pressure, saving current values at [0].
//   Step 3: Locate the peak-density active cell for CGS logging.
//   Step 4: Advance active cells with retarded free-fall density,
//           compressional heating, and species/metal density scaling.
//
// Residency & Invariants: Host-only (RequireOnHost kBaryons read-write on
// the owning rank; no-op elsewhere or without baryon fields). Persistent
// history slots freefall_density/pressure[0..2] use heap allocations.
int grid::SolveOneZoneFreefall() {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  this->DebugCheck("SolveRadiativeCooling");

  const auto ctx = this->BuildPhysicsContext(enzo::ctx::PhysicsContextOptions::Cooling());
  const int size = ctx.size;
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
  const Real DensityUnits = ctx.units.DensityUnits;

  int i, j, k, t, index;
  enzo::ScratchScope scratch;
  const std::size_t n_cells = static_cast<std::size_t>(size);

  // Step 1: Compute pooled gamma_field, pressure, and Omukai force_factor.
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

  const int MetalNum = ctx.colours.Metal;
  const int MetalFieldPresent = ctx.colours.has_metals() ? TRUE : FALSE;

  /* Calculate new density and energy. */

  Real NewDensity, DensityRatio;
  Real FreefallTimeConstant = enzo::pow(((32 * GravitationalConstant) / (3 * pi)), 0.5);

  // Step 2: Allocate and shift the 3-step density/pressure history ring.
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

  // Step 3: Find the densest active cell for diagnostic logging.
  int max_rho_index = -1;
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

  // Step 4: Advance density, energy, and species/metal fields per cell.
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
