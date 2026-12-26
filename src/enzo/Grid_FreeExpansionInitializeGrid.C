/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE GRID FOR FREE EXPANSION BLAST WAVE) 
/
/  written by: John Wise
/  date:       August, 2009
/  modified1:  
/
/  PURPOSE: Sets the velocity and density in a freely expanding blast wave.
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
#include "EnzoProblemInitHelpers.h"
#include "phys_constants.h"

// Initializes a freely expanding supernova blast wave inside FreeExpansionRadius
// (code length) with ejecta mass FreeExpansionMass (solar masses), energy
// FreeExpansionEnergy (erg), and optional cap FreeExpansionMaxVelocity (km/s, or
// derived from E_ej/M_ej if FLOAT_UNDEFINED), converted via DensityUnits,
// VelocityUnits, LengthUnits, and TimeUnits into uniform ambient FreeExpansionDensity.
// Runs on host CPU on the owning MPI rank with pre-allocated hydro/MHD fields.
int grid::FreeExpansionInitializeGrid(int FreeExpansionFullBox, Real FreeExpansionDensity,
                                      double FreeExpansionEnergy, Real FreeExpansionMaxVelocity,
                                      Real FreeExpansionMass, Real FreeExpansionRadius,
                                      Real DensityUnits, Real VelocityUnits, Real LengthUnits,
                                      Real TimeUnits) {
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  const Real DensitySlope = 9.0;  // density decreases as (v/vcore)^n
                                  // outside the core.

  int i, j, k, dim, index;
  Real delx, dely, delz, r2, radius, router2, speed, density = FreeExpansionDensity;
  FLOAT Center[] = {0, 0, 0};

  /* Find fields: density, total energy, velocity1-3. */

  enzo::init::GridHydroMHDFieldIndices hf;
  if (enzo::init::IdentifyGridHydroMHDFields(*this, hf) == FAIL) {
    ENZO_FAIL("Error in IdentifyGridHydroMHDFields.\n");
  }

  /* Compute some normalization factors, core and maximum velocity,
     time, and radius where the free expansion stage ends */

  double R_M, v_max, BlastTime, v_core, rho_0, r_max, normalization;
  double M_ej, E_ej;

  rho_0 = FreeExpansionDensity * DensityUnits;
  M_ej = FreeExpansionMass * SolarMass;
  E_ej = FreeExpansionEnergy;
  R_M = enzo::pow((3 * M_ej) / (4 * pi * rho_0), 1.0 / 3);
  r_max = FreeExpansionRadius * LengthUnits;

  if (FreeExpansionMaxVelocity == FLOAT_UNDEFINED)
    v_max = 1.165 * sqrt(2.0 * E_ej / M_ej) / (1.0 + enzo::pow(r_max / R_M, 3.0)) / VelocityUnits;
  else
    v_max = FreeExpansionMaxVelocity * 1e5 / VelocityUnits;

  BlastTime = (r_max / LengthUnits) / v_max;
  v_core = sqrt((10.0 * E_ej * (DensitySlope - 5)) / (3.0 * M_ej * (DensitySlope - 3)));
  normalization =
      (10.0 * (DensitySlope - 5) * E_ej) / (4.0 * pi * DensitySlope) / enzo::pow(v_core, 5.0);

  if (FreeExpansionFullBox)
    for (dim = 0; dim < GridRank; dim++)
      Center[dim] = 0.5;

  // Absorb units
  v_core /= VelocityUnits;

  router2 = FreeExpansionRadius * FreeExpansionRadius;

  for (k = 0; k < GridDimension[2]; k++) {
    delz = (GridRank > 2) ? (CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - Center[2]) : 0;
    for (j = 0; j < GridDimension[1]; j++) {
      dely = (GridRank > 1) ? (CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - Center[1]) : 0;
      index = GRIDINDEX_NOGHOST(0, j, k);
      for (i = 0; i < GridDimension[0]; i++, index++) {
        delx = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - Center[0];
        r2 = delx * delx + dely * dely + delz * delz;
        if (r2 < router2) {
          radius = sqrt(r2);
          speed = radius / BlastTime;
          if (speed <= v_core)
            density = normalization / enzo::pow(BlastTime * TimeUnits, 3.0) / DensityUnits;
          else if (speed <= v_max)
            density = normalization / enzo::pow(BlastTime * TimeUnits, 3.0) /
                      enzo::pow(speed / v_core, DensitySlope) / DensityUnits;
          else
            density = FreeExpansionDensity;
          density = enzo::max(density, FreeExpansionDensity);

          // Store density and homologous radial velocity (v = r / BlastTime) with
          // zero thermal energy so TotalEnergy equals specific kinetic energy 0.5*v^2.
          BaryonField[hf.DensNum][index] = density;
          if (radius > Real(0)) {
            if (hf.Vel1Num >= 0)
              BaryonField[hf.Vel1Num][index] = speed * delx / radius;
            if (GridRank > 1 && hf.Vel2Num >= 0)
              BaryonField[hf.Vel2Num][index] = speed * dely / radius;
            if (GridRank > 2 && hf.Vel3Num >= 0)
              BaryonField[hf.Vel3Num][index] = speed * delz / radius;
          } else {
            if (hf.Vel1Num >= 0)
              BaryonField[hf.Vel1Num][index] = Real(0);
            if (GridRank > 1 && hf.Vel2Num >= 0)
              BaryonField[hf.Vel2Num][index] = Real(0);
            if (GridRank > 2 && hf.Vel3Num >= 0)
              BaryonField[hf.Vel3Num][index] = Real(0);
          }
          if (hf.TENum >= 0)
            BaryonField[hf.TENum][index] = Real(0.5) * speed * speed;

        }  // ENDIF r2 < router2
      }  // ENDFOR i
    }  // ENDFOR j
  }  // ENDFOR k

  return SUCCESS;
}
