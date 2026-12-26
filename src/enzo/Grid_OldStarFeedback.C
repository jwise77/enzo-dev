/***********************************************************************
/
/  GRID: ADD Stellar Feedback to Elliptical Galaxies (Hernquist profile)
/
/  written by: Yuan Li
/  date:       Aug, 2015
/  modified1: 
/
/  PURPOSE: Stellar wind adds mass, and SN Ia adds heat
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <time.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"

// Deposits continuous stellar wind mass and Type Ia supernova energy from a Hernquist
// stellar profile centered at (0.5, 0.5, 0.5) in code coordinates over timestep `dtFixed`.
// Scales the profile by `ClusterSMBHBCG` (10^11 M_sun), `EllipticalGalaxyRe` (kpc),
// `OldStarFeedbackAlpha` (10^-19 s^-1), and `SNIaFeedbackEnergy`. Updates `DensNum`,
// `TENum` (preserving magnetic energy in MHD runs), and `GENum` on host.
int grid::OldStarFeedback() {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  int DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;
  int B1Num = -1, B2Num = -1, B3Num = -1;
  if (enzo::hydro::is_mhd(HydroMethod)) {
    if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                         B2Num, B3Num) == FAIL)
      ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  } else {
    if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL)
      ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }

  // Convert Hernquist scale radius a = R_e / 1.8153 from kpc to code length units.

  int i, j, k;
  Real a = 0;

  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1, TimeUnits = 1.0,
       VelocityUnits = 1.0;
  double MassUnits = 1.0;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               &MassUnits, Time) == FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }

  Real EnergyUnits;
  EnergyUnits = MassUnits * enzo::pow(VelocityUnits, 2.0);

  a = (EllipticalGalaxyRe * kpc_cm / 1.8153) / LengthUnits;  // in code unit

  FLOAT r, x, y = 0, z = 0, rho_star = 0;

  for (k = 0; k < GridDimension[2]; k++)
    for (j = 0; j < GridDimension[1]; j++)
      for (i = 0; i < GridDimension[0]; i++) {
        /* Compute position */

        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        if (GridRank > 1)
          y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
        if (GridRank > 2)
          z = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k];

        /* Find distance from center (0.5, 0.5, 0.5). */

        r = sqrt(enzo::pow(fabs(x - 0.5), 2) + enzo::pow(fabs(y - 0.5), 2) +
                 enzo::pow(fabs(z - 0.5), 2));
        r = enzo::max(r, 0.1 * CellWidth[0][0]);
        rho_star =
            ClusterSMBHBCG * SolarMass * 1.0e11 * a /
            (2.0 * pi * r * enzo::pow((r + a) * LengthUnits, 3));  //both r and a are in code units
        const int idx = GRIDINDEX_NOGHOST(i, j, k);
        const Real old_rho = BaryonField[DensNum][idx];
        const Real drho =
            rho_star * (dtFixed * TimeUnits) * OldStarFeedbackAlpha * 1.0e-19 / DensityUnits;
        const Real new_rho = old_rho + drho;
        const Real dE_vol =
            (0.000475 * rho_star * (dtFixed * TimeUnits) * SNIaFeedbackEnergy  //SNIa
             + rho_star * (dtFixed * TimeUnits) * OldStarFeedbackAlpha * 1.0e-19 *
                   enzo::pow(300.0 * 1.0e5, 2))  //Stellar
            / EnergyUnits;
        Real b2_half = Real(0.0);
        if (enzo::hydro::is_mhd(HydroMethod) && B1Num >= 0 && B2Num >= 0 && B3Num >= 0) {
          const Real bx = BaryonField[B1Num][idx];
          const Real by = BaryonField[B2Num][idx];
          const Real bz = BaryonField[B3Num][idx];
          b2_half = Real(0.5) * (bx * bx + by * by + bz * bz);
        }
        const Real te_hydro_old =
            (old_rho > Real(0.0)) ? (BaryonField[TENum][idx] - b2_half / old_rho) : Real(0.0);
        BaryonField[TENum][idx] = (old_rho * te_hydro_old + dE_vol) / new_rho + b2_half / new_rho;
        if (DualEnergyFormalism && GENum >= 0) {
          BaryonField[GENum][idx] = (old_rho * BaryonField[GENum][idx] + dE_vol) / new_rho;
        }
        BaryonField[DensNum][idx] = new_rho;
      }

  return SUCCESS;
}
