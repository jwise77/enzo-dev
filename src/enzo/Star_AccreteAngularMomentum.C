/***********************************************************************
/
/  ADD ACCRETED ANGULAR MOMENTUM ONTO THE STAR PARTICLE (for MBH_JETS)
/
/  written by: Ji-hoon Kim
/  date:       November, 2009
/  modified1: 
/
/  purpose:  For MBHFeedback = 2 to 5 (FeedbackFlag=MBH_JETS) calculate 
/            angular momentum accreted onto MBH; this will not affect 
/            Star_Accrete.  
/
************************************************************************/
#include <stdlib.h>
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
#include "Star.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"

/* Compute mass-weighted specific angular momentum of gas in the 3x3x3 cell stencil
   centered on an active MBH particle (MBHFeedback in [2, 5]) and add DeltaMass * j_gas
   to this->accreted_angmom [Msun * Mpc * km/s] for MBH_JETS feedback.
   Preconditions: Host-only read of 3D CurrentGrid baryon fields on the owning MPI rank;
   skips silently if the 27-cell stencil extends outside grid boundaries. */
int Star::AccreteAngularMomentum(void) {
  if (CurrentGrid == NULL || type != MBH || (MBHFeedback < 2 || MBHFeedback > 5))
    return SUCCESS;

  if (CurrentGrid->ReturnProcessorNumber() != MyProcessorNumber)
    return SUCCESS;

  if (CurrentGrid->GridRank != MAX_DIMENSION) {
    ENZO_FAIL("star:AccreteAngularMomentum: 1 or 2 dimension is not implemented! \n");
  }

  CurrentGrid->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);

  int dim, i, j, k, index;
  double gas_angmom[] = {0.0, 0.0, 0.0}, total_gas_mass = 0.0, gas_mass = 0.0;
  FLOAT CellVolume = 1, BoxSize = 1, DensityConversion = 1, VelocityConversion = 1;
  FLOAT a = 1, dadt;
  FLOAT delx, dely, delz, velx, vely, velz, time = CurrentGrid->Time;

  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, time);

  int DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum;
  CurrentGrid->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum);

  if (ComovingCoordinates) {
    CosmologyComputeExpansionFactor(time, &a, &dadt);
    BoxSize = ComovingBoxSize / HubbleConstantNow * a / (1 + InitialRedshift);
  } else
    BoxSize = LengthUnits / Mpc_cm;  // to Mpc

  DensityConversion =
      FLOAT(double(DensityUnits) / SolarMass * pow(Mpc_cm, 3));  // to SolarMass/Mpc^3
  VelocityConversion = FLOAT(double(VelocityUnits) / 1.0e5);     // to km/s

  const Real dx0 = Real(CurrentGrid->CellWidth[0][0]);
  const Real dx1 = Real(CurrentGrid->CellWidth[1][0]);
  const Real dx2 = Real(CurrentGrid->CellWidth[2][0]);

  CellVolume = (dx0 * BoxSize) * (dx1 * BoxSize) * (dx2 * BoxSize);  // in Mpc^3

  /* indices for Star particle */

  i = (int)((pos[0] - CurrentGrid->CellLeftEdge[0][0]) / dx0);
  j = (int)((pos[1] - CurrentGrid->CellLeftEdge[1][0]) / dx1);
  k = (int)((pos[2] - CurrentGrid->CellLeftEdge[2][0]) / dx2);

  /* Check whether the current grid contains all 27 stencil cells before indexing. */

  if (i < 1 || i > CurrentGrid->GridDimension[0] - 2 || j < 1 ||
      j > CurrentGrid->GridDimension[1] - 2 || k < 1 || k > CurrentGrid->GridDimension[2] - 2) {
    return SUCCESS;
  }

  /* Find angular momentum in 27 cells */

  for (int kk = -1; kk <= 1; kk++) {
    // relative position
    delz = (CurrentGrid->CellLeftEdge[2][k + kk] + 0.5 * CurrentGrid->CellWidth[2][0] - pos[2]) *
           BoxSize;  // in Mpc

    for (int jj = -1; jj <= 1; jj++) {
      dely = (CurrentGrid->CellLeftEdge[1][j + jj] + 0.5 * CurrentGrid->CellWidth[1][0] - pos[1]) *
             BoxSize;

      for (int ii = -1; ii <= 1; ii++) {
        delx =
            (CurrentGrid->CellLeftEdge[0][i + ii] + 0.5 * CurrentGrid->CellWidth[0][0] - pos[0]) *
            BoxSize;

        index = i + ii +
                (j + jj + (k + kk) * CurrentGrid->GridDimension[1]) * CurrentGrid->GridDimension[0];
        gas_mass = CurrentGrid->BaryonField[DensNum][index] * DensityConversion *
                   CellVolume;  // in SolarMass

        // relative velocity
        velx = (CurrentGrid->BaryonField[Vel1Num][index] - vel[0]) * VelocityConversion;  // in km/s
        vely = (CurrentGrid->BaryonField[Vel2Num][index] - vel[1]) * VelocityConversion;
        velz = (CurrentGrid->BaryonField[Vel3Num][index] - vel[2]) * VelocityConversion;

        // store gas angular momentum in: SolarMass * Mpc * km/s
        gas_angmom[0] += gas_mass * (vely * delz - velz * dely);
        gas_angmom[1] += gas_mass * (-velx * delz + velz * delx);
        gas_angmom[2] += gas_mass * (velx * dely - vely * delx);
        total_gas_mass += gas_mass;
      }
    }
  }

  //  fprintf(stdout, "star::AAM: gas_angmom = (%g, %g, %g), total_gas_mass = %g, DeltaMass = %g\n",
  //	  gas_angmom[0], gas_angmom[1], gas_angmom[2], total_gas_mass, DeltaMass);

  if (total_gas_mass <= 0.0)
    return SUCCESS;

  // specific gas angular momentum in: Mpc * km/s
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    gas_angmom[dim] /= total_gas_mass;

  // finally store angular momentum onto MBH in: SolarMass * Mpc * km/s
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    this->accreted_angmom[dim] += (Real)(this->DeltaMass * gas_angmom[dim]);

  //  fprintf(stdout, "star::AAM: this->accreted_angmom = (%g, %g, %g)\n",
  //	  this->accreted_angmom[0], this->accreted_angmom[1], this->accreted_angmom[2]);

  return SUCCESS;
}
