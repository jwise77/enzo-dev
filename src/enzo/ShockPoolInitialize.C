/***********************************************************************
/
/  INITIALIZE A SHOCK POOL SIMULATION
/
/  written by: Greg Bryan
/  date:       February, 1995
/  modified1:
/
/  PURPOSE:
/    The shock pool sets up a system which introduces a shock from the
/    left boundary.  The initial active region is completely uniform,
/    and wave enters via inflow boundary conditions.
/
/    In the frame in which the shock is stationary, the definitions are:
/                     |
/       Velocity2     |   Velocity1
/       Density2      |   Density1
/       Pressure2     |   Pressure1
/                     |
/
/    The laboratory frame (in which LabVelocity1 = 0) is related to this
/      frame through:
/                       Velocity1 = LabVelocity1 - ShockVelocity
/                       Velocity2 = LabVelocity2 - ShockVelocity
/
/    The MachNumber = |     Velocity1 / SoundSpeed1 |
/                   = | ShockVelocity / SoundSpeed1 |
/                     (if LabVelocity1 = 0)
/
/    See also Mihalas & Mihalas (Foundations of Radiation Hydrodynamics,
/        p. 236) eq. 56-40
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine intializes a new simulation based on the parameter file.
//

#include <string.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "EnzoProblemInitHelpers.h"
#define DEFINE_STORAGE
#include "ShockPoolGlobalData.h"
#undef DEFINE_STORAGE

// Problem initializer for the planar or oblique ShockPool test (ShockPoolGlobalData.h).
//
// Physics & discretization: Initializes a uniform pre-shock domain and computes post-shock
// Rankine-Hugoniot jump states (Mihalas & Mihalas, Foundations of Radiation Hydrodynamics,
// eq. 56-40) for ShockPoolMachNumber and Gamma, rotated by ShockPoolAngle (degrees from x)
// in code units. Under Zeus_Hydro, TotalEnergy fields store specific internal energy only.
//
// Algorithm steps:
//   Step 1: Set pre-shock defaults and parse ShockPool* parameters from fptr.
//   Step 2: Compute post-shock Rankine-Hugoniot states, energies, and inflow BCs.
//   Step 3: Populate TopGrid, optional level-1 subgrid, uniform field schema, and root log.
//
// MPI / OpenMP / GPU: Executed redundantly on all MPI ranks so ShockPoolGlobalData,
// boundary conditions, and grids stay rank-consistent; only ROOT_PROCESSOR logs output.
int ShockPoolInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData) {
  /* parameter declarations */

  Real ShockPoolMachNumber;
  FLOAT ShockPoolSubgridLeft, ShockPoolSubgridRight;

  /* local declarations */

  char line[MAX_LINE_LENGTH];
  int dim, ret, NumberOfSubgridZones[MAX_DIMENSION] = {0}, SubgridDims[MAX_DIMENSION];
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];
  Real MachSquared, SoundSpeed1;
  Real ShockPoolShockVel, ShockPoolPressure, ShockPoolShockPressure;
  const Real TwoPi = 6.283185;
  Real ZeroBField[3] = {0.0, 0.0, 0.0};

  // Step 1: Set pre-shock defaults (code units) and parse ShockPool* parameters.

  ShockPoolAngle = 0.0;       // x direction
  ShockPoolMachNumber = 2.0;  // Velocity1 / SoundSpeed1

  ShockPoolDensity = 1.0;      // Density in region 1 (preshock)
  ShockPoolPressure = 1.0;     // Pressure in region 1
  ShockPoolVelocity[0] = 0.0;  // LabVelocity in region 1
  ShockPoolVelocity[1] = 0.0;  //  Note: these should all be zero for
  ShockPoolVelocity[2] = 0.0;  //        the MachNumber to be correct

  ShockPoolSubgridLeft = 0.0;   // start of subgrid
  ShockPoolSubgridRight = 0.0;  // end of subgrid

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "ShockPoolAngle", ShockPoolAngle);
    ret += enzo::read_param(line, "ShockPoolMachNumber", ShockPoolMachNumber);

    ret += enzo::read_param(line, "ShockPoolDensity", ShockPoolDensity);
    ret += enzo::read_param(line, "ShockPoolPressure", ShockPoolPressure);
    ret += enzo::read_param(line, "ShockPoolVelocity1", ShockPoolVelocity[0]);
    ret += enzo::read_param(line, "ShockPoolVelocity2", ShockPoolVelocity[1]);
    ret += enzo::read_param(line, "ShockPoolVelocity3", ShockPoolVelocity[2]);

    ret += enzo::read_param(line, "ShockPoolSubgridLeft", ShockPoolSubgridLeft);
    ret += enzo::read_param(line, "ShockPoolSubgridRight", ShockPoolSubgridRight);
    ret += enzo::read_param(line, "ShockPoolDelay", ShockPoolDelay);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "ShockPool") && line[0] != '#' &&
        MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  // Step 2: Compute Rankine-Hugoniot post-shock state, energies, and inflow BCs.

  MachSquared = ShockPoolMachNumber * ShockPoolMachNumber;
  ShockPoolShockDensity =
      ShockPoolDensity * ((Gamma + 1.0) * MachSquared) / ((Gamma - 1.0) * MachSquared + 2.0);
  ShockPoolShockPressure =
      ShockPoolPressure * (2.0 * Gamma * MachSquared - (Gamma - 1.0)) / (Gamma + 1.0);
  SoundSpeed1 = sqrt(Gamma * ShockPoolPressure / ShockPoolDensity);
  ShockPoolShockVel =
      SoundSpeed1 * ShockPoolMachNumber * (1.0 - ShockPoolDensity / ShockPoolShockDensity);
  ShockPoolShockVelocity[0] = cos(ShockPoolAngle * TwoPi / 360.) * ShockPoolShockVel;
  ShockPoolShockVelocity[1] = sin(ShockPoolAngle * TwoPi / 360.) * ShockPoolShockVel;
  ShockPoolShockVelocity[2] = 0.0;

  /* Compute internal and total energies (Zeus stores internal energy in TotalEnergy). */

  const Real ShockPoolInternalEnergy = ShockPoolPressure / ((Gamma - 1.0) * ShockPoolDensity);
  ShockPoolTotalEnergy = ShockPoolInternalEnergy;
  ShockPoolShockTotalEnergy = ShockPoolShockPressure / ((Gamma - 1.0) * ShockPoolShockDensity);
  if (HydroMethod != Zeus_Hydro) {
    for (dim = 0; dim < MetaData.TopGridRank; dim++) {
      ShockPoolTotalEnergy += 0.5 * enzo::pow(ShockPoolVelocity[dim], 2);
      ShockPoolShockTotalEnergy += 0.5 * enzo::pow(ShockPoolShockVelocity[dim], 2);
    }
  }

  /* Compute the speed of the shock itself. */

  ShockPoolShockSpeed = SoundSpeed1 * ShockPoolMachNumber;

  /* set the inflow boundary on the left, otherwise leave things alone. */

  for (dim = 0; dim < MetaData.TopGridRank; dim++)
    MetaData.LeftFaceBoundaryCondition[dim] = inflow;

  // Step 3: Populate TopGrid, optional level-1 subgrid, field schema, and parameter log.

  if (TopGrid.GridData->InitializeUniformGrid(ShockPoolDensity, ShockPoolTotalEnergy,
                                              ShockPoolInternalEnergy, ShockPoolVelocity,
                                              ZeroBField) == FAIL) {
    ENZO_FAIL("Error in InitializeUniformGrid.");
  }

  /* If requested, create a subgrid */

  for (dim = 0; dim < MetaData.TopGridRank; dim++)
    NumberOfSubgridZones[dim] = enzo::nint((ShockPoolSubgridRight - ShockPoolSubgridLeft) /
                                           ((DomainRightEdge[dim] - DomainLeftEdge[dim]) /
                                            Real(MetaData.TopGridDims[dim]))) *
                                RefineBy;

  if (NumberOfSubgridZones[0] > 0) {
    /* create a new HierarchyEntry, attach to the top grid and fill it out */

    HierarchyEntry *Subgrid = new HierarchyEntry;
    TopGrid.NextGridNextLevel = Subgrid;
    Subgrid->NextGridNextLevel = NULL;
    Subgrid->NextGridThisLevel = NULL;
    Subgrid->ParentGrid = &TopGrid;

    /* compute the dimensions and left/right edges for the subgrid */

    for (dim = 0; dim < MetaData.TopGridRank; dim++) {
      SubgridDims[dim] = NumberOfSubgridZones[dim] + 2 * NumberOfGhostZones;
      LeftEdge[dim] = ShockPoolSubgridLeft;
      RightEdge[dim] = ShockPoolSubgridRight;
    }

    /* create a new subgrid and initialize it */

    Subgrid->GridData = new grid;
    Subgrid->GridData->InheritProperties(TopGrid.GridData);
    Subgrid->GridData->PrepareGrid(MetaData.TopGridRank, SubgridDims, LeftEdge, RightEdge, 0);
    if (Subgrid->GridData->InitializeUniformGrid(ShockPoolDensity, ShockPoolTotalEnergy,
                                                 ShockPoolInternalEnergy, ShockPoolVelocity,
                                                 ZeroBField) == FAIL) {
      ENZO_FAIL("Error in InitializeUniformGrid (subgrid).");
    }
  }

  /* set up field names and units */

  enzo::init::RegisterUniformGridDataLabels(MetaData.TopGridRank);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "ShockPoolAngle        = {:f}\n", ShockPoolAngle);
    enzo::print(Outfptr, "ShockPoolMachNumber   = {:f}\n\n", ShockPoolMachNumber);

    enzo::print(Outfptr, "ShockPoolDensity      = {:f}\n", ShockPoolDensity);
    enzo::print(Outfptr, "ShockPoolPressure     = {:f}\n", ShockPoolPressure);
    enzo::print(Outfptr, "ShockPoolVelocity1    = {:f}\n", ShockPoolVelocity[0]);
    enzo::print(Outfptr, "ShockPoolVelocity2    = {:f}\n", ShockPoolVelocity[1]);
    enzo::print(Outfptr, "ShockPoolVelocity3    = {:f}\n\n", ShockPoolVelocity[2]);

    enzo::print(Outfptr, "ShockPoolSubgridLeft  = {}\n", enzo::full_prec(ShockPoolSubgridLeft));
    enzo::print(Outfptr, "ShockPoolSubgridRight = {}\n\n", enzo::full_prec(ShockPoolSubgridRight));
  }

  return SUCCESS;
}
