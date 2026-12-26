/***********************************************************************
/
/  INITIALIZE A WAVE POOL SIMULATION
/
/  written by: Greg Bryan
/  date:       February, 1995
/  modified1:
/
/  PURPOSE:
/    The wave pool sets up a system which allows a 1d sinusoidal wave to
/    enter from the left boundary.  The initial active region
/    is completely uniform, and wave enters via inflow boundary conditions.
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine intializes a new simulation based on the parameter file.
//

#include <string.h>
#include <stdio.h>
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
#include "WavePoolGlobalData.h"
#undef DEFINE_STORAGE

// Initializes the 1D inflow wave-pool test problem on the host CPU in code units.
// Parses wave and uniform background parameters from fptr (defining storage for
// WavePoolGlobalData.h), enforces inflow boundaries on all left faces of MetaData,
// initializes TopGrid (and an optional refined subgrid spanning
// [WavePoolSubgridLeft, WavePoolSubgridRight]), registers uniform-grid field
// labels, and writes parameters to Outfptr on ROOT_PROCESSOR.
int WavePoolInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  int dim, ret, NumberOfSubgridZones[MAX_DIMENSION] = {0}, SubgridDims[MAX_DIMENSION];
  Real WavePoolTotalEnergy;
  FLOAT WavePoolSubgridLeft, WavePoolSubgridRight;
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];
  Real ZeroBField[3] = {0.0, 0.0, 0.0};

  /* set default parameters */

  WavePoolAmplitude = 0.01;   // linear wave
  WavePoolWavelength = 0.1;   // one-tenth of the box
  WavePoolNumberOfWaves = 1;  // just one wave
  WavePoolAngle = 0.0;        // direction of wave propogation wrt x-axis

  WavePoolDensity = 1.0;  // uniform pool
  WavePoolPressure = 1.0;
  WavePoolVelocity[0] = 0.0;  // x, y and z velocities
  WavePoolVelocity[1] = 0.0;
  WavePoolVelocity[2] = 0.0;

  WavePoolSubgridLeft = 0.0;   // start of subgrid
  WavePoolSubgridRight = 0.0;  // end of subgrid

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "WavePoolAmplitude", WavePoolAmplitude);
    ret += enzo::read_param(line, "WavePoolWavelength", WavePoolWavelength);
    ret += enzo::read_param(line, "WavePoolNumberOfWaves", WavePoolNumberOfWaves);
    ret += enzo::read_param(line, "WavePoolAngle", WavePoolAngle);

    ret += enzo::read_param(line, "WavePoolDensity", WavePoolDensity);
    ret += enzo::read_param(line, "WavePoolPressure", WavePoolPressure);
    ret += enzo::read_param(line, "WavePoolVelocity1", WavePoolVelocity[0]);
    ret += enzo::read_param(line, "WavePoolVelocity2", WavePoolVelocity[1]);
    ret += enzo::read_param(line, "WavePoolVelocity3", WavePoolVelocity[2]);

    ret += enzo::read_param(line, "WavePoolSubgridLeft", WavePoolSubgridLeft);
    ret += enzo::read_param(line, "WavePoolSubgridRight", WavePoolSubgridRight);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "WavePool"))
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  /* set the inflow boundary on the left, otherwise leave things alone. */

  for (dim = 0; dim < MetaData.TopGridRank; dim++)
    MetaData.LeftFaceBoundaryCondition[dim] = inflow;

  /* compute internal and total energy (Zeus stores internal energy in TotalEnergy) */

  const Real WavePoolInternalEnergy = WavePoolPressure / ((Gamma - 1.0) * WavePoolDensity);
  WavePoolTotalEnergy = WavePoolInternalEnergy;
  if (HydroMethod != Zeus_Hydro) {
    for (dim = 0; dim < MetaData.TopGridRank; dim++)
      WavePoolTotalEnergy += 0.5 * WavePoolVelocity[dim] * WavePoolVelocity[dim];
  }

  /* set up grid */

  if (TopGrid.GridData->InitializeUniformGrid(WavePoolDensity, WavePoolTotalEnergy,
                                              WavePoolInternalEnergy, WavePoolVelocity,
                                              ZeroBField) == FAIL) {
    ENZO_FAIL("Error in InitializeUniformGrid.");
  }

  /* If requested, create a subgrid */

  for (dim = 0; dim < MetaData.TopGridRank; dim++)
    NumberOfSubgridZones[dim] = enzo::nint((WavePoolSubgridRight - WavePoolSubgridLeft) /
                                           ((DomainRightEdge[dim] - DomainLeftEdge[dim]) /
                                            FLOAT(MetaData.TopGridDims[dim]))) *
                                RefineBy;

  if (NumberOfSubgridZones[0] > 0) {
    /* create a new HierarchyEntry, attach to the top grid and fill it out */

    HierarchyEntry *Subgrid = new HierarchyEntry;
    TopGrid.NextGridNextLevel = Subgrid;
    Subgrid->NextGridNextLevel = NULL;
    Subgrid->NextGridThisLevel = NULL;
    Subgrid->ParentGrid = &TopGrid;

    /* Compute the dimensions and left/right edges for the subgrid. */

    for (dim = 0; dim < MetaData.TopGridRank; dim++) {
      SubgridDims[dim] = NumberOfSubgridZones[dim] + 2 * NumberOfGhostZones;
      LeftEdge[dim] = WavePoolSubgridLeft;
      RightEdge[dim] = WavePoolSubgridRight;
    }

    /* create a new subgrid and initialize it */

    Subgrid->GridData = new grid;
    Subgrid->GridData->InheritProperties(TopGrid.GridData);
    Subgrid->GridData->PrepareGrid(MetaData.TopGridRank, SubgridDims, LeftEdge, RightEdge, 0);
    if (Subgrid->GridData->InitializeUniformGrid(WavePoolDensity, WavePoolTotalEnergy,
                                                 WavePoolInternalEnergy, WavePoolVelocity,
                                                 ZeroBField) == FAIL) {
      ENZO_FAIL("Error in InitializeUniformGrid (subgrid).");
    }
  }

  /* set up field names and units */

  enzo::init::RegisterUniformGridDataLabels(MetaData.TopGridRank);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "WavePoolAmplitude     = {:f}\n", WavePoolAmplitude);
    enzo::print(Outfptr, "WavePoolWavelength    = {:f}\n", WavePoolWavelength);
    enzo::print(Outfptr, "WavePoolNumberOfWaves = {:f}\n", WavePoolNumberOfWaves);
    enzo::print(Outfptr, "WavePoolAngle         = {:f}\n\n", WavePoolAngle);

    enzo::print(Outfptr, "WavePoolDensity       = {:f}\n", WavePoolDensity);
    enzo::print(Outfptr, "WavePoolPressure      = {:f}\n", WavePoolPressure);
    enzo::print(Outfptr, "WavePoolVelocity1     = {:f}\n", WavePoolVelocity[0]);
    enzo::print(Outfptr, "WavePoolVelocity2     = {:f}\n", WavePoolVelocity[1]);
    enzo::print(Outfptr, "WavePoolVelocity3     = {:f}\n\n", WavePoolVelocity[2]);

    enzo::print(Outfptr, "WavePoolSubgridLeft   = {}\n", enzo::full_prec(WavePoolSubgridLeft));
    enzo::print(Outfptr, "WavePoolSubgridRight  = {}\n\n", enzo::full_prec(WavePoolSubgridRight));
  }

  return SUCCESS;
}
