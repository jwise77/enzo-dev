/***********************************************************************
/
/  INITIALIZE A DOUBLE-MACH REFLECTION TEST
/
/  written by: Greg Bryan
/  date:       March, 1997
/  modified1:
/
/  PURPOSE:
/    Initializes the double Mach reflection of a strong shock
/           test problem from Woodward and Collela.
/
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

// Initializes the Woodward & Colella (1984) Mach 10 double-Mach reflection shock test.
// Reads optional DoubleMachSubgridLeft/Right bounds from fptr, initializes TopGrid and an
// optional static RefineBy subgrid with post-shock conditions (d0=8.0, e0=291.25,
// u0=8.25*sqrt(3)/2, v0=-4.125 in code units), configures Exterior inflow/outflow/
// reflecting faces, registers the basic hydro field schema, and logs bounds to Outfptr.
int DoubleMachInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                         ExternalBoundary &Exterior) {
  /* local declarations */

  char line[MAX_LINE_LENGTH];
  int dim, ret, NumberOfSubgridZones[MAX_DIMENSION] = {0}, SubgridDims[MAX_DIMENSION] = {0};
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];

  /* set default parameters */

  Real d0 = 8.0, e0 = 291.25, u0 = 8.25 * sqrt(3.0) / 2.0, v0 = -8.25 * 0.5, w0 = 0;
  FLOAT DoubleMachSubgridLeft = 0.0;   // start of subgrid
  FLOAT DoubleMachSubgridRight = 0.0;  // end of subgrid

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "DoubleMachSubgridLeft", DoubleMachSubgridLeft);
    ret += enzo::read_param(line, "DoubleMachSubgridRight", DoubleMachSubgridRight);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "DoubleMach"))
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  /* set up grid */

  if (TopGrid.GridData->DoubleMachInitializeGrid(d0, e0, u0, v0, w0) == FAIL) {
    ENZO_FAIL("Error in DoubleMachInitializeGrid.\n");
  }

  /* If requested, create a subgrid */

  for (dim = 0; dim < MetaData.TopGridRank; dim++)
    NumberOfSubgridZones[dim] = enzo::nint((DoubleMachSubgridRight - DoubleMachSubgridLeft) /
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

    /* compute the dimensions and left/right edges for the subgrid */

    for (dim = 0; dim < MetaData.TopGridRank; dim++) {
      SubgridDims[dim] = NumberOfSubgridZones[dim] + 2 * NumberOfGhostZones;
      LeftEdge[dim] = DoubleMachSubgridLeft;
      RightEdge[dim] = DoubleMachSubgridRight;
    }

    /* create a new subgrid and initialize it */

    Subgrid->GridData = new grid;
    Subgrid->GridData->InheritProperties(TopGrid.GridData);
    Subgrid->GridData->PrepareGrid(MetaData.TopGridRank, SubgridDims, LeftEdge, RightEdge, 0);
    if (Subgrid->GridData->DoubleMachInitializeGrid(d0, e0, u0, v0, w0) == FAIL) {
      ENZO_FAIL("Error in DoubleMachInitializeGrid (subgrid).\n");
    }
  }

  /* Initialize the exterior. */

  Exterior.Prepare(TopGrid.GridData);

  /* set up field names and units */

  const enzo::init::FieldSchema schema =
      enzo::init::BuildBasicHydroFieldSchema(MetaData.TopGridRank, DualEnergyFormalism != 0);
  enzo::init::RegisterGlobalFieldSchema(schema, false);

  Real InflowValue[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
  Real Dummy[MAX_NUMBER_OF_BARYON_FIELDS] = {0};
  InflowValue[schema.find_or_zero(Density)] = d0;
  InflowValue[schema.find_or_zero(TotalEnergy)] = e0 / d0 + 0.5 * (u0 * u0 + v0 * v0 + w0 * w0);
  if (DualEnergyFormalism != 0) {
    InflowValue[schema.find_or_zero(InternalEnergy)] = e0 / d0;
  }
  InflowValue[schema.find_or_zero(Velocity1)] = u0;
  if (MetaData.TopGridRank > 1) {
    InflowValue[schema.find_or_zero(Velocity2)] = v0;
  }
  if (MetaData.TopGridRank > 2) {
    InflowValue[schema.find_or_zero(Velocity3)] = w0;
  }

  if (Exterior.InitializeExternalBoundaryFace(0, inflow, outflow, InflowValue, Dummy) == FAIL) {
    ENZO_FAIL("Error in InitializeExternalBoundaryFace.\n");
  }

  Exterior.InitializeExternalBoundaryFace(1, inflow, inflow, InflowValue, InflowValue);
  if (MetaData.TopGridRank > 2)
    Exterior.InitializeExternalBoundaryFace(2, reflecting, reflecting, Dummy, Dummy);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "DoubleMachSubgridLeft  = {}\n", enzo::full_prec(DoubleMachSubgridLeft));
    enzo::print(Outfptr, "DoubleMachSubgridRight = {}\n\n",
                enzo::full_prec(DoubleMachSubgridRight));
  }

  return SUCCESS;
}
