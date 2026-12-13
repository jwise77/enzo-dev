/***********************************************************************
/
/  DETERMINE MINIMUM AND MAXIMUM SIZES FOR SUBGRIDS
/
/  written by: John Wise
/  date:       August, 2010
/  modified1:
/
/  PURPOSE:  This is done for every level>0.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <unistd.h>
#include <string.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "CommunicationUtilities.h"

#define MINIMUM_EDGE 4
#define MINIMUM_SIZE 512

Eint DetermineSubgridSizeExtrema(std::int64_t NumberOfCells, Eint level,
                                 Eint MaximumStaticSubgridLevel) {
  if (SubgridSizeAutoAdjust == FALSE)
    return SUCCESS;

  /* Now determine subgrid size parameters */

  Eint grids_per_proc = (level > MaximumStaticSubgridLevel) ? OptimalSubgridsPerProcessor : 8;

  MaximumSubgridSize = NumberOfCells / (NumberOfCores * grids_per_proc);
  MaximumSubgridSize = enzo::max(MaximumSubgridSize, MINIMUM_SIZE);
  if (level > MaximumStaticSubgridLevel)
    MinimumSubgridEdge = enzo::nint(pow(MaximumSubgridSize, 0.33333) * 0.25);
  else
    MinimumSubgridEdge = enzo::nint(pow(MaximumSubgridSize, 0.33333) * 0.1);
  MinimumSubgridEdge += MinimumSubgridEdge % 2;
  MinimumSubgridEdge = enzo::max(MinimumSubgridEdge, MINIMUM_EDGE);

  if (debug)
    enzo::print("DetermineSGSize: MaxSubgridSize = {}, MinSubgridEdge = {}, ncells = {}\n",
                MaximumSubgridSize, MinimumSubgridEdge, NumberOfCells);

  return SUCCESS;
}
