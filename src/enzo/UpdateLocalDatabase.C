/***********************************************************************
/
/  WRITES THE NEW OUTPUT INTO THE DATABASE FILE
/
/  written by: Matthew Turk
/  date:       May, 2011
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine writes the parameter file in the argument and sets parameters
//   based on it.

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#ifdef USE_SQLITE
#include "sqlite3.h"
#endif
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"

#ifdef USE_SQLITE
const char creation_query[] =
    "CREATE TABLE IF NOT EXISTS simulation_outputs ("
    "dset_uuid TEXT PRIMARY KEY, "
    "output_type TEXT NOT NULL, "
    "pf_path TEXT NOT NULL, "
    "creation_time INTEGER NOT NULL, "
    "last_seen_time INTEGER NOT NULL, "
    "simulation_uuid TEXT NOT NULL, "
    "redshift REAL, time REAL, "
    "topgrid0 INTEGER, topgrid1 INTEGER, topgrid2 INTEGER)";
#endif

/* function prototypes */

int UpdateLocalDatabase(TopGridData &MetaData, int CurrentTimeID, char *dset_uuid, char *Filename) {
  /* Legacy USE_SQLITE / DatabaseLocation output database support was retired in Enzo 4.0. */
  return SUCCESS;
}
