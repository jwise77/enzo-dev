
//
// ExtraOutput
//
// Written by: David Collins
// date      : May 25, 2011.  3:36 pm.  Cold in my office.
//
// Purpose   : To provide a horrific amount of data.  Calls to ExtraOutput(), thus WriteAllData,
//             are sprinkled throughout the code,which helps debug events throughout the evolution.
//             Output positions are indicated by an integer, and outputs are of the form
//             EDXX_YYYY/ExtraOutputXX_YYYY, where XX is the identifier of the dump and YYYY is a counter
//             for that dump location.
//
//             Output is controlled by the parameter ExtraOutput, a list of integers.  Each integer
//             corresponds to a location in the code.  Each dump is performed every time the location is reached,
//             which will result in qute a lot of data if one is not careful.
//
//             ExtraOuput is, by design, not re-written into the parameter file when data dumps are made,
//             to prevent writing too much data.
//
#include "preincludes.h"

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdlib.h>
#include <stdio.h>
#include <unistd.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CommunicationUtilities.h"
#ifdef TRANSFER
#include "ImplicitProblemABC.h"
#endif
Eint Group_WriteAllData(char *basename, Eint filenumber, HierarchyEntry *TopGrid,
                        TopGridData &MetaData, ExternalBoundary *Exterior,
#ifdef TRANSFER
                        ImplicitProblemABC *ImplicitSolver,
#endif
                        FLOAT WriteTime = -1, Eint CheckpointDump = FALSE);
Eint *output_number = NULL;
Eint ExtraOutput(Eint output_flag, LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
                 Eint level, ExternalBoundary *Exterior
#ifdef TRANSFER
                 ,
                 ImplicitProblemABC *ImplicitSolver
#endif
                 ,
                 const char *message) {
  //initialize output_number array.
  Eint n_outputs = 100;
  if (output_number == NULL) {
    output_number = new Eint[n_outputs];
    for (Eint nout = 0; nout < n_outputs; nout++) {
      output_number[nout] = 0;
    }
  }

  //Check for ouptut
  Eint WriteOut = FALSE;
  for (Eint i = 0; i < MAX_EXTRA_OUTPUTS; i++) {
    if (output_flag == ExtraOutputs[i]) {
      WriteOut = TRUE;
      break;
    }
  }

  if (WriteOut) {
    fflush(stdout);
    enzo::print(stderr, "Extra Output ED{:02d}_{:04d} {}\n", output_flag,
                output_number[output_flag], message);
    LevelHierarchyEntry *Temp2 = LevelArray[0];
    while (Temp2->NextGridThisLevel != NULL)
      Temp2 = Temp2->NextGridThisLevel; /* ugh: find last in linked list */
    //#ifdef USE_HDF5_GROUPS
    enzo::format_to_buf(MetaData->ExtraDumpName, MAX_LINE_LENGTH, "Extra{:02d}_", output_flag);
    enzo::format_to_buf(MetaData->ExtraDumpDir, MAX_LINE_LENGTH, "ED{:02d}_", output_flag);
    if (Group_WriteAllData(MetaData->ExtraDumpName, output_number[output_flag]++,
                           Temp2->GridHierarchyEntry, *MetaData, Exterior,
#ifdef TRANSFER
                           ImplicitSolver,
#endif
                           -1, FALSE) == FAIL) {
      ENZO_FAIL("Error in Group_WriteAllData.");
    }
    fflush(stdout);
  }
  return SUCCESS;
}
