/***********************************************************************
/
/  INITIALIZE PYTHON INTERFACE AND START INTERPRETER
/
/  written by: Matthew Turk
/  date:       September, 2008
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "CommunicationUtilities.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "CosmologyParameters.h"
#include "TopGridData.h"


Eint ExposeDataHierarchy(TopGridData *MetaData, HierarchyEntry *Grid, 
		       Eint &GridID, FLOAT WriteTime, Eint reset, Eint ParentID, Eint level);
void ExposeGridHierarchy(Eint NumberOfGrids);
void ExportParameterFile(TopGridData *MetaData, FLOAT CurrentTime, FLOAT OldTime, Real dtFixed);

Eint CallPython(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
               Eint level, Eint from_topgrid)
{
#ifndef USE_PYTHON
    return SUCCESS;
#else
    if(access("user_script.py", F_OK) == -1) return SUCCESS;

    NumberOfPythonCalls++;
    if (from_topgrid) {
      NumberOfPythonTopGridCalls++;
      if (!(PythonTopGridSkip) ||
	  (NumberOfPythonTopGridCalls % PythonTopGridSkip) != 0) return SUCCESS;
    }
    else {
      if (LevelArray[level+1] != NULL) return SUCCESS;
      NumberOfPythonSubcycleCalls++;
      if (!(PythonSubcycleSkip) ||
	  (NumberOfPythonSubcycleCalls % PythonSubcycleSkip) != 0) return SUCCESS;
    }

    FLOAT CurrentTime, OldTime;
    Real dtFixed;
    Eint num_grids, start_index;
    num_grids = 0; start_index = 1;

    PyDict_Clear(grid_dictionary);
    PyDict_Clear(old_grid_dictionary);

    LevelHierarchyEntry *Temp2 = LevelArray[0];
    /* Count the grids */
    /* I think there is a better idiom for this somewhere
       but I couldn't find it, and I think this works     */
    for (Eint lc = 0; LevelArray[lc] != NULL; lc++){
        Temp2 = LevelArray[lc];
        while (Temp2 != NULL) {
            num_grids++; Temp2 = Temp2->NextGridThisLevel;
        }
    }
    ExposeGridHierarchy(num_grids);
    Temp2 = LevelArray[0];
    while (Temp2->NextGridThisLevel != NULL)
        Temp2 = Temp2->NextGridThisLevel; /* ugh: find last in linked list */
    CurrentTime = LevelArray[level]->GridData->ReturnTime();
    OldTime = LevelArray[level]->GridData->ReturnOldTime();
    dtFixed = LevelArray[level]->GridData->ReturnTimeStep();
    if (ExposeDataHierarchy(MetaData, Temp2->GridHierarchyEntry, start_index,
                CurrentTime, 1, 0, 0) == FAIL) {
        enzo::print(stderr, "Error in ExposeDataHierarchy\n");
        return FAIL;
    }

    ExportParameterFile(MetaData, CurrentTime, OldTime, dtFixed);

    CommunicationBarrier();
    if(PythonReloadScript == TRUE) PyRun_SimpleString("reload(user_script)\n");
    PyRun_SimpleString("user_script.main()\n");

    PyDict_Clear(grid_dictionary);
    PyDict_Clear(old_grid_dictionary);
    PyDict_Clear(hierarchy_information);
    PyDict_Clear(yt_parameter_file);
    PyDict_Clear(conversion_factors);
    PyRun_SimpleString("gc.collect()\n");
    return SUCCESS;
#endif
}

