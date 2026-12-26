/***********************************************************************
/
/  CHECK FOR QUEUE RE-SUBMIT
/
/  written by: John Wise
/  date:       July, 2008
/  modified1:
/
/  PURPOSE: Stop job and resubmit to queue if the next topgrid timestep 
/           will exceed the wallclock limit (StopCPUTime).
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"

double ReturnWallTime();
// Stop the run and submit a continuation job when accumulated wall-clock time
// plus the previous top-grid cycle (MetaData.CPUTime + LastCycleCPUTime, in
// seconds) exceeds MetaData.StopCPUTime and MetaData.ResubmitOn is enabled.
// ROOT_PROCESSOR runs MetaData.ResubmitCommand via system(); all ranks set Stop.
int CheckForResubmit(TopGridData &MetaData, int &Stop) {
  if (MetaData.ResubmitOn == FALSE)
    return SUCCESS;

  char *cmd = new char[512];
  //double CurrentCPUTime = ReturnWallTime() - MetaData.StartCPUTime;

  if (MetaData.CPUTime + MetaData.LastCycleCPUTime > MetaData.StopCPUTime) {
    if (debug)
      enzo::print(
          "Next topgrid timestep will exceed StopCPUTime.  Stopping.\nExecuting resubmission "
          "script, {}\n",
          MetaData.ResubmitCommand);
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      if (MetaData.DataDumpDir != NULL)
        enzo::format_to_buf(cmd, 512, "{}/{} {} {}{:04d}/{}{:04d}", MetaData.GlobalDir,
                            MetaData.ResubmitCommand, NumberOfProcessors, MetaData.DataDumpDir,
                            MetaData.DataDumpNumber - 1, MetaData.DataDumpName,
                            MetaData.DataDumpNumber - 1);
      else
        enzo::format_to_buf(cmd, 512, "{}/{} {} {}{:04d}", MetaData.GlobalDir,
                            MetaData.ResubmitCommand, NumberOfProcessors, MetaData.DataDumpName,
                            MetaData.DataDumpNumber - 1);
      enzo::print("command: {}\n", cmd);
      int rc = system(cmd);
      if (rc != 0) {
        enzo::print(stderr, "Warning: ResubmitCommand exited with status {}\n", rc);
      }
    }
    Stop = TRUE;
  }  // ENDIF

  delete[] cmd;

  return SUCCESS;
}
