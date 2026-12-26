/***********************************************************************
/
/  CHECK FOR OUTPUT
/
/  written by: Greg Bryan
/  date:       January, 1996
/  modified:   Robert Harkness
/  date:       January, 2007
/              Mods for group in-core i/o
/  date:       May, 2008
/              Remove Dan Reynold's iso_grav code
/
/  PURPOSE:
/    This routine checks a number of criteria for output and then calls
/      the appropriate routine.
/
************************************************************************/
#include "preincludes.h"

#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>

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
#include "LevelHierarchy.h"
#include "CosmologyParameters.h"
#include "CommunicationUtilities.h"
#ifdef TRANSFER
#include "ImplicitProblemABC.h"
#endif
#include "DumpPathHelpers.h"

double ReturnWallTime(void);
void my_exit(int status);

// Purpose: Evaluate restart, CPU wall-clock, simulation-time, cycle, and
//   cosmological-redshift output triggers and write snapshots via
//   Group_WriteAllData, setting MetaData.WroteData when an output occurs.
//
// Units & Cadence: MetaData.Time, dtDataDump, and CosmologyOutputRedshiftTime
//   use code time units; MetaData.CPUTime, LastCycleCPUTime, and StopCPUTime
//   are measured in wall-clock seconds.
//
// Algorithm Steps:
//   Step 1: Force a restart dump if Restart == TRUE and write RestartParamFile
//           on ROOT_PROCESSOR, then return immediately.
//   Step 2: Write a safety dump if the next cycle could exceed StopCPUTime.
//   Step 3: Write a time-cadence dump when MetaData.Time reaches the interval.
//   Step 4: Write a cycle-cadence dump when CycleNumber reaches the interval.
//   Step 5: Write redshift dumps for reached CosmologyOutputRedshiftTime entries.
//
// MPI & State Invariants: Group_WriteAllData is collective across all MPI
//   ranks; only ROOT_PROCESSOR writes RestartParamFile. Non-restart dumps
//   temporarily zero MetaData.CPUTime so output I/O is excluded from serialized
//   CPUTime, then restore SavedCPUTime.
int CheckForOutput(HierarchyEntry *TopGrid, TopGridData &MetaData, ExternalBoundary *Exterior,
#ifdef TRANSFER
                   ImplicitProblemABC *ImplicitSolver,
#endif
                   int Restart) {

  /* Declarations. */

  char *Name;
  int i, Number;
  MetaData.WroteData = FALSE;
  double SavedCPUTime;

  // Step 1: Write a forced restart dump and record RestartParamFile on root.

  char *param;
  FILE *pfptr;

  if (Restart == TRUE && MetaData.WroteData == FALSE) {
    MetaData.CycleLastRestartDump = MetaData.CycleNumber;

    if (debug)
      enzo::print("Writing restart dump.\n");
    Group_WriteAllData(MetaData.RestartDumpName, MetaData.RestartDumpNumber++, TopGrid, MetaData,
                       Exterior
#ifdef TRANSFER
                       ,
                       ImplicitSolver
#endif
    );

    /* On the root processor, write the restart parameter filename to
       a file that will be read by a (batch) script to restart enzo.
       We cannot call another MPI application from here. */

    if (MyProcessorNumber == ROOT_PROCESSOR) {
      param = new char[512];
      if (MetaData.RestartDumpDir != NULL)
        enzo::format_to_buf(param, 512, "{}{:04d}/{}{:04d}", MetaData.RestartDumpDir,
                            MetaData.RestartDumpNumber - 1, MetaData.RestartDumpName,
                            MetaData.RestartDumpNumber - 1);
      else
        enzo::format_to_buf(param, 512, "{}{:04d}", MetaData.RestartDumpName,
                            MetaData.RestartDumpNumber - 1);

      if ((pfptr = fopen("RestartParamFile", "w")) == NULL)
        ENZO_FAIL("Error opening RestartParamFile");
      enzo::print(pfptr, "{}", param);
      fclose(pfptr);

      delete[] param;
    }  // ENDIF ROOT_PROCESSOR

    MetaData.WroteData = TRUE;
    return SUCCESS;
  }

  // Step 2: Check CPU time limit; dump early if less than LastCycleCPUTime
  // remains before StopCPUTime so a valid restart snapshot is preserved.

  Real FractionalCPUTime = 1.0 - MetaData.LastCycleCPUTime / MetaData.StopCPUTime;

  if (debug)
    enzo::print("CPUTime-output: Frac = {:f}, Current = {:g} ({:g}), Stop = {:f}, Last = {:g}\n",
                FractionalCPUTime, ReturnWallTime() - MetaData.StartCPUTime, MetaData.CPUTime,
                MetaData.StopCPUTime, MetaData.LastCycleCPUTime);
  if (MetaData.CPUTime + MetaData.LastCycleCPUTime > FractionalCPUTime * MetaData.StopCPUTime &&
      MetaData.StartCPUTime > 0 && MetaData.WroteData == FALSE) {
    MetaData.CycleLastDataDump = MetaData.CycleNumber;
    SavedCPUTime = MetaData.CPUTime;
    MetaData.CPUTime = 0.0;
    if (debug)
      enzo::print("CPUtime-based output!\n");
    Group_WriteAllData(MetaData.DataDumpName, MetaData.DataDumpNumber++, TopGrid, MetaData, Exterior
#ifdef TRANSFER
                       ,
                       ImplicitSolver
#endif
    );
    MetaData.CPUTime = SavedCPUTime;
    MetaData.WroteData = TRUE;
  }  // ENDIF

  // Step 3: Write a snapshot when simulation code time reaches the next interval.

  if (MetaData.Time >= MetaData.TimeLastDataDump + MetaData.dtDataDump &&
      MetaData.dtDataDump > 0.0) {
    SavedCPUTime = MetaData.CPUTime;
    MetaData.CPUTime = 0.0;
    MetaData.TimeLastDataDump += MetaData.dtDataDump;

    char *time_dump_name = enzo::io::EffectiveTimeDumpName(MetaData);
    const char *time_dump_dir = enzo::io::EffectiveTimeDumpDir(MetaData);
    const int time_dump_num = enzo::io::NextTimeDumpNumber(MetaData);
    Group_WriteAllData(time_dump_name, time_dump_num, TopGrid, MetaData, Exterior,
#ifdef TRANSFER
                       ImplicitSolver,
#endif
                       -1, FALSE, time_dump_dir);

    MetaData.CPUTime = SavedCPUTime;
    MetaData.WroteData = TRUE;
  }

  // Step 4: Write a snapshot when CycleNumber reaches the cycle-skip interval.

  if (MetaData.CycleNumber >= MetaData.CycleLastDataDump + MetaData.CycleSkipDataDump &&
      MetaData.CycleSkipDataDump > 0) {
    SavedCPUTime = MetaData.CPUTime;
    MetaData.CPUTime = 0.0;
    MetaData.CycleLastDataDump += MetaData.CycleSkipDataDump;

    Group_WriteAllData(MetaData.DataDumpName, MetaData.DataDumpNumber++, TopGrid, MetaData, Exterior
#ifdef TRANSFER
                       ,
                       ImplicitSolver
#endif
    );

    MetaData.CPUTime = SavedCPUTime;
    MetaData.WroteData = TRUE;
  }

  // Step 5: Write snapshots for any reached cosmological output redshifts.

  if (ComovingCoordinates)
    for (i = 0; i < MAX_NUMBER_OF_OUTPUT_REDSHIFTS; i++)
      if (CosmologyOutputRedshift[i] != -1)
        if (MetaData.Time >= CosmologyOutputRedshiftTime[i]) {
          CosmologyOutputRedshift[i] = -1;  // done, turn it off
          if (CosmologyOutputRedshiftName[i] == NULL) {
            Name = MetaData.RedshiftDumpName;
            Number = i;  // append number to end of name
          } else {
            Name = CosmologyOutputRedshiftName[i];
            Number = -1;  // Don't append number (####) to end of name
          }

          SavedCPUTime = MetaData.CPUTime;
          MetaData.CPUTime = 0.0;
          Group_WriteAllData(Name, Number, TopGrid, MetaData, Exterior
#ifdef TRANSFER
                             ,
                             ImplicitSolver
#endif
          );

          MetaData.CPUTime = SavedCPUTime;
          MetaData.WroteData = TRUE;
        }

  return SUCCESS;
}

// Check for a user-created "stopNext" sentinel file after a non-restart
// top-grid output (when MetaData.WroteData and FileDirectedOutput are TRUE).
// ROOT_PROCESSOR tests and unlinks "stopNext" and broadcasts detection and
// unlink-error flags to all MPI ranks so all ranks fail or set Stop collectively.
int CheckForStopNext(const TopGridData &MetaData, int Restart, int &Stop, int &StoppedByStopNext) {
  StoppedByStopNext = FALSE;
  if (Restart == TRUE || MetaData.WroteData == FALSE || FileDirectedOutput != TRUE) {
    return SUCCESS;
  }

  int StopNextFlags[2] = {FALSE, FALSE};
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if (access("stopNext", F_OK) != -1) {
      if (unlink("stopNext") == 0) {
        enzo::print("Detected stopNext\n");
        enzo::print("Stopping after top-grid output on cycle {}.\n", MetaData.CycleNumber);
        StopNextFlags[0] = TRUE;
      } else if (errno != ENOENT) {
        enzo::print("Detected stopNext\n");
        StopNextFlags[1] = TRUE;
      }
    }
  }

  CommunicationBroadcastValues(StopNextFlags, 2, ROOT_PROCESSOR);
  if (StopNextFlags[1] == TRUE) {
    ENZO_FAIL("Error deleting stopNext");
  }
  if (StopNextFlags[0] == TRUE) {
    Stop = TRUE;
    StoppedByStopNext = TRUE;
  }

  return SUCCESS;
}
