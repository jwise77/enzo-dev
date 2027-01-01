//
// OutputFromEvolveLevel.C
//
// Written by: David Collins
// date      : June 10, 2009, 3:37 pm
//
// Purpose   : Control various outputs from the EvolveLevel routine.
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
#include "EnzoParamIO.h"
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

int WriteTracerParticleData(char *basename, int filenumber, LevelHierarchyEntry *LevelArray[],
                            TopGridData *MetaData, FLOAT WriteTime);
int Group_WriteAllData(char *basename, int filenumber, HierarchyEntry *TopGrid,
                       TopGridData &MetaData, ExternalBoundary *Exterior,
#ifdef TRANSFER
                       ImplicitProblemABC *ImplicitSolver,
#endif
                       FLOAT WriteTime = -1, int CheckpointDump = FALSE);
void my_exit(int status);
int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);

#define TIME_MESSAGING

EXTERN int LevelCycleCount[MAX_DEPTH_OF_HIERARCHY];

// Polls runtime file-directed output/exit signal files on ROOT_PROCESSOR when
// FileDirectedOutput == TRUE, unlinks consumed signal files, and broadcasts
// updated output, exit, checkpoint, and subcycle-skip flags to all MPI ranks.
// `stopNow` requests a restartable checkpoint dump (CheckpointDump = TRUE)
// before exiting, whereas `outputNow` requests a standard interpolated output.
int PollFileDirectedOutputSignals(TopGridData *MetaData, int &WriteOutput, int &ExitEnzo,
                                  int &CheckpointDump) {
  if (FileDirectedOutput != TRUE) {
    return SUCCESS;
  }

  int outputNow = -1, stopNow = -1, subcycleCount = -1, checkpointDumpNow = -1;
  int OutputFlagArray[5] = {-1, -1, -1, -1, -1};

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    outputNow = access("outputNow", F_OK);
    subcycleCount = access("subcycleCount", F_OK);
    stopNow = access("stopNow", F_OK);
    checkpointDumpNow = access("checkpointDump", F_OK);

    if (outputNow != -1) {
      enzo::print("Detected outputNow\n");
      WriteOutput = TRUE;
    }

    if (stopNow != -1) {
      enzo::print("Detected stopNow\n");
      ExitEnzo = TRUE;
      WriteOutput = TRUE;
      CheckpointDump = TRUE;
    }

    if (checkpointDumpNow != -1) {
      // ExitEnzo = TRUE;
      WriteOutput = TRUE;
      CheckpointDump = TRUE;
    }

    /* Check to see if new subcycle information has been given to us */

    if (subcycleCount != -1) {
      enzo::print("Detected subcycleCount\n");

      FILE *fptr;
      if ((fptr = fopen("subcycleCount", "r")) == NULL) {
        enzo::print(stderr, "Error opening subcycle file subcycleCount.  Continuing.\n");
      } else {
        /* Grab the number of cycles to dump on */
        char line[MAX_LINE_LENGTH];
        if (fgets(line, MAX_LINE_LENGTH, fptr) == NULL) {
          enzo::print(stderr, "Error reading subcycle file subcycleCount.  Skipping.\n");
        } else {
          enzo::scan_values(line, MetaData->SubcycleSkipDataDump);
          MetaData->SubcycleLastDataDump = MetaData->SubcycleNumber;
        }
        fclose(fptr);
      }
    }

    if (outputNow != -1)
      if (unlink("outputNow")) {
        ENZO_FAIL("Error deleting 'outputNow'");
      }
    if (subcycleCount != -1)
      if (unlink("subcycleCount")) {
        enzo::print(stderr, "Error deleting subcycleCount.\n");
      }
    if (stopNow != -1)
      if (unlink("stopNow")) {
        ENZO_FAIL("Error deleting stopNow");
      }
    if (checkpointDumpNow != -1)
      if (unlink("checkpointDump")) {
        ENZO_FAIL("Error deleting checkpointDump");
      }

    // Now we fill the array we're going to broadcast
    OutputFlagArray[0] = WriteOutput;
    OutputFlagArray[1] = ExitEnzo;
    OutputFlagArray[2] = CheckpointDump;
    OutputFlagArray[3] = MetaData->SubcycleSkipDataDump;
    OutputFlagArray[4] = MetaData->SubcycleLastDataDump;

  }  // Root Processor only

  /* This packs up a broadcast for all the flags */

  CommunicationBroadcastValues(OutputFlagArray, 5, ROOT_PROCESSOR);
  WriteOutput = OutputFlagArray[0];
  ExitEnzo = OutputFlagArray[1];
  CheckpointDump = OutputFlagArray[2];
  MetaData->SubcycleSkipDataDump = OutputFlagArray[3];
  MetaData->SubcycleLastDataDump = OutputFlagArray[4];

  return SUCCESS;
}

// Purpose & Pipeline Role:
//   Evaluates runtime, density, subcycle, and file-directed output or exit
//   criteria from EvolveLevel and writes AMR hierarchy dumps when triggered.
//
// Inputs, Outputs, & Triggers:
//   LevelArray[] holds the AMR hierarchy; MetaData stores output intervals,
//   counters, and stop thresholds; level is the current AMR level (0 = root);
//   Exterior and ImplicitSolver (when TRANSFER is enabled) are passed to
//   Group_WriteAllData; OutputNow forces an immediate dump.
//
// Algorithm Steps:
//   Step 1: When at the finest populated level (LevelArray[level + 1] == NULL),
//     check tracer dumps, OutputFirstTimeAtLevel, and global MPI-reduced peak
//     CGS gas/metal-enriched densities against output and exit thresholds.
//   Step 2: Poll file-directed triggers (outputNow, subcycleCount, stopNow
//     [checkpoint dump + exit], checkpointDump) on root and broadcast flags,
//     then check interpolated time dumps, subcycle skip intervals, and
//     StopFirstTimeAtLevel.
//   Step 3: Write a full hierarchy snapshot via Group_WriteAllData if
//     WriteOutput == TRUE and decrement OutputsLeftBeforeExit when active.
//   Step 4: If ExitEnzo == TRUE, close movie handles, write RunFinished on
//     ROOT_PROCESSOR, and terminate cleanly via my_exit(EXIT_SUCCESS).
//
// MPI Residency & State Invariants:
//   Collective across all MPI ranks (MPI_MAX reductions, root-to-all flag
//   broadcasts, Group_WriteAllData, and my_exit). Filesystem polling and
//   unlinking execute on ROOT_PROCESSOR only before broadcasting state.
int OutputFromEvolveLevel(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, int level,
                          ExternalBoundary *Exterior, int OutputNow
#ifdef TRANSFER
                          ,
                          ImplicitProblemABC *ImplicitSolver
#endif
) {

  int WriteOutput = FALSE, ExitEnzo = FALSE;
  int CheckpointDump = FALSE;
  WriteOutput = OutputNow;

  // Step 1: Evaluate finest-level output, tracer, and density-stop triggers.
  if (LevelArray[level + 1] == NULL) {
    /* Check for tracer particle output */

    if (LevelArray[level]->GridData->ReturnTime() >=
            MetaData->TimeLastTracerParticleDump + MetaData->dtTracerParticleDump &&
        MetaData->dtTracerParticleDump > 0.0) {
      MetaData->TimeLastTracerParticleDump += MetaData->dtTracerParticleDump;
      if (WriteTracerParticleData(MetaData->TracerParticleDumpName,
                                  MetaData->TracerParticleDumpNumber++, LevelArray, MetaData,
                                  LevelArray[level]->GridData->ReturnTime()) == FAIL) {
        ENZO_FAIL("Error in WriteTracerParticleData.");
      }
    }

    /* Check for new level output */

    if (MetaData->OutputFirstTimeAtLevel > 0 && level >= MetaData->OutputFirstTimeAtLevel) {
      MetaData->OutputFirstTimeAtLevel = level + 1;
      WriteOutput = TRUE;
    }

    if (OutputOnDensity == 1 || StopFirstTimeAtDensity > 0. ||
        StopFirstTimeAtMetalEnrichedDensity > 0.) {
      /* Get our units, but only if we need to. */
      Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1,
           VelocityUnits = 1;
      FLOAT Time = LevelArray[level]->GridData->ReturnTime();
      if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                   Time) == FAIL) {
        ENZO_FAIL("Error in GetUnits.");
      }

      /* Make sure we are all synced up across processors. */
      if (StopFirstTimeAtMetalEnrichedDensity > 0.) {
#ifdef USE_MPI
        Real max_dens[2] = {CurrentMaximumDensity, CurrentMaximumMetalEnrichedDensity};
        CommunicationAllReduceValues(max_dens, 2, MPI_MAX);
        CurrentMaximumDensity = max_dens[0];
        CurrentMaximumMetalEnrichedDensity = max_dens[1];
#endif
      } else {
        CurrentMaximumDensity = CommunicationMaxValue(CurrentMaximumDensity);
      }
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print(stderr, "Current maximum density is {:g} g/cm^3.\n",
                    (CurrentMaximumDensity * DensityUnits));
      }

      if (StopFirstTimeAtMetalEnrichedDensity > 0.) {
        if (MyProcessorNumber == ROOT_PROCESSOR) {
          enzo::print(stderr, "Current maximum metal enriched density is {:g} g/cm^3.\n",
                      (CurrentMaximumMetalEnrichedDensity * DensityUnits));
        }
      }

      // Trigger logarithmic CGS density-interval output when peak density advances.
      if (OutputOnDensity == 1 && IncrementDensityOutput > 0.0) {
        if (log10(CurrentMaximumDensity * DensityUnits) > CurrentDensityOutput) {
          while (log10(CurrentMaximumDensity * DensityUnits) > CurrentDensityOutput) {
            CurrentDensityOutput += IncrementDensityOutput;
          }
          enzo::print(stderr, "Outputting based on DensMax == {:f} (now set to {:f})\n",
                      log10(CurrentMaximumDensity * DensityUnits), CurrentDensityOutput);
          WriteOutput = TRUE;
        }
      }

      // Trigger final dump and exit once peak CGS gas or metal-enriched density
      // reaches the configured stopping threshold.
      if (StopFirstTimeAtDensity > 0. &&
          CurrentMaximumDensity * DensityUnits >= StopFirstTimeAtDensity) {
        if (MyProcessorNumber == ROOT_PROCESSOR) {
          enzo::print(stderr, "Exiting after reaching max density of {:g} g/cm^3.\n",
                      (StopFirstTimeAtDensity));
        }
        ExitEnzo = TRUE;
        WriteOutput = TRUE;
      }

      if (StopFirstTimeAtMetalEnrichedDensity > 0. &&
          CurrentMaximumMetalEnrichedDensity * DensityUnits >=
              StopFirstTimeAtMetalEnrichedDensity) {
        if (MyProcessorNumber == ROOT_PROCESSOR) {
          enzo::print(stderr, "Exiting after reaching max density of {:g} g/cm^3.\n",
                      (StopFirstTimeAtMetalEnrichedDensity));
        }
        ExitEnzo = TRUE;
        WriteOutput = TRUE;
      }

    }  // end: if (OutputOnDensity == 1 || ...

    // Step 2: Poll file-directed triggers (outputNow, subcycleCount, stopNow,
    // checkpointDump; stopNext is handled in CheckForStopNext) and check
    // interpolated, subcycle, and finest-level exit criteria.
    if (PollFileDirectedOutputSignals(MetaData, WriteOutput, ExitEnzo, CheckpointDump) == FAIL) {
      ENZO_FAIL("Error in PollFileDirectedOutputSignals.");
    }

    /* We also reset checkpoint state here */
    if (CheckpointRestart == TRUE)
      CheckpointRestart = FALSE;

    /* Check to see if we should start outputting interpolated data based on
       the time passed (dtInterpolatedDataDump < dtDataDump).
       This is mostly for making movies or looking at the interim data where TopGrid dt is too long.
       In principle, this output shouldn't be used for restart. */

    if (LevelArray[level]->GridData->ReturnTime() >=
            MetaData->TimeLastInterpolatedDataDump + MetaData->dtInterpolatedDataDump &&
        MetaData->dtInterpolatedDataDump > 0.0) {
      enzo::print("Writing data based on dtInterpolatedDataDump ({:f} {:f} {:f})\n",
                  LevelArray[level]->GridData->ReturnTime(), MetaData->TimeLastInterpolatedDataDump,
                  MetaData->dtInterpolatedDataDump);
      MetaData->TimeLastInterpolatedDataDump += MetaData->dtInterpolatedDataDump;
      WriteOutput = TRUE;
    }

    /* Check to see if we should start outputting interpolated data based on
       the cycles of the highest level */

    if (MetaData->SubcycleNumber >=
            MetaData->SubcycleLastDataDump + MetaData->SubcycleSkipDataDump &&
        MetaData->SubcycleSkipDataDump > 0) {
      enzo::print("Writing data based on SubcycleDumpSkipping ({} {} {})\n",
                  MetaData->SubcycleNumber, MetaData->SubcycleLastDataDump,
                  MetaData->SubcycleSkipDataDump);
      MetaData->SubcycleLastDataDump += MetaData->SubcycleSkipDataDump;
      WriteOutput = TRUE;
    }

    if (MetaData->StopFirstTimeAtLevel > 0 && level >= MetaData->StopFirstTimeAtLevel) {
      ExitEnzo = TRUE;
      WriteOutput = TRUE;
    }

  }  //Finest Level

  FILE *Exit_fptr;

  // Step 3: Write full hierarchy snapshot and update remaining output count.
  if (WriteOutput == TRUE) {
    LevelHierarchyEntry *Temp2 = LevelArray[0];
    while (Temp2->NextGridThisLevel != NULL)
      Temp2 = Temp2->NextGridThisLevel; /* ugh: find last in linked list */
    if (Group_WriteAllData(MetaData->DataDumpName, MetaData->DataDumpNumber++,
                           Temp2->GridHierarchyEntry, *MetaData, Exterior,
#ifdef TRANSFER
                           ImplicitSolver,
#endif
                           LevelArray[level]->GridData->ReturnTime(), CheckpointDump) == FAIL) {
      ENZO_FAIL("Error in Group_WriteAllData.");
    }

    if (MetaData->NumberOfOutputsBeforeExit) {
      MetaData->OutputsLeftBeforeExit--;
      if (MetaData->OutputsLeftBeforeExit <= 0) {
        if (MyProcessorNumber == ROOT_PROCESSOR) {
          enzo::print(stderr, "Exiting after writing{} datadumps.\n",
                      MetaData->NumberOfOutputsBeforeExit);
        }
        ExitEnzo = TRUE;
      }
    }

  }  //WriteOutput == TRUE

  // Step 4: Finalize movie handles, write RunFinished on root, and exit.
  if (ExitEnzo == TRUE) {
    if (MovieSkipTimestep != INT_UNDEFINED) {
      enzo::print(stderr, "Closing movie file.\n");
      MetaData->AmiraGrid.AMRHDF5Close();
      MetaData->AmiraGrid.AMRHDF5CloseSeparateParticles();
    }
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "Stopping due to request on level {}\n", level);
      Exit_fptr = fopen("RunFinished", "w");
      if (Exit_fptr != NULL) {
        fclose(Exit_fptr);
      }
    }
    my_exit(EXIT_SUCCESS);
  }

  return SUCCESS;
}
