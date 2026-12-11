/***********************************************************************
/
/  GRID CLASS (WRITE OUT TASK MEMORY MAP)
/
/  written by: Robert Harkness
/  date:       January 2006
/
/  PURPOSE:
/
************************************************************************/
#ifdef USE_MPI
#include <mpi.h>
#endif
#include <string.h>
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
void my_exit(Eint status);

// function prototypes

Eint grid::WriteMemoryMap(FILE *fptr, char *base_name, Eint grid_id) {
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(fptr, "Grid {:8d}  PN {:8d}  Memory {:16d}\n", grid_id, ProcessorNumber,
                TaskMemory[ProcessorNumber]);
  }

  return SUCCESS;
}
