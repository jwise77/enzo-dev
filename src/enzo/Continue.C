/***********************************************************************
/
/  ENZO Test for continue
/
/  written by: Robert Harkness
/  date:       February, 2007
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <stdio.h>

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
#include "version.def"


Eint CommunicationBroadcastValue(Eint *Value, Eint BroadcastProcessor);
void my_exit(Eint status);

void ContinueExecution(void)
{

  FILE *con;
  Eint flag, zero;

  zero = 0;
  flag = 1;

  if (MyProcessorNumber == 0) {

    con = fopen("ContinueFlag", "r");

    if (con != NULL) {
      enzo::fscan_param_line(con, "Continue", flag);
      fclose(con);
    }

    enzo::print(stderr, "Continuation Flag = {}\n", flag);

  }

  CommunicationBroadcastValue(&flag, zero);

  if ( flag == FALSE ) {

    my_exit(zero);

  }

}
