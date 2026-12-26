/***********************************************************************
/
/  CHECKS THE ACCURACY OF THE GRAVITY SOLVER (FOR SPHERE)
/
/  written by: Greg Bryan
/  date:       September, 1995
/  modified1:
/
/  PURPOSE:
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
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"

/* function prototypes */

char TGSOutputFileName[] = "TestGravitySphereCheckResults.out";

/*
 * Writes radial and tangential gravitational force diagnostics (r, f_tang,
 * f_radial, f_analytic in code units) for a spherical mass distribution across
 * all grids in LevelArray to TestGravitySphereCheckResults.out. Host-only
 * diagnostic; exits with FAIL on file open or grid evaluation error.
 */
int TestGravitySphereCheckResults(LevelHierarchyEntry *LevelArray[]) {
  /* declarations */

  int level;
  FILE *fptr;

  /* Open output file. */

  if ((fptr = fopen(TGSOutputFileName, "w")) == NULL) {
    enzo::print(stderr, "TestGravitySphereCheckResults:\nError opening file {}.\n",
                TGSOutputFileName);
    exit(FAIL);
  }

  /* Output header. */

  enzo::print(fptr, "#     r         f_tang         f_radial        f_analytic\n");

  /* For each grid on each level, check the results. */

  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    LevelHierarchyEntry *Level = LevelArray[level];

    while (Level != NULL) {
      if (Level->GridData->TestGravitySphereCheckResults(fptr) == FAIL) {
        enzo::print(stderr, "Error in grid->TestGravitySphereCheckResults\n");
        exit(FAIL);
      }

      /* Next grid on the this level. */

      Level = Level->NextGridThisLevel;
    }

  }  // end: loop over levels

  /* Close output file. */

  fclose(fptr);

  return SUCCESS;
}
