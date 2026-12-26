/***********************************************************************
/
/  ASSIGN ACCRETED ANGULAR MOMENTUM FROM THE FILE
/
/  written by: Ji-hoon Kim 
/  date:       November, 2009
/  modified1:
/
************************************************************************/
#include <stdlib.h>
#include <stdio.h>
#include <assert.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Star.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"

/* Restore accreted_angmom [Msun * Mpc * km/s] and NotEjectedMass [Msun] for this MBH
   particle by scanning MBHParticleIOFilename and taking the last row matching Identifier.
   Host-side restart I/O when CurrentGrid != NULL; assumes zero accreted angular momentum
   if the file is missing and aborts on malformed non-comment lines. */
void Star::AssignAccretedAngularMomentum(void) {
  if (CurrentGrid == NULL)
    return;

  FILE *fptr;
  int dim;
  PINT dummy_pint[2] = {0, 0};
  Real dummy[2], AccretedAngularMomentum[] = {0.0, 0.0, 0.0};
  double dummy_double[2];
  char line[MAX_LINE_LENGTH];

  if ((fptr = fopen(MBHParticleIOFilename, "r")) == NULL) {
    enzo::print(stderr, "Error opening file {}\n", MBHParticleIOFilename);
    enzo::print(stderr, "Assume zero angular momentum accreted onto MBH so far.\n");
  } else {
    // naturally, the last line in the file matching the ID is used for angular momentum
    while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL)
      if (line[0] != '#') {
        // order: time, regular star count, MBH id, MBH mass, MBH angular momentum
        if (enzo::scan_values(line, dummy[0], dummy_pint[0], dummy_pint[1], dummy_double[0],
                              AccretedAngularMomentum[0], AccretedAngularMomentum[1],
                              AccretedAngularMomentum[2], dummy_double[1]) != 8) {
          ENZO_VFAIL("star::AAAM: File structure wrong: {}\n", MBHParticleIOFilename)
        }

        // go through the file and pick the right one that matches the ID
        if (Identifier == dummy_pint[1]) {
          // accreted angular momentum
          for (dim = 0; dim < MAX_DIMENSION; dim++)
            accreted_angmom[dim] = AccretedAngularMomentum[dim];
          // not ejected mass yet
          NotEjectedMass = static_cast<Real>(dummy_double[1]);
        }
      }

    fclose(fptr);
  }

  return;
}
