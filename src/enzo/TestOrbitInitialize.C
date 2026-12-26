/***********************************************************************
/
/  INITIALIZE A GRAVITY TEST
/
/  written by: Greg Bryan
/  date:       August, 2005
/  modified1:
/
/  PURPOSE:
/    Initialize a particle orbit test.  Create two particles, one in the
/     center of the grid and the other a much less massive test particle
/     in order to test how well the gravity and integration works.
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine intializes a new simulation based on the parameter file.
//

#include <string.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "EnzoProblemInitHelpers.h"

// Problem initializer for the two-body/N-body Keplerian orbit gravity test (TestOrbit).
// Places a central mass TestOrbitCentralMass and TestOrbitNumberOfParticles orbiting bodies
// of mass TestOrbitTestMass at TestOrbitRadius (code units) on TopGrid; when
// TestOrbitUseBaryons is enabled for potential output, forces HydroMethod = NoHydro and a
// tiny_number uniform gas floor. Executed redundantly on all MPI ranks; CPU-only setup.
int TestOrbitInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  int ret;

  /* Error check. */

  if (!SelfGravity)
    enzo::print(stderr, "TestGravity: gravity is off!?!");

  /* set default parameters */

  int TestOrbitNumberOfParticles = 1;  // number of test particles
  FLOAT TestOrbitRadius = 0.2;
  Real TestOrbitCentralMass = 1.0;
  Real TestOrbitTestMass = 1.0e-6;
  int TestOrbitUseBaryons = FALSE;  // not on by default

  // Quantities for the baryon field if we turn it on (necessary for the potential)
  Real TestOrbitBackgroundVelocity[3] = {0.0, 0.0, 0.0};  // gas initally at rest
  Real TestOrbitBackgroundDensity;
  Real TestOrbitBackgroundEnergy = 1.0;
  Real ZeroBField[3] = {0.0, 0.0, 0.0};

  /* The test orbit background density needs to be small, otherwise bad things will 
     happen to the orbit.  The reason for this is that the test orbit requires 
     non-periodic (isolated) gravity boundary conditions, and it's hard to maintain
     a circular orbit inside of a cube of gas.  BUT, we need to have baryon fields
     enabled in order to write out the gravitational potential, so we compromise by
     setting this to the smallest practical number.  As long as 
     (bayron density) * (simulation volume) is much smaller than the mass of 
     the big particle at the center of the volume, everything ought to be fine.
     --BWO, May 2013 */

  TestOrbitBackgroundDensity = tiny_number;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "TestOrbitNumberOfParticles", TestOrbitNumberOfParticles);
    ret += enzo::read_param(line, "TestOrbitRadius", TestOrbitRadius);
    ret += enzo::read_param(line, "TestOrbitCentralMass", TestOrbitCentralMass);
    ret += enzo::read_param(line, "TestOrbitTestMass", TestOrbitTestMass);
    ret += enzo::read_param(line, "TestOrbitUseBaryons", TestOrbitUseBaryons);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "TestOrbit") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  if (TestOrbitUseBaryons == TRUE && enzo::hydro::is_active(HydroMethod)) {
    HydroMethod = NoHydro;
    enzo::print(stderr, "TestOrbit: UseBaryons = TRUE, turning off hydro!\n");
  }

  /* set up uniform top grid if we're using baryon fields (this
     must be done if we want to write out the gravitational potential). */
  if (TestOrbitUseBaryons == TRUE)
    if (TopGrid.GridData->InitializeUniformGrid(
            TestOrbitBackgroundDensity, TestOrbitBackgroundEnergy, TestOrbitBackgroundEnergy,
            TestOrbitBackgroundVelocity, ZeroBField) == FAIL) {
      ENZO_FAIL("Error in InitializeUniformGrid.");
    }

  /* put particles in the grid - doesn't need grid baryon quantities initialized */
  if (TopGrid.GridData->TestOrbitInitializeGrid(TestOrbitNumberOfParticles, TestOrbitRadius,
                                                TestOrbitCentralMass, TestOrbitTestMass,
                                                TestOrbitUseBaryons) == FAIL) {
    ENZO_FAIL("Error in TestOrbitInitializeGrid.\n");
  }

  /* set up field names and units */

  enzo::init::RegisterUniformGridDataLabels(MetaData.TopGridRank);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "TestOrbitNumberOfParticles = {}\n", TestOrbitNumberOfParticles);
    enzo::print(Outfptr, "TestOrbitRadius            = {}\n", enzo::full_prec(TestOrbitRadius));
    enzo::print(Outfptr, "TestOrbitCentralMass       = {}\n",
                enzo::full_prec(TestOrbitCentralMass));
    enzo::print(Outfptr, "TestOrbitTestMass          = {}\n", enzo::full_prec(TestOrbitTestMass));
    enzo::print(Outfptr, "TestOrbitUseBaryons        = {}\n\n", TestOrbitUseBaryons);
  }

  return SUCCESS;
}
