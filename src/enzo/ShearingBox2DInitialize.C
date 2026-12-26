/***********************************************************************
/
/  INITIALIZE A SHEARING BOX TEST
/
/  written by: Fen Zhao
/  date:       June, 2009
/  modified1:
/
/  PURPOSE:
/    Set up exither an advecting sphere or the standard shearing box simluation
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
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
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "EnzoProblemInitHelpers.h"

void WriteListOfFloats(FILE *fptr, int N, Real floats[]);
void WriteListOfFloats(FILE *fptr, int N, FLOAT floats[]);

// Initializes the 2D MHD shearing-box simulation (shear along y, radial along x).
// Parses ThermalMagneticRatio (plasma beta), FluctuationAmplitudeFraction,
// ShearingGeometry (code length), InitialMagneticFieldConfiguration, and
// ShearingBoxRefineAtStart from fptr, populates TopGrid and optional AMR subgrids
// without parent projection, and registers the 2D shearing-box schema across all ranks.
int ShearingBox2DInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                            TopGridData &MetaData)

{
  //Lets Assume the shear is in the y direction and the x direction is radial

  /* declarations */

  char line[MAX_LINE_LENGTH];

  /* set default parameters */

  /* read input from file */

  Real ThermalMagneticRatio = 400;
  Real FluctuationAmplitudeFraction = 0.1;
  Real ShearingGeometry = 2.0;
  int InitialMagneticFieldConfiguration = 0;
  int RefineAtStart = 1;

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    /* read parameters */
    enzo::read_param(line, "ShearingBoxRefineAtStart", RefineAtStart);
    enzo::read_param(line, "ShearingBoxThermalMagneticRatio", ThermalMagneticRatio);
    enzo::read_param(line, "ShearingBoxFluctuationAmplitudeFraction", FluctuationAmplitudeFraction);
    enzo::read_param(line, "ShearingBoxGeometry", ShearingGeometry);
    enzo::read_param(line, "ShearingBoxInitialMagneticFieldConfiguration",
                     InitialMagneticFieldConfiguration);
  }

  if (TopGrid.GridData->ShearingBox2DInitializeGrid(ThermalMagneticRatio,
                                                    FluctuationAmplitudeFraction, ShearingGeometry,
                                                    InitialMagneticFieldConfiguration) == FAIL)
    ENZO_FAIL("Error in ShearingBoxInitializeGrid.\n");

  if (RefineAtStart) {
    enzo::init::RefineAtStartOptions opts;
    opts.project_to_parent = false;
    if (enzo::init::RefineHierarchyAtStart(
            MetaData, TopGrid,
            [&](grid *subgrid, int /*child_level*/) {
              if (subgrid->ShearingBox2DInitializeGrid(
                      ThermalMagneticRatio, FluctuationAmplitudeFraction, ShearingGeometry,
                      InitialMagneticFieldConfiguration) == FAIL) {
                ENZO_FAIL("Error in ShearingBoxInitializeGrid.\n");
              }
              return SUCCESS;
            },
            opts) == FAIL) {
      ENZO_FAIL("Error in RebuildHierarchy.\n");
    }
  }  // end: if (RefineAtStart)

  /* set up field names and units */

  enzo::init::RegisterGlobalFieldSchema(enzo::init::BuildShearingBox2DFieldSchema(), false);

  return SUCCESS;
}
