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
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"

// void WriteListOfFloats(FILE *fptr, int N, float floats[]);
// void WriteListOfFloats(FILE *fptr, int N, FLOAT floats[]);
// void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);
// int RebuildHierarchy(TopGridData *MetaData,
// 		     LevelHierarchyEntry *LevelArray[], int level);
// void WriteListOfFloats(FILE *fptr, int N, float floats[]);
// void WriteListOfFloats(FILE *fptr, int N, EFLOAT floats[]);
// void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);
// int RebuildHierarchy(TopGridData *MetaData,
// 		     LevelHierarchyEntry *LevelArray[], int level);
// int GetUnits(float *DensityUnits, float *LengthUnits,
// 		      float *TemperatureUnits, float *TimeUnits,
// 		      float *VelocityUnits, EFLOAT Time);

void WriteListOfFloats(FILE *fptr, Eint N, Real floats[]);
void WriteListOfFloats(FILE *fptr, Eint N, FLOAT floats[]);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, Eint level);
Eint RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level);

Eint ShearingBox2DInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                             TopGridData &MetaData)

{
  //Lets Assume the shear is in the y direction and the x direction is radial

  const char *DensName = "Density";
  const char *TEName = "TotalEnergy";
  const char *GEName = "GasEnergy";
  const char *Vel1Name = "x-velocity";
  const char *Vel2Name = "y-velocity";
  //const char *Vel3Name = "z-velocity";
  const char *BxName = "Bx";
  const char *ByName = "By";
  // const char *BzName = "Bz";
  const char *PhiName = "Phi";

  /* declarations */

  char line[MAX_LINE_LENGTH];

  /* set default parameters */

  /* read input from file */

  Real ThermalMagneticRatio = 400;
  Real FluctuationAmplitudeFraction = 0.1;
  Real ShearingGeometry = 2.0;
  Eint InitialMagneticFieldConfiguration = 0;
  Eint RefineAtStart = 1;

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
    /* Declare, initialize and fill out the LevelArray. */

    LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];
    for (Eint level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
      LevelArray[level] = NULL;
    AddLevel(LevelArray, &TopGrid, 0);

    /* Add levels to the maximum depth or until no new levels are created,
       and re-initialize the level after it is created. */

    for (Eint level = 0; level < MaximumRefinementLevel; level++) {
      if (RebuildHierarchy(&MetaData, LevelArray, level) == FAIL) {
        ENZO_FAIL("Error in RebuildHierarchy.\n");
      }
      if (LevelArray[level + 1] == NULL)
        break;
      LevelHierarchyEntry *Temp = LevelArray[level + 1];
      while (Temp != NULL) {
        if (Temp->GridData->ShearingBox2DInitializeGrid(
                ThermalMagneticRatio, FluctuationAmplitudeFraction, ShearingGeometry,
                InitialMagneticFieldConfiguration) == FAIL)
          ENZO_FAIL("Error in ShearingBoxInitializeGrid.\n");
        Temp = Temp->NextGridThisLevel;
      }
    }  // end: loop over levels
  }  // end: if (CollapseTestRefineAtStart)

  /* set up field names and units */

  Eint count = 0;
  DataLabel[count++] = (char *)DensName;
  DataLabel[count++] = (char *)Vel1Name;
  DataLabel[count++] = (char *)Vel2Name;
  //DataLabel[count++] =  (char*) Vel3Name;
  DataLabel[count++] = (char *)TEName;
  if (DualEnergyFormalism) {
    DataLabel[count++] = (char *)GEName;
  }
  if (HydroMethod == MHD_RK) {
    DataLabel[count++] = (char *)BxName;
    DataLabel[count++] = (char *)ByName;
    // DataLabel[count++] =  (char*) BzName;
    DataLabel[count++] = (char *)PhiName;
  }
  if (UsePoissonDivergenceCleaning) {
    DataLabel[count++] = "Phip";
  }

  for (Eint i = 0; i < count; i++) {
    DataUnits[i] = NULL;
  }

  return SUCCESS;
}
