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

Eint WriteAllData(char *basename, Eint filenumber, HierarchyEntry *TopGrid, TopGridData &MetaData,
                  ExternalBoundary *Exterior, FLOAT WriteTime);
void WriteListOfFloats(FILE *fptr, Eint N, Real floats[]);
void WriteListOfFloats(FILE *fptr, Eint N, FLOAT floats[]);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, Eint level);
Eint RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

Eint CRShockTubesInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                            TopGridData &MetaData) {
  const char *DensName = "Density";
  const char *TEName = "TotalEnergy";
  const char *GEName = "GasEnergy";
  const char *Vel1Name = "x-velocity";
  const char *Vel2Name = "y-velocity";
  const char *Vel3Name = "z-velocity";
  const char *BxName = "Bx";
  const char *ByName = "By";
  const char *BzName = "Bz";
  const char *PhiName = "Phi";
  const char *CRName = "CREnergyDensity";

  /* declarations */

  char line[MAX_LINE_LENGTH];
  Eint ret, level, i;

  /* set default parameters */

  Eint RefineAtStart = FALSE;
  Real InitialDiscontinuity = 0.5, SecondDiscontinuity = 0.5, LeftDensity = 1.0, RightDensity = 1.0,
       CenterDensity = 1.0, LeftVelocityX = 0.0, RightVelocityX = 0.0, CenterVelocityX = 0.0,
       LeftVelocityY = 0.0, RightVelocityY = 0.0, CenterVelocityY = 0.0, LeftVelocityZ = 0.0,
       RightVelocityZ = 0.0, CenterVelocityZ = 0.0, LeftPressure = 1.0, RightPressure = 1.0,
       CenterPressure = 1.0, LeftCRDensity = 1.0, RightCRDensity = 1.0, CenterCRDensity = 1.0,
       LeftBx = 0.0, RightBx = 0.0, CenterBx = 0.0, LeftBy = 0.0, RightBy = 0.0, CenterBy = 0.0,
       LeftBz = 0.0, RightBz = 0.0, CenterBz = 0.0;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */
    ret += enzo::read_param(line, "HydroShockTubesRefineAtStart", RefineAtStart);
    ret += enzo::read_param(line, "HydroShockTubesInitialDiscontinuity", InitialDiscontinuity);
    ret += enzo::read_param(line, "HydroShockTubesSecondDiscontinuity", SecondDiscontinuity);
    ret += enzo::read_param(line, "HydroShockTubesLeftVelocityX", LeftVelocityX);
    ret += enzo::read_param(line, "HydroShockTubesLeftVelocityY", LeftVelocityY);
    ret += enzo::read_param(line, "HydroShockTubesLeftVelocityZ", LeftVelocityZ);
    ret += enzo::read_param(line, "HydroShockTubesLeftPressure", LeftPressure);
    ret += enzo::read_param(line, "HydroShockTubesLeftDensity", LeftDensity);
    ret += enzo::read_param(line, "HydroShockTubesLeftCREnDensity", LeftCRDensity);
    ret += enzo::read_param(line, "HydroShockTubesRightVelocityX", RightVelocityX);
    ret += enzo::read_param(line, "HydroShockTubesRightVelocityY", RightVelocityY);
    ret += enzo::read_param(line, "HydroShockTubesRightVelocityZ", RightVelocityZ);
    ret += enzo::read_param(line, "HydroShockTubesRightPressure", RightPressure);
    ret += enzo::read_param(line, "HydroShockTubesRightDensity", RightDensity);
    ret += enzo::read_param(line, "HydroShockTubesRightCREnDensity", RightCRDensity);
    ret += enzo::read_param(line, "HydroShockTubesCenterVelocityX", CenterVelocityX);
    ret += enzo::read_param(line, "HydroShockTubesCenterVelocityY", CenterVelocityY);
    ret += enzo::read_param(line, "HydroShockTubesCenterVelocityZ", CenterVelocityZ);
    ret += enzo::read_param(line, "HydroShockTubesCenterPressure", CenterPressure);
    ret += enzo::read_param(line, "HydroShockTubesCenterDensity", CenterDensity);
    ret += enzo::read_param(line, "HydroShockTubesCenterCREnDensity", CenterCRDensity);
    ret += enzo::read_param(line, "HydroShockTubesLeftBx", LeftBx);
    ret += enzo::read_param(line, "HydroShockTubesRightBx", RightBx);
    ret += enzo::read_param(line, "HydroShockTubesCenterBx", CenterBx);
    ret += enzo::read_param(line, "HydroShockTubesLeftBy", LeftBy);
    ret += enzo::read_param(line, "HydroShockTubesRightBy", RightBy);
    ret += enzo::read_param(line, "HydroShockTubesCenterBy", CenterBy);
    ret += enzo::read_param(line, "HydroShockTubesLeftBz", LeftBz);
    ret += enzo::read_param(line, "HydroShockTubesRightBz", RightBz);
    ret += enzo::read_param(line, "HydroShockTubesCenterBz", CenterBz);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "HydroShockTubes") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               MetaData.Time) == FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }

  /* set up grid */

  TopGrid.GridData->CRShockTubesInitializeGrid(
      InitialDiscontinuity, SecondDiscontinuity, LeftDensity, RightDensity, CenterDensity,
      LeftVelocityX, RightVelocityX, CenterVelocityX, LeftVelocityY, RightVelocityY,
      CenterVelocityY, LeftVelocityZ, RightVelocityZ, CenterVelocityZ, LeftPressure, RightPressure,
      CenterPressure, LeftCRDensity, RightCRDensity, CenterCRDensity, LeftBx, RightBx, CenterBx,
      LeftBy, RightBy, CenterBy, LeftBz, RightBz, CenterBz);

  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */

  if (MinimumMassForRefinement[0] == FLOAT_UNDEFINED) {
    MinimumMassForRefinement[0] = MinimumOverDensityForRefinement[0];
    for (Eint dim = 0; dim < MetaData.TopGridRank; dim++)
      MinimumMassForRefinement[0] *=
          (DomainRightEdge[dim] - DomainLeftEdge[dim]) / Real(MetaData.TopGridDims[dim]);
  }

  /* If requested, refine the grid to the desired level. */

  if (RefineAtStart) {
    /* Declare, initialize and fill out the LevelArray. */

    LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];
    for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
      LevelArray[level] = NULL;
    AddLevel(LevelArray, &TopGrid, 0);

    /* Add levels to the maximum depth or until no new levels are created,
       and re-initialize the level after it is created. */

    for (level = 0; level < MaximumRefinementLevel; level++) {
      enzo::print("In level {}\n", level);
      if (RebuildHierarchy(&MetaData, LevelArray, level) == FAIL) {
        enzo::print(stderr, "Error in RebuildHierarchy.\n");
        return FAIL;
      }
      if (LevelArray[level + 1] == NULL)
        break;
      LevelHierarchyEntry *Temp = LevelArray[level + 1];
      while (Temp != NULL) {
        Temp->GridData->CRShockTubesInitializeGrid(
            InitialDiscontinuity, SecondDiscontinuity, LeftDensity, RightDensity, CenterDensity,
            LeftVelocityX, RightVelocityX, CenterVelocityX, LeftVelocityY, RightVelocityY,
            CenterVelocityY, LeftVelocityZ, RightVelocityZ, CenterVelocityZ, LeftPressure,
            RightPressure, CenterPressure, LeftCRDensity, RightCRDensity, CenterCRDensity, LeftBx,
            RightBx, CenterBx, LeftBy, RightBy, CenterBy, LeftBz, RightBz, CenterBz);
        Temp = Temp->NextGridThisLevel;
      }
    }  // end: loop over levels

    /* Loop back from the bottom, restoring the consistency among levels. */

    for (level = MaximumRefinementLevel; level > 0; level--) {
      LevelHierarchyEntry *Temp = LevelArray[level];
      while (Temp != NULL) {
        if (Temp->GridData->ProjectSolutionToParentGrid(*LevelArray[level - 1]->GridData) == FAIL) {
          enzo::print(stderr, "Error in grid->ProjectSolutionToParentGrid.\n");
          return FAIL;
        }
        Temp = Temp->NextGridThisLevel;
      }
    }

    //WriteAllData(MetaData.DataDumpName, MetaData.DataDumpNumber,
    //       &TopGrid, MetaData, Exterior, -1);

  }  // end: if (RefineAtStart)

  /* set up field names and units */

  Eint count = 0;
  DataLabel[count++] = DensName;
  DataLabel[count++] = Vel1Name;
  DataLabel[count++] = Vel2Name;
  DataLabel[count++] = Vel3Name;
  DataLabel[count++] = TEName;
  if (DualEnergyFormalism) {
    DataLabel[count++] = GEName;
  }
  if (HydroMethod == MHD_RK) {
    DataLabel[count++] = BxName;
    DataLabel[count++] = ByName;
    DataLabel[count++] = BzName;
    DataLabel[count++] = PhiName;
  }
  DataLabel[count++] = CRName;
  for (i = 0; i < count; i++)
    DataUnits[i] = NULL;

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "HydroShockTubesRefineAtStart        = {}\n", RefineAtStart);
    enzo::print(Outfptr, "HydroShockTubesInitialDiscontinuity = {:f}\n", InitialDiscontinuity);
    enzo::print(Outfptr, "HydroShockTubesLeftDensity          = {:f}\n", LeftDensity);
    enzo::print(Outfptr, "HydroShockTubesRightDensity         = {:f}\n", RightDensity);
    enzo::print(Outfptr, "HydroShockTubesLeftVelocityX        = {:f}\n", LeftVelocityX);
    enzo::print(Outfptr, "HydroShockTubesRightVelocityX       = {:f}\n", RightVelocityX);
    enzo::print(Outfptr, "HydroShockTubesLeftVelocityY        = {:f}\n", LeftVelocityY);
    enzo::print(Outfptr, "HydroShockTubesRightVelocityY       = {:f}\n", RightVelocityY);
    enzo::print(Outfptr, "HydroShockTubesLeftVelocityZ        = {:f}\n", LeftVelocityZ);
    enzo::print(Outfptr, "HydroShockTubesRightVelocityZ       = {:f}\n", RightVelocityZ);
    enzo::print(Outfptr, "HydroShockTubesLeftPressure         = {:f}\n", LeftPressure);
    enzo::print(Outfptr, "HydroShockTubesRightPressure        = {:f}\n", RightPressure);
    enzo::print(Outfptr, "HydroShockTubesLeftCREnDensity        = {:f}\n", LeftCRDensity);
    enzo::print(Outfptr, "HydroShockTubesRightCREnDensity       = {:f}\n", RightCRDensity);

    enzo::print(Outfptr, "HydroShockTubesSecondDiscontinuity = {:f}\n", SecondDiscontinuity);
    enzo::print(Outfptr, "HydroShockTubesCenterDensity       = {:f}\n", CenterDensity);
    enzo::print(Outfptr, "HydroShockTubesCenterVelocityX     = {:f}\n", CenterVelocityX);
    enzo::print(Outfptr, "HydroShockTubesCenterVelocityY     = {:f}\n", CenterVelocityY);
    enzo::print(Outfptr, "HydroShockTubesCenterVelocityZ     = {:f}\n", CenterVelocityZ);
    enzo::print(Outfptr, "HydroShockTubesCenterPressure      = {:f}\n", CenterPressure);
    enzo::print(Outfptr, "HydroShockTubesCenterCREnDensity     = {:f}\n", CenterCRDensity);
    enzo::print(Outfptr, "HydroShockTubesLeftBx     = {:f}\n", LeftBx);
    enzo::print(Outfptr, "HydroShockTubesRightBx     = {:f}\n", RightBx);
    enzo::print(Outfptr, "HydroShockTubesCenterBx     = {:f}\n", CenterBx);
    enzo::print(Outfptr, "HydroShockTubesLeftBy     = {:f}\n", LeftBy);
    enzo::print(Outfptr, "HydroShockTubesRightBy     = {:f}\n", RightBy);
    enzo::print(Outfptr, "HydroShockTubesCenterBy     = {:f}\n", CenterBy);
    enzo::print(Outfptr, "HydroShockTubesLeftBz     = {:f}\n", LeftBz);
    enzo::print(Outfptr, "HydroShockTubesRightBz     = {:f}\n", RightBz);
    enzo::print(Outfptr, "HydroShockTubesCenterBz     = {:f}\n", CenterBz);
  }

  return SUCCESS;
}
