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

Eint CRTransportTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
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
  Eint TestType = 0;

  Real Center = 0.5, GasDensity = 1.0, VelocityX = 0.0, VelocityY = 0.0, VelocityZ = 0.0,
       GasPressure = 0.0, CREnergyDensity = 1.0, Bx = 0.0, By = 0.0, Bz = 0.0;

  /* read input from file */
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;
    /* read parameters */

    ret += enzo::read_param(line, "CRTransportTestType", TestType);
    ret += enzo::read_param(line, "CRTransportTestRefineAtStart", RefineAtStart);
    ret += enzo::read_param(line, "CRTransportTestCenter", Center);
    ret += enzo::read_param(line, "CRTransportTestVelocityX", VelocityX);
    ret += enzo::read_param(line, "CRTransportTestVelocityY", VelocityY);
    ret += enzo::read_param(line, "CRTransportTestVelocityZ", VelocityZ);
    ret += enzo::read_param(line, "CRTransportTestGasPressure", GasPressure);
    ret += enzo::read_param(line, "CRTransportTestDensity", GasDensity);
    ret += enzo::read_param(line, "CRTransportTestCREnergyDensity", CREnergyDensity);
    ret += enzo::read_param(line, "CRTransportTestBx", Bx);
    ret += enzo::read_param(line, "CRTransportTestBy", By);
    ret += enzo::read_param(line, "CRTransportTestBz", Bz);

    if (ret == 0 && strstr(line, "=") && strstr(line, "CRTransportTest") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               MetaData.Time) == FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }

  /* set up grid */
  TopGrid.GridData->CRTransportTestInitializeGrid(TestType, Center, GasDensity, VelocityX,
                                                  VelocityY, VelocityZ, GasPressure,
                                                  CREnergyDensity, Bx, By, Bz);

  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */
  enzo::print("CRTransportTestInitialize\n");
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
        Temp->GridData->CRTransportTestInitializeGrid(TestType, Center, GasDensity, VelocityX,
                                                      VelocityY, VelocityZ, GasPressure,
                                                      CREnergyDensity, Bx, By, Bz);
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
    enzo::print(Outfptr, "CRTransportTestRefineAtStart        = {}\n", RefineAtStart);
    enzo::print(Outfptr, "CRTransportTestCenter = {:f}\n", Center);
    enzo::print(Outfptr, "CRTransportTestDensity          = {:f}\n", GasDensity);
    enzo::print(Outfptr, "CRTransportTestVelocityX        = {:f}\n", VelocityX);
    enzo::print(Outfptr, "CRTransportTestVelocityY        = {:f}\n", VelocityY);
    enzo::print(Outfptr, "CRTransportTestVelocityZ       = {:f}\n", VelocityZ);
    enzo::print(Outfptr, "CRTransportTestGasPressure         = {:f}\n", GasPressure);
    enzo::print(Outfptr, "CRTransportCREnergyDensity       = {:f}\n", CREnergyDensity);
    enzo::print(Outfptr, "CRTransportTestBx     = {:f}\n", Bx);
    enzo::print(Outfptr, "CRTransportTestBy     = {:f}\n", By);
    enzo::print(Outfptr, "CRTransportTestBz     = {:f}\n", Bz);
  }

  return SUCCESS;
}
