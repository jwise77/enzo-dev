/***********************************************************************
/
/  INITIALIZE MHD WAVE 1D TEST
/
/  written by: Peng Wang
/  date:       June, 2007
/  modified1: J. S. Oishi
/
/
************************************************************************/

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
#include "EnzoPhysConstants.h"

Eint WriteAllData(char *basename, Eint filenumber, HierarchyEntry *TopGrid, TopGridData &MetaData,
                  ExternalBoundary *Exterior, FLOAT WriteTime);
void WriteListOfFloats(FILE *fptr, Eint N, Real floats[]);
void WriteListOfFloats(FILE *fptr, Eint N, FLOAT floats[]);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, Eint level);
Eint RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

Eint MHD1DTestWavesInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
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

  /* declarations */

  char line[MAX_LINE_LENGTH];
  Eint ret, level, i;

  /* set default parameters */

  Eint RefineAtStart = FALSE;
  Real DensityPert = 1.0e-6, VelocityXPert = 0, VelocityYPert = 0, VelocityZPert = 0,
       EtotPert = 1.0, BxPert = 0.0, ByPert = 0.0, BzPert = 0.0;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */
    ret += enzo::read_param(line, "RefineAtStart", RefineAtStart);
    ret += enzo::read_param(line, "VelocityXPert", VelocityXPert);
    ret += enzo::read_param(line, "VelocityYPert", VelocityYPert);
    ret += enzo::read_param(line, "VelocityZPert", VelocityZPert);
    ret += enzo::read_param(line, "EtotPert", EtotPert);
    ret += enzo::read_param(line, "DensityPert", DensityPert);
    ret += enzo::read_param(line, "BxPert", BxPert);
    ret += enzo::read_param(line, "ByPert", ByPert);
    ret += enzo::read_param(line, "BzPert", BzPert);
    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "CollapseTest") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               MetaData.Time) == FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }
  double PressureUnits = DensityUnits * pow(VelocityUnits, 2);
  double MagneticUnits = sqrt(4.0 * M_PI * PressureUnits);

  enzo::print(
      "DensityUnits={:g},VelocityUnits={:g},LengthUnits={:g},TimeUnits={:g} ({:g} "
      "yr),PressureUnits={:g}\n",
      DensityUnits, VelocityUnits, LengthUnits, TimeUnits, TimeUnits / enzo::phys::yr_s,
      PressureUnits);

  if (UsePhysicalUnit) {
    DensityPert /= DensityUnits;
    VelocityXPert /= VelocityUnits;
    VelocityYPert /= VelocityUnits;
    VelocityZPert /= VelocityUnits;
    EtotPert /= PressureUnits;
    BxPert /= MagneticUnits;
    ByPert /= MagneticUnits;
    BzPert /= MagneticUnits;
  }

  /* set up grid */

  if (TopGrid.GridData->MHD1DTestWavesInitializeGrid(DensityPert, VelocityXPert, VelocityYPert,
                                                     VelocityZPert, EtotPert, BxPert, ByPert,
                                                     BzPert) == FAIL) {
    enzo::print(stderr, "Error in MHD1DTestInitializeGrid.\n");
    return FAIL;
  }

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
        if (Temp->GridData->MHD1DTestWavesInitializeGrid(DensityPert, VelocityXPert, VelocityYPert,
                                                         VelocityZPert, EtotPert, BxPert, ByPert,
                                                         BzPert) == FAIL) {
          enzo::print(stderr, "Error in MHD1DTestInitializeGrid.\n");
          return FAIL;
        }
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
  DataLabel[count++] = BxName;
  DataLabel[count++] = ByName;
  DataLabel[count++] = BzName;
  DataLabel[count++] = PhiName;

  for (i = 0; i < count; i++)
    DataUnits[i] = NULL;

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "RefineAtStart      = {}\n", RefineAtStart);
    enzo::print(Outfptr, "DensityPert       = {:f}\n", DensityPert);
    enzo::print(Outfptr, "VelocityXPert = {:f}\n", VelocityXPert);
    enzo::print(Outfptr, "VelocityYPert = {:f}\n", VelocityYPert);
    enzo::print(Outfptr, "VelocityZPert = {:f}\n", VelocityZPert);
    enzo::print(Outfptr, "BxPert = {:f}\n", BxPert);
    enzo::print(Outfptr, "ByPert = {:f}\n", ByPert);
    enzo::print(Outfptr, "BzPert = {:f}\n", BzPert);
    enzo::print(Outfptr, "EtotPert = {:f}\n", EtotPert);
  }
  //return FAIL;
  return SUCCESS;
}
