////////////////////////////////////////////////////////////////////////////////
//
//  Conduction Test Problem
//
//  written by: David A. Ventimiglia, Brian O'Shea
//  date:       June 2009
//  modified:  February 10, 2011 by BWO
//
//  PURPOSE: This initializes a bubble with user-controlled entropy in an
//     ambient medium that is initially in hydrostatic equilibrium
//     (with density, temperature profile controlled by the user).  The
//     bubble then does its thing based on its entropy relative to the
//     ambient medium.
//
//  RETURNS: SUCCESS or FAIL
//
////////////////////////////////////////////////////////////////////////////////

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
#include "TopGridData.h"

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, double *MassUnits, FLOAT Time);

// Problem Initializer
Eint StratifiedMediumExplosionInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                         TopGridData &MetaData) {
  if (debug) {
    enzo::print("Entering StratifiedMediumExplosionInitialize\n");
    fflush(stdout);
  }

  char line[MAX_LINE_LENGTH];
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];
  Eint i, j, dim, ret, NumberOfSubgridZones[MAX_DIMENSION], SubgridDims[MAX_DIMENSION];

  Real StratifiedMediumExplosionDensity = 1.0;
  Real StratifiedMediumExplosionTotalEnergy = 1.0;
  Real StratifiedMediumExplosionGasEnergy = 1.0;
  Real StratifiedMediumExplosionEnergy = 1.0;
  Real StratifiedMediumExplosionVelocity[3] = {0.0, 0.0, 0.0};
  Real StratifiedMediumExplosionInitialUniformBField[3] = {0.0, 0.0, 0.0};  // in Gauss

  FLOAT StratifiedMediumExplosionRadiusOfBubble = 0.1;  // units of box size
  Eint StratifiedMediumExplosionPulseType = 1;          // pulse type
  FLOAT StratifiedMediumExplosionCenter[MAX_DIMENSION] = {0.5, 0.5, 0.5};

  FLOAT StratifiedMediumExplosionSubgridLeft[3] = {0.0, 0.0, 0.0};
  FLOAT StratifiedMediumExplosionSubgridRight[3] = {0.0, 0.0, 0.0};

  // Read parameters

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;
    ret += enzo::read_param(line, "StratifiedMediumExplosionRadiusOfBubble",
                            StratifiedMediumExplosionRadiusOfBubble);
    ret +=
        enzo::read_param(line, "StratifiedMediumExplosionEnergy", StratifiedMediumExplosionEnergy);
    ret += enzo::read_param(line, "StratifiedMediumExplosionPulseType",
                            StratifiedMediumExplosionPulseType);
    ret += enzo::read_param_array(line, "StratifiedMediumExplosionCenter",
                                  StratifiedMediumExplosionCenter, 3);
    ret += enzo::read_param_array(line, "StratifiedMediumExplosionSubgridLeft",
                                  StratifiedMediumExplosionSubgridLeft, 3);
    ret += enzo::read_param_array(line, "StratifiedMediumExplosionSubgridRight",
                                  StratifiedMediumExplosionSubgridRight, 3);

    ret += enzo::read_param(line, "TestProblemUseMetallicityField",
                            TestProblemData.UseMetallicityField);
    ret += enzo::read_param(line, "TestProblemInitialMetallicityFraction",
                            TestProblemData.MetallicityField_Fraction);

    if (ret == 0 && strstr(line, "=") && strstr(line, "StratifiedMediumExplosion") &&
        line[0] != '#' && MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "*** warning: the following parameter line was not interpreted:\n{}\n",
                  line);
    }
  }

  StratifiedMediumExplosionGasEnergy = StratifiedMediumExplosionTotalEnergy;

  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1.0, TimeUnits = 1.0,
       VelocityUnits = 1.0;
  double MassUnits = 1.0;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               &MassUnits, 0.0) == FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }

  // Create a uniform grid
  if (TopGrid.GridData->InitializeUniformGrid(
          StratifiedMediumExplosionDensity, StratifiedMediumExplosionTotalEnergy,
          StratifiedMediumExplosionGasEnergy, StratifiedMediumExplosionVelocity,
          StratifiedMediumExplosionInitialUniformBField) == FAIL) {
    ENZO_FAIL("Error in InitializeUniformGrid.");
  }

  // first pass puts in the stratified medium
  if (TopGrid.GridData->StratifiedMediumExplosionInitialize(
          StratifiedMediumExplosionRadiusOfBubble, StratifiedMediumExplosionPulseType,
          StratifiedMediumExplosionEnergy, StratifiedMediumExplosionCenter) == FAIL) {
    ENZO_FAIL("Error in StratifiedMediumExplosionInitialize.");
  }

  /*------------------------------------------------------*/

  /* Create as many subgrids as there are refinement levels
     needed to resolve the initial explosion region upon the start-up. */

  HierarchyEntry **Subgrid;
  if (MaximumRefinementLevel > 0)
    Subgrid = new HierarchyEntry *[MaximumRefinementLevel];

  /* Create new HierarchyEntries. */

  Eint lev;
  for (lev = 0; lev < MaximumRefinementLevel; lev++)
    Subgrid[lev] = new HierarchyEntry;

  for (lev = 0; lev < MaximumRefinementLevel; lev++) {
    for (dim = 0; dim < MetaData.TopGridRank; dim++)
      NumberOfSubgridZones[dim] = enzo::nint((StratifiedMediumExplosionSubgridRight[dim] -
                                              StratifiedMediumExplosionSubgridLeft[dim]) /
                                             ((DomainRightEdge[dim] - DomainLeftEdge[dim]) /
                                              Real(MetaData.TopGridDims[dim]))) *
                                  Eint(enzo::pow(RefineBy, lev + 1));

    if (debug)
      enzo::print("StratifiedMediumExplosion:: Level[{}]: NumberOfSubgridZones[0] = {}\n", lev + 1,
                  NumberOfSubgridZones[0]);

    if (NumberOfSubgridZones[0] > 0) {
      /* fill them out */

      if (lev == 0)
        TopGrid.NextGridNextLevel = Subgrid[0];
      Subgrid[lev]->NextGridThisLevel = NULL;
      if (lev == MaximumRefinementLevel - 1)
        Subgrid[lev]->NextGridNextLevel = NULL;
      else
        Subgrid[lev]->NextGridNextLevel = Subgrid[lev + 1];
      if (lev == 0)
        Subgrid[lev]->ParentGrid = &TopGrid;
      else
        Subgrid[lev]->ParentGrid = Subgrid[lev - 1];

      /* compute the dimensions and left/right edges for the subgrid */

      for (dim = 0; dim < MetaData.TopGridRank; dim++) {
        SubgridDims[dim] = NumberOfSubgridZones[dim] + 2 * NumberOfGhostZones;
        LeftEdge[dim] = StratifiedMediumExplosionSubgridLeft[dim];
        RightEdge[dim] = StratifiedMediumExplosionSubgridRight[dim];
      }

      /* create a new subgrid and initialize it */

      Subgrid[lev]->GridData = new grid;
      Subgrid[lev]->GridData->InheritProperties(TopGrid.GridData);
      Subgrid[lev]->GridData->PrepareGrid(MetaData.TopGridRank, SubgridDims, LeftEdge, RightEdge,
                                          0);
      if (Subgrid[lev]->GridData->InitializeUniformGrid(
              StratifiedMediumExplosionDensity, StratifiedMediumExplosionTotalEnergy,
              StratifiedMediumExplosionGasEnergy, StratifiedMediumExplosionVelocity,
              StratifiedMediumExplosionInitialUniformBField) == FAIL) {
        ENZO_FAIL("Error in InitializeUniformGrid (subgrid).");
      }

      /* set up the initial explosion area on the finest resolution subgrid */

      if (lev == MaximumRefinementLevel - 1)
        if (Subgrid[lev]->GridData->StratifiedMediumExplosionInitialize(
                StratifiedMediumExplosionRadiusOfBubble, StratifiedMediumExplosionPulseType,
                StratifiedMediumExplosionEnergy, StratifiedMediumExplosionCenter) == FAIL) {
          ENZO_FAIL("Error in StratifiedMediumExplosionInitialize[Sub]Grid.");
        }

    } else {
      enzo::print("StratifiedMediumExplosion: single grid start-up.\n");
    }
  }

  /* set up subgrids from level 1 to max refinement level -1 */

  for (lev = MaximumRefinementLevel - 1; lev > 0; lev--)
    if (Subgrid[lev]->GridData->ProjectSolutionToParentGrid(*(Subgrid[lev - 1]->GridData)) ==
        FAIL) {
      ENZO_FAIL("Error in ProjectSolutionToParentGrid.");
    }

  /* set up the root grid */

  if (MaximumRefinementLevel > 0) {
    if (Subgrid[0]->GridData->ProjectSolutionToParentGrid(*(TopGrid.GridData)) == FAIL) {
      ENZO_FAIL("Error in ProjectSolutionToParentGrid.");
    }
  } else if (TopGrid.GridData->StratifiedMediumExplosionInitialize(
                 StratifiedMediumExplosionRadiusOfBubble, StratifiedMediumExplosionPulseType,
                 StratifiedMediumExplosionEnergy, StratifiedMediumExplosionCenter) == FAIL) {
    ENZO_FAIL("Error in StratifiedMediumExplosionInitializeGrid.");
  }

  /*------------------------------------------------------*/

  // Then perturb it

  // set up field names and units
  i = 0;
  DataLabel[i++] = "Density";
  DataLabel[i++] = "TotalEnergy";
  if (DualEnergyFormalism) {
    DataLabel[i++] = "GasEnergy";
  }
  if (MetaData.TopGridRank > 0) {
    DataLabel[i++] = "x-velocity";
  }
  if (MetaData.TopGridRank > 1 || HydroMethod > 2) {
    DataLabel[i++] = "y-velocity";
  }
  if (MetaData.TopGridRank > 2 || HydroMethod > 2) {
    DataLabel[i++] = "z-velocity";
  }

  if (TestProblemData.UseMetallicityField)
    DataLabel[i++] = "Metal_Density";

  for (j = 0; j < i; j++)
    DataUnits[j] = NULL;

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "StratifiedMediumExplosionRadiusOfBubble = {:f}\n",
                StratifiedMediumExplosionRadiusOfBubble);
    enzo::print(Outfptr, "StratifiedMediumExplosionPulseType = {}\n",
                StratifiedMediumExplosionPulseType);
    enzo::print(Outfptr, "StratifiedMediumExplosionEnergy = {:f}\n",
                StratifiedMediumExplosionEnergy);
    enzo::print(Outfptr, "StratifiedMediumExplosionCenter = {:f} {:f} {:f}\n",
                StratifiedMediumExplosionCenter[0], StratifiedMediumExplosionCenter[1],
                StratifiedMediumExplosionCenter[2]);
    enzo::print(Outfptr, "TestProblemUseMetallicityField  = {}\n",
                TestProblemData.UseMetallicityField);
    enzo::print(Outfptr, "TestProblemInitialMetallicityFraction  = {:f}\n",
                TestProblemData.MetallicityField_Fraction);
  }

  if (debug) {
    enzo::print("Exiting StratifiedMediumExplosionInitialize\n");
    fflush(stdout);
  }

  return SUCCESS;
}
