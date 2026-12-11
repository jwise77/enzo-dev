/***********************************************************************
/
/  INITIALIZE A THE SPHERICAL INFALL TEST
/
/  written by: Greg Bryan
/  date:       August, 1995
/  modified1:
/
/  PURPOSE:
/     This routines sets up a test of Bertschinger's 1985 self-similar
/     spherical infall solution (ApJ 1985).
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
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#define DEFINE_STORAGE
#include "SphericalInfall.h"
#undef DEFINE_STORAGE

void WriteListOfFloats(FILE *fptr, Eint N, FLOAT floats[]);

Eint SphericalInfallInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData) {
  const char *DensName = "Density";
  const char *TEName = "TotalEnergy";
  const char *GEName = "GasEnergy";
  const char *Vel1Name = "x-velocity";
  const char *Vel2Name = "y-velocity";
  const char *Vel3Name = "z-velocity";
  const char *GPotName = "Grav_Potential";

  /* declarations */

  char line[MAX_LINE_LENGTH];
  Eint dim, ret, i;
  Eint NumberOfSubgridZones[MAX_DIMENSION] = {0}, SubgridDims[MAX_DIMENSION];
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];

  /* Error check. */

  if (!SelfGravity)
    enzo::print(stderr, "SphericalInfall: gravity is off!?!");

  /* set default parameters */

  Real SphericalInfallInitialPerturbation = 0.1;  // density of central peak
  FLOAT SphericalInfallSubgridLeft = 0.0;         // start of subgrid
  FLOAT SphericalInfallSubgridRight = 0.0;        // end of subgrid
  Real SphericalInfallOmegaBaryonNow = 1.0;
  Real SphericalInfallOmegaCDMNow = 0.0;
  Eint SphericalInfallUseBaryons = TRUE;
  Eint SphericalInfallSubgridIsStatic = FALSE;
  SphericalInfallFixedAcceleration = FALSE;
  SphericalInfallFixedMass = FLOAT_UNDEFINED;
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    SphericalInfallCenter[dim] = FLOAT_UNDEFINED;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "SphericalInfallInitialPerturbation",
                            SphericalInfallInitialPerturbation);
    ret += enzo::read_param(line, "SphericalInfallSubgridLeft", SphericalInfallSubgridLeft);
    ret += enzo::read_param(line, "SphericalInfallOmegaBaryonNow", SphericalInfallOmegaBaryonNow);
    ret += enzo::read_param(line, "SphericalInfallOmegaCDMNow", SphericalInfallOmegaCDMNow);
    ret += enzo::read_param(line, "SphericalInfallSubgridRight", SphericalInfallSubgridRight);
    ret += enzo::read_param(line, "SphericalInfallUseBaryons", SphericalInfallUseBaryons);
    ret += enzo::read_param(line, "SphericalInfallSubgridIsStatic", SphericalInfallSubgridIsStatic);
    ret += enzo::read_param(line, "SphericalInfallFixedAcceleration",
                            SphericalInfallFixedAcceleration);
    ret += enzo::read_param(line, "SphericalInfallFixedMass", SphericalInfallFixedMass);
    ret += enzo::read_param_array(line, "SphericalInfallCenter", SphericalInfallCenter, 3);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "SphericalInfall") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  /* Set SphericalInfallCenter if left unset. */

  for (dim = 0; dim < MetaData.TopGridRank; dim++)
    if (SphericalInfallCenter[dim] == FLOAT_UNDEFINED)
      SphericalInfallCenter[dim] =
          (FLOAT(MetaData.TopGridDims[dim] / 2) + 0.5) / FLOAT(MetaData.TopGridDims[dim]);

  /* If using FixedAcceleration, set FixedMass and zero the Perturbation. */

  if (SphericalInfallFixedAcceleration) {
    if (SphericalInfallFixedMass == FLOAT_UNDEFINED)
      SphericalInfallFixedMass = SphericalInfallInitialPerturbation /
                                 enzo::pow(Real(MetaData.TopGridDims[0]), MetaData.TopGridRank);

    SphericalInfallInitialPerturbation = 0.0;
  }

  /* If there is a subgrid, decrease the perturbation by RefineBy^Rank. */

  Real TempPerturbation = SphericalInfallInitialPerturbation;
  if (SphericalInfallSubgridLeft != 0.0 || SphericalInfallSubgridRight != 0.0)
    TempPerturbation /= enzo::pow(Real(RefineBy), MetaData.TopGridRank);

  /* Set up grid. */

  if (TopGrid.GridData->SphericalInfallInitializeGrid(
          TempPerturbation, SphericalInfallUseBaryons, SphericalInfallOmegaBaryonNow,
          SphericalInfallOmegaCDMNow, SphericalInfallSubgridIsStatic) == FAIL) {
    ENZO_FAIL("Error in SphericalInfallInitializeGrid.\n");
  }

  /* If requested, create a subgrid */

  for (dim = 0; dim < MetaData.TopGridRank; dim++)
    NumberOfSubgridZones[dim] =
        enzo::nint(
            (SphericalInfallSubgridRight - SphericalInfallSubgridLeft) /
            ((DomainRightEdge[dim] - DomainLeftEdge[dim]) / FLOAT(MetaData.TopGridDims[dim]))) *
        RefineBy;

  if (NumberOfSubgridZones[0] > 0) {
    /* create a new HierarchyEntry, attach to the top grid and fill it out */

    HierarchyEntry *Subgrid = new HierarchyEntry;
    TopGrid.NextGridNextLevel = Subgrid;
    Subgrid->NextGridNextLevel = NULL;
    Subgrid->NextGridThisLevel = NULL;
    Subgrid->ParentGrid = &TopGrid;

    /* compute the dimensions and left/right edges for the subgrid */

    for (dim = 0; dim < MetaData.TopGridRank; dim++) {
      SubgridDims[dim] = NumberOfSubgridZones[dim] + 2 * NumberOfGhostZones;
      LeftEdge[dim] = SphericalInfallSubgridLeft;
      RightEdge[dim] = SphericalInfallSubgridRight;
    }

    /* Set static refine regions. */

    if (SphericalInfallSubgridIsStatic == TRUE) {
      StaticRefineRegionLevel[0] = 0;
      for (dim = 0; dim < MetaData.TopGridRank; dim++) {
        StaticRefineRegionLeftEdge[0][dim] = LeftEdge[dim];
        StaticRefineRegionRightEdge[0][dim] = RightEdge[dim];
      }
      for (dim = MetaData.TopGridRank; dim < MAX_DIMENSION; dim++) {
        StaticRefineRegionLeftEdge[0][dim] = DomainLeftEdge[dim];
        StaticRefineRegionRightEdge[0][dim] = DomainRightEdge[dim];
      }
    }

    /* create a new subgrid and initialize it */

    Subgrid->GridData = new grid;
    Subgrid->GridData->InheritProperties(TopGrid.GridData);
    Subgrid->GridData->PrepareGrid(MetaData.TopGridRank, SubgridDims, LeftEdge, RightEdge, 0);
    if (Subgrid->GridData->SphericalInfallInitializeGrid(
            SphericalInfallInitialPerturbation, SphericalInfallUseBaryons,
            SphericalInfallOmegaBaryonNow, SphericalInfallOmegaCDMNow, FALSE) == FAIL) {
      ENZO_FAIL("Error in SphericalInfallInitializeGrid (2).\n");
    }
  }

  /* -------------------------------------------------------------------- */
  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set).
     Note: multiply MinimumMassForRefinement by the OmegaBaryonNow since the
     routine that uses this parameter only counts baryonic mass. */

  for (i = 0; i < MAX_FLAGGING_METHODS; i++) {
    if (MinimumMassForRefinement[i] == FLOAT_UNDEFINED) {
      MinimumMassForRefinement[i] = SphericalInfallOmegaBaryonNow / OmegaMatterNow;
      if (CellFlaggingMethod[i] == 4)
        MinimumMassForRefinement[i] = SphericalInfallOmegaCDMNow / OmegaMatterNow;

      MinimumMassForRefinement[i] *= MinimumOverDensityForRefinement[i];
      for (dim = 0; dim < MetaData.TopGridRank; dim++)
        MinimumMassForRefinement[i] *=
            (DomainRightEdge[dim] - DomainLeftEdge[dim]) / Real(MetaData.TopGridDims[dim]);
    }
  }

  /* set up field names and units */

  Eint count = 0;
  DataLabel[count++] = DensName;
  DataLabel[count++] = TEName;
  if (DualEnergyFormalism)
    DataLabel[count++] = GEName;
  DataLabel[count++] = Vel1Name;
  DataLabel[count++] = Vel2Name;
  DataLabel[count++] = Vel3Name;
  if (WritePotential)
    DataLabel[count++] = GPotName;

  DataUnits[0] = NULL;
  DataUnits[1] = NULL;
  DataUnits[2] = NULL;
  DataUnits[3] = NULL;
  DataUnits[4] = NULL;
  DataUnits[5] = NULL;
  DataUnits[6] = NULL;

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "SphericalInfallInitialPerturbation = {:g}\n",
                SphericalInfallInitialPerturbation);
    enzo::print(Outfptr, "SphericalInfallSubgridLeft         = {}\n",
                enzo::full_prec(SphericalInfallSubgridLeft));
    enzo::print(Outfptr, "SphericalInfallSubgridRight        = {}\n",
                enzo::full_prec(SphericalInfallSubgridRight));
    enzo::print(Outfptr, "SphericalInfallOmegaBaryonNow      = {:g}\n",
                SphericalInfallOmegaBaryonNow);
    enzo::print(Outfptr, "SphericalInfallOmegaCDMNow         = {:g}\n", SphericalInfallOmegaCDMNow);
    enzo::print(Outfptr, "SphericalInfallUseBaryons          = {}\n", SphericalInfallUseBaryons);
    enzo::print(Outfptr, "SphericalInfallSubgridIsStatic     = {}\n",
                SphericalInfallSubgridIsStatic);
    enzo::print(Outfptr, "SphericalInfallFixedAcceleration   = {}\n",
                SphericalInfallFixedAcceleration);
    enzo::print(Outfptr, "SphericalInfallCenter              = ");
    WriteListOfFloats(Outfptr, MetaData.TopGridRank, SphericalInfallCenter);
    enzo::print(Outfptr, "SphericalInfallFixedMass           = {:g}\n\n", SphericalInfallFixedMass);
  }

  return SUCCESS;
}
