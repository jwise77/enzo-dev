/***********************************************************************
/
/  AUTOMATICALLY GENERATES A SET OF REFINED INITIAL GRIDS
/
/  written by: Greg Bryan
/  date:       June, 2005
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "macros_and_parameters.h"
#include "global_data.h"
#include "CosmologyParameters.h"
#include "Parameters.h"

/* function prototypes */

int GenerateRealization(parmstruct *Parameters, parmstruct *SubGridParameters);
int intpow(int base, int exponent);

/* Build a nested hierarchy of refined initial-condition grids from a single
 * root parameter specification, write EnzoMultigridParameters, and invoke
 * GenerateRealization on every level from coarse to fine.
 *
 * Each refined level region is snapped to parent-level (level - 1) cell
 * boundaries padded by AutomaticSubgridBuffer coarse cells so child grids
 * nest cleanly with refinement factor RefineBy. Grid edges written to
 * EnzoMultigridParameters are fractional box coordinates in [0, 1], shifted
 * periodically when NewCenter is set (and the subgrid does not fill MaxDims)
 * to match the recentering applied inside GenerateRealization.
 *
 * Algorithm:
 *   Step 1: Validate mutually exclusive recentering flags and MAX_LEVELS.
 *   Step 2: Derive per-level LevelParms (StartIndex in finest-level units,
 *           dimensions, .<level> filenames, and relative refinement factors).
 *   Step 3: Emit EnzoMultigridParameters with recentered [0, 1] grid bounds.
 *   Step 4: Call GenerateRealization sequentially for levels 0..Lmax.
 *
 * Serial single-process execution; returns SUCCESS or exits on error.
 * Per-level filename strings allocated with new[] live until process exit. */
int AutomaticSubgridGeneration(parmstruct *Parameters) {
  /* locals */

  int level, dim, StartIndex[3], EndIndex[3], LevelDims[3];
  parmstruct LevelParms[MAX_LEVELS];
  FLOAT FinalLeftEdge[3], FinalRightEdge[3];

  /* Step 1: Validate mutually exclusive options and MAX_LEVELS bound. */

  if (Parameters->StartIndexInNewCenterTopGridSystem[0] != INT_UNDEFINED) {
    enzo::print(stderr,
                "Cannot set both StartIndexInNewCenterTopGridSystem and "
                "MaximumInitialRefinementLevel; pick only one.\n");
    exit(EXIT_FAILURE);
  }

  if (Parameters->MaximumInitialRefinementLevel >= MAX_LEVELS) {
    enzo::print(stderr, "You must increase the value of MAX_LEVELS\n");
    exit(EXIT_FAILURE);
  }

  /* Step 2: Populate per-level parameters, indices, names, and refinements. */

  for (level = 0; level <= Parameters->MaximumInitialRefinementLevel; level++) {
    /* create a copy of the parameter file. */

    LevelParms[level] = *Parameters;

    /* compute GridDims and StartIndex (except for level 0). */

    if (level > 0) {
      for (dim = 0; dim < Parameters->Rank; dim++) {
        /* Compute the dimensions at the level which is one coarser so that we 
	   start and end of a grid boundary of that level's grid. */

        LevelDims[dim] = Parameters->RootGridDims[dim] * intpow(Parameters->RefineBy, level - 1);

        /* Compute the start and end indices in the coarse level grid.   This is the
	   bit of code which actually sets the size of the regions. */

        StartIndex[dim] = enzo::max(int(LevelDims[dim] * Parameters->RefineRegionLeftEdge[dim]) -
                                        Parameters->AutomaticSubgridBuffer,
                                    0);
        EndIndex[dim] = int(LevelDims[dim] * Parameters->RefineRegionRightEdge[dim]) +
                        Parameters->AutomaticSubgridBuffer;

        /* Convert to the most refined level for start index. */

        LevelParms[level].StartIndex[dim] =
            StartIndex[dim] *
            intpow(Parameters->RefineBy, Parameters->MaximumInitialRefinementLevel - (level - 1));

        /* Compute the dimensions of the grid on this level. */

        if (Parameters->GridRefinement)
          LevelParms[level].GridDims[dim] =
              (EndIndex[dim] - StartIndex[dim] + 1) * Parameters->RefineBy;
        if (Parameters->ParticleRefinement)
          LevelParms[level].ParticleDims[dim] =
              (EndIndex[dim] - StartIndex[dim] + 1) * Parameters->RefineBy;

      }  // end: loop over dims
    }  // end: if (level > 0)

    /* Set the names. */

    if (Parameters->ParticlePositionName != NULL) {
      LevelParms[level].ParticlePositionName = new char[MAX_LINE_LENGTH];
      enzo::format_to_buf(LevelParms[level].ParticlePositionName, MAX_LINE_LENGTH, "{}.{}",
                          Parameters->ParticlePositionName, level);
    }
    if (Parameters->ParticleVelocityName != NULL) {
      LevelParms[level].ParticleVelocityName = new char[MAX_LINE_LENGTH];
      enzo::format_to_buf(LevelParms[level].ParticleVelocityName, MAX_LINE_LENGTH, "{}.{}",
                          Parameters->ParticleVelocityName, level);
    }
    if (Parameters->ParticleMassName != NULL) {
      LevelParms[level].ParticleMassName = new char[MAX_LINE_LENGTH];
      enzo::format_to_buf(LevelParms[level].ParticleMassName, MAX_LINE_LENGTH, "{}.{}",
                          Parameters->ParticleMassName, level);
    }
    if (Parameters->GridDensityName != NULL) {
      LevelParms[level].GridDensityName = new char[MAX_LINE_LENGTH];
      enzo::format_to_buf(LevelParms[level].GridDensityName, MAX_LINE_LENGTH, "{}.{}",
                          Parameters->GridDensityName, level);
    }
    if (Parameters->GridVelocityName != NULL) {
      LevelParms[level].GridVelocityName = new char[MAX_LINE_LENGTH];
      enzo::format_to_buf(LevelParms[level].GridVelocityName, MAX_LINE_LENGTH, "{}.{}",
                          Parameters->GridVelocityName, level);
    }

    /* Set Grid and Particle Refinement. */

    for (dim = 0; dim < Parameters->Rank; dim++) {
      LevelParms[level].GridRefinement =
          Parameters->GridRefinement *
          intpow(Parameters->RefineBy, Parameters->MaximumInitialRefinementLevel - level);
      LevelParms[level].ParticleRefinement =
          Parameters->ParticleRefinement *
          intpow(Parameters->RefineBy, Parameters->MaximumInitialRefinementLevel - level);
    }  // end: loop over dims

    enzo::print("level {}   ", level);
    if (Parameters->GridRefinement) {
      enzo::print("GridDims = ");
      for (dim = 0; dim < Parameters->Rank; dim++)
        enzo::print("{} ", LevelParms[level].GridDims[dim]);
    }
    if (Parameters->ParticleRefinement) {
      enzo::print("   ParticleDims = ");
      for (dim = 0; dim < Parameters->Rank; dim++)
        enzo::print("{} ", LevelParms[level].ParticleDims[dim]);
    }
    enzo::print("\n");

  }  // end: loop over levels

  /* Step 3: Write EnzoMultigridParameters fragment with [0, 1] grid edges. */

  FILE *fptr = fopen("EnzoMultigridParameters", "w");
  if (fptr != NULL) {
    enzo::print(fptr, "CosmologySimulationNumberOfInitialGrids = {}\n",
                Parameters->MaximumInitialRefinementLevel + 1);
    for (level = 1; level <= Parameters->MaximumInitialRefinementLevel; level++) {
      /* Compute the position of the left corner of the grid in the final, moved
	 coordinate system.   This is only required for output here and should
	 match the code in GenerateRealization. */

      for (dim = 0; dim < Parameters->Rank; dim++) {
        if (LevelParms[level].NewCenter[0] != INT_UNDEFINED &&
            LevelParms[level].MaxDims[dim] !=
                LevelParms[level].ParticleDims[dim] * LevelParms[level].ParticleRefinement)
          FinalLeftEdge[dim] =
              FLOAT((LevelParms[level].StartIndex[dim] + LevelParms[level].MaxDims[dim] / 2 - 1 -
                     LevelParms[level].NewCenter[dim] + LevelParms[level].MaxDims[dim]) %
                    LevelParms[level].MaxDims[dim]) /
              FLOAT(LevelParms[level].MaxDims[dim]);
        else
          FinalLeftEdge[dim] =
              FLOAT(LevelParms[level].StartIndex[dim]) / FLOAT(LevelParms[level].MaxDims[dim]);
        FinalRightEdge[dim] = FinalLeftEdge[dim] + FLOAT(LevelParms[level].ParticleDims[dim] *
                                                         LevelParms[level].ParticleRefinement) /
                                                       FLOAT(LevelParms[level].MaxDims[dim]);
      }  // end: loop over dims

      /* Output parameters to a fragment of an enzo parameter file. */

      enzo::print(fptr, "CosmologySimulationGridDimension[{}]     = ", level);
      for (dim = 0; dim < Parameters->Rank; dim++)
        if (Parameters->GridRefinement)
          enzo::print(fptr, "{} ", LevelParms[level].GridDims[dim]);
        else
          enzo::print(fptr, "{} ", LevelParms[level].ParticleDims[dim]);
      enzo::print(fptr, "\n");

      enzo::print(fptr, "CosmologySimulationGridLeftEdge[{}]     = ", level);
      for (dim = 0; dim < Parameters->Rank; dim++)
        enzo::print(fptr, "{} ", enzo::full_prec(FinalLeftEdge[dim]));
      enzo::print(fptr, "\n");

      enzo::print(fptr, "CosmologySimulationGridRightEdge[{}]     = ", level);
      for (dim = 0; dim < Parameters->Rank; dim++)
        enzo::print(fptr, "{} ", enzo::full_prec(FinalRightEdge[dim]));
      enzo::print(fptr, "\n");

      enzo::print(fptr, "CosmologySimulationGridLevel[{}]         = {}\n", level, level);

    }  // end: loop over levels

    fclose(fptr);

  }  // end: if (fptr != NULL)

  /* Step 4: Generate realizations sequentially from coarsest to finest. */

  for (level = 0; level < Parameters->MaximumInitialRefinementLevel; level++) {
    enzo::print("Generating level {}\n", level);
    if (GenerateRealization(LevelParms + level, LevelParms + level + 1) == FAIL) {
      enzo::print(stderr, "Error in GenerateRealization on level {}\n", level);
      exit(EXIT_FAILURE);
    }

  }  // end: loop over levels

  enzo::print("Generating level {}\n", level);
  GenerateRealization(LevelParms + Parameters->MaximumInitialRefinementLevel, NULL);

  return SUCCESS;
}

/* Integer power, this isn't efficient but it keeps things integer. */

int intpow(int base, int exponent) {
  int ret = 1;
  for (int i = 0; i < exponent; i++)
    ret *= base;

  return ret;
}
