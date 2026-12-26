/***********************************************************************
/
/  READ A PARAMETER FILE
/
/  written by: Greg Bryan
/  date:       June, 1997
/  modified1:  Robert Harkness
/  date:       October, 2003
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine reads the parameter file in the argument
// and sets parameters based upon it.

#include <stdio.h>
#include <string.h>
#include <math.h>

#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "global_data.h"
#include "Parameters.h"

int intpow(int base, int exponent);

/*
 * Parses an inits parameter file and resolves subgrid coordinate mappings.
 *
 * Purpose:
 *   Reads grid, particle, refinement, and output filename keys from fptr into
 *   Parameters, derives fine-level box dimensions, translates fractional or
 *   top-grid recentering coordinates, and computes top-grid index bounds.
 *
 * Parameters & Coordinate Frames:
 *   When MaximumInitialRefinementLevel is set, MaxDims is computed as
 *   RootGridDims * RefineBy^MaximumInitialRefinementLevel. Fractional
 *   NewCenterFloat in [0, 1] maps to fine-grid NewCenter index shifted by -1.
 *   StartIndexInNewCenterTopGridSystem and EndIndexInNewCenterTopGridSystem
 *   are mapped using MoveBy = NewCenter - (MaxDims/2 - 1) into periodic-wrapped
 *   fine-grid StartIndex and GridDims/ParticleDims.
 *
 * Algorithm:
 *   Step 1: Read parameter lines sequentially and populate parmstruct fields.
 *   Step 2: Derive MaxDims from RootGridDims and MaximumInitialRefinementLevel.
 *   Step 3: Populate default MaxDims, WaveNumberCutoff, and inactive-axis sizes.
 *   Step 4: Convert fractional NewCenterFloat [0, 1] to fine-grid NewCenter.
 *   Step 5: Map recentered top-grid subgrid bounds to fine StartIndex and dims.
 *   Step 6: Compute top-grid Starts/Ends and mask unused-axis bounds.
 *
 * Validation:
 *   Returns FAIL if NewCenterFloat conflicts with NewCenter, lies outside
 *   [0, 1], omits RootGridDims, or MaxDims conflicts with refinement settings.
 */
int ReadParameterFile(FILE *fptr, parmstruct *Parameters) {
  char line[MAX_LINE_LENGTH];
  int dim, ret;
  char *dummy = new char[MAX_LINE_LENGTH];
  dummy[0] = 0;

  if (debug)
    enzo::print("Reading parameter file\n");

  // Step 1: Read parameter lines sequentially and populate parmstruct fields.

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    // Read Parameters

    ret += enzo::read_param(line, "Rank", Parameters->Rank);
    ret += enzo::read_param(line, "GridRefinement", Parameters->GridRefinement);
    ret += enzo::read_param(line, "ParticleRefinement", Parameters->ParticleRefinement);
    ret += enzo::read_param_array(line, "GridDims", Parameters->GridDims, 3);
    ret += enzo::read_param_array(line, "ParticleDims", Parameters->ParticleDims, 3);
    ret += enzo::read_param_array(line, "MaxDims", Parameters->MaxDims, 3);
    ret += enzo::read_param_array(line, "NewCenter", Parameters->NewCenter, 3);
    ret += enzo::read_param_array(line, "NewCenterFloat", Parameters->NewCenterFloat, 3);
    ret += enzo::read_param_array(line, "StartIndex", Parameters->StartIndex, 3);
    ret += enzo::read_param_array(line, "StartIndexInNewCenterTopGridSystem",
                                  Parameters->StartIndexInNewCenterTopGridSystem, 3);
    ret += enzo::read_param_array(line, "EndIndexInNewCenterTopGridSystem",
                                  Parameters->EndIndexInNewCenterTopGridSystem, 3);
    ret += enzo::read_param_array(line, "TopGridStart", Parameters->TopGridStart, 3);
    ret += enzo::read_param_array(line, "TopGridEnd", Parameters->TopGridEnd, 3);
    ret += enzo::read_param_array(line, "RootGridDims", Parameters->RootGridDims, 3);
    ret +=
        enzo::read_param_array(line, "RefineRegionLeftEdge", Parameters->RefineRegionLeftEdge, 3);
    ret +=
        enzo::read_param_array(line, "RefineRegionRightEdge", Parameters->RefineRegionRightEdge, 3);

    ret += enzo::read_param(line, "WaveNumberCutoff", Parameters->WaveNumberCutoff);
    ret += enzo::read_param(line, "InitializeParticles", Parameters->InitializeParticles);
    ret += enzo::read_param(line, "InitializeGrids", Parameters->InitializeGrids);
    ret += enzo::read_param(line, "RandomNumberGenerator", Parameters->RandomNumberGenerator);
    ret += enzo::read_param(line, "RefineBy", Parameters->RefineBy);
    ret += enzo::read_param(line, "MaximumInitialRefinementLevel",
                            Parameters->MaximumInitialRefinementLevel);
    ret += enzo::read_param(line, "AutomaticSubgridBuffer", Parameters->AutomaticSubgridBuffer);

    // Parse output dataset path strings (reallocated on each matched key).
    if (enzo::read_param_str(line, "ParticlePositionName", dummy, MAX_LINE_LENGTH) == 1)
      Parameters->ParticlePositionName = dummy;
    if (enzo::read_param_str(line, "ParticleVelocityName", dummy, MAX_LINE_LENGTH) == 1)
      Parameters->ParticleVelocityName = dummy;
    if (enzo::read_param_str(line, "ParticleMassName", dummy, MAX_LINE_LENGTH) == 1)
      Parameters->ParticleMassName = dummy;
    if (enzo::read_param_str(line, "ParticleTypeName", dummy, MAX_LINE_LENGTH) == 1)
      Parameters->ParticleTypeName = dummy;
    if (enzo::read_param_str(line, "GridDensityName", dummy, MAX_LINE_LENGTH) == 1)
      Parameters->GridDensityName = dummy;
    if (enzo::read_param_str(line, "GridVelocityName", dummy, MAX_LINE_LENGTH) == 1)
      Parameters->GridVelocityName = dummy;

    // If the dummy char space was used, then make another

    if (*dummy != 0) {
      dummy = new char[MAX_LINE_LENGTH];
      ret++;
    }

    // check to see if the line belongs to one of the test problems

    if (strstr(line, "Cosmology"))
      ret++;
    if (strstr(line, "PowerSpectrum"))
      ret++;

    // if the line is suspicious, issue a warning

    if (ret == 0 && strstr(line, "=") != NULL && line[0] != '#')
      enzo::print(stderr, "Warning: the following parameter line was not interpreted:\n{}", line);
  }

  // Clean up

  delete[] dummy;

  for (dim = 0; dim < Parameters->Rank; dim++) {
    enzo::print("Check: Parameters->MaxDims[{}] = {}\n", dim, Parameters->MaxDims[dim]);
    enzo::print("Check: Parameters->NewCenterFloat[{}] = {:f}\n", dim,
                Parameters->NewCenterFloat[dim]);
    enzo::print("Check: Parameters->NewCenter[{}] = {}\n", dim, Parameters->NewCenter[dim]);
    enzo::print("Check: Parameters->StartIndexInNewCenterTopGridSystem[{}] = {}\n", dim,
                Parameters->StartIndexInNewCenterTopGridSystem[dim]);
    enzo::print("Check: Parameters->EndIndexInNewCenterTopGridSystem[{}] = {}\n", dim,
                Parameters->EndIndexInNewCenterTopGridSystem[dim]);
    enzo::print("Check: Parameters->TopGridStart[{}] = {}\n", dim, Parameters->TopGridStart[dim]);
    enzo::print("Check: Parameters->TopGridEnd[{}] = {}\n", dim, Parameters->TopGridEnd[dim]);
  }

  // Step 2: Derive MaxDims from RootGridDims and MaximumInitialRefinementLevel.

  if (Parameters->MaximumInitialRefinementLevel != INT_UNDEFINED) {
    /* Set RootGridDims so that NewCenterFloat will work. */

    for (dim = 0; dim < Parameters->Rank; dim++)
      if (Parameters->RootGridDims[dim] == INT_UNDEFINED) {
        if (Parameters->GridDims[dim] == INT_UNDEFINED)
          Parameters->RootGridDims[dim] = Parameters->ParticleDims[dim];
        else
          Parameters->RootGridDims[dim] = Parameters->GridDims[dim];
      }
    if (debug)
      enzo::print("RootGridDims = {} {} {}\n", Parameters->RootGridDims[0],
                  Parameters->RootGridDims[1], Parameters->RootGridDims[2]);

    /* Set MaxDims based on RootGridDims and max refinement level (N*r^l). */

    for (dim = 0; dim < Parameters->Rank; dim++) {
      int dim_temp = Parameters->RootGridDims[dim] *
                     intpow(Parameters->RefineBy, Parameters->MaximumInitialRefinementLevel);
      if (Parameters->MaxDims[dim] != INT_UNDEFINED && Parameters->MaxDims[dim] != dim_temp) {
        enzo::print(stderr, "Do not set MaxDims with MaximumInitialRefinementLevel\n");
        return FAIL;
      }
      Parameters->MaxDims[dim] = dim_temp;
    }
    if (debug)
      enzo::print("MaxDims = {} {} {}\n", Parameters->MaxDims[0], Parameters->MaxDims[1],
                  Parameters->MaxDims[2]);

  }  // end: if using AutomaticSubgridGeneration

  // Step 3: Populate default MaxDims, WaveNumberCutoff, and inactive-axis sizes.

  for (dim = 0; dim < Parameters->Rank; dim++)
    if (Parameters->MaxDims[dim] == INT_UNDEFINED)
      Parameters->MaxDims[dim] =
          enzo::max(Parameters->ParticleDims[dim], Parameters->GridDims[dim]);

  if (Parameters->WaveNumberCutoff == INT_UNDEFINED)
    Parameters->WaveNumberCutoff = Parameters->MaxDims[0] / 2;

  for (dim = Parameters->Rank; dim < 3; dim++) {
    Parameters->MaxDims[dim] = 1;
    Parameters->ParticleDims[dim] = 1;
    Parameters->GridDims[dim] = 1;
  }

  // Step 4: Convert fractional NewCenterFloat [0, 1] to fine-grid NewCenter.

  int SetNewCenter = FALSE;

  for (dim = 0; dim < Parameters->Rank; dim++)
    if (Parameters->NewCenterFloat[dim] != FLOAT_UNDEFINED) {
      if (Parameters->NewCenter[dim] != INT_UNDEFINED) {
        enzo::print(stderr, "You have set both NewCenterFloat and NewCenter -- use only one.\n");
        return FAIL;
      }
      if (Parameters->NewCenterFloat[dim] < 0 || Parameters->NewCenterFloat[dim] > 1) {
        enzo::print(stderr, "NewCenterFloat must be >= 0 and < 1.\n");
        return FAIL;
      }
      if (Parameters->RootGridDims[dim] == INT_UNDEFINED) {
        enzo::print(stderr, "You must set RootGridDims.\n");
        return FAIL;
      }
      Parameters->NewCenter[dim] =
          enzo::nint(Parameters->NewCenterFloat[dim] * Parameters->RootGridDims[dim]) *
              Parameters->MaxDims[dim] / Parameters->RootGridDims[dim] -
          1;
      Parameters->NewCenter[dim] =
          (Parameters->NewCenter[dim] + Parameters->MaxDims[dim]) % Parameters->MaxDims[dim];
      SetNewCenter = TRUE;
    }

  if (SetNewCenter)
    enzo::print("Setting NewCenter = {} {} {}\n", Parameters->NewCenter[0],
                Parameters->NewCenter[1], Parameters->NewCenter[2]);

  // Step 5: Map recentered top-grid subgrid bounds to fine StartIndex and dims.

  for (dim = 0; dim < Parameters->Rank; dim++) {
    enzo::print("Parameters->StartIndexInNewCenterTopGridSystem[{}] = {}\n", dim,
                Parameters->StartIndexInNewCenterTopGridSystem[dim]);
    enzo::print("Parameters->EndIndexInNewCenterTopGridSystem[{}] = {}\n", dim,
                Parameters->EndIndexInNewCenterTopGridSystem[dim]);
  }

  // Convert each active dimension when StartIndexInNewCenterTopGridSystem is set.
  int SetWithNewSystem = FALSE;

  for (dim = 0; dim < Parameters->Rank; dim++)
    if (Parameters->StartIndexInNewCenterTopGridSystem[dim] != INT_UNDEFINED) {
      if (Parameters->RootGridDims[dim] == INT_UNDEFINED) {
        enzo::print(stderr, "You must set RootGridDims.\n");
        return FAIL;
      }
      SetWithNewSystem = TRUE;
      int MoveBy = Parameters->NewCenter[dim] - (Parameters->MaxDims[dim] / 2 - 1);
      Parameters->StartIndex[dim] =
          (Parameters->StartIndexInNewCenterTopGridSystem[dim] * Parameters->MaxDims[dim]) /
              Parameters->RootGridDims[dim] +
          MoveBy;
      Parameters->StartIndex[dim] =
          (Parameters->StartIndex[dim] + Parameters->MaxDims[dim]) % Parameters->MaxDims[dim];
      // Scale top-grid index span to fine grid and particle array dimensions.
      if (Parameters->InitializeGrids)
        Parameters->GridDims[dim] = (Parameters->EndIndexInNewCenterTopGridSystem[dim] -
                                     Parameters->StartIndexInNewCenterTopGridSystem[dim] + 1) *
                                    (Parameters->MaxDims[dim] /
                                     (Parameters->RootGridDims[dim] * Parameters->GridRefinement));
      if (Parameters->InitializeParticles)
        Parameters->ParticleDims[dim] =
            (Parameters->EndIndexInNewCenterTopGridSystem[dim] -
             Parameters->StartIndexInNewCenterTopGridSystem[dim] + 1) *
            (Parameters->MaxDims[dim] /
             (Parameters->RootGridDims[dim] * Parameters->ParticleRefinement));
    }

  if (SetWithNewSystem) {
    enzo::print("Setting StartIndex = {} {} {}\n", Parameters->StartIndex[0],
                Parameters->StartIndex[1], Parameters->StartIndex[2]);
    enzo::print("Setting GridDims = {} {} {}\n", Parameters->GridDims[0], Parameters->GridDims[1],
                Parameters->GridDims[2]);
    enzo::print("Setting ParticleDims = {} {} {}\n", Parameters->ParticleDims[0],
                Parameters->ParticleDims[1], Parameters->ParticleDims[2]);
  }

  // Step 6: Compute top-grid Starts/Ends and mask unused-axis bounds.
  // StartIndex/EndIndexInNewCenterTopGridSystem remain intact here for
  // parallel nested subgrid I/O in ring and enzo.

  for (dim = 0; dim < Parameters->Rank; dim++) {
    enzo::print("Parameters->StartIndexInNewCenterTopGridSystem[{}] = {}\n", dim,
                Parameters->StartIndexInNewCenterTopGridSystem[dim]);
    enzo::print("Parameters->EndIndexInNewCenterTopGridSystem[{}] = {}\n", dim,
                Parameters->EndIndexInNewCenterTopGridSystem[dim]);
  }

  int EndIndex;
  int Starts[3];
  int Ends[3];

  for (dim = 0; dim < Parameters->Rank; dim++) {
    Starts[dim] =
        (Parameters->StartIndex[dim] * Parameters->RootGridDims[dim]) / Parameters->MaxDims[dim];
    EndIndex = Parameters->StartIndex[dim] + Parameters->GridRefinement * Parameters->GridDims[dim];
    Ends[dim] = ((EndIndex * Parameters->RootGridDims[dim]) / Parameters->MaxDims[dim]) - 1;
  }

  for (dim = Parameters->Rank; dim < 3; dim++) {
    Starts[dim] = INT_UNDEFINED;
    Ends[dim] = INT_UNDEFINED;
    Parameters->TopGridStart[dim] = INT_UNDEFINED;
    Parameters->TopGridEnd[dim] = INT_UNDEFINED;
  }

  enzo::print("Starts: {} {} {}\n", Starts[0], Starts[1], Starts[2]);
  enzo::print("Ends:   {} {} {}\n", Ends[0], Ends[1], Ends[2]);
  enzo::print("TopGridStart: {} {} {}\n", Parameters->TopGridStart[0], Parameters->TopGridStart[1],
              Parameters->TopGridStart[2]);
  enzo::print("TopGridEnd:   {} {} {}\n", Parameters->TopGridEnd[0], Parameters->TopGridEnd[1],
              Parameters->TopGridEnd[2]);

  return SUCCESS;
}
