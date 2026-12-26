/*------------------------------------------------------------------------
  SET REFINE REGION FROM EVOLVING REGION
  By John Wise

  History:
     03 May 2005 : JHW -- Created 
     26 April 2019: BWO -- updated for MustRefine and CoolingRefine regions,
                           added linear interpolation between times for all regions.
------------------------------------------------------------------------*/

#include <stdlib.h>
#include <stdio.h>
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "CosmologyParameters.h"

void my_exit(int status);

// Purpose: Updates the bounding boxes of evolving standard (RefineRegion), must-refine
//   (MustRefineRegion), and cooling-refine (CoolingRefineRegion) subvolumes for the
//   current simulation epoch during EvolveHierarchy.
//
// Physics & Interpolation: Accepts code time; when ComovingCoordinates is enabled,
//   converts time to redshift z = (1 + InitialRedshift) / a - 1 via
//   CosmologyComputeExpansionFactor. Tracks with *TimeType == 1 use descending redshift
//   tables while *TimeType == 0 uses ascending code-time tables. Edges (in code length
//   units) are linearly interpolated between bracketing entries [timestep, timestep+1]
//   and clamped at the final entry; when StaticRefineRegion entries exist, standard
//   RefineRegion is intersected with the innermost static box instead.
//
// Steps:
//   1. Exit early if no evolving track is active; compute redshift if comoving.
//   2. Update RefineRegion edges (plus CellFlaggingMethod == 12 MustRefine mirror).
//   3. Update MustRefineRegion edges and MustRefineRegionMinRefinementLevel.
//   4. Update CoolingRefineRegion edges.
//
// MPI / Error Invariants: Evaluates identically on every rank from broadcast global
//   tables without communication; aborts via my_exit(EXIT_FAILURE) if time or redshift
//   lies outside an active track's [0, Ntimes - 1] bounds.
int SetEvolveRefineRegion(FLOAT time) {
  int timestep, staticRegion, i;
  FLOAT a = 1.0, dadt = 0.0, redshift = 0.0;

  // Step 1: Exit early if no evolving refinement track is configured.
  if (EvolveRefineRegionTime[0] <= FLOAT_UNDEFINED &&
      EvolveMustRefineRegionTime[0] <= FLOAT_UNDEFINED &&
      EvolveCoolingRefineRegionTime[0] <= FLOAT_UNDEFINED)
    return SUCCESS;

  if (debug1) {
    enzo::print("SetEvolveRefineRegion: setting region.\n");
    enzo::print("SetEvolveRefineRegion: EvolveRefineRegionTime[0]:        {:f}\n",
                EvolveRefineRegionTime[0]);
    enzo::print("SetEvolveRefineRegion: EvolveMustRefineRegionTime[0]:    {:f}\n",
                EvolveMustRefineRegionTime[0]);
    enzo::print("SetEvolveRefineRegion: EvolveCoolingRefineRegionTime[0]: {:f}\n",
                EvolveCoolingRefineRegionTime[0]);
  }

  /* If TimeType is redshift, calculate redshift */

  if (ComovingCoordinates) {
    CosmologyComputeExpansionFactor(time, &a, &dadt);
    redshift = (1 + InitialRedshift) / a - 1;
  }

  // Step 2: Update standard RefineRegion from EvolveRefineRegion track.
  if ((RefineRegionTimeType == 1) || (RefineRegionTimeType == 0)) {
    /* Find closest time step with <time */
    /* Set time=redshift if that's what we're doing. */
    if (RefineRegionTimeType == 1) {  // redshift

      time = redshift;

      /* Check to see if the current redshift is within the bounds of the given time file.  This assumes
	 that EvolveRefineRegionTime[0] is the highest redshift and the last output is the lowest (for the 
	 given track file).  */
      if (time > EvolveRefineRegionTime[0] ||
          time < EvolveRefineRegionTime[EvolveRefineRegionNtimes - 1]) {
        enzo::print(stderr,
                    "SetEvolveRefineRegion ERROR: current simulation redshift is outside of range "
                    "of track file redshifts!");
        my_exit(EXIT_FAILURE);
      }

      for (timestep = 0; timestep < EvolveRefineRegionNtimes; timestep++) {
        if (time > EvolveRefineRegionTime[timestep]) {
          break;
        }
      }
    } else {  // code time

      /* Check to see if the current time is within the bounds of the given time file.  This assumes
	 that EvolveRefineRegionTime[0] is the earliest time and the last output is the latest time (for
	 the given track file). */
      if (time < EvolveRefineRegionTime[0] ||
          time > EvolveRefineRegionTime[EvolveRefineRegionNtimes - 1]) {
        enzo::print(stderr,
                    "SetEvolveRefineRegion ERROR: current simulation time is outside of range of "
                    "track file times!");
        my_exit(EXIT_FAILURE);
      }

      for (timestep = 0; timestep < EvolveRefineRegionNtimes; timestep++) {
        if (time < EvolveRefineRegionTime[timestep]) {
          break;
        }
      }
    }
    timestep -= 1;
    if (timestep < 0)
      return SUCCESS;

    /* Set RefineRegion to EvolveRefineRegion or innermost StaticRefineRegion */

    staticRegion = 0;
    while (StaticRefineRegionLevel[staticRegion] != INT_UNDEFINED)
      staticRegion++;
    staticRegion -= 1;

    for (i = 0; i < MAX_DIMENSION; i++)
      if (staticRegion < 0) {
        /* If we're at the last timestep in our EvolveRefineRegion track, just use that;
	   otherwise, linearly interpolate between this time and the next time to avoid
	   the refinement region jumping around. */
        if (timestep == EvolveRefineRegionNtimes - 1) {
          RefineRegionLeftEdge[i] = EvolveRefineRegionLeftEdge[timestep][i];
          RefineRegionRightEdge[i] = EvolveRefineRegionRightEdge[timestep][i];

        } else {
          RefineRegionLeftEdge[i] =
              EvolveRefineRegionLeftEdge[timestep][i] +
              (time - EvolveRefineRegionTime[timestep]) *
                  (EvolveRefineRegionLeftEdge[timestep + 1][i] -
                   EvolveRefineRegionLeftEdge[timestep][i]) /
                  (EvolveRefineRegionTime[timestep + 1] - EvolveRefineRegionTime[timestep]);

          RefineRegionRightEdge[i] =
              EvolveRefineRegionRightEdge[timestep][i] +
              (time - EvolveRefineRegionTime[timestep]) *
                  (EvolveRefineRegionRightEdge[timestep + 1][i] -
                   EvolveRefineRegionRightEdge[timestep][i]) /
                  (EvolveRefineRegionTime[timestep + 1] - EvolveRefineRegionTime[timestep]);

        }  // if(timestep == EvolveRefineRegionNtimes-1)

      } else {
        RefineRegionLeftEdge[i] = enzo::max(EvolveRefineRegionLeftEdge[timestep][i],
                                            StaticRefineRegionLeftEdge[staticRegion][i]);
        RefineRegionRightEdge[i] = enzo::min(EvolveRefineRegionRightEdge[timestep][i],
                                             StaticRefineRegionRightEdge[staticRegion][i]);
      }  // if (staticRegion < 0) {

    if (debug1)
      enzo::print(stdout, "SetEvolveRefineRegion: EvolveRegion: {:f} {:f} {:f} {:f} {:f} {:f}\n",
                  RefineRegionLeftEdge[0], RefineRegionLeftEdge[1], RefineRegionLeftEdge[2],
                  RefineRegionRightEdge[0], RefineRegionRightEdge[1], RefineRegionRightEdge[2]);

    for (int flag_method = 0; flag_method < MAX_FLAGGING_METHODS; flag_method++) {
      if (CellFlaggingMethod[flag_method] == 12) {
        for (int dim = 0; dim < MAX_DIMENSION; dim++) {
          MustRefineRegionLeftEdge[dim] = EvolveRefineRegionLeftEdge[timestep][dim];
          MustRefineRegionRightEdge[dim] = EvolveRefineRegionRightEdge[timestep][dim];
        }
      }
    }

  }  // if((RefineRegionTimeType == 1) || (RefineRegionTimeType == 0) )

  // Step 3: Update MustRefineRegion and minimum refinement level from track.
  if ((MustRefineRegionTimeType == 1) || (MustRefineRegionTimeType == 0)) {
    /* Find closest time step with <time */
    /* Set time=redshift if that's what we're doing. */
    if (MustRefineRegionTimeType == 1) {  // redshift
      time = redshift;

      /* Check to see if the current redshift is within the bounds of the given time file.  This assumes
	 that EvolveMustRefineRegionTime[0] is the highest redshift and the last output is the lowest (for the 
	 given track file).  */
      if (time > EvolveMustRefineRegionTime[0] ||
          time < EvolveMustRefineRegionTime[EvolveMustRefineRegionNtimes - 1]) {
        enzo::print(stderr,
                    "SetEvolveRefineRegion ERROR for EvolveMustRefineRegions: current simulation "
                    "redshift is outside of range of track file redshifts!");
        my_exit(EXIT_FAILURE);
      }

      for (timestep = 0; timestep < EvolveMustRefineRegionNtimes; timestep++) {
        if (time > EvolveMustRefineRegionTime[timestep]) {
          break;
        }
      }
    } else {  // code time

      /* Check to see if the current time is within the bounds of the given time file.  This assumes
	 that EvolveMustRefineRegionTime[0] is the earliest time and the last output is the latest time (for
	 the given track file). */
      if (time < EvolveMustRefineRegionTime[0] ||
          time > EvolveMustRefineRegionTime[EvolveMustRefineRegionNtimes - 1]) {
        enzo::print(stderr,
                    "SetEvolveRefineRegion ERROR for EvolveMustRefineRegion: current simulation "
                    "time is outside of range of track file times!");
        my_exit(EXIT_FAILURE);
      }

      for (timestep = 0; timestep < EvolveMustRefineRegionNtimes; timestep++) {
        if (time < EvolveMustRefineRegionTime[timestep]) {
          break;
        }
      }
    }
    timestep -= 1;
    if (timestep < 0)
      return SUCCESS;

    /* Set MustRefineRegion to EvolveMustRefineRegion */

    for (i = 0; i < MAX_DIMENSION; i++) {
      if (timestep == EvolveMustRefineRegionNtimes - 1) {
        MustRefineRegionLeftEdge[i] = EvolveMustRefineRegionLeftEdge[timestep][i];
        MustRefineRegionRightEdge[i] = EvolveMustRefineRegionRightEdge[timestep][i];
      } else {
        MustRefineRegionLeftEdge[i] =
            EvolveMustRefineRegionLeftEdge[timestep][i] +
            (time - EvolveMustRefineRegionTime[timestep]) *
                (EvolveMustRefineRegionLeftEdge[timestep + 1][i] -
                 EvolveMustRefineRegionLeftEdge[timestep][i]) /
                (EvolveMustRefineRegionTime[timestep + 1] - EvolveMustRefineRegionTime[timestep]);

        MustRefineRegionRightEdge[i] =
            EvolveMustRefineRegionRightEdge[timestep][i] +
            (time - EvolveMustRefineRegionTime[timestep]) *
                (EvolveMustRefineRegionRightEdge[timestep + 1][i] -
                 EvolveMustRefineRegionRightEdge[timestep][i]) /
                (EvolveMustRefineRegionTime[timestep + 1] - EvolveMustRefineRegionTime[timestep]);
      }
    }  // for (i = 0; i < MAX_DIMENSION; i++)

    MustRefineRegionMinRefinementLevel = EvolveMustRefineRegionMinLevel[timestep];

    if (debug1)
      enzo::print(
          stdout,
          "SetEvolveRefineRegion: EvolveMustRefineRegion: {:f} {:f} {:f} {:f} {:f} {:f} {}\n",
          MustRefineRegionLeftEdge[0], MustRefineRegionLeftEdge[1], MustRefineRegionLeftEdge[2],
          MustRefineRegionRightEdge[0], MustRefineRegionRightEdge[1], MustRefineRegionRightEdge[2],
          MustRefineRegionMinRefinementLevel);

  }  // if((MustRefineRegionTimeType == 1) || (MustRefineRegionTimeType == 0) )

  // Step 4: Update CoolingRefineRegion from EvolveCoolingRefineRegion track.
  if ((CoolingRefineRegionTimeType == 1) || (CoolingRefineRegionTimeType == 0)) {
    /* Find closest time step with <time */
    /* Set time=redshift if that's what we're doing. */
    if (CoolingRefineRegionTimeType == 1) {  // redshift
      time = redshift;

      /* Check to see if the current redshift is within the bounds of the given time file.  This assumes
	 that EvolveCoolingRefineRegionTime[0] is the highest redshift and the last output is the lowest (for the 
	 given track file).  */
      if (time > EvolveCoolingRefineRegionTime[0] ||
          time < EvolveCoolingRefineRegionTime[EvolveCoolingRefineRegionNtimes - 1]) {
        enzo::print(stderr,
                    "SetEvolveRefineRegion ERROR: current simulation redshift is outside of range "
                    "of track file redshifts!  (Cooling time box)");
        my_exit(EXIT_FAILURE);
      }

      for (timestep = 0; timestep < EvolveCoolingRefineRegionNtimes; timestep++) {
        if (time > EvolveCoolingRefineRegionTime[timestep]) {
          break;
        }
      }
    } else {  // code time

      /* Check to see if the current time is within the bounds of the given time file.  This assumes
	 that EvolveRefineRegionTime[0] is the earliest time and the last output is the latest time (for
	 the given track file). */
      if (time < EvolveCoolingRefineRegionTime[0] ||
          time > EvolveCoolingRefineRegionTime[EvolveCoolingRefineRegionNtimes - 1]) {
        enzo::print(stderr,
                    "SetEvolveRefineRegion ERROR: current simulation time is outside of range of "
                    "track file times! (Cooling time box)");
        my_exit(EXIT_FAILURE);
      }

      for (timestep = 0; timestep < EvolveCoolingRefineRegionNtimes; timestep++) {
        if (time < EvolveCoolingRefineRegionTime[timestep]) {
          break;
        }
      }
    }
    timestep -= 1;
    if (timestep < 0)
      return SUCCESS;

    /* Set CoolingRefineRegion to EvolveCoolingRefineRegion */

    for (i = 0; i < MAX_DIMENSION; i++) {
      CoolingRefineRegionLeftEdge[i] = EvolveCoolingRefineRegionLeftEdge[timestep][i];
      CoolingRefineRegionRightEdge[i] = EvolveCoolingRefineRegionRightEdge[timestep][i];

      /* If we're at the last timestep in our EvolveCoolingRefineRegion track, just use that;
	 otherwise, linearly interpolate between this time and the next time to avoid
	 the refinement region jumping around. */
      if (timestep == EvolveCoolingRefineRegionNtimes - 1) {
        CoolingRefineRegionLeftEdge[i] = EvolveCoolingRefineRegionLeftEdge[timestep][i];
        CoolingRefineRegionRightEdge[i] = EvolveCoolingRefineRegionRightEdge[timestep][i];

      } else {
        CoolingRefineRegionLeftEdge[i] = EvolveCoolingRefineRegionLeftEdge[timestep][i] +
                                         (time - EvolveCoolingRefineRegionTime[timestep]) *
                                             (EvolveCoolingRefineRegionLeftEdge[timestep + 1][i] -
                                              EvolveCoolingRefineRegionLeftEdge[timestep][i]) /
                                             (EvolveCoolingRefineRegionTime[timestep + 1] -
                                              EvolveCoolingRefineRegionTime[timestep]);

        CoolingRefineRegionRightEdge[i] = EvolveCoolingRefineRegionRightEdge[timestep][i] +
                                          (time - EvolveCoolingRefineRegionTime[timestep]) *
                                              (EvolveCoolingRefineRegionRightEdge[timestep + 1][i] -
                                               EvolveCoolingRefineRegionRightEdge[timestep][i]) /
                                              (EvolveCoolingRefineRegionTime[timestep + 1] -
                                               EvolveCoolingRefineRegionTime[timestep]);

      }  // if(timestep == EvolveCoolingRefineRegionNtimes-1)

    }  // for (i = 0; i < MAX_DIMENSION; i++){

    if (debug1)
      enzo::print(
          stdout,
          "SetEvolveRefineRegion: EvolveCoolingRefineRegion: {:f} {:f} {:f} {:f} {:f} {:f}\n",
          CoolingRefineRegionLeftEdge[0], CoolingRefineRegionLeftEdge[1],
          CoolingRefineRegionLeftEdge[2], CoolingRefineRegionRightEdge[0],
          CoolingRefineRegionRightEdge[1], CoolingRefineRegionRightEdge[2]);

  }  // if((CoolingRefineRegionTimeType == 1) || (CoolingRefineRegionTimeType == 0) )

  return SUCCESS;
}
