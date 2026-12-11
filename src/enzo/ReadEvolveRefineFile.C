/*------------------------------------------------------------------------

  READ EVOLVING REFINE REGION FILE
  By John Wise

  File format: 
    EvolveRefineRegion:        (time or redshift) x_left y_left z_left x_right y_right z_right
    EvolveMustRefineRegion:    (time or redshift) x_left y_left z_left x_right y_right z_right min_level
    EvolveCoolingRefineRegion: (time or redshift) x_left y_left z_left x_right y_right z_right min_level

  Notes:  A "RefineRegion" adjusts the boundaries of the rectangular solid area within which 
          refinement based on any refinement criteria is allowed to occur.  A "MustRefineRegion"
	  forces refinement to min_level, and within that region additional refinement can occur,
	  up to MaximumRefinementLevel, based on any refinement criteria.  A CoolingRefineRegion
	  restricts refinement based on the cooling time to only a subvolume of the simulation, 
	  and is useful because the cooling time criterion can result in very aggressive refinement
	  in some circumstances.  **IN PRINCIPLE ALL OF THESE CAN BE USED SIMULTANEOUSLY**

  History:
     03 May 2005 : JHW -- Created
     26 April 2019: BWO -- Added evolving MustRefine and CoolingRefine regions.

------------------------------------------------------------------------*/

#include <stdlib.h>
#include <stdio.h>
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"

Eint ReadEvolveRefineFile(void) {
  FILE *fptr;

  /* Read in data file for an evolving RefineRegion */
  if ((RefineRegionTimeType == 0) || (RefineRegionTimeType == 1)) {
    if ((fptr = fopen(RefineRegionFile, "r")) == NULL) {
      enzo::print(stderr, "Error opening refine region file {}.\n", RefineRegionFile);
      return FAIL;
    }

    char line[MAX_LINE_LENGTH];
    Eint nret, i = 0;
    EvolveRefineRegionNtimes = 0;
    while ((fgets(line, MAX_LINE_LENGTH, fptr) != NULL)) {
      nret = enzo::scan_values(line, EvolveRefineRegionTime[i], EvolveRefineRegionLeftEdge[i][0],
                               EvolveRefineRegionLeftEdge[i][1], EvolveRefineRegionLeftEdge[i][2],
                               EvolveRefineRegionRightEdge[i][0], EvolveRefineRegionRightEdge[i][1],
                               EvolveRefineRegionRightEdge[i][2]);
      if (nret != 7) {
        enzo::print(stderr, "WARNING: ReadEvolveRefineFile cannot interpret line {}", line);
        continue;
      }
      i++;
      EvolveRefineRegionNtimes++;
    }

    fclose(fptr);

    // Error check - are there too many input times?
    if (EvolveRefineRegionNtimes > MAX_REFINE_REGIONS) {
      enzo::print(stderr,
                  "Too many EvolveRefineRegion times in your file!\nIncrease MAX_REFINE_REGIONS in "
                  "macros_and_parameters.h!\n");
      return FAIL;
    }
  }

  /* Read in data file for an evolving MustRefineRegion  */
  if ((MustRefineRegionTimeType == 0) || (MustRefineRegionTimeType == 1)) {
    if ((fptr = fopen(MustRefineRegionFile, "r")) == NULL) {
      enzo::print(stderr, "Error opening MustRefine region file {}.\n", MustRefineRegionFile);
      return FAIL;
    }

    char line[MAX_LINE_LENGTH];
    Eint nret, i = 0;
    EvolveMustRefineRegionNtimes = 0;
    while ((fgets(line, MAX_LINE_LENGTH, fptr) != NULL)) {
      nret = enzo::scan_values(
          line, EvolveMustRefineRegionTime[i], EvolveMustRefineRegionLeftEdge[i][0],
          EvolveMustRefineRegionLeftEdge[i][1], EvolveMustRefineRegionLeftEdge[i][2],
          EvolveMustRefineRegionRightEdge[i][0], EvolveMustRefineRegionRightEdge[i][1],
          EvolveMustRefineRegionRightEdge[i][2], EvolveMustRefineRegionMinLevel[i]);
      if (debug1 && MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print(stderr, "Here is the line (MustRefineRegion): {} \n", line);
        enzo::print(stderr, ". . . and here is the value (MustRefineRegion): {} \n",
                    EvolveMustRefineRegionMinLevel[i]);
      }
      if (nret != 8) {
        enzo::print(stderr,
                    "WARNING: ReadEvolveRefineFile (MustRefineRegion) cannot interpret line {}",
                    line);
        continue;
      }
      i++;
      EvolveMustRefineRegionNtimes++;
    }

    fclose(fptr);

    // Error check - are there too many input times?
    if (EvolveMustRefineRegionNtimes > MAX_REFINE_REGIONS) {
      enzo::print(stderr,
                  "Too many EvolveMustRefineRegion times in your file!\nIncrease "
                  "MAX_REFINE_REGIONS in macros_and_parameters.h!\n");
      return FAIL;
    }

    /* print out debugging information for evolving MustRefine region */
    if (debug1 && MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print("ReadEvolveMustRefineFile: I have a MustRefineRegion with TimeType {} \n",
                  MustRefineRegionTimeType);

      enzo::print(
          "ReadEvolveRefineFile: And here is what I think my times, edges, and minimum levels "
          "are:\n");

      for (Eint i = 0; i < EvolveMustRefineRegionNtimes; i++) {
        enzo::print(
            "ReadEvolveRefineFile (MustRefineRegion): {:f} {:f} {:f} {:f} {:f} {:f} {:f} {}\n",
            EvolveMustRefineRegionTime[i], EvolveMustRefineRegionLeftEdge[i][0],
            EvolveMustRefineRegionLeftEdge[i][1], EvolveMustRefineRegionLeftEdge[i][2],
            EvolveMustRefineRegionRightEdge[i][0], EvolveMustRefineRegionRightEdge[i][1],
            EvolveMustRefineRegionRightEdge[i][2], EvolveMustRefineRegionMinLevel[i]);
      }  // for loop

      fflush(stdout);

    }  // if(debug1 && MyProcessorNumber == ROOT_PROCESSOR)

  }  // if((MustRefineRegionTimeType == 0) || (MustRefineRegionTimeType == 1))

  /* Read in CoolingRefineRegion information.  Note that this requires a file that is 
     EXACTLY like the MustRefineRegion file, which includes a level as the last entry in 
     each row of the file.  This is NOT USED but must be there, and is done because we often use
     the same file for both criteria.  */
  if ((CoolingRefineRegionTimeType == 0) || (CoolingRefineRegionTimeType == 1)) {
    if ((fptr = fopen(CoolingRefineRegionFile, "r")) == NULL) {
      enzo::print(stderr, "Error opening CoolingRefine region file {}.\n", CoolingRefineRegionFile);
      return FAIL;
    }

    char line[MAX_LINE_LENGTH];
    Eint nret, i = 0, dummy = 0;
    EvolveCoolingRefineRegionNtimes = 0;
    while ((fgets(line, MAX_LINE_LENGTH, fptr) != NULL)) {
      nret = enzo::scan_values(
          line, EvolveCoolingRefineRegionTime[i], EvolveCoolingRefineRegionLeftEdge[i][0],
          EvolveCoolingRefineRegionLeftEdge[i][1], EvolveCoolingRefineRegionLeftEdge[i][2],
          EvolveCoolingRefineRegionRightEdge[i][0], EvolveCoolingRefineRegionRightEdge[i][1],
          EvolveCoolingRefineRegionRightEdge[i][2], dummy);
      if (debug1 && MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print(stderr, "Here is the line (CoolingRefineRegion): {} \n", line);
        enzo::print(stderr, ". . . and here is the value (CoolingRefineRegion): {} \n", dummy);
      }
      if (nret != 8) {
        enzo::print(stderr, "WARNING: ReadEvolveRefineFile cannot interpret line {}", line);
        continue;
      }
      i++;
      EvolveCoolingRefineRegionNtimes++;
    }

    fclose(fptr);

    // Error check - are there too many input times?
    if (EvolveCoolingRefineRegionNtimes > MAX_REFINE_REGIONS) {
      enzo::print(stderr,
                  "Too many EvolveCoolingRefineRegion times in your file!\nIncrease "
                  "MAX_REFINE_REGIONS in macros_and_parameters.h!\n");
      return FAIL;
    }

    /* print out debugging information for evolving MustRefine region */
    if (debug1 && MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print("ReadEvolveRefineFile: I have a CoolingRefineRegion with TimeType {} \n",
                  CoolingRefineRegionTimeType);

      enzo::print(
          "ReadEvolveRefineFile: And here is what I think my times, edges, and minimum levels "
          "are:\n");

      for (Eint i = 0; i < EvolveCoolingRefineRegionNtimes; i++) {
        enzo::print(
            "ReadEvolveRefineFile (CoolingRefineRegion): {:f} {:f} {:f} {:f} {:f} {:f} {:f}\n",
            EvolveCoolingRefineRegionTime[i], EvolveCoolingRefineRegionLeftEdge[i][0],
            EvolveCoolingRefineRegionLeftEdge[i][1], EvolveCoolingRefineRegionLeftEdge[i][2],
            EvolveCoolingRefineRegionRightEdge[i][0], EvolveCoolingRefineRegionRightEdge[i][1],
            EvolveCoolingRefineRegionRightEdge[i][2]);
      }  // for loop

      fflush(stdout);

    }  // if(debug1 && MyProcessorNumber == ROOT_PROCESSOR)

  }  // if((CoolingRefineRegionTimeType == 0) || (CoolingRefineRegionTimeType == 1))

  return SUCCESS;
}
