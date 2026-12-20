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
#include "EnzoTableBroadcast.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"

namespace {

Eint ReadEightColumnRefineRegionFile(const char *filename, const char *label, Eint time_type,
                                     FLOAT times[], FLOAT left_edge[][MAX_DIMENSION],
                                     FLOAT right_edge[][MAX_DIMENSION], Eint *min_level_out,
                                     Eint &ntimes_out) {
  std::string table_text;
  if (!enzo::read_text_file_rank0_bcast(filename, table_text)) {
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "Error opening {} region file {}.\n", label, filename);
    }
    return FAIL;
  }

  enzo::MemoryLineReader reader(table_text);
  char line[MAX_LINE_LENGTH];
  Eint i = 0;
  ntimes_out = 0;
  while (reader.getline(line, MAX_LINE_LENGTH)) {
    Eint dummy = 0;
    Eint &level_target = (min_level_out != nullptr) ? min_level_out[i] : dummy;
    const Eint nret =
        enzo::scan_values(line, times[i], left_edge[i][0], left_edge[i][1], left_edge[i][2],
                          right_edge[i][0], right_edge[i][1], right_edge[i][2], level_target);
    if (debug1 && MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "Here is the line ({}): {} \n", label, line);
      enzo::print(stderr, ". . . and here is the value ({}): {} \n", label, level_target);
    }
    if (nret != 8) {
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print(stderr, "WARNING: ReadEvolveRefineFile ({}) cannot interpret line {}", label,
                    line);
      }
      continue;
    }
    i++;
    ntimes_out++;
  }

  if (ntimes_out > MAX_REFINE_REGIONS) {
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr,
                  "Too many Evolve{} times in your file!\nIncrease "
                  "MAX_REFINE_REGIONS in macros_and_parameters.h!\n",
                  label);
    }
    return FAIL;
  }

  if (debug1 && MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print("ReadEvolveRefineFile: I have a {} with TimeType {} \n", label, time_type);
    enzo::print(
        "ReadEvolveRefineFile: And here is what I think my times, edges, and minimum levels "
        "are:\n");
    for (Eint j = 0; j < ntimes_out; j++) {
      if (min_level_out != nullptr) {
        enzo::print("ReadEvolveRefineFile ({}): {:f} {:f} {:f} {:f} {:f} {:f} {:f} {}\n", label,
                    times[j], left_edge[j][0], left_edge[j][1], left_edge[j][2], right_edge[j][0],
                    right_edge[j][1], right_edge[j][2], min_level_out[j]);
      } else {
        enzo::print("ReadEvolveRefineFile ({}): {:f} {:f} {:f} {:f} {:f} {:f} {:f}\n", label,
                    times[j], left_edge[j][0], left_edge[j][1], left_edge[j][2], right_edge[j][0],
                    right_edge[j][1], right_edge[j][2]);
      }
    }
    fflush(stdout);
  }

  return SUCCESS;
}

}  // namespace

Eint ReadEvolveRefineFile(void) {
  /* Read in data file for an evolving RefineRegion */
  if ((RefineRegionTimeType == 0) || (RefineRegionTimeType == 1)) {
    std::string table_text;
    if (!enzo::read_text_file_rank0_bcast(RefineRegionFile, table_text)) {
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print(stderr, "Error opening refine region file {}.\n", RefineRegionFile);
      }
      return FAIL;
    }

    enzo::MemoryLineReader reader(table_text);
    char line[MAX_LINE_LENGTH];
    Eint nret, i = 0;
    EvolveRefineRegionNtimes = 0;
    while (reader.getline(line, MAX_LINE_LENGTH)) {
      nret = enzo::scan_values(line, EvolveRefineRegionTime[i], EvolveRefineRegionLeftEdge[i][0],
                               EvolveRefineRegionLeftEdge[i][1], EvolveRefineRegionLeftEdge[i][2],
                               EvolveRefineRegionRightEdge[i][0], EvolveRefineRegionRightEdge[i][1],
                               EvolveRefineRegionRightEdge[i][2]);
      if (nret != 7) {
        if (MyProcessorNumber == ROOT_PROCESSOR) {
          enzo::print(stderr, "WARNING: ReadEvolveRefineFile cannot interpret line {}", line);
        }
        continue;
      }
      i++;
      EvolveRefineRegionNtimes++;
    }

    // Error check - are there too many input times?
    if (EvolveRefineRegionNtimes > MAX_REFINE_REGIONS) {
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print(
            stderr,
            "Too many EvolveRefineRegion times in your file!\nIncrease MAX_REFINE_REGIONS in "
            "macros_and_parameters.h!\n");
      }
      return FAIL;
    }
  }

  /* Read in data file for an evolving MustRefineRegion */
  if ((MustRefineRegionTimeType == 0) || (MustRefineRegionTimeType == 1)) {
    if (ReadEightColumnRefineRegionFile(
            MustRefineRegionFile, "MustRefineRegion", MustRefineRegionTimeType,
            EvolveMustRefineRegionTime, EvolveMustRefineRegionLeftEdge,
            EvolveMustRefineRegionRightEdge, EvolveMustRefineRegionMinLevel,
            EvolveMustRefineRegionNtimes) == FAIL) {
      return FAIL;
    }
  }

  /* Read in CoolingRefineRegion information (same 8-column format; level column unused). */
  if ((CoolingRefineRegionTimeType == 0) || (CoolingRefineRegionTimeType == 1)) {
    if (ReadEightColumnRefineRegionFile(
            CoolingRefineRegionFile, "CoolingRefineRegion", CoolingRefineRegionTimeType,
            EvolveCoolingRefineRegionTime, EvolveCoolingRefineRegionLeftEdge,
            EvolveCoolingRefineRegionRightEdge, nullptr, EvolveCoolingRefineRegionNtimes) == FAIL) {
      return FAIL;
    }
  }

  return SUCCESS;
}
