/***********************************************************************
/
/  READ METAL-COOLING RATIOS
/
/  written by: John Wise
/  date:       May, 2008
/  modified1:
/
/ PURPOSE: For analysis purposes, read a table with ratios of a single
/          metal cooling line and total metal cooling tabulated by 
/          temperature and electron fraction.
/
/  RETURNS: ENZO_SUCCESS or FAIL
/
************************************************************************/

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "CosmologyParameters.h"
#include "EnzoTableBroadcast.h"

#define NUMBER_OF_COOLANTS 11

// Reads the analysis table of individual metal-line-to-total metal cooling ratios from filename
// on rank 0 and broadcasts the full text to all MPI ranks via enzo::read_text_file_rank0_bcast.
// Parses bin counts and ranges into CoolData.MR_NumberOf* / CoolData.MR_*Start/*End, allocates
// CoolData.metal_ratios, and fills dimensionless ratios in (ixe, itemp, icool) order for
// NUMBER_OF_COOLANTS (11) coolants. Returns SUCCESS or aborts on I/O or format errors.
int ReadMetalCoolingRatios(char *filename) {
  char line[MAX_LINE_LENGTH];
  int nbins;

  std::string table_text;
  if (!enzo::read_text_file_rank0_bcast(filename, table_text)) {
    ENZO_VFAIL("Error opening metal cooling table {}\n", filename)
  }

  enzo::MemoryLineReader reader(table_text);

  // The second and third lines have the number of bins and temp/x_e
  // ranges, respectively.

  reader.getline(line, MAX_LINE_LENGTH);
  reader.getline(line, MAX_LINE_LENGTH);
  if (line[0] != '#' || enzo::scan_values(line + 1, CoolData.MR_NumberOfTemperatureBins,
                                          CoolData.MR_NumberOfElectronFracBins) != 2) {
    ENZO_FAIL("Error reading number of bins (line 2)\n");
  }

  reader.getline(line, MAX_LINE_LENGTH);
  if (line[0] != '#' ||
      enzo::scan_values(line + 1, CoolData.MR_TemperatureStart, CoolData.MR_TemperatureEnd,
                        CoolData.MR_ElectronFracStart, CoolData.MR_ElectronFracEnd) != 4) {
    ENZO_FAIL("Error reading number of ranges (line 3)\n");
  }

  int icool, ixe, itemp, index;
  Real dummy;

  nbins = NUMBER_OF_COOLANTS * CoolData.MR_NumberOfTemperatureBins *
          CoolData.MR_NumberOfElectronFracBins;
  CoolData.metal_ratios = new Real[nbins];

  // Pass comments
  reader.skip_comment_lines('#');

  // Read the rate table
  index = 0;
  for (ixe = 0; ixe < CoolData.MR_NumberOfElectronFracBins; ixe++) {
    // Throw away line that indicates electron fraction bin and value
    reader.scan_tokens(dummy, dummy);

    for (itemp = 0; itemp < CoolData.MR_NumberOfTemperatureBins; itemp++) {
      // Throw away first column (temperature)
      reader.scan_tokens(dummy);

      // Read ratios
      for (icool = 0; icool < NUMBER_OF_COOLANTS; icool++, index++) {
        if (reader.scan_tokens(CoolData.metal_ratios[index]) != 1) {
          ENZO_VFAIL("EOF reached at itemp = {}, ixe = {}, icool = {}\n", itemp, ixe, icool)
        }
      }  // ENDFOR icool
    }  // ENDFOR temperature
  }  // ENDFOR electron fraction

  return SUCCESS;
}
