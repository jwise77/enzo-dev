/***********************************************************************
/
/  INITIALIZE THE TABULATED LW BACKGROUND
/
/  written by: Michele Trenti and Britton Smith
/  date:       April, 2009
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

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

/* Load the tabulated Lyman-Werner background spectrum from LW_J21.in on the
   root MPI rank, broadcast the file text to all ranks, and populate
   RadiationData.LymanWerner_redshift and RadiationData.LymanWerner_J21
   (redshift z and J21 specific-intensity bins; returns SUCCESS or FAIL). */
int InitializeLymanWernerTable() {
  /* Open input file for data. */

  std::string table_text;
  if (!enzo::read_text_file_rank0_bcast("LW_J21.in", table_text)) {
    ENZO_FAIL("Error opening LW_J21.in\n");
  }

  /* Read rate data, skipping over comments (count first). */

  enzo::MemoryLineReader reader(table_text);
  int index = 0;
  char line[MAX_LINE_LENGTH];
  RadiationData.NumberOfLWRedshiftBins = 0;
  while (reader.getline(line, MAX_LINE_LENGTH))
    if (line[0] != '#')
      RadiationData.NumberOfLWRedshiftBins++;
  RadiationData.LymanWerner_J21 = new Real[RadiationData.NumberOfLWRedshiftBins];
  RadiationData.LymanWerner_redshift = new Real[RadiationData.NumberOfLWRedshiftBins];
  reader.rewind();
  while (reader.getline(line, MAX_LINE_LENGTH))
    if (line[0] != '#')
      if (enzo::scan_values(line, RadiationData.LymanWerner_redshift[index],
                            RadiationData.LymanWerner_J21[index]) == 2) {
        index++;
      }
  RadiationData.NumberOfLWRedshiftBins = index;

  if (debug) {
    enzo::print("InitializeLymanWernerTable: NumberOfLWRedshiftBins = {}\n",
                RadiationData.NumberOfLWRedshiftBins);
    enzo::print("InitializeLymanWernerTable: RedshiftStart = {:e}\n",
                RadiationData.LymanWerner_redshift[0]);
    enzo::print("InitializeLymanWernerTable: RedshiftEnd = {:e}\n",
                RadiationData.LymanWerner_redshift[RadiationData.NumberOfLWRedshiftBins - 1]);
  }

  return SUCCESS;
}
