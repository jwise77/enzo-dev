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

/* Load the tabulated Lyman-Werner background spectrum from LymanWernerTableFile
   (default LW_J21.in) on the root MPI rank, broadcast the file text to all
   ranks, and populate RadiationData.LymanWerner_redshift and
   RadiationData.LymanWerner_J21 (returns SUCCESS or FAIL). */
int InitializeLymanWernerTable() {
  /* Open input file for data. */
  const char *lw_filename =
      (RadiationData.LymanWernerTableFile != NULL && RadiationData.LymanWernerTableFile[0] != '\0')
          ? RadiationData.LymanWernerTableFile
          : "LW_J21.in";

  std::string table_text;
  if (!enzo::read_text_file_rank0_bcast(lw_filename, table_text)) {
    ENZO_VFAIL("Error opening Lyman-Werner background table {}\n", lw_filename);
  }

  /* Read rate data, skipping over comments (count first). */

  enzo::MemoryLineReader reader(table_text);
  int index = 0;
  char line[MAX_LINE_LENGTH];
  RadiationData.NumberOfLWRedshiftBins = 0;
  while (reader.getline(line, MAX_LINE_LENGTH))
    if (line[0] != '#')
      RadiationData.NumberOfLWRedshiftBins++;
  delete[] RadiationData.LymanWerner_J21;
  delete[] RadiationData.LymanWerner_redshift;
  RadiationData.LymanWerner_J21 = new Real[RadiationData.NumberOfLWRedshiftBins];
  RadiationData.LymanWerner_redshift = new Real[RadiationData.NumberOfLWRedshiftBins];
  reader.rewind();
  while (reader.getline(line, MAX_LINE_LENGTH))
    if (line[0] != '#')
      if (enzo::scan_values(line, RadiationData.LymanWerner_redshift[index],
                            RadiationData.LymanWerner_J21[index]) == 2) {
        index++;
      }
  if (index <= 0) {
    ENZO_VFAIL("InitializeLymanWernerTable: no valid redshift bins found in {}\n", lw_filename);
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
