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
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "CosmologyParameters.h"
#include "EnzoTableBroadcast.h"

/* Load the tabulated Lyman-Werner background spectrum from LymanWernerTableFile
   (default LW_J21.in) on the root MPI rank, broadcast the file text to all
   ranks, validate strict redshift monotonicity and non-negative J21, normalize
   into descending redshift order, and populate RadiationData.LymanWerner_*. */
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

  enzo::MemoryLineReader reader(table_text);
  char line[MAX_LINE_LENGTH];
  std::vector<double> z_vals;
  std::vector<double> j21_vals;
  int line_no = 0;
  while (reader.getline(line, MAX_LINE_LENGTH)) {
    ++line_no;
    const char *p = enzo::detail::skip_ws(line);
    if (*p == '\0' || *p == '\n' || *p == '\r' || *p == '#') {
      continue;
    }
    double z_in = 0.0;
    double j21_in = 0.0;
    if (enzo::scan_values(p, z_in, j21_in) != 2 || !std::isfinite(z_in) || !std::isfinite(j21_in)) {
      ENZO_VFAIL("InitializeLymanWernerTable: malformed row at {}:{}:\n{}", lw_filename, line_no,
                 line);
    }
    if (!(j21_in >= 0.0)) {
      ENZO_VFAIL("InitializeLymanWernerTable: negative J21 ({:e}) at {}:{}\n", j21_in, lw_filename,
                 line_no);
    }
    z_vals.push_back(z_in);
    j21_vals.push_back(j21_in);
  }
  if (z_vals.empty()) {
    ENZO_VFAIL("InitializeLymanWernerTable: no valid redshift bins found in {}\n", lw_filename);
  }

  if (z_vals.size() >= 2 && z_vals.front() < z_vals.back()) {
    std::reverse(z_vals.begin(), z_vals.end());
    std::reverse(j21_vals.begin(), j21_vals.end());
  }
  for (std::size_t i = 1; i < z_vals.size(); ++i) {
    if (!(z_vals[i] < z_vals[i - 1])) {
      ENZO_VFAIL(
          "InitializeLymanWernerTable: redshifts in {} must be strictly monotonic "
          "(z[{}] = {:e}, z[{}] = {:e})\n",
          lw_filename, i - 1, z_vals[i - 1], i, z_vals[i]);
    }
  }

  delete[] RadiationData.LymanWerner_J21;
  delete[] RadiationData.LymanWerner_redshift;
  const int nbins = static_cast<int>(z_vals.size());
  RadiationData.NumberOfLWRedshiftBins = nbins;
  RadiationData.LymanWerner_J21 = new Real[nbins];
  RadiationData.LymanWerner_redshift = new Real[nbins];
  for (int i = 0; i < nbins; ++i) {
    const std::size_t idx = static_cast<std::size_t>(i);
    RadiationData.LymanWerner_redshift[i] = static_cast<Real>(z_vals[idx]);
    RadiationData.LymanWerner_J21[i] = static_cast<Real>(j21_vals[idx]);
  }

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
