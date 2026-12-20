/***********************************************************************
/
/  INITIALIZE THE TABULATED HM12 Photo-ionization/heating rates
/
/  written by: Gabriel Altay
/  date:       April, 2013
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
#include "phys_constants.h"

Eint InitializeHM12Photorates() {
  /* Open input file for data. */

  std::string table_text;
  if (!enzo::read_text_file_rank0_bcast("hm12_photorates.dat", table_text)) {
    ENZO_FAIL("Error opening hm12_photorates.dat\n");
  }

  /* Read rate data, skipping over comments (count first).
   Note that photoheating rates are per ion in eV/s */

  enzo::MemoryLineReader reader(table_text);
  Eint index = 0;
  char line[MAX_LINE_LENGTH];

  RateData.HM12NumberOfRedshiftBins = 0;

  while (reader.getline(line, MAX_LINE_LENGTH)) {
    if (line[0] != '#')
      RateData.HM12NumberOfRedshiftBins++;
  }

  RateData.HM12Redshifts = new Real[RateData.HM12NumberOfRedshiftBins];
  RateData.HM12GH1 = new Real[RateData.HM12NumberOfRedshiftBins];
  RateData.HM12GHe1 = new Real[RateData.HM12NumberOfRedshiftBins];
  RateData.HM12GHe2 = new Real[RateData.HM12NumberOfRedshiftBins];
  RateData.HM12GhH1 = new Real[RateData.HM12NumberOfRedshiftBins];
  RateData.HM12GhHe1 = new Real[RateData.HM12NumberOfRedshiftBins];
  RateData.HM12GhHe2 = new Real[RateData.HM12NumberOfRedshiftBins];
  RateData.HM12Compton = new Real[RateData.HM12NumberOfRedshiftBins];

  reader.rewind();
  while (reader.getline(line, MAX_LINE_LENGTH)) {
    if (line[0] != '#')
      if (enzo::scan_values(line, RateData.HM12Redshifts[index], RateData.HM12GH1[index],
                            RateData.HM12GhH1[index], RateData.HM12GHe1[index],
                            RateData.HM12GhHe1[index], RateData.HM12GHe2[index],
                            RateData.HM12GhHe2[index], RateData.HM12Compton[index]) == 8) {
        RateData.HM12GH1[index] = log10(RateData.HM12GH1[index]);
        RateData.HM12GhH1[index] = log10(RateData.HM12GhH1[index] * erg_eV);

        RateData.HM12GHe1[index] = log10(RateData.HM12GHe1[index]);
        RateData.HM12GhHe1[index] = log10(RateData.HM12GhHe1[index] * erg_eV);

        RateData.HM12GHe2[index] = log10(RateData.HM12GHe2[index]);
        RateData.HM12GhHe2[index] = log10(RateData.HM12GhHe2[index] * erg_eV);

        RateData.HM12Compton[index] = log10(RateData.HM12Compton[index] * erg_eV);

        index++;
      }
  }

  if (index <= 0) {
    ENZO_FAIL("InitializeHM12Photorates: no valid redshift bins found in hm12_photorates.dat\n");
  }
  RateData.HM12NumberOfRedshiftBins = index;
  RateData.HM12RedshiftLo = RateData.HM12Redshifts[0];
  RateData.HM12RedshiftHi = RateData.HM12Redshifts[RateData.HM12NumberOfRedshiftBins - 1];

  if (debug) {
    enzo::print("InitializeHM12Photorates: HM12NumberOfRedshiftBins = {}\n",
                RateData.HM12NumberOfRedshiftBins);
    enzo::print("InitializeHM12Photorates: HM12RedshiftLo = {:e}\n", RateData.HM12RedshiftLo);
    enzo::print("InitializeHM12Photorates: HM12RedshiftHi = {:e}\n", RateData.HM12RedshiftHi);
  }

  return SUCCESS;
}
