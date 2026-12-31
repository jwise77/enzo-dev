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

/* Load UV background photoionization and photoheating rates from
   HM12PhotoratesFile (default hm12_photorates.dat) via rank-0 broadcast,
   convert heating rates from eV/s to log10(erg/s) and ionization rates to
   log10(s^-1), and populate RateData.HM12*. */
int InitializeHM12Photorates() {
  /* Open input file for data. */
  const char *hm12_filename =
      (RateData.HM12PhotoratesFile != NULL && RateData.HM12PhotoratesFile[0] != '\0')
          ? RateData.HM12PhotoratesFile
          : "hm12_photorates.dat";

  std::string table_text;
  if (!enzo::read_text_file_rank0_bcast(hm12_filename, table_text)) {
    ENZO_VFAIL("Error opening photorates table {}\n", hm12_filename);
  }

  /* Count non-comment redshift rows and allocate RateData.HM12* lookup arrays. */

  enzo::MemoryLineReader reader(table_text);
  int index = 0;
  char line[MAX_LINE_LENGTH];

  RateData.HM12NumberOfRedshiftBins = 0;

  while (reader.getline(line, MAX_LINE_LENGTH)) {
    if (line[0] != '#')
      RateData.HM12NumberOfRedshiftBins++;
  }

  delete[] RateData.HM12Redshifts;
  delete[] RateData.HM12GH1;
  delete[] RateData.HM12GHe1;
  delete[] RateData.HM12GHe2;
  delete[] RateData.HM12GhH1;
  delete[] RateData.HM12GhHe1;
  delete[] RateData.HM12GhHe2;
  delete[] RateData.HM12Compton;
  RateData.HM12Redshifts = new Real[RateData.HM12NumberOfRedshiftBins];
  RateData.HM12GH1 = new Real[RateData.HM12NumberOfRedshiftBins];
  RateData.HM12GHe1 = new Real[RateData.HM12NumberOfRedshiftBins];
  RateData.HM12GHe2 = new Real[RateData.HM12NumberOfRedshiftBins];
  RateData.HM12GhH1 = new Real[RateData.HM12NumberOfRedshiftBins];
  RateData.HM12GhHe1 = new Real[RateData.HM12NumberOfRedshiftBins];
  RateData.HM12GhHe2 = new Real[RateData.HM12NumberOfRedshiftBins];
  RateData.HM12Compton = new Real[RateData.HM12NumberOfRedshiftBins];

  // Parse columns and store log10 rates (converting eV/s heating rates to erg/s).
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

  // Record exact parsed bin count and redshift range bounds.
  if (index <= 0) {
    ENZO_VFAIL("InitializeHM12Photorates: no valid redshift bins found in {}\n", hm12_filename);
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
