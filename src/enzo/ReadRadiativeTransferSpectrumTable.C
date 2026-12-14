/***********************************************************************
/
/  READ THE SPECTRUM TABLE
/
/  written by: Ji-hoon Kim
/  date:       February, 2010
/  modified1:
/
/  PURPOSE:
/    For RadiaitveTransferTraceSpectrum = TRUE, initialize the spectrum
/    table.  The table must be tabulated against column density (rows),
/    and should contain (1) the fraction of photons left in the ray, and
/    (2) the mean energy of the spectrum at a given column density.
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#ifdef TRANSFER

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "CosmologyParameters.h"

Eint ReadRadiativeTransferSpectrumTable(Real TemperatureUnits, Real LengthUnits, Real aUnits,
                                        Real DensityUnits, Real TimeUnits) {
  FILE *fptr;
  char line[MAX_LINE_LENGTH];
  Eint i, nbins;

  // open the file

  if ((fptr = fopen(RadiativeTransferTraceSpectrumTable, "r")) == NULL) {
    ENZO_VFAIL("Error opening spectrum table {}\n", RadiativeTransferTraceSpectrumTable)
  }

  // The second line gives the number of lines in this file

  fgets(line, MAX_LINE_LENGTH, fptr);  // pass the first line
  fgets(line, MAX_LINE_LENGTH, fptr);
  if (line[0] != '#' || enzo::scan_values(line + 1, nbins) != 1) {
    ENZO_FAIL("Error reading number of bins (line 2)\n");
  }

  // Initialize

  RadiativeTransferSpectrumTable.NumberOfColumnDensityBins = nbins;
  RadiativeTransferSpectrumTable.columndensity_table = new Real[nbins];
  RadiativeTransferSpectrumTable.fractionphotons_table[0] = new Real[nbins];
  RadiativeTransferSpectrumTable.fractionphotons_table[1] = new Real[nbins];
  RadiativeTransferSpectrumTable.fractionphotons_table[2] = new Real[nbins];
  RadiativeTransferSpectrumTable.meanenergy_table = new Real[nbins];

  // Read the spectrum table

  for (i = 0; i < nbins; i++) {
    if (enzo::fscan_values(fptr, RadiativeTransferSpectrumTable.columndensity_table[i],
                           RadiativeTransferSpectrumTable.fractionphotons_table[0][i],
                           RadiativeTransferSpectrumTable.fractionphotons_table[1][i],
                           RadiativeTransferSpectrumTable.fractionphotons_table[2][i],
                           RadiativeTransferSpectrumTable.meanenergy_table[i]) != 5) {
      ENZO_VFAIL("Error reading RadiationData line {}\n", i)
    }
  }

  fclose(fptr);

#ifdef OUTPUT_SPECTRUM_FOR_CHECK
  // Write out the spectrum table for check

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    FILE *fptr2 = fopen("spectrum_table.out", "w");
    for (i = 0; i < RadiativeTransferSpectrumTable.NumberOfColumnDensityBins; i++)
      enzo::print(fptr2, "{:g}  {:f}  {:f}  {:f}  {:f}\n",
                  RadiativeTransferSpectrumTable.columndensity_table[i],
                  RadiativeTransferSpectrumTable.fractionphotons_table[0][i],
                  RadiativeTransferSpectrumTable.fractionphotons_table[1][i],
                  RadiativeTransferSpectrumTable.fractionphotons_table[2][i],
                  RadiativeTransferSpectrumTable.meanenergy_table[i]);

    fclose(fptr2);
  }
#endif

  return SUCCESS;
}

#endif
