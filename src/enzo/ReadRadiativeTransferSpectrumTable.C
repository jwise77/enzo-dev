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
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "RadiativeTransferSpectrumTable.h"
#include "CosmologyParameters.h"
#include "EnzoTableBroadcast.h"

// Initializes RadiativeTransferSpectrumTable from RadiativeTransferTraceSpectrumTable when
// TRANSFER is enabled. Reads the ASCII table on rank 0 and broadcasts its contents to all MPI
// ranks via enzo::read_text_file_rank0_bcast.
//
// Inputs:
//   TemperatureUnits, LengthUnits, aUnits, DensityUnits, TimeUnits - accepted for interface
//   compatibility with sibling rate-table readers (unused; table values are read verbatim).
// Side effects / MPI:
//   Allocates column density, 3-species photon-fraction, and mean-energy arrays of length nbins
//   on every rank. Only ROOT_PROCESSOR writes spectrum_table.out when OUTPUT_SPECTRUM_FOR_CHECK
//   is defined. Returns SUCCESS or aborts on I/O or format errors.
int ReadRadiativeTransferSpectrumTable(Real TemperatureUnits, Real LengthUnits, Real aUnits,
                                       Real DensityUnits, Real TimeUnits) {
  char line[MAX_LINE_LENGTH];
  int i, nbins;

  std::string table_text;
  if (!enzo::read_text_file_rank0_bcast(RadiativeTransferTraceSpectrumTable, table_text)) {
    ENZO_VFAIL("Error opening spectrum table {}\n", RadiativeTransferTraceSpectrumTable)
  }

  enzo::MemoryLineReader reader(table_text);

  // The second line gives the number of lines in this file

  reader.getline(line, MAX_LINE_LENGTH);  // pass the first line
  reader.getline(line, MAX_LINE_LENGTH);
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
    if (reader.scan_tokens(RadiativeTransferSpectrumTable.columndensity_table[i],
                           RadiativeTransferSpectrumTable.fractionphotons_table[0][i],
                           RadiativeTransferSpectrumTable.fractionphotons_table[1][i],
                           RadiativeTransferSpectrumTable.fractionphotons_table[2][i],
                           RadiativeTransferSpectrumTable.meanenergy_table[i]) != 5) {
      ENZO_VFAIL("Error reading RadiationData line {}\n", i)
    }
  }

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
