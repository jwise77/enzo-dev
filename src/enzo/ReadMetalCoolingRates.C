/***********************************************************************
/
/  INITIALIZE THE METAL-COOLING RATES
/
/  written by: John Wise
/  date:       May, 2008
/  modified1:
/
/  PURPOSE:
/    For runs with chemical feedback, initialize the CoolData.metals 
/    rate table.  The table must be tabulated against temperature (rows) 
/    and electron fraction (columns).  Number of temperature bins must be 
/    equal to CoolData.NumberOfTemperatureBins.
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
#include "phys_constants.h"

Eint ReadMetalCoolingRates(Real TemperatureUnits, Real LengthUnits, Real aUnits, Real DensityUnits,
                           Real TimeUnits, Real aye) {
  char line[MAX_LINE_LENGTH];
  Eint i, NumberOfTemperatureBins;
  Real TemperatureRange[2];

  std::string table_text;
  if (!enzo::read_text_file_rank0_bcast(MetalCoolingTable, table_text)) {
    ENZO_VFAIL("Error opening metal cooling table {}\n", MetalCoolingTable)
  }

  enzo::MemoryLineReader reader(table_text);

  // The second and third lines have the number of bins and temp/x_e
  // ranges, respectively.

  reader.getline(line, MAX_LINE_LENGTH);
  reader.getline(line, MAX_LINE_LENGTH);
  if (line[0] != '#' || enzo::scan_values(line + 1, NumberOfTemperatureBins,
                                          CoolData.NumberOfElectronFracBins) != 2) {
    ENZO_FAIL("Error reading number of bins (line 2)\n");
  }

  if (NumberOfTemperatureBins != CoolData.NumberOfTemperatureBins) {
    ENZO_VFAIL(
        "Number of temperature bins (={}) in metal cooling table MUST "
        "equal\nNumberOfTemperatureBins in other rate tables (={})\n",
        NumberOfTemperatureBins, CoolData.NumberOfTemperatureBins)
  }

  reader.getline(line, MAX_LINE_LENGTH);
  if (line[0] != '#' ||
      enzo::scan_values(line + 1, TemperatureRange[0], TemperatureRange[1],
                        CoolData.ElectronFracStart, CoolData.ElectronFracEnd) != 4) {
    ENZO_FAIL("Error reading number of ranges (line 3)\n");
  }

  if (TemperatureRange[0] != CoolData.TemperatureStart ||
      TemperatureRange[1] != CoolData.TemperatureEnd) {
    ENZO_VFAIL(
        "Temperature range [{:g}, {:g}] in metal cooling table MUST equal the\ntemperature range "
        "[{:g}, {:g}] in the other rate tables.\n",
        TemperatureRange[0], TemperatureRange[1], CoolData.TemperatureStart,
        CoolData.TemperatureEnd)
  }

  Eint ixe, itemp, index, nbins;
  nbins = CoolData.NumberOfTemperatureBins * CoolData.NumberOfElectronFracBins;
  CoolData.metals = new Real[nbins];

  // Pass comments
  reader.skip_comment_lines('#');

  // Read the rate table
  index = 0;
  for (itemp = 0; itemp < CoolData.NumberOfTemperatureBins; itemp++)
    for (ixe = 0; ixe < CoolData.NumberOfElectronFracBins; ixe++) {
      index = ixe * CoolData.NumberOfTemperatureBins + itemp;
      if (reader.scan_tokens(CoolData.metals[index]) != 1) {
        ENZO_VFAIL("EOF reached at itemp = {}, ixe = {}\n", itemp, ixe)
      }
    }

  /* Convert to code units (a la calc_rates.src) */

  double tbase1, xbase1, dbase1, coolunit;

  tbase1 = TimeUnits;
  xbase1 = LengthUnits / (aye * aUnits);
  dbase1 = DensityUnits * pow(aye * aUnits, 3.0);
  coolunit = (pow(aUnits, 5) * xbase1 * xbase1 * mh * mh) / (pow(tbase1, 3) * dbase1);

  for (i = 0; i < nbins; i++)
    CoolData.metals[i] /= coolunit;

#define OUTPUT_METAL_COOLING

#ifdef OUTPUT_METAL_COOLING
  /* Output cooling rate in code units. */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    FILE *fptr2 = fopen("metal_cool_rates.out", "w");
    for (itemp = 0; itemp < CoolData.NumberOfTemperatureBins; itemp++) {
      enzo::print(fptr2, "{:g}\t",
                  log10(CoolData.TemperatureStart) +
                      (log10(CoolData.TemperatureEnd) - log10(CoolData.TemperatureStart)) *
                          Real(itemp) / Real(CoolData.NumberOfTemperatureBins - 1));
      for (ixe = 0; ixe < CoolData.NumberOfElectronFracBins; ixe++) {
        index = ixe * CoolData.NumberOfTemperatureBins + itemp;
        enzo::print(fptr2, "{:g}\t", CoolData.metals[index]);
      }
      enzo::print(fptr2, "\n");
    }
    fclose(fptr2);
  }
#endif

  return SUCCESS;
}
