/***********************************************************************
 *
 *  STOCHASTIC FORCING CLASS: ReadSpectrum, WriteSpectrum, 
 *                            WriteParameters
 *
 *  written by: Wolfram Schmidt
 *  date:       November, 2005
 *  modified1: Oct, 2014: updated to support Enzo 2.4 // P. Grete
 *
 *  PURPOSE: reads/writes the forcing spectrum from/to a file
 *
 ***********************************************************************/

#include "preincludes.h"
#include "StochasticForcing.h"
#include "global_data.h"
#include "EnzoParamIO.h"

Eint StochasticForcing::ReadSpectrum(char *fname) {
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    FILE *fptr;

    if (debug)
      enzo::print("ReadSpectrum: reading data\n");

    if ((fptr = fopen(fname, "r")) == NULL) {
      ENZO_VFAIL("ReadSpectrum: failed to open file  {}\n", fname)
    }

    char line[MAX_LINE_LENGTH];

    for (Eint dim = 0; dim < SpectralRank; dim++)
      for (Eint m = 0; m < NumNonZeroModes; m++) {
        fgets(line, MAX_LINE_LENGTH, fptr);
        enzo::scan_values(line, SpectrumEven[dim][m], SpectrumOdd[dim][m]);
      }

    fclose(fptr);
  }

  return SUCCESS;
}

Eint StochasticForcing::WriteSpectrum(char *fname) {
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    FILE *fptr;

    if (debug)
      enzo::print("WriteSpectrum: writing data to file {}\n", fname);

    if ((fptr = fopen(fname, "w")) == NULL) {
      ENZO_VFAIL("WriteSpectrum: failed to open file  {}\n", fname)
    }

    for (Eint dim = 0; dim < SpectralRank; dim++)
      for (Eint m = 0; m < NumNonZeroModes; m++)
        enzo::print(fptr, "{:.16f} {:.16f}\n", SpectrumEven[dim][m], SpectrumOdd[dim][m]);

    fclose(fptr);
  }

  return SUCCESS;
}

void StochasticForcing::WriteParameters(FILE *fptr) {
  enzo::print(fptr, "DrivenFlowWeight            = {:f}\n", SolenoidalWeight);
  enzo::print(fptr, "DrivenFlowAlpha             = {} {} {}\n", alpha[0], alpha[1], alpha[2]);
  enzo::print(fptr, "DrivenFlowSeed             = {}\n", DrivenFlowSeed);
  enzo::print(fptr, "DrivenFlowBandWidth         = {:f} {:f} {:f}\n", BandWidth[0], BandWidth[1],
              BandWidth[2]);
  enzo::print(fptr, "DrivenFlowVelocity          = {:f} {:f} {:f}\n", IntgrVelocity[0],
              IntgrVelocity[1], IntgrVelocity[2]);
  enzo::print(fptr, "DrivenFlowAutoCorrl         = {:f} {:f} {:f}\n",
              AutoCorrlTime[0] / IntgrTime[0], AutoCorrlTime[1] / IntgrTime[1],
              AutoCorrlTime[2] / IntgrTime[2]);
}
