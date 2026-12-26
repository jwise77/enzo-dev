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

// Read SpectralRank x NumNonZeroModes cosine and sine forcing coefficients
// (SpectrumEven, SpectrumOdd) from ASCII file fname on ROOT_PROCESSOR only.
// Caller must broadcast via CommunicationBroadcastSpectrum() for other ranks.
int StochasticForcing::ReadSpectrum(char *fname) {
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    FILE *fptr;

    if (debug)
      enzo::print("ReadSpectrum: reading data\n");

    if ((fptr = fopen(fname, "r")) == NULL) {
      ENZO_VFAIL("ReadSpectrum: failed to open file  {}\n", fname)
    }

    char line[MAX_LINE_LENGTH];

    for (int dim = 0; dim < SpectralRank; dim++)
      for (int m = 0; m < NumNonZeroModes; m++) {
        if (fgets(line, MAX_LINE_LENGTH, fptr) == NULL) {
          fclose(fptr);
          ENZO_VFAIL("ReadSpectrum: unexpected EOF in {}\n", fname);
        }
        enzo::scan_values(line, SpectrumEven[dim][m], SpectrumOdd[dim][m]);
      }

    fclose(fptr);
  }

  return SUCCESS;
}

// Write active cosine and sine forcing mode coefficients (SpectrumEven,
// SpectrumOdd) in 16-digit ASCII format to file fname on ROOT_PROCESSOR.
int StochasticForcing::WriteSpectrum(char *fname) {
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    FILE *fptr;

    if (debug)
      enzo::print("WriteSpectrum: writing data to file {}\n", fname);

    if ((fptr = fopen(fname, "w")) == NULL) {
      ENZO_VFAIL("WriteSpectrum: failed to open file  {}\n", fname)
    }

    for (int dim = 0; dim < SpectralRank; dim++)
      for (int m = 0; m < NumNonZeroModes; m++)
        enzo::print(fptr, "{:.16f} {:.16f}\n", SpectrumEven[dim][m], SpectrumOdd[dim][m]);

    fclose(fptr);
  }

  return SUCCESS;
}

// Serialize stochastic forcing configuration parameters (weight, alpha, seed,
// bandwidth, integral velocity, dimensionless autocorrelation) to sec.
void StochasticForcing::WriteParameters(enzo::ParamSection &sec) {
  sec.write("DrivenFlowWeight", SolenoidalWeight);
  sec.write_multi("DrivenFlowAlpha", alpha[0], alpha[1], alpha[2]);
  sec.write("DrivenFlowSeed", DrivenFlowSeed);
  sec.write_multi("DrivenFlowBandWidth", BandWidth[0], BandWidth[1], BandWidth[2]);
  sec.write_multi("DrivenFlowVelocity", IntgrVelocity[0], IntgrVelocity[1], IntgrVelocity[2]);
  sec.write_multi("DrivenFlowAutoCorrl", AutoCorrlTime[0] / IntgrTime[0],
                  AutoCorrlTime[1] / IntgrTime[1], AutoCorrlTime[2] / IntgrTime[2]);
}

void StochasticForcing::WriteParameters(FILE *fptr) {
  enzo::ParamSection sec(fptr, "Stochastic Forcing");
  WriteParameters(sec);
}
