/***********************************************************************
/
/  GRID CLASS (COMPUTE THE X-RAY EMISSIVITY FIELD)
/
/  written by: Greg Bryan
/  date:       February, 2000
/  modified1:
/
/  PURPOSE:  Compute X-ray emissivity in given band.  Input field must
/            be the temperature.  Units are in 10^-23 ergs/cm^3/s.
/            Does not allocate xray_emissivity field.
/
/  RETURNS:
/
************************************************************************/

// Use a lookup table to compute the X-ray emissivity in the requested
//   band.  Current version assumes complete ionization.

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "fortran.def"
#include "Grid.h"
#include "CosmologyParameters.h"
#include "EnzoScratchPool.h"
#include "EnzoTableBroadcast.h"
#include "phys_constants.h"

/* function prototypes */

/* The following variables are used only in computing the emissivity,
   and are read in from the specified file which is created with a
   Raymond-Smith code.
   SpectrumEnergykeV is the energy of each bin (in keV),
   SpectrumEmissivity is the emissivity in that bin, at that temperature,
   temp1, temp2 are log10(K) of the first and last temperature bins. */

static int FirstTimeCalled = TRUE;
static std::string CachedXrayTableFileName;
static Real *SpectrumEnergykeV = NULL, *SpectrumEmissivity = NULL;
static int NumberOfSpectralBins = 0;
static int NumberOfTemperatureBins = 0;
static Real temp1 = 0.0, temp2 = 0.0;

namespace {
// Parse a Raymond-Smith spectral emissivity table from text into module-static arrays
// SpectrumEnergykeV (keV) and row-major SpectrumEmissivity (10^-23 erg cm^3 s^-1 per bin),
// setting temp1/temp2 (log10 K bounds), CachedXrayTableFileName, and FirstTimeCalled = FALSE.
// Frees prior heap allocations and aborts via ENZO_FAIL/ENZO_VFAIL on malformed input.
int ParseXrayEmissivityTable(std::string_view text, const char *XrayTableFileName) {
  enzo::MemoryLineReader reader(text);
  char dummy[MAX_LINE_LENGTH];

  /* read in table description: ignore first two lines, then read
     # of temperature bins and min/max temperature (log10(K)), then
     skip one line and read in number of spectral bins.  */

  reader.getline(dummy, MAX_LINE_LENGTH);
  reader.getline(dummy, MAX_LINE_LENGTH);
  if (reader.scan_tokens(NumberOfTemperatureBins, temp1, temp2) != 3) {
    ENZO_FAIL("Error reading temperature info\n");
  }
  if (debug && MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print("NumberOfTemperatureBins = {} ({:g}-{:g})\n", NumberOfTemperatureBins, temp1,
                temp2);
  reader.getline(dummy, MAX_LINE_LENGTH);
  reader.getline(dummy, MAX_LINE_LENGTH);
  reader.scan_tokens(NumberOfSpectralBins);
  if (debug && MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print("NumberOfSpectralBins = {}\n", NumberOfSpectralBins);

  /* Skip five lines and read in spectral energy bins and then emissivity
     table (one per temperature bin). */

  for (int j = 0; j < 5; j++)
    reader.getline(dummy, MAX_LINE_LENGTH);

  delete[] SpectrumEnergykeV;
  delete[] SpectrumEmissivity;
  SpectrumEnergykeV = new Real[NumberOfSpectralBins];
  SpectrumEmissivity = new Real[NumberOfTemperatureBins * NumberOfSpectralBins];

  for (int j = 0; j < NumberOfSpectralBins; j++)
    if (reader.scan_tokens(SpectrumEnergykeV[j]) != 1) {
      ENZO_VFAIL("Error reading energy: {}\n", XrayTableFileName)
    }

  int n = 0;
  for (int i = 0; i < NumberOfTemperatureBins; i++)
    for (int j = 0; j < NumberOfSpectralBins; j++, n++) {
      if (reader.scan_tokens(SpectrumEmissivity[n]) != 1) {
        ENZO_VFAIL("Error reading file {}\n", XrayTableFileName)
      }
    }

  CachedXrayTableFileName = XrayTableFileName;
  FirstTimeCalled = FALSE;
  return SUCCESS;
}
}  // namespace

// Collective rank-0-read and MPI-broadcast initializer for the Raymond-Smith X-ray spectral
// table XrayTableFileName. Idempotent when the same filename is already cached; returns FAIL
// if XrayTableFileName is NULL or aborts via ENZO_VFAIL on read/parse error.
int InitializeXrayEmissivityTable(const char *XrayTableFileName) {
  if (XrayTableFileName == NULL) {
    return FAIL;
  }
  if (!FirstTimeCalled && CachedXrayTableFileName == XrayTableFileName) {
    return SUCCESS;
  }
  std::string table_text;
  if (!enzo::read_text_file_rank0_bcast(XrayTableFileName, table_text)) {
    ENZO_VFAIL("Error in spectral file {}\n", XrayTableFileName)
  }
  return ParseXrayEmissivityTable(table_text, XrayTableFileName);
}

// Compute X-ray volume emissivity into caller-allocated xray_emissivity (proper CGS
// 10^-23 erg cm^-3 s^-1, floored at 1e-20) over observer-frame band (keV1, keV2) across all
// grid cells (including ghost zones) from temperature (K) and baryon density. Redshifts the
// band by 1 + CurrentRedshift, assumes full ionization (fh = 0.76), and interpolates linearly
// in log10(T). No-op on remote/empty grids; requires host kBaryons (kReadOnly).
int grid::ComputeXrayEmissivity(Real *temperature, Real *xray_emissivity, Real keV1, Real keV2,
                                char *XrayTableFileName) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  }
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0)
    return SUCCESS;

  /* Compute the size of the fields. */

  int DensNum, i, j, size = 1;
  for (int dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* Find Density, if possible. */

  if ((DensNum = FindField(Density, FieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find density.\n");
  }

  Real DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1, TemperatureUnits = 1,
       CurrentRedshift = 1.0;
  FLOAT a, dadt;

  /* Find the temperature units. */

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  if (ComovingCoordinates) {
    CosmologyComputeExpansionFactor(Time, &a, &dadt);
    CurrentRedshift = (1.0 + InitialRedshift) / a - 1.0;
  }

  /* If not already preloaded collectively (e.g. standalone anyl), read locally once. */

  if (FirstTimeCalled || CachedXrayTableFileName != XrayTableFileName) {
    std::string table_text;
    if (!enzo::read_text_file_local(XrayTableFileName, table_text)) {
      ENZO_VFAIL("Error in spectral file {}\n", XrayTableFileName)
    }
    ParseXrayEmissivityTable(table_text, XrayTableFileName);
  }

  /* Create a single look-up table for the current redshift and energy band. */

  enzo::ScratchScope scratch;
  Real *TotalEmissivity = scratch.alloc<Real>(static_cast<std::size_t>(NumberOfTemperatureBins));
  Real keV1_shifted = keV1 * (1.0 + CurrentRedshift), keV2_shifted = keV2 * (1.0 + CurrentRedshift);
  for (i = 0; i < NumberOfTemperatureBins; i++) {
    TotalEmissivity[i] = 0;
    for (j = 0; j < NumberOfSpectralBins; j++)
      if (SpectrumEnergykeV[j] > keV1_shifted && SpectrumEnergykeV[j] < keV2_shifted)
        TotalEmissivity[i] += SpectrumEmissivity[i * NumberOfSpectralBins + j];
  }

  /* Loop over grid and compute emissivity
     (fh is hydrogen fraction by mass). */

  Real temp, ne, nH, frac, fh = 0.76;
  Real ConvertToNumberDensity = DensityUnits / mh;
  Real deltemp = (temp2 - temp1) / Real(NumberOfTemperatureBins - 1);
  for (i = 0; i < size; i++) {
    /* Get temperature and electron number density (assume fully ionized). */

    temp = log10(temperature[i]);
    nH = fh * BaryonField[DensNum][i] * ConvertToNumberDensity;
    ne = nH + 0.5 * (1.0 - fh) * BaryonField[DensNum][i] * ConvertToNumberDensity;

#define NO_ENTROPY_FLOOR
#ifdef ENTROPY_FLOOR

    /* If the density is greater than 200 times the mean (note: the problem
       is that we don't have access to the mean omega baryon, so just guess
       it -- fix this), then set the density such that the "entropy" is no
       greater than 100 keV cm^2. */

    if (BaryonField[DensNum][i] > 0.04 / OmegaMatterNow * 200.0) {
      //      ne = min(ne, POW(temperature[i]/(100*1.16e7), 1.5));
      ne = enzo::pow((enzo::pow(ne, -0.666666) + 200 * 1.16e7 / temperature[i]), -1.5);
      nH = ne * 2.0 * fh / (1.0 + fh);
    }

#endif /* ENTROPY_FLOOR */

    /* Look-up temperature and compute temperature bins to interpolate from. */

    temp = enzo::min(enzo::max(temp, temp1), temp2 * 0.999);
    j = enzo::min(enzo::max(int((temp - temp1) / deltemp), int(0)),
                  static_cast<int>(NumberOfTemperatureBins) - 2);
    frac = (temp - (temp1 + j * deltemp)) / deltemp;

    if (frac < -0.01 || frac > 1.01) {
      ENZO_VFAIL("prob: {:g} {} {} {:g}\n", frac, j, i, temp)
    }
    frac = enzo::min(enzo::max(frac, 0), 1);

    /* Add up the emissivity in selected (redshifted) band and multiply
       by n_e * n_H (assuming complete ionization!),
       in units of 10^-23 erg cm^-3 s^-1. */

    xray_emissivity[i] = TotalEmissivity[j] * (1.0 - frac) + TotalEmissivity[j + 1] * frac;
    xray_emissivity[i] *= ne * nH;
    xray_emissivity[i] = enzo::max(xray_emissivity[i], 1e-20);
  }

  return SUCCESS;
}
