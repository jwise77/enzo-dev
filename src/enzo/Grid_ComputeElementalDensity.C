/***********************************************************************
/
/  GRID CLASS (COMPUTE IONIZED ELEMENTAL DENSITY FIELD)
/
/  written by: Greg Bryan
/  date:       February, 2000
/  modified1:
/
/  PURPOSE:  This routine computes the elemental number density due to
/            collisional ionized of one of two species: OVII, OVIII.
/            Some code originally from Taotao Fang.
/            It also can use a generalized density, temperature look-up table
/
/            Temperature field must be passed in; elemental density
/            field must be allocated before calling this routine.
/             Type refers to element type:
/               0 - OVII             1 - OVIII
/               2 - SiXIII           3 - SIXIV
/               4 - FeXXV            5 - FeXXVI
/               6 - Oxygen using lookup table
/
/            Metallicity is 0.3 unless there is a metallcity field
/
/  RETURNS:
/
************************************************************************/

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
#include "Grid.h"
#include "CosmologyParameters.h"
#include "EnzoTableBroadcast.h"
#include "phys_constants.h"

/* function prototypes */

static int Type6TableRead = FALSE;
static Real *Type6LookupTable = NULL, *Type6TableDensity = NULL, *Type6TableTemperature = NULL;
static int Type6TableSize[2] = {0, 0};

namespace {
// Parse the 2D oxygen ionization table (fraction_data.out) from text into module-static
// arrays: Type6TableDensity (log10 n_H in cm^-3), Type6TableTemperature (log10 T in K), and
// row-major Type6LookupTable (linear ion fraction; column 4 is unused). Frees prior buffers,
// sets Type6TableRead = TRUE, and aborts via ENZO_FAIL/ENZO_VFAIL on malformed input.
int ParseElementalDensityTable(std::string_view text) {
  enzo::MemoryLineReader reader(text);
  Real DummyFloat = 0.0;

  if (reader.scan_param_line("NumberOfDensityPoints", Type6TableSize[0]) != 1) {
    ENZO_FAIL("Erroring reading number of density points\n");
  }
  if (reader.scan_param_line("NumberOfTemperaturePoints", Type6TableSize[1]) != 1) {
    ENZO_FAIL("Erroring reading number of temperature points\n");
  }
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print("NumberOfBins (temp,dens) = {},{}\n", Type6TableSize[0], Type6TableSize[1]);
  }

  delete[] Type6TableDensity;
  delete[] Type6TableTemperature;
  delete[] Type6LookupTable;
  Type6TableDensity = new Real[Type6TableSize[0]];
  Type6TableTemperature = new Real[Type6TableSize[1]];
  Type6LookupTable = new Real[Type6TableSize[0] * Type6TableSize[1]];
  for (int n = 0, j = 0; j < Type6TableSize[1]; j++)
    for (int i = 0; i < Type6TableSize[0]; i++, n++)
      if (reader.scan_tokens(Type6TableDensity[i], Type6TableTemperature[j], Type6LookupTable[n],
                             DummyFloat) != 4) {
        ENZO_VFAIL("Error reading table {} {}\n", i, j)
      }
  Type6TableRead = TRUE;
  return SUCCESS;
}
}  // namespace

// Collective rank-0-read and MPI-broadcast initializer for the Type 6 oxygen fraction table
// (fraction_data.out). Idempotent once Type6TableRead == TRUE; aborts if the file cannot be
// read on rank 0 or fails parsing.
int InitializeElementalDensityTable() {
  if (Type6TableRead == TRUE) {
    return SUCCESS;
  }
  const char filename[] = "fraction_data.out";
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print("reading {}\n", filename);
  }
  std::string table_text;
  if (!enzo::read_text_file_rank0_bcast(filename, table_text)) {
    ENZO_VFAIL("Erroring opening {}.\n", filename)
  }
  return ParseElementalDensityTable(table_text);
}

/* Look-up table for collisional ionization; the first column is log T, in K,
   the second is fraction abundance, in log. */

Real OVIILookupTable[] = {5.2, 4.845, 5.3, 2.554, 5.4, 0.937, 5.5, 0.200, 5.6, 0.044, 5.7, 0.013,
                          5.8, 0.005, 5.9, 0.003, 6.0, 0.004, 6.1, 0.019, 6.2, 0.077, 6.3, 0.232,
                          6.4, 0.547, 6.5, 1.038, 6.6, 1.610, 6.7, 2.175, 6.8, 2.699, 6.9, 3.178,
                          7.0, 3.616, 7.1, 4.017, 7.2, 4.387, 7.3, 4.730};

Real OVIIILookupTable[] = {5.8, 4.656, 5.9, 3.310, 6.0, 2.234, 6.1, 1.403, 6.2, 0.807,
                           6.3, 0.452, 6.4, 0.355, 6.5, 0.498, 6.6, 0.766, 6.7, 1.057,
                           6.8, 1.331, 6.9, 1.578, 7.0, 1.799, 7.1, 1.997, 7.2, 2.175,
                           7.3, 2.336, 7.4, 2.487, 7.5, 2.625, 7.6, 2.755, 7.7, 2.687};

Real SiXIIILookupTable[] = {
    6.00, 4.675, 6.10, 2.376, 6.20, 0.926, 6.30, 0.295, 6.40, 0.106, 6.50, 0.049, 6.60, 0.029,
    6.70, 0.029, 6.80, 0.055, 6.90, 0.130, 7.00, 0.283, 7.10, 0.539, 7.20, 0.887, 7.30, 1.283,
    7.40, 1.686, 7.50, 2.074, 7.60, 2.440, 7.70, 2.783, 7.80, 3.103, 7.90, 3.405, 8.00, 3.690};

Real SiXIVLookupTable[] = {6.40,  4.447, 6.50,  3.268, 6.60,  2.342, 6.70,  1.614, 6.80,
                           1.055, 6.90,  0.658, 7.00,  0.424, 7.10,  0.354, 7.20,  0.420,
                           7.30,  0.566, 7.40,  0.744, 7.50,  0.926, 7.60,  1.102, 7.70,
                           1.267, 7.80,  1.421, 7.90,  1.566, 8.00,  1.702};

Real FeXXVLookupTable[] = {6.9, 4.755, 7.0, 2.865, 7.1, 1.601, 7.2, 0.842, 7.3, 0.453, 7.4, 0.269,
                           7.5, 0.180, 7.6, 0.139, 7.7, 0.132, 7.8, 0.160, 7.9, 0.227, 8.0, 0.336,
                           8.1, 0.487, 8.2, 0.671, 8.3, 0.879, 8.4, 1.101, 8.5, 1.328, 8.6, 1.557,
                           8.7, 1.787, 8.8, 2.015, 8.9, 2.242, 9.0, 2.469};

Real FeXXVILookupTable[] = {7.10, 4.891, 7.20, 3.523, 7.30, 2.620, 7.40, 1.964, 7.50, 1.458,
                            7.60, 1.061, 7.70, 0.757, 7.80, 0.540, 7.90, 0.407, 8.00, 0.350,
                            8.10, 0.355, 8.20, 0.405, 8.30, 0.482, 8.40, 0.574, 8.50, 0.675,
                            8.60, 0.780, 8.70, 0.891, 8.80, 0.999, 8.90, 1.105, 9.00, 1.208};

int ElementalTableSizes[6] = {
    sizeof(OVIILookupTable) / (2 * sizeof(Real)),   sizeof(OVIIILookupTable) / (2 * sizeof(Real)),
    sizeof(SiXIIILookupTable) / (2 * sizeof(Real)), sizeof(SiXIVLookupTable) / (2 * sizeof(Real)),
    sizeof(FeXXVLookupTable) / (2 * sizeof(Real)),  sizeof(FeXXVILookupTable) / (2 * sizeof(Real))};

/* Solar abundances ratio of O/H by number (first line),
   Si/H by number (second line), Fe/H by number (third line). */

Real ElementalBaseAbundance[7] = {8.53e-4, 8.53e-4, 3.58e-5, 3.58e-5, 3.23e-5, 3.23e-5, 8.53e-4};

// Compute the collisional/tabulated ion number density in proper cm^-3 from cell temperature
// (K) and baryon mass density across all grid cells (including ghost zones), writing output
// into caller-allocated elemental_density[size] for species Type 0-6 (0: OVII, 1: OVIII,
// 2: SiXIII, 3: SiXIV, 4: FeXXV, 5: FeXXVI, 6: tabulated oxygen).
//
// Physics and discretization: converts code mass density to hydrogen number density
// n_H = 0.76 * rho * DensityUnits / m_H, scales by solar number ratio ElementalBaseAbundance[Type]
// and local metallicity (MetalNum/DensNum if present, otherwise DefaultMetallicity = 0.3), and
// multiplies by the ionization fraction interpolated linearly in log10(T) for Type 0-5 (tables
// store -log10(fraction)) or bilinearly in (log10(n_H), log10(T)) for Type 6.
//
// Algorithm:
//   Step 1: Skip non-owning/empty grids, require host baryons, locate fields, and get CGS units.
//   Step 2: Select the 1D ion table (Type 0-5) or locally load fraction_data.out (Type 6).
//   Step 3: Loop over all grid cells, evaluate n_H and n_elem, and interpolate the ion fraction.
//
// Residency and invariants: runs serially on the owning MPI rank (ProcessorNumber ==
// MyProcessorNumber) after RequireOnHost(kBaryons, kReadOnly). Cells with rho <= 0 are left
// unmodified in elemental_density.
int grid::ComputeElementalDensity(Real *temperature, Real *elemental_density, int Type) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  }
  const Real DefaultMetallicity = 0.3;

  // Step 1: Skip non-owning/empty grids, locate Density/Metallicity, and fetch CGS units.

  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0)
    return SUCCESS;

  /* Compute the size of the fields. */

  int DensNum, i, size = 1;
  for (int dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* Find Density, if possible. */

  if ((DensNum = FindField(Density, FieldType, NumberOfBaryonFields)) < 0) {
    ENZO_FAIL("Cannot find density.\n");
  }

  /* Find metallicity field and set flag. */

  int MetallicityField = FALSE, MetalNum;
  if ((MetalNum = FindField(Metallicity, FieldType, NumberOfBaryonFields)) != -1)
    MetallicityField = TRUE;
  else
    MetalNum = 0;

  /* Find the temperature units if we are using comoving coordinates. */

  Real DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1, TemperatureUnits = 1;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  // Step 2: Select 1D ion lookup table (Type 0-5) or prepare 2D Type 6 oxygen table.

  const Real *table1d = NULL;
  int npts1d = 0;

  switch (Type) {
    case 0:
      table1d = OVIILookupTable;
      break;
    case 1:
      table1d = OVIIILookupTable;
      break;
    case 2:
      table1d = SiXIIILookupTable;
      break;
    case 3:
      table1d = SiXIVLookupTable;
      break;
    case 4:
      table1d = FeXXVLookupTable;
      break;
    case 5:
      table1d = FeXXVILookupTable;
      break;
    case 6:
      break; /* general Oxygen */
    default:
      ENZO_VFAIL("Unrecognized element type: {}\n", Type)
  }

  if (Type < 6) {
    npts1d = ElementalTableSizes[Type];
  } else {
    /* Local fallback if not preloaded collectively (e.g., standalone anyl). */

    if (Type6TableRead == FALSE) {
      const char filename[] = "fraction_data.out";
      enzo::print("reading {}\n", filename);
      std::string table_text;
      if (!enzo::read_text_file_local(filename, table_text)) {
        ENZO_VFAIL("Erroring opening {}.\n", filename)
      }
      ParseElementalDensityTable(table_text);
    }
  }

  // Step 3: Loop over all grid cells, compute nH (fh = 0.76), and interpolate ion fraction.

  Real fh = 0.76, ConvertToNumberDensity = DensityUnits / mh;
  Real nElement, nH, LogFraction, Metallicity, Fraction, deld = 0.0, delt = 0.0, logd, logt, dd, dt;
  int ilogd, ilogt;

  if (Type < 6) {
    delt = table1d[2] - table1d[0];
  } else {
    deld = (Type6TableDensity[1] - Type6TableDensity[0]);
    delt = (Type6TableTemperature[1] - Type6TableTemperature[0]);
  }

  for (i = 0; i < size; i++)

    if (BaryonField[DensNum][i] > 0) {
      /* Get metallicity for this cell. */

      if (MetallicityField)
        Metallicity = BaryonField[MetalNum][i] / BaryonField[DensNum][i];
      else
        Metallicity = DefaultMetallicity;

#define DONT_USE_DENSITY_DEPENDENT_METALLICITY
#ifdef USE_DENSITY_DEPENDENT_METALLICITY

      /* This is a fit to Cen & Ostriker metallicity function from simul. */

      Real baryonfraction = 0.1333;
      Metallicity = enzo::pow(10.0, 0.34 * log10(BaryonField[DensNum][i] / baryonfraction) - 1.62);

#endif /* USE_DENSITY_DEPENDENT_METALLICITY */

      /* Get elemental number density (of all ionization states). */

      nH = fh * BaryonField[DensNum][i] * ConvertToNumberDensity;
      nElement = nH * ElementalBaseAbundance[Type] * Metallicity;

      /* Convert log(temperature.) into an integer in the table */

      logt = log10(enzo::max(temperature[i], 1));

      if (Type == 6) {
        logt = enzo::min(enzo::max(logt, Type6TableTemperature[0]),
                         Type6TableTemperature[Type6TableSize[1] - 1]);

        ilogt = int((logt - Type6TableTemperature[0]) / delt);
        ilogt = enzo::max(int(0), enzo::min(ilogt, Type6TableSize[1] - 2));

        dt = (logt - Type6TableTemperature[ilogt]) / delt;

        /* Convert log(densit) into an integer in the table */

        logd = log10(enzo::max(nH, tiny_number));
        logd = enzo::min(enzo::max(logd, Type6TableDensity[0]),
                         Type6TableDensity[Type6TableSize[0] - 1]);

        ilogd = int((logd - Type6TableDensity[0]) / deld);
        ilogd = enzo::max(int(0), enzo::min(ilogd, Type6TableSize[0] - 2));

        dd = (logd - Type6TableDensity[ilogd]) / deld;

        /* Lookup in 2-dimensional table (linear fraction). */

        Fraction = Type6LookupTable[ilogt * Type6TableSize[0] + ilogd] * (1.0 - dd) * (1.0 - dt) +
                   Type6LookupTable[ilogt * Type6TableSize[0] + ilogd + 1] * dd * (1.0 - dt) +
                   Type6LookupTable[(ilogt + 1) * Type6TableSize[0] + ilogd] * (1.0 - dd) * dt +
                   Type6LookupTable[(ilogt + 1) * Type6TableSize[0] + ilogd + 1] * dd * dt;

      } else {
        /* Lookup in 1-dimensional interleaved (logT, -logFrac) table. */

        logt = enzo::min(enzo::max(logt, table1d[0]), table1d[2 * (npts1d - 1)]);

        ilogt = int((logt - table1d[0]) / delt);
        ilogt = enzo::max(int(0), enzo::min(ilogt, npts1d - 2));

        dt = (logt - table1d[2 * ilogt]) / delt;

        LogFraction = table1d[2 * ilogt + 1] * (1.0 - dt) + table1d[2 * (ilogt + 1) + 1] * dt;

        Fraction = enzo::pow(10, -LogFraction);
      }

      /* Set density based on fraction. */

      elemental_density[i] = nElement * Fraction;

    }  // end: loop over grid

  return SUCCESS;
}
