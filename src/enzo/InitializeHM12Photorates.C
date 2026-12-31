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
#include "phys_constants.h"

/* Load UV background photoionization and photoheating rates from
   HM12PhotoratesFile (default hm12_photorates.dat) via rank-0 broadcast,
   validate strict ascending redshift order and non-negative rates in FP64,
   convert heating rates from eV/s to log10(erg/s) and ionization rates to
   log10(s^-1) with a finite -99 floor for FP32 safety, and populate
   RateData.HM12*. */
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

  // Parse all columns in FP64 and clamp log10 at -99 so floored or zero
  // rates stay finite even under 32-bit Real (ENZO_PRECISION=32).
  auto safe_log10 = [](double v) noexcept -> Real {
    constexpr double kMinLog10Rate = -99.0;
    return static_cast<Real>((v > 0.0) ? std::max(kMinLog10Rate, std::log10(v)) : kMinLog10Rate);
  };

  enzo::MemoryLineReader reader(table_text);
  char line[MAX_LINE_LENGTH];
  std::vector<Real> z_vals;
  std::vector<Real> gh1_vals;
  std::vector<Real> ghh1_vals;
  std::vector<Real> ghe1_vals;
  std::vector<Real> ghhe1_vals;
  std::vector<Real> ghe2_vals;
  std::vector<Real> ghhe2_vals;
  std::vector<Real> comp_vals;

  int line_no = 0;
  double prev_z = 0.0;
  while (reader.getline(line, MAX_LINE_LENGTH)) {
    ++line_no;
    const char *p = enzo::detail::skip_ws(line);
    if (*p == '\0' || *p == '\n' || *p == '\r' || *p == '#') {
      continue;
    }
    double z_in = 0.0;
    double gh1 = 0.0;
    double ghh1 = 0.0;
    double ghe1 = 0.0;
    double ghhe1 = 0.0;
    double ghe2 = 0.0;
    double ghhe2 = 0.0;
    double comp = 0.0;
    if (enzo::scan_values(p, z_in, gh1, ghh1, ghe1, ghhe1, ghe2, ghhe2, comp) != 8 ||
        !std::isfinite(z_in)) {
      ENZO_VFAIL("InitializeHM12Photorates: malformed row at {}:{}:\n{}", hm12_filename, line_no,
                 line);
    }
    if (!(gh1 >= 0.0 && ghh1 >= 0.0 && ghe1 >= 0.0 && ghhe1 >= 0.0 && ghe2 >= 0.0 && ghhe2 >= 0.0 &&
          comp >= 0.0)) {
      ENZO_VFAIL("InitializeHM12Photorates: negative rate at {}:{}\n", hm12_filename, line_no);
    }
    if (!z_vals.empty() && !(z_in > prev_z)) {
      ENZO_VFAIL(
          "InitializeHM12Photorates: redshifts in {} must be strictly ascending "
          "(z[{}] = {:e}, z[{}] = {:e})\n",
          hm12_filename, z_vals.size() - 1, prev_z, z_vals.size(), z_in);
    }
    prev_z = z_in;
    z_vals.push_back(static_cast<Real>(z_in));
    gh1_vals.push_back(safe_log10(gh1));
    ghh1_vals.push_back(safe_log10(ghh1 * erg_eV));
    ghe1_vals.push_back(safe_log10(ghe1));
    ghhe1_vals.push_back(safe_log10(ghhe1 * erg_eV));
    ghe2_vals.push_back(safe_log10(ghe2));
    ghhe2_vals.push_back(safe_log10(ghhe2 * erg_eV));
    comp_vals.push_back(safe_log10(comp * erg_eV));
  }

  // Record exact parsed bin count and redshift range bounds.
  if (z_vals.empty()) {
    ENZO_VFAIL("InitializeHM12Photorates: no valid redshift bins found in {}\n", hm12_filename);
  }

  delete[] RateData.HM12Redshifts;
  delete[] RateData.HM12GH1;
  delete[] RateData.HM12GHe1;
  delete[] RateData.HM12GHe2;
  delete[] RateData.HM12GhH1;
  delete[] RateData.HM12GhHe1;
  delete[] RateData.HM12GhHe2;
  delete[] RateData.HM12Compton;

  const int nbins = static_cast<int>(z_vals.size());
  RateData.HM12NumberOfRedshiftBins = nbins;
  RateData.HM12Redshifts = new Real[nbins];
  RateData.HM12GH1 = new Real[nbins];
  RateData.HM12GHe1 = new Real[nbins];
  RateData.HM12GHe2 = new Real[nbins];
  RateData.HM12GhH1 = new Real[nbins];
  RateData.HM12GhHe1 = new Real[nbins];
  RateData.HM12GhHe2 = new Real[nbins];
  RateData.HM12Compton = new Real[nbins];
  for (int i = 0; i < nbins; ++i) {
    const std::size_t idx = static_cast<std::size_t>(i);
    RateData.HM12Redshifts[i] = z_vals[idx];
    RateData.HM12GH1[i] = gh1_vals[idx];
    RateData.HM12GhH1[i] = ghh1_vals[idx];
    RateData.HM12GHe1[i] = ghe1_vals[idx];
    RateData.HM12GhHe1[i] = ghhe1_vals[idx];
    RateData.HM12GHe2[i] = ghe2_vals[idx];
    RateData.HM12GhHe2[i] = ghhe2_vals[idx];
    RateData.HM12Compton[i] = comp_vals[idx];
  }
  RateData.HM12RedshiftLo = RateData.HM12Redshifts[0];
  RateData.HM12RedshiftHi = RateData.HM12Redshifts[nbins - 1];

  if (debug) {
    enzo::print("InitializeHM12Photorates: HM12NumberOfRedshiftBins = {}\n",
                RateData.HM12NumberOfRedshiftBins);
    enzo::print("InitializeHM12Photorates: HM12RedshiftLo = {:e}\n", RateData.HM12RedshiftLo);
    enzo::print("InitializeHM12Photorates: HM12RedshiftHi = {:e}\n", RateData.HM12RedshiftHi);
  }

  return SUCCESS;
}
