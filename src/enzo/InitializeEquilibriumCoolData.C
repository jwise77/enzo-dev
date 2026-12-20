/***********************************************************************
/
/  INITIALIZE THE EQUILIBRIUM COOL RATES
/
/  written by: Greg Bryan
/  date:       March, 1997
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

/* function prototypes */

Eint InitializeEquilibriumCoolData(FLOAT Time) {
  /* Declarations. */

  FLOAT a = 1, dadt;
  Real temp = 0.0, dummy = 0.0;

  /* Set relevant CoolData parameters. */

  CoolData.HydrogenFractionByMass = 0.76;

  /* Open input file for data. */

  if (RadiativeCoolingModel == 1) {
    std::string table_text;
    if (!enzo::read_text_file_rank0_bcast("cool_rates.in", table_text)) {
      ENZO_FAIL("Error opening cool_rates.in\n");
    }

    /* Read rate data, skipping over comments (count first). */

    enzo::MemoryLineReader reader(table_text);
    Eint index = 0;
    char line[MAX_LINE_LENGTH];
    CoolData.NumberOfTemperatureBins = 0;
    while (reader.getline(line, MAX_LINE_LENGTH))
      if (line[0] != '#')
        CoolData.NumberOfTemperatureBins++;
    CoolData.EquilibriumRate = new Real[CoolData.NumberOfTemperatureBins];
    reader.rewind();
    while (reader.getline(line, MAX_LINE_LENGTH))
      if (line[0] != '#')
        if (enzo::scan_values(line, temp, dummy, CoolData.EquilibriumRate[index]) == 3) {
          CoolData.EquilibriumRate[index] = enzo::pow(10, CoolData.EquilibriumRate[index]);
          if (index == 0)
            CoolData.TemperatureStart = enzo::pow(10, temp);
          index++;
        }
    if (index <= 0) {
      ENZO_FAIL("InitializeEquilibriumCoolData: no valid rows found in cool_rates.in\n");
    }
    CoolData.NumberOfTemperatureBins = index;
    CoolData.TemperatureEnd = enzo::pow(10, temp);

    if (debug) {
      enzo::print("InitializeEqCoolData: NumberOfTemperatureBins = {}\n",
                  CoolData.NumberOfTemperatureBins);
      enzo::print("InitializeEqCoolData: TemperatureStart = {:g}\n", CoolData.TemperatureStart);
      enzo::print("InitializeEqCoolData: TemperatureEnd = {:g}\n", CoolData.TemperatureEnd);
    }

    /* If using cosmology, compute the expansion factor and get units. */

    Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1,
         aUnits = 1;

    if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                 Time) == FAIL) {
      ENZO_FAIL("Error in GetUnits.\n");
    }

    if (ComovingCoordinates) {
      if (CosmologyComputeExpansionFactor(Time, &a, &dadt) == FAIL) {
        ENZO_FAIL("Error in CosmologyComputeExpansionFactors.\n");
      }

      aUnits = 1.0 / (1.0 + InitialRedshift);
    }

    /* Get conversion units */

    /* t/x/dbase1 is the number (z dependant) that converts from the
       dimensionless code units to physical units.  Also, in the
       code aye = 1 at z=zinit, so to convert the usual a (=1 at z=0)
       to a' (written in the code as aye), we use a = a'*[a]  */

    /* Set the dimension of the cooling coefficients (including constants)
     (this equation has a rho because e is the specific energy, not
      energy/unit volume).
       delta(e)  = L     * n1        * n2        * dt     / dens   / a^3
       [e]       = L     * [dens]/mh * [dens]/mh * [time] / [dens] / [a]^3
       delta(e') = L'    * n1'       * n2'       * dt'    / dens'  / a'^3 [']
     so L = [L] * L' where [L] = [e] * mh**2 * [a]^3 / ([dens] * [time]) [']
       but [e] = ([a]*[x])**2 / [time]**2 and ([a] = 1 / (1 + zri) )
      [L] = ([a]**5 * [x]**2 * mh**2) / ([dens] * [time]**3)  */

    double tbase1 = TimeUnits;
    double xbase1 = LengthUnits / (a * aUnits);
    double dbase1 = DensityUnits * enzo::pow(a * aUnits, 3);
    double CoolUnit = (enzo::pow(aUnits, 5) * enzo::pow(xbase1, 2) * enzo::pow(mh, 2)) /
                      (enzo::pow(tbase1, 3) * dbase1);
    for (index = 0; index < CoolData.NumberOfTemperatureBins; index++)
      CoolData.EquilibriumRate[index] /= CoolUnit;

    /*  Photoelectric heating by UV-irradiated dust (Wolfire 1995)
      Default is 8.5e-26 for epsilon=0.05, G_0=1.7 (rate in erg s^-1 cm^-3) 
      The extra factor of dbase1/mh is taken out when used in cool1d.F */

    CoolData.gammah = PhotoelectricHeatingRate / CoolUnit;

    /* Output cooling rate in code units. */

    if (MyProcessorNumber == ROOT_PROCESSOR) {
      FILE *fptr = fopen("cool_rates.out", "w");
      if (fptr == NULL) {
        ENZO_FAIL("InitializeEquilibriumCoolData: cannot open cool_rates.out for writing.");
      }
      const Real inv_bins = (CoolData.NumberOfTemperatureBins > 1)
                                ? Real(1.0) / Real(CoolData.NumberOfTemperatureBins - 1)
                                : Real(0.0);
      for (index = 0; index < CoolData.NumberOfTemperatureBins; index++)
        enzo::print(fptr, "{:g} {:g}\n",
                    log10(CoolData.TemperatureStart) +
                        (log10(CoolData.TemperatureEnd) - log10(CoolData.TemperatureStart)) *
                            Real(index) * inv_bins,
                    CoolData.EquilibriumRate[index]);
      fclose(fptr);
    }  // end rootgrid if

  } else if (RadiativeCoolingModel == 3) {
    CoolData.NumberOfTemperatureBins = 2;
    CoolData.EquilibriumRate = new Real[CoolData.NumberOfTemperatureBins];
    CoolData.TemperatureEnd = 1e4;
    CoolData.TemperatureStart = 18;
  }

  return SUCCESS;
}
