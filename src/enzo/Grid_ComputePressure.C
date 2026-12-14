/***********************************************************************
/
/  GRID CLASS (COMPUTE THE PRESSURE FIELD AT THE GIVEN TIME)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/
************************************************************************/

// Compute the pressure at the requested time.  The pressure here is
//   just the ideal-gas equation-of-state.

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
#include "hydro_rk/EOS.h"

/* function prototypes */

Eint grid::ComputePressure(FLOAT time, Real *pressure, Real MinimumSupportEnergyCoefficient,
                           Eint IncludeCRs) {
  /* declarations */

  Real density, gas_energy, total_energy = 0, min_pressure;
  Real velocity1, velocity2 = 0, velocity3 = 0;
  Eint i, size = 1;

  /* Error Check */

  if (time < OldTime || time > Time) {
    ENZO_FAIL("requested time is outside available range.\n");
  }

  /* Compute interpolation coefficients. */

  Real coef, coefold;
  if (Time - OldTime > 0)
    coef = (time - OldTime) / (Time - OldTime);
  else
    coef = 1;

  coefold = 1 - coef;

  /* Compute the size of the grid. */

  for (Eint dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* Find fields: density, total energy, velocity1-3, magnetic fields, cosmic rays. */
  Eint DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
  Eint B1Num = 0, B2Num = 0, B3Num = 0, PhiNum = 0, CRNum = 0;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num, PhiNum, CRNum) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }

  const bool is_mhd =
      (UseMHD != 0) || (UseMHDCT != 0) || (HydroMethod == MHD_RK) || (HydroMethod == MHD_Li);
  const bool is_barotropic_eos = (EOSType >= 1 && EOSType <= 5) || (EOSType == 7);

  /* If using Zeus_Hydro, then TotalEnergy is really GasEnergy so don't
     subtract the kinetic energy term. */

  Real OneHalf = 0.5;
  if (HydroMethod == Zeus_Hydro)
    OneHalf = 0.0;

  /* Loop over the grid, compute the thermal energy, then the pressure,
     the timestep and finally the implied timestep. */

  /* special loop for no interpolate. */

  if (time == Time)

    for (i = 0; i < size; i++) {
      if (EquationOfState == 1) {
        pressure[i] = IsothermalSoundSpeed * IsothermalSoundSpeed * BaryonField[DensNum][i];
      } else {
        if (EquationOfState == 0)
          total_energy = BaryonField[TENum][i];
        density = BaryonField[DensNum][i];
        velocity1 = BaryonField[Vel1Num][i];
        if (MaxVelocityIndex > 1)
          velocity2 = BaryonField[Vel2Num][i];
        if (MaxVelocityIndex > 2)
          velocity3 = BaryonField[Vel3Num][i];

        if (is_barotropic_eos) {
          /* If using barotropic/polytropic EOS, calculate pressure directly from density */
          Real e = 0.0, h = 0.0, cs = 0.0, dpdrho = 0.0, dpde = 0.0;
          EOS(pressure[i], density, e, h, cs, dpdrho, dpde, EOSType, 0, time);
        } else {
          if (DualEnergyFormalism == 0) {
            /* gas energy = E - 1/2 v^2 - 1/2 B^2 / rho. */
            gas_energy = total_energy - OneHalf * (velocity1 * velocity1 + velocity2 * velocity2 +
                                                   velocity3 * velocity3);

            if (is_mhd && HydroMethod != Zeus_Hydro) {
              Real B2 = BaryonField[B1Num][i] * BaryonField[B1Num][i] +
                        BaryonField[B2Num][i] * BaryonField[B2Num][i] +
                        BaryonField[B3Num][i] * BaryonField[B3Num][i];
              gas_energy -= OneHalf * B2 / density;
            }
          } else {
            gas_energy = BaryonField[GENum][i];
          }

          if (EOSType == 6) {
            Real h = 0.0, cs = 0.0, dpdrho = 0.0, dpde = 0.0;
            EOS(pressure[i], density, gas_energy, h, cs, dpdrho, dpde, EOSType, 2, time);
          } else {
            pressure[i] = (Gamma - 1.0) * density * gas_energy;
          }

          if (!(pressure[i] >= tiny_number))
            pressure[i] = tiny_number;

          min_pressure = MinimumSupportEnergyCoefficient * (Gamma - 1.0) * density * density;

          if (!(pressure[i] >= min_pressure))
            pressure[i] = min_pressure;
        }

      }  //EquationOfState == 0

    }  // end of loop

  else

    /* general case: */

    for (i = 0; i < size; i++) {
      if (EquationOfState == 1) {
        pressure[i] = coef * BaryonField[DensNum][i] + coefold * OldBaryonField[DensNum][i];
        pressure[i] *= IsothermalSoundSpeed * IsothermalSoundSpeed;

      } else {
        total_energy = coef * BaryonField[TENum][i] + coefold * OldBaryonField[TENum][i];
        density = coef * BaryonField[DensNum][i] + coefold * OldBaryonField[DensNum][i];
        velocity1 = coef * BaryonField[Vel1Num][i] + coefold * OldBaryonField[Vel1Num][i];
        if (MaxVelocityIndex > 1)
          velocity2 = coef * BaryonField[Vel2Num][i] + coefold * OldBaryonField[Vel2Num][i];
        if (MaxVelocityIndex > 2)
          velocity3 = coef * BaryonField[Vel3Num][i] + coefold * OldBaryonField[Vel3Num][i];

        if (is_barotropic_eos) {
          /* If using barotropic/polytropic EOS, calculate pressure directly from density */
          Real e = 0.0, h = 0.0, cs = 0.0, dpdrho = 0.0, dpde = 0.0;
          EOS(pressure[i], density, e, h, cs, dpdrho, dpde, EOSType, 0, time);
        } else {
          /* gas energy = E - 1/2 v^2 - 1/2 B^2 / rho. */
          if (DualEnergyFormalism == 0) {
            Real kineticE =
                OneHalf * (velocity1 * velocity1 + velocity2 * velocity2 + velocity3 * velocity3);
            gas_energy = total_energy - kineticE;

            if (is_mhd && HydroMethod != Zeus_Hydro) {
              const Real bx =
                  (OldBaryonField[B1Num] != NULL)
                      ? (coef * BaryonField[B1Num][i] + coefold * OldBaryonField[B1Num][i])
                      : BaryonField[B1Num][i];
              const Real by =
                  (OldBaryonField[B2Num] != NULL)
                      ? (coef * BaryonField[B2Num][i] + coefold * OldBaryonField[B2Num][i])
                      : BaryonField[B2Num][i];
              const Real bz =
                  (OldBaryonField[B3Num] != NULL)
                      ? (coef * BaryonField[B3Num][i] + coefold * OldBaryonField[B3Num][i])
                      : BaryonField[B3Num][i];
              Real B2 = bx * bx + by * by + bz * bz;
              gas_energy -= OneHalf * B2 / density;
            }
          } else {
            gas_energy = coef * BaryonField[GENum][i] + coefold * OldBaryonField[GENum][i];
          }

          if (EOSType == 6) {
            Real h = 0.0, cs = 0.0, dpdrho = 0.0, dpde = 0.0;
            EOS(pressure[i], density, gas_energy, h, cs, dpdrho, dpde, EOSType, 2, time);
          } else {
            pressure[i] = (Gamma - 1.0) * density * gas_energy;
          }

          if (!(pressure[i] >= tiny_number))
            pressure[i] = tiny_number;

          min_pressure = MinimumSupportEnergyCoefficient * (Gamma - 1.0) * density * density;

          if (!(pressure[i] >= min_pressure))
            pressure[i] = min_pressure;
        }
      }  //EquationOfState == 0

    } /* end of loop over cells */

  /* Correct for Gamma from H2. */

  if (MultiSpecies > 1) {
    Real TemperatureUnits = 1, number_density, nH2, GammaH2Inverse,
         GammaInverse = 1.0 / (Gamma - 1.0), x, Gamma1, temp;
    Real DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1;

    /* Find Multi-species fields. */

    Eint DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
        HDINum;
    if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                              H2IINum, DINum, DIINum, HDINum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
    }

    /* Find the temperature units. */

    if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                 Time) == FAIL) {
      ENZO_FAIL("Error in GetUnits.\n");
    }

    for (i = 0; i < size; i++) {
      number_density =
          0.25 * (BaryonField[HeINum][i] + BaryonField[HeIINum][i] + BaryonField[HeIIINum][i]) +
          BaryonField[HINum][i] + BaryonField[HIINum][i] + BaryonField[DeNum][i];

      nH2 = 0.5 * (BaryonField[H2INum][i] + BaryonField[H2IINum][i]);

      /* First, approximate temperature. */

      if (number_density == 0)
        number_density = tiny_number;
      temp = enzo::max(TemperatureUnits * pressure[i] / (number_density + nH2), 1);

      /* Only do full computation if there is a reasonable amount of H2.
	 The second term in GammaH2Inverse accounts for the vibrational
	 degrees of freedom. */

      GammaH2Inverse = 0.5 * 5.0;
      if (nH2 / number_density > 1e-3) {
        x = 6100.0 / temp;
        if (x < 10.0)
          GammaH2Inverse = 0.5 * (5 + 2.0 * x * x * exp(x) / enzo::pow(exp(x) - 1.0, 2));
      }

      Gamma1 =
          1.0 + (nH2 + number_density) / (nH2 * GammaH2Inverse + number_density * GammaInverse);

      /* Correct pressure with improved Gamma. */

      pressure[i] *= (Gamma1 - 1.0) / (Gamma - 1.0);

    }  // end: loop over i

  }  // end: if (MultiSpecies > 1)

  /* To emulate the opacity limit in turbulent star formation 
     simulations */

  Real Gamma1 = Gamma;
  if ((ProblemType == 60 || ProblemType == 61) && SelfGravity == 1)

    for (i = 0; i < size; i++) {
      Gamma1 = enzo::min(Gamma + (log10(BaryonField[DensNum][i]) - 8.0) * 0.3999 / 2.5, 1.4);
      pressure[i] *= (Gamma1 - 1.0) / (Gamma - 1.0);
    }

  /* If cosmic rays present, add pressure contribution */
  if (CRModel && IncludeCRs) {
    Real crDensity;
    for (i = 0; i < size; i++) {
      crDensity = BaryonField[CRNum][i];
      pressure[i] += enzo::max((CRgamma - 1.0) * crDensity, 0.0);
    }  // end for
  }  // end CRModel if

  return SUCCESS;
}
