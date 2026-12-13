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
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "hydro_rk/EOS.h"

/* function prototypes */

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

Eint grid::ComputePressure(FLOAT time, Real *pressure, Real MinimumSupportEnergyCoefficient,
                           Eint IncludeCRs) {
  /* declarations */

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

  /* Find fields: density, total energy, velocity1-3. */
  Eint DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num, B3Num, CRNum;
  if (CRModel) {
    if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, CRNum) ==
        FAIL) {
      ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
    }
  } else {
    if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                         B2Num, B3Num) == FAIL) {
      ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
    }
  }

  /* If using Zeus_Hydro, then TotalEnergy is really GasEnergy so don't
     subtract the kinetic energy term. */

  Real OneHalf = 0.5;
  if (HydroMethod == Zeus_Hydro)
    OneHalf = 0.0;

  /* Loop over the grid, compute the thermal energy, then the pressure,
     the timestep and finally the implied timestep. */

  /* special loop for no interpolate. */

  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();

  if (time == Time) {
#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && size >= 4096 && EOSType == 0) num_threads(inner_nt) \
    schedule(static)
#endif
    for (Eint ci = 0; ci < size; ci++) {
      if (EquationOfState == 1) {
        pressure[ci] = IsothermalSoundSpeed * IsothermalSoundSpeed * BaryonField[DensNum][ci];
      } else {
        Real l_total_energy = (EquationOfState == 0) ? BaryonField[TENum][ci] : Real(0);
        Real l_density = BaryonField[DensNum][ci];
        Real l_v1 = BaryonField[Vel1Num][ci];
        Real l_v2 = (MaxVelocityIndex > 1) ? BaryonField[Vel2Num][ci] : Real(0);
        Real l_v3 = (MaxVelocityIndex > 2) ? BaryonField[Vel3Num][ci] : Real(0);

        if (EOSType > 0) {
          /* If using polytropic EOS, calculate pressure directly from density */

          Real e, h, cs, dpdrho, dpde;
          EOS(pressure[ci], l_density, e, h, cs, dpdrho, dpde, EOSType, 0);

          /* also reset energy */
          Real kineticE = OneHalf * (l_v1 * l_v1 + l_v2 * l_v2 + l_v3 * l_v3);
          BaryonField[TENum][ci] = e + kineticE;

          if (HydroMethod == MHD_RK || UseMHDCT) {
            Real B2 = pow(BaryonField[B1Num][ci], 2) + pow(BaryonField[B2Num][ci], 2) +
                      pow(BaryonField[B3Num][ci], 2);
            BaryonField[TENum][ci] += OneHalf * B2 / l_density;
          }

        } else {
          Real l_gas_energy;
          if (DualEnergyFormalism == 0) {
            /* gas energy = E - 1/2 v^2. */
            l_gas_energy = l_total_energy - OneHalf * (l_v1 * l_v1 + l_v2 * l_v2 + l_v3 * l_v3);

            if (UseMHD) {
              Real B2 = pow(BaryonField[B1Num][ci], 2) + pow(BaryonField[B2Num][ci], 2) +
                        pow(BaryonField[B3Num][ci], 2);
              l_gas_energy -= OneHalf * B2 / l_density;
            }
          } else {
            l_gas_energy = BaryonField[GENum][ci];
          }

          Real l_p = (Gamma - 1.0) * l_density * l_gas_energy;
          if (l_p < tiny_number)
            l_p = tiny_number;

          Real l_min_p = MinimumSupportEnergyCoefficient * (Gamma - 1.0) * l_density * l_density;
          if (l_p < l_min_p)
            l_p = l_min_p;
          pressure[ci] = l_p;
        }

      }  //EquationOfState == 0

    }  // end of loop
  } else {
    /* general case: */

#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && size >= 4096 && EOSType == 0) num_threads(inner_nt) \
    schedule(static)
#endif
    for (Eint ci = 0; ci < size; ci++) {
      if (EquationOfState == 1) {
        pressure[ci] = coef * BaryonField[DensNum][ci] + coefold * OldBaryonField[DensNum][ci];
        pressure[ci] *= IsothermalSoundSpeed * IsothermalSoundSpeed;

      } else {
        Real l_total_energy = coef * BaryonField[TENum][ci] + coefold * OldBaryonField[TENum][ci];
        Real l_density = coef * BaryonField[DensNum][ci] + coefold * OldBaryonField[DensNum][ci];
        Real l_v1 = coef * BaryonField[Vel1Num][ci] + coefold * OldBaryonField[Vel1Num][ci];
        Real l_v2 = (MaxVelocityIndex > 1)
                        ? (coef * BaryonField[Vel2Num][ci] + coefold * OldBaryonField[Vel2Num][ci])
                        : Real(0);
        Real l_v3 = (MaxVelocityIndex > 2)
                        ? (coef * BaryonField[Vel3Num][ci] + coefold * OldBaryonField[Vel3Num][ci])
                        : Real(0);

        if (EOSType > 0) {
          /* If using polytropic EOS, calculate pressure directly from density */
          Real e, h, cs, dpdrho, dpde;
          EOS(pressure[ci], l_density, e, h, cs, dpdrho, dpde, EOSType, 0);

          /* also reset energy */
          Real kineticE = OneHalf * (l_v1 * l_v1 + l_v2 * l_v2 + l_v3 * l_v3);
          BaryonField[TENum][ci] = e + kineticE;

          if (HydroMethod == MHD_RK || UseMHDCT) {
            Real B2 = pow(BaryonField[B1Num][ci], 2) + pow(BaryonField[B2Num][ci], 2) +
                      pow(BaryonField[B3Num][ci], 2);
            BaryonField[TENum][ci] += OneHalf * B2 / l_density;
          }

        } else {
          /* gas energy = E - 1/2 v^2. */
          Real l_gas_energy;
          if (DualEnergyFormalism == 0) {
            Real kineticE = OneHalf * (l_v1 * l_v1 + l_v2 * l_v2 + l_v3 * l_v3);
            l_gas_energy = l_total_energy - kineticE;

            if (HydroMethod == MHD_RK || UseMHDCT) {
              Real B2 = pow(BaryonField[B1Num][ci], 2) + pow(BaryonField[B2Num][ci], 2) +
                        pow(BaryonField[B3Num][ci], 2);
              l_gas_energy -= OneHalf * B2 / l_density;
            }
          } else {
            l_gas_energy = coef * BaryonField[GENum][ci] + coefold * OldBaryonField[GENum][ci];
          }

          Real l_p = (Gamma - 1.0) * l_density * l_gas_energy;
          if (l_p < tiny_number)
            l_p = tiny_number;

          Real l_min_p = MinimumSupportEnergyCoefficient * (Gamma - 1.0) * l_density * l_density;
          if (l_p < l_min_p)
            l_p = l_min_p;
          pressure[ci] = l_p;
        }
      }  //EquationOfState == 0

    } /* end of loop over cells */
  }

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
