/***********************************************************************
/
/  CALCULATE MASS ACCRETION ONTO STAR PARTICLE
/
/  written by: John Wise
/  date:       March, 2009
/  modified1: Ji-hoon Kim
/             July, 2009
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
#include "Star.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"
#include "EnzoScratchPool.h"

// Computes instantaneous accretion rate (`mdot` [Msun/s]) and Bondi radius (`BondiRadius` [code
// length]) for `BlackHole` and `MBH` star particles, returning the host cell code density in
// `density` and storing one accretion sample at `OldTime` (or `Time - dtFixed` if non-positive).
//
// Governing Physics & Modes:
// - Bondi-Hoyle-Lyttleton baseline: `mdot = 4 pi G^2 M^2 rho / (c_s^2 + v_rel^2)^(3/2)` and
//   `R_B = 2 G M / (c_s^2 + v_rel^2)` with optional `MBHAccretingMassRatio` or analytic
//   `min((dx / R_B)^1.5, 1)` resolution correction (Wang et al. 2009).
// - `MBHAccretion` selects: 2/12 fixed T & `v_rel=0`; 3/13 fixed rate; 4/14 `v_rel=0`;
//   5/15 Krumholz et al. (2006) Eq. (3) vorticity suppression; 6/16 DeBuhr et al. (2010) Eq. (6)
//   alpha-disk; 7/17 Cen (2011) 27-cell angular-momentum alpha-disk; 8/18 `-rho A div(v)`.
// - Caps `mdot` at the Eddington rate using `max(MBHFeedbackRadiativeEfficiency, 0.1)` unless
//   `MBHAccretion >= 10` or `BONDI_ACCRETION_CORRECT_NUMERICAL` is selected.
//
// Algorithm Steps:
//   Step 1: Check ownership, fetch host baryons/units/species, and compute cell temperature.
//   Step 2: Evaluate `BlackHole` Bondi-Hoyle accretion rate and store sample.
//   Step 3: Evaluate `MBH` accretion rate with mode-specific corrections/alternatives.
//   Step 4: Apply Eddington cap, floor/NaN guards, and commit accretion sample.
//
// MPI / OpenMP / GPU Residency & Invariants:
// - Host-only read (`RequireOnHost` on `kBaryons`); no MPI collectives (skips remote ranks).
// - Temporary temperature array is allocated from thread-local `enzo::ScratchScope`.
int Star::CalculateMassAccretion(Real &BondiRadius, Real &density) {
  if ((this->type != BlackHole && this->type != MBH) || (this->CurrentGrid == NULL))
    return SUCCESS;

  if (this->type == MBH && MBHAccretion == 0)
    return SUCCESS;

  if (CurrentGrid->ReturnProcessorNumber() != MyProcessorNumber)
    return SUCCESS;

  // Step 1: Ensure host baryon residency, evaluate units at step start, and locate host cell.
  CurrentGrid->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);

  const int AccretionType = LOCAL_ACCRETION;
  FLOAT time = CurrentGrid->OldTime;

  if (time <= 0)
    time = CurrentGrid->Time - CurrentGrid->dtFixed;

  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, time);

  int DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;
  int DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
      HDINum;

  /* Find fields: density, total energy, velocity1-3. */

  if (CurrentGrid->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) ==
      FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }

  /* Find Multi-species fields. */

  if (MultiSpecies)
    if (CurrentGrid->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum,
                                           H2INum, H2IINum, DINum, DIINum, HDINum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
    }

  int igrid[MAX_DIMENSION], dim, index, size = 1;
  Real c_s, mu, number_density, old_mass, mdot;
  Real mdot_original = 0.0, mdot_Edd;
  Real *temperature, v_rel;

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    size *= CurrentGrid->GridDimension[dim];
    if (dim < CurrentGrid->GridRank) {
      const int raw_idx =
          (int)((pos[dim] - CurrentGrid->GridLeftEdge[dim]) / CurrentGrid->CellWidth[dim][0]);
      const int max_idx = CurrentGrid->GridEndIndex[dim] - CurrentGrid->GridStartIndex[dim];
      igrid[dim] = enzo::max(int(0), enzo::min(raw_idx, max_idx));
    } else {
      igrid[dim] = 0;
    }
  }

  enzo::ScratchScope temp_scratch;
  temperature = temp_scratch.alloc<Real>(static_cast<std::size_t>(size));
  if (CurrentGrid->ComputeTemperatureField(temperature) == FAIL) {
    ENZO_FAIL("Error in ComputeTemperatureField.\n");
  }

  /* Reset the accretion rate (DeltaMass) */

  this->ResetAccretion();

  // Step 2: Evaluate Bondi-Hoyle-Lyttleton accretion for non-MBH BlackHole particles.
  if (AccretionType == LOCAL_ACCRETION && this->type != MBH) {
    // Calculate gas density inside cell
    index = ((igrid[2] + CurrentGrid->GridStartIndex[2]) * CurrentGrid->GridDimension[1] +
             igrid[1] + CurrentGrid->GridStartIndex[1]) *
                CurrentGrid->GridDimension[0] +
            igrid[0] + CurrentGrid->GridStartIndex[0];
    density = CurrentGrid->BaryonField[DensNum][index];
    if (MultiSpecies == 0) {
      number_density = density * DensityUnits / (Mu * mh);
      mu = Mu;
    } else {
      number_density =
          CurrentGrid->BaryonField[HINum][index] + CurrentGrid->BaryonField[HIINum][index] +
          CurrentGrid->BaryonField[DeNum][index] +
          0.25 *
              (CurrentGrid->BaryonField[HeINum][index] + CurrentGrid->BaryonField[HeIINum][index] +
               CurrentGrid->BaryonField[HeIIINum][index]);
      if (MultiSpecies > 1)
        number_density += CurrentGrid->BaryonField[HMNum][index] +
                          0.5 * (CurrentGrid->BaryonField[H2INum][index] +
                                 CurrentGrid->BaryonField[H2IINum][index]);
      mu = (number_density > 0.0) ? (density / number_density) : Mu;
    }

    c_s = sqrt(Gamma * kboltz * temperature[index] / (mu * mh));
    old_mass = (Real)(this->Mass);

    // Calculate gas relative velocity (cm/s)
    const int vel_nums[3] = {Vel1Num, Vel2Num, Vel3Num};
    v_rel = 0.0;
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      if (dim < CurrentGrid->GridRank && vel_nums[dim] >= 0) {
        delta_vel[dim] = vel[dim] - CurrentGrid->BaryonField[vel_nums[dim]][index];
      } else {
        delta_vel[dim] = vel[dim];
      }
      v_rel += delta_vel[dim] * delta_vel[dim];
    }
    v_rel = sqrt(v_rel) * VelocityUnits;

    // Calculate accretion rate in SolarMass/s
    const Real v2_sum = c_s * c_s + v_rel * v_rel;
    mdot = (v2_sum > 0.0) ? (4.0 * PI * GravConst * GravConst * (old_mass * old_mass * SolarMass) *
                             (density * DensityUnits) / enzo::pow(v2_sum, 1.5))
                          : Real(0.0);

    //this->DeltaMass += mdot * (CurrentGrid->dtFixed * TimeUnits);

    this->SetSingleAccretionSample(time, mdot);

    if (mdot > 0.0)
      enzo::print(
          stdout,
          "BH Accretion[{}]: time = {:f}, mdot = {:g} SolarMass/yr, M_BH = {:f} SolarMass, rho = "
          "{:g} g/cm3, T = {:g} K, v_rel = {:g} cm/s, pos = {} {} {}, vel = {:f} {:f} {:f}\n",
          Identifier, time, mdot * yr_s, Mass, density * DensityUnits, temperature[index], v_rel,
          enzo::full_prec(pos[0]), enzo::full_prec(pos[1]), enzo::full_prec(pos[2]), vel[0], vel[1],
          vel[2]);

  }  // ENDIF LOCAL_ACCRETION with type != MBH

  /* Let us just make a separate routine for MBH Accretion;
     It became too comlicated...  By Ji-hoon Kim in Dec.2010 */

  // Step 3: Evaluate MBH accretion with configured Bondi, vorticity, disk, or flux-inflow model.
  if (AccretionType == LOCAL_ACCRETION && this->type == MBH) {
    // Calculate gas density inside cell
    index = ((igrid[2] + CurrentGrid->GridStartIndex[2]) * CurrentGrid->GridDimension[1] +
             igrid[1] + CurrentGrid->GridStartIndex[1]) *
                CurrentGrid->GridDimension[0] +
            igrid[0] + CurrentGrid->GridStartIndex[0];
    density = CurrentGrid->BaryonField[DensNum][index];

    //     fprintf(stdout, "index = %" ISYM ", density = %g\n", index, density);
    //     fprintf(stdout, "igrid[0], igrid[1], igrid[2] = %" ISYM ", %" ISYM ", %" ISYM "\n", igrid[0], igrid[1], igrid[2]);
    //     fprintf(stdout, "pos[0], [1], [2] = %g %g %g\n", pos[0], pos[1], pos[2]);
    //     fprintf(stdout, "GridLeftEdge[0], [1], [2] = %g, %g, %g\n",
    // 	    CurrentGrid->GridLeftEdge[0], CurrentGrid->GridLeftEdge[1], CurrentGrid->GridLeftEdge[2]);
    //     fprintf(stdout, "GridDimension[0], [1], [2] = %" ISYM ", %" ISYM ", %" ISYM "\n",
    // 	    CurrentGrid->GridDimension[0], CurrentGrid->GridDimension[1], CurrentGrid->GridDimension[2]);

    if (MultiSpecies == 0) {
      number_density = density * DensityUnits / (Mu * mh);
      mu = Mu;
    } else {
      /*
      printf("star::CMA: HI, HII, De, HeI, HeII, HeIII, index = %" ISYM " %" ISYM " %" ISYM " %" ISYM " %" ISYM " %" ISYM " %" ISYM "\n",
	     HINum, HIINum, DeNum, HeINum, HeIINum, HeIIINum, index);
      */
      number_density =
          CurrentGrid->BaryonField[HINum][index] + CurrentGrid->BaryonField[HIINum][index] +
          CurrentGrid->BaryonField[DeNum][index] +
          0.25 *
              (CurrentGrid->BaryonField[HeINum][index] + CurrentGrid->BaryonField[HeIINum][index] +
               CurrentGrid->BaryonField[HeIIINum][index]);
      if (MultiSpecies > 1)
        number_density += CurrentGrid->BaryonField[HMNum][index] +
                          0.5 * (CurrentGrid->BaryonField[H2INum][index] +
                                 CurrentGrid->BaryonField[H2IINum][index]);
      mu = (number_density > 0.0) ? (density / number_density) : Mu;
    }

    // Calculate gas relative velocity (cm/s)
    const int vel_nums[3] = {Vel1Num, Vel2Num, Vel3Num};
    v_rel = 0.0;
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      if (dim < CurrentGrid->GridRank && vel_nums[dim] >= 0) {
        delta_vel[dim] = vel[dim] - CurrentGrid->BaryonField[vel_nums[dim]][index];
      } else {
        delta_vel[dim] = vel[dim];
      }
      v_rel += delta_vel[dim] * delta_vel[dim];
    }
    v_rel = sqrt(v_rel) * VelocityUnits;

    // For MBH, if requested, fix the temperature and/or zero v_rel
    // so you don't get overpowered by high T SN bubble

    if (MBHAccretion == 2 || MBHAccretion == 12) {
      v_rel = 0.0;
      temperature[index] = MBHAccretionFixedTemperature;
    } else if (MBHAccretion == 4 || MBHAccretion == 14 || MBHAccretion == 5 || MBHAccretion == 15) {
      v_rel = 0.0;
    }

    c_s = sqrt(Gamma * kboltz * temperature[index] / (mu * mh));

    old_mass = (Real)(this->Mass);

    // Calculate accretion rate in SolarMass/s
    const Real v2_sum = c_s * c_s + v_rel * v_rel;
    mdot = (v2_sum > 0.0) ? (4.0 * PI * GravConst * GravConst * (old_mass * old_mass * SolarMass) *
                             (density * DensityUnits) / enzo::pow(v2_sum, 1.5))
                          : Real(0.0);

    /* For MBH, MBHAccretingMassRatio is implemented; when we resolve Bondi radius, 
       the local density used to calculate mdot can be higher than what was supposed 
       to be used (density at Bondi radius), resulting in the overestimation of mdot. 
       MBHAccretingMassRatio (=< 1) can be used to fix this.  Or one might try using
       the density profile of R^-1.5 to estimate the density at R_Bondi 
       (similar to Wang et al. 2009) -Ji-hoon Kim, Sep.2009 */

    mdot_original = mdot;
    BondiRadius = (v2_sum > 0.0) ? (2.0 * GravConst * old_mass * SolarMass / v2_sum / LengthUnits)
                                 : Real(0.0);

    if (MBHAccretingMassRatio > 0) {
      mdot *= MBHAccretingMassRatio;
    } else if (MBHAccretingMassRatio == BONDI_ACCRETION_CORRECT_ANALYTIC) {
      mdot *= enzo::min(enzo::pow(CurrentGrid->CellWidth[0][0] / BondiRadius, 1.5), 1.0);
    }

    /* Don't take out too much mass suddenly; this is usually not needed 
       because mdot is almost always very small */

    //  mdot_UpperLimit = 0.10 * density * DensityUnits *
    //	POW(CurrentGrid->CellWidth[0][0]*LengthUnits, 3.0) / SolarMass /
    //	(CurrentGrid->dtFixed) / TimeUnits;
    //  mdot = min(mdot, mdot_UpperLimit);

    /* If requested, just fix mdot (e.g. to 1e-4 SolarMass/yr) */

    if (MBHAccretion == 3 || MBHAccretion == 13)
      mdot = MBHAccretionFixedRate / yr_s;

    /* If requested, modify (suppress) Bondi-Hoyle formalism 
       by taking vorticity into account using Krumholz et al.(2006); see Eq.(3) */

    if (MBHAccretion == 5 || MBHAccretion == 15) {
      if (CurrentGrid->GridRank != 3)
        ENZO_FAIL("Devised only for three dimension.");

      double vorticity;
      Real curl_x, curl_y, curl_z;
      int index_yp1, index_ym1, index_zp1, index_zm1;
      FLOAT dx = CurrentGrid->CellWidth[0][0], dy = CurrentGrid->CellWidth[1][0],
            dz = CurrentGrid->CellWidth[2][0];

      index_yp1 = ((igrid[2] + CurrentGrid->GridStartIndex[2]) * CurrentGrid->GridDimension[1] +
                   igrid[1] + 1 + CurrentGrid->GridStartIndex[1]) *
                      CurrentGrid->GridDimension[0] +
                  igrid[0] + CurrentGrid->GridStartIndex[0];
      index_ym1 = ((igrid[2] + CurrentGrid->GridStartIndex[2]) * CurrentGrid->GridDimension[1] +
                   igrid[1] - 1 + CurrentGrid->GridStartIndex[1]) *
                      CurrentGrid->GridDimension[0] +
                  igrid[0] + CurrentGrid->GridStartIndex[0];
      index_zp1 = ((igrid[2] + 1 + CurrentGrid->GridStartIndex[2]) * CurrentGrid->GridDimension[1] +
                   igrid[1] + CurrentGrid->GridStartIndex[1]) *
                      CurrentGrid->GridDimension[0] +
                  igrid[0] + CurrentGrid->GridStartIndex[0];
      index_zm1 = ((igrid[2] - 1 + CurrentGrid->GridStartIndex[2]) * CurrentGrid->GridDimension[1] +
                   igrid[1] + CurrentGrid->GridStartIndex[1]) *
                      CurrentGrid->GridDimension[0] +
                  igrid[0] + CurrentGrid->GridStartIndex[0];
      // Compute centered finite-difference velocity curl on the 6-neighbor stencil [1/time].
      curl_x = Real((0.5 *
                         (CurrentGrid->BaryonField[Vel3Num][index_yp1] -
                          CurrentGrid->BaryonField[Vel3Num][index_ym1]) /
                         dy -
                     0.5 *
                         (CurrentGrid->BaryonField[Vel2Num][index_zp1] -
                          CurrentGrid->BaryonField[Vel2Num][index_zm1]) /
                         dz));
      curl_y = Real((0.5 *
                         (CurrentGrid->BaryonField[Vel1Num][index_zp1] -
                          CurrentGrid->BaryonField[Vel1Num][index_zm1]) /
                         dz -
                     0.5 *
                         (CurrentGrid->BaryonField[Vel3Num][index + 1] -
                          CurrentGrid->BaryonField[Vel3Num][index - 1]) /
                         dx));
      curl_z = Real((0.5 *
                         (CurrentGrid->BaryonField[Vel2Num][index + 1] -
                          CurrentGrid->BaryonField[Vel2Num][index - 1]) /
                         dx -
                     0.5 *
                         (CurrentGrid->BaryonField[Vel1Num][index_yp1] -
                          CurrentGrid->BaryonField[Vel1Num][index_ym1]) /
                         dy));

      // Calculate dimensionless vorticity described in Krumholz et al.
      vorticity = sqrt(curl_x * curl_x + curl_y * curl_y + curl_z * curl_z) / TimeUnits *
                  BondiRadius * LengthUnits / c_s;

      mdot *= enzo::pow(1 + enzo::pow(0.34 / (1 + enzo::pow(vorticity, 0.9)), -2.0), -0.5);

      if (mdot > 0.0) {
        enzo::print(
            stdout,
            "BH Accretion[{}]: time = {:f}, mdot = {:g} SolarMass/yr, M_BH = {:f} SolarMass, rho = "
            "{:g} g/cm3, c_s = {:g} cm/s, vorticity = {:g} /s, suppression factor = {:g}\n",
            Identifier, time, mdot * yr_s, Mass, density * DensityUnits, c_s, vorticity,
            enzo::pow(1 + enzo::pow(0.34 / (1 + enzo::pow(vorticity, 0.9)), -2.0), -0.5));
        //	this->PrintInfo();
      }
    }

    /* If requested, adandon Bondi-Hoyle formalism and
       use the alpha disk formalism in DeBuhr et al.(2010); see Eq.(6)  */

    if (MBHAccretion == 6 || MBHAccretion == 16) {
      double alpha = 0.1;

      // Calculate accretion rate in SolarMass/s
      // mdot = 3pi*alpha * c_s^2 * Sigma / Omega
      //      = 3pi*alpha * c_s^2 * rho*R / sqrt(G*M/(R/2)^3)
      //      = 3pi*alpha * c_s^2 * rho*R / sqrt(G*rho*8 + G*M_BH/(R/2)^3)
      mdot = 3.0 * PI * alpha * (c_s * c_s) / SolarMass *
             (density * DensityUnits * CurrentGrid->CellWidth[0][0] * LengthUnits) /
             sqrt(GravConst * density * DensityUnits * 8.0 +
                  GravConst * (old_mass * SolarMass) /
                      enzo::pow(CurrentGrid->CellWidth[0][0] * LengthUnits / 2.0, 3.0));

      if (mdot > 0.0) {
        enzo::print(
            stdout,
            "BH Accretion[{}]: time = {:f}, mdot = {:g} SolarMass/yr, M_BH = {:f} SolarMass, rho = "
            "{:g} g/cm3, c_s = {:g} cm/s, T = {:g} K, Omega1 = {:g} /s, Omeag2 = {:g} /s\n",
            Identifier, time, mdot * yr_s, Mass, density * DensityUnits, c_s, temperature[index],
            sqrt(GravConst * density * DensityUnits * 8.0),
            sqrt(GravConst * old_mass * SolarMass /
                 enzo::pow(CurrentGrid->CellWidth[0][0] * LengthUnits / 2.0, 3.0)));
        //	this->PrintInfo();
      }
    }

    /* If requested, adandon Bondi-Hoyle formalism and
       use modified version of the alpha disk formalism derived with Cen (2011) */

    if (MBHAccretion == 7 || MBHAccretion == 17) {
      int index_L;
      double alpha = 0.1, kappa = 0.4, lambda;
      double gas_angmom[] = {0.0, 0.0, 0.0}, total_gas_mass = 0.0, gas_mass = 0.0;
      FLOAT CellVolume = 1, BoxSize = 1, DensityConversion = 1, VelocityConversion = 1;
      FLOAT a = 1, dadt;
      FLOAT delx, dely, delz, velx, vely, velz;

      if (ComovingCoordinates) {
        CosmologyComputeExpansionFactor(time, &a, &dadt);
        BoxSize = ComovingBoxSize / HubbleConstantNow * a / (1 + InitialRedshift);
      } else
        BoxSize = LengthUnits / Mpc_cm;  // to Mpc

      DensityConversion =
          FLOAT(double(DensityUnits) / SolarMass * enzo::pow(Mpc_cm, 3));  // to SolarMass/Mpc^3
      VelocityConversion = FLOAT(double(VelocityUnits) / km_cm);           // to km/s

      for (dim = 0; dim < MAX_DIMENSION; dim++)
        CellVolume *= CurrentGrid->CellWidth[0][0] * BoxSize;  // in Mpc^3

      /* Find angular momentum in 27 cells */

      for (int kk = -1; kk <= 1; kk++) {
        // relative position
        delz = (CurrentGrid->CellLeftEdge[2][igrid[2] + kk + CurrentGrid->GridStartIndex[2]] +
                0.5 * CurrentGrid->CellWidth[2][0] - pos[2]) *
               BoxSize;  // in Mpc

        for (int jj = -1; jj <= 1; jj++) {
          dely = (CurrentGrid->CellLeftEdge[1][igrid[1] + jj + CurrentGrid->GridStartIndex[1]] +
                  0.5 * CurrentGrid->CellWidth[1][0] - pos[1]) *
                 BoxSize;

          for (int ii = -1; ii <= 1; ii++) {
            delx = (CurrentGrid->CellLeftEdge[0][igrid[0] + ii + CurrentGrid->GridStartIndex[0]] +
                    0.5 * CurrentGrid->CellWidth[0][0] - pos[0]) *
                   BoxSize;

            index_L =
                ((igrid[2] + kk + CurrentGrid->GridStartIndex[2]) * CurrentGrid->GridDimension[1] +
                 igrid[1] + jj + CurrentGrid->GridStartIndex[1]) *
                    CurrentGrid->GridDimension[0] +
                igrid[0] + ii + CurrentGrid->GridStartIndex[0];

            gas_mass = CurrentGrid->BaryonField[DensNum][index_L] * DensityConversion *
                       CellVolume;  // in SolarMass

            // relative velocity
            velx = (CurrentGrid->BaryonField[Vel1Num][index_L] - vel[0]) *
                   VelocityConversion;  // in km/s
            vely = (CurrentGrid->BaryonField[Vel2Num][index_L] - vel[1]) * VelocityConversion;
            velz = (CurrentGrid->BaryonField[Vel3Num][index_L] - vel[2]) * VelocityConversion;

            // store gas angular momentum in: SolarMass * Mpc * km/s
            gas_angmom[0] += gas_mass * (vely * delz - velz * dely);
            gas_angmom[1] += gas_mass * (-velx * delz + velz * delx);
            gas_angmom[2] += gas_mass * (velx * dely - vely * delx);
            total_gas_mass += gas_mass;
          }
        }
      }

      // specific gas angular momentum in: Mpc * km/s
      if (total_gas_mass > 0.0) {
        for (dim = 0; dim < MAX_DIMENSION; dim++)
          gas_angmom[dim] /= total_gas_mass;
      }

      // the specific angular momentum in Keplerian orbit in: Mpc * km/s
      double Keplerian_angmom =
          sqrt(GravConst * old_mass * SolarMass / (CurrentGrid->CellWidth[0][0] * LengthUnits)) /
          km_cm * CurrentGrid->CellWidth[0][0] * BoxSize;

      // now lambda = the ratio of specific angular momentum (the real vs. the Keplerian orbit)
      lambda = fabs(gas_angmom[2]) / Keplerian_angmom;

      if (mdot > 0.0) {
        enzo::print(stdout,
                    "Star::CalculateMassAccretion: method=7: lambda = {:g}, gas_angmom[2] = {:g}, "
                    "Keplerian_angmom = {:g}\n",
                    lambda, gas_angmom[2], Keplerian_angmom);
      }

#ifdef DONT_BOTHER_AND_JUST_FIX_LAMBDA
      lambda = 0.1;
#endif

      // Calculate accretion rate in SolarMass/s
      // mdot = 3pi*alpha * c_s^2 * Sigma / Omega
      //      = 3^(4/3)/4^(1/3) * pi * (3*kboltz/mh)^(4/3) * (3*kappa/(16*sigma_SB*G))^(1/3) * alpha^(4/3) *
      //        M^(-1/3) * Sigma^(5/3) * R * lambda^(-4/3)
      mdot = enzo::pow(3.0, 4.0 / 3.0) / enzo::pow(4.0, 1.0 / 3.0) * enzo::phys::pi / SolarMass *
             enzo::pow(3.0 * kboltz / mh, 4.0 / 3.0) *
             enzo::pow(3.0 * kappa / 16.0 / enzo::phys::sigma_sb / GravConst, 1.0 / 3.0) *
             enzo::pow(alpha, 4.0 / 3.0) * enzo::pow(old_mass * SolarMass, -1.0 / 3.0) *
             enzo::pow(density * DensityUnits * CurrentGrid->CellWidth[0][0] * LengthUnits,
                       5.0 / 3.0) *
             CurrentGrid->CellWidth[0][0] * LengthUnits * enzo::pow(lambda, -7.0 / 3.0);

      //    if (mdot > 0.0) {
      // 	fprintf(stdout, "BH Accretion[%" ISYM"]: time = %" FSYM", mdot = %" GSYM" SolarMass/yr, "
      // 		"M_BH = %lf SolarMass, rho = %" GSYM" g/cm3, c_s = %" GSYM" cm/s, T = %" GSYM" K\n",
      // 		Identifier, time, mdot*yr, Mass, density*DensityUnits, c_s, temperature[index]);
      //	this->PrintInfo();
      //    }
    }

    /* If requested, adandon Bondi-Hoyle formalism and
       just use the actual converging mass into the cell to calculate mdot */

    if (MBHAccretion == 8 || MBHAccretion == 18) {
      if (CurrentGrid->GridRank != 3)
        ENZO_FAIL("Converging mass flow accretion requires 3D.");
      int index_i1, index_j1, index_k1, index_i2, index_j2, index_k2;
      Real divergence = 0.0;
      index_i1 = ((igrid[2] + CurrentGrid->GridStartIndex[2]) * CurrentGrid->GridDimension[1] +
                  igrid[1] + CurrentGrid->GridStartIndex[1]) *
                     CurrentGrid->GridDimension[0] +
                 igrid[0] + 1 + CurrentGrid->GridStartIndex[0];
      index_j1 = ((igrid[2] + CurrentGrid->GridStartIndex[2]) * CurrentGrid->GridDimension[1] +
                  igrid[1] + 1 + CurrentGrid->GridStartIndex[1]) *
                     CurrentGrid->GridDimension[0] +
                 igrid[0] + CurrentGrid->GridStartIndex[0];
      index_k1 = ((igrid[2] + 1 + CurrentGrid->GridStartIndex[2]) * CurrentGrid->GridDimension[1] +
                  igrid[1] + CurrentGrid->GridStartIndex[1]) *
                     CurrentGrid->GridDimension[0] +
                 igrid[0] + CurrentGrid->GridStartIndex[0];
      index_i2 = ((igrid[2] + CurrentGrid->GridStartIndex[2]) * CurrentGrid->GridDimension[1] +
                  igrid[1] + CurrentGrid->GridStartIndex[1]) *
                     CurrentGrid->GridDimension[0] +
                 igrid[0] - 1 + CurrentGrid->GridStartIndex[0];
      index_j2 = ((igrid[2] + CurrentGrid->GridStartIndex[2]) * CurrentGrid->GridDimension[1] +
                  igrid[1] - 1 + CurrentGrid->GridStartIndex[1]) *
                     CurrentGrid->GridDimension[0] +
                 igrid[0] + CurrentGrid->GridStartIndex[0];
      index_k2 = ((igrid[2] - 1 + CurrentGrid->GridStartIndex[2]) * CurrentGrid->GridDimension[1] +
                  igrid[1] + CurrentGrid->GridStartIndex[1]) *
                     CurrentGrid->GridDimension[0] +
                 igrid[0] + CurrentGrid->GridStartIndex[0];

      // Zeus (HydroMethod == 2) uses face-staggered one-sided differences; others use centered.
      if (HydroMethod == 2) {
        divergence =
            CurrentGrid->BaryonField[Vel1Num][index_i1] - CurrentGrid->BaryonField[Vel1Num][index] +
            CurrentGrid->BaryonField[Vel2Num][index_j1] - CurrentGrid->BaryonField[Vel2Num][index] +
            CurrentGrid->BaryonField[Vel3Num][index_k1] - CurrentGrid->BaryonField[Vel3Num][index];
      } else {
        divergence = CurrentGrid->BaryonField[Vel1Num][index_i1] -
                     CurrentGrid->BaryonField[Vel1Num][index_i2] +
                     CurrentGrid->BaryonField[Vel2Num][index_j1] -
                     CurrentGrid->BaryonField[Vel2Num][index_j2] +
                     CurrentGrid->BaryonField[Vel3Num][index_k1] -
                     CurrentGrid->BaryonField[Vel3Num][index_k2];
      }

      // Calculate accretion rate in SolarMass/s
      // mdot = -rho * A * div(v) in SolarMass/sec (if no converging flow, no accretion)
      mdot = enzo::max(0.0, -density * DensityUnits *
                                enzo::pow(CurrentGrid->CellWidth[0][0] * LengthUnits, 2.0) *
                                divergence * VelocityUnits / SolarMass);
    }

    // Step 4: Calculate Eddington accretion rate in SolarMass/s; cap radiative efficiency
    // floor at 0.1 even if MBHFeedbackRadiativeEfficiency is lowered for multi-mode feedback.

    mdot_Edd = 4.0 * PI * GravConst * old_mass * mh /
               enzo::max(MBHFeedbackRadiativeEfficiency, 0.1) / sigma_thompson / clight;
    if (MBHAccretion < 10 && MBHAccretingMassRatio != BONDI_ACCRETION_CORRECT_NUMERICAL) {
      mdot = enzo::min(mdot, mdot_Edd);
    }

    /* No accretion if the BH is in some low-density and cold cell. */
    if (density < tiny_number || temperature[index] < 10 || isnan(mdot))
      mdot = 0.0;

    this->SetSingleAccretionSample(time, mdot);

    if (mdot > 0.0) {
      enzo::print(stdout,
                  "BH Accretion[{}]: time = {:f}, mdot = {:g} ({:g}/{:g}) SolarMass/yr, M_BH = "
                  "{:f} SolarMass, rho = {:g} g/cm3, T = {:g} K, v_rel = {:g} cm/s\n",
                  Identifier, time, mdot * yr_s, mdot_original * yr_s, mdot_Edd * yr_s, Mass,
                  density * DensityUnits, temperature[index], v_rel);
      //    this->PrintInfo();
    }

  }  // ENDIF LOCAL_ACCRETION with type == MBH

  if (AccretionType == BONDI_ACCRETION || AccretionType == RADIAL_ACCRETION) {
    ENZO_VFAIL("AccretionType = {} not implemented yet.\n", AccretionType);
  }

  return SUCCESS;
}
