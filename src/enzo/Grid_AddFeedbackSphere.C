/***********************************************************************
/
/  GRID: ADD SPHERICAL STAR PARTICLE FEEDBACK TO CELLS
/
/  written by: John Wise
/  date:       September, 2005
/  modified1: Ji-hoon Kim to include MBH_THERMAL feedback
/             July, 2009
/  modified2: Ji-hoon Kim to include MBH_JETS feedback
/             November, 2009
/
/  PURPOSE:
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <time.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "list.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Star.h"
#include "Hierarchy.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"

#ifdef CONFIG_BFLOAT_4
#define TOLERANCE 1e-06
#endif
#ifdef CONFIG_BFLOAT_8
#define TOLERANCE 1e-12
#endif
#ifdef CONFIG_BFLOAT_16
#define TOLERANCE 1e-15
#endif

#define MAX_TEMPERATURE 1e8

Eint grid::AddFeedbackSphere(Star *cstar, Eint level, Real radius, Real DensityUnits,
                             Real LengthUnits, Real VelocityUnits, Real TemperatureUnits,
                             Real TimeUnits, double EjectaDensity, double EjectaMetalDensity,
                             double EjectaThermalEnergy, double Q_HI, double sigma_HI, Real deltaE,
                             Eint &CellsModified) {
  const Real WhalenMaxVelocity = 35;  // km/s

  Eint dim, i, j, k, index;
  Eint sx, sy, sz;
  FLOAT delx, dely, delz, radius2, Radius, DomainWidth[MAX_DIMENSION];
  Real coef, speed, maxVelocity;
  Real OldDensity;
  Real r1, norm, ramp, factor, newGE, fh;
  double increase;

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  /* If the radius is less than the cell width, return */

  if (radius < CellWidth[0][0])
    return SUCCESS;

  /* Check if sphere overlaps with this grid */

  for (dim = 0; dim < GridRank; dim++)
    if (cstar->pos[dim] - radius > GridRightEdge[dim] ||
        cstar->pos[dim] + radius < GridLeftEdge[dim])
      return SUCCESS;

  for (dim = 0; dim < GridRank; dim++)
    DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];

  /* Find fields: density, total energy, velocity1-3, magnetic fields. */

  Eint DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
  Eint B1Num = 0, B2Num = 0, B3Num = 0;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }

  const bool is_zeus = (HydroMethod == Zeus_Hydro);
  const bool is_mhd =
      (UseMHD != 0) || (UseMHDCT != 0) || (HydroMethod == MHD_RK) || (HydroMethod == MHD_Li);
  const bool use_dual = (GENum >= 0 && DualEnergyFormalism != 0);
  auto cell_old_ge = [&](Eint idx, Real rho_old) -> Real {
    if (is_zeus)
      return BaryonField[TENum][idx];
    if (use_dual)
      return BaryonField[GENum][idx];
    const Real vx = BaryonField[Vel1Num][idx];
    const Real vy = (MaxVelocityIndex > 1) ? BaryonField[Vel2Num][idx] : Real(0);
    const Real vz = (MaxVelocityIndex > 2) ? BaryonField[Vel3Num][idx] : Real(0);
    Real b2_over_rho = Real(0);
    if (is_mhd) {
      b2_over_rho = (BaryonField[B1Num][idx] * BaryonField[B1Num][idx] +
                     BaryonField[B2Num][idx] * BaryonField[B2Num][idx] +
                     BaryonField[B3Num][idx] * BaryonField[B3Num][idx]) /
                    rho_old;
    }
    return BaryonField[TENum][idx] - Real(0.5) * (vx * vx + vy * vy + vz * vz) -
           Real(0.5) * b2_over_rho;
  };
  auto cell_write_energy = [&](Eint idx, Real rho_new, Real ge_val) {
    if (use_dual)
      BaryonField[GENum][idx] = ge_val;
    if (is_zeus) {
      BaryonField[TENum][idx] = ge_val;
      return;
    }
    const Real vx = BaryonField[Vel1Num][idx];
    const Real vy = (MaxVelocityIndex > 1) ? BaryonField[Vel2Num][idx] : Real(0);
    const Real vz = (MaxVelocityIndex > 2) ? BaryonField[Vel3Num][idx] : Real(0);
    Real te = ge_val + Real(0.5) * (vx * vx + vy * vy + vz * vz);
    if (is_mhd) {
      te += Real(0.5) *
            (BaryonField[B1Num][idx] * BaryonField[B1Num][idx] +
             BaryonField[B2Num][idx] * BaryonField[B2Num][idx] +
             BaryonField[B3Num][idx] * BaryonField[B3Num][idx]) /
            rho_new;
    }
    BaryonField[TENum][idx] = te;
  };

  /* Find Multi-species fields. */

  Eint DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0, HMNum = 0,
       H2INum = 0, H2IINum = 0, DINum = 0, DIINum = 0, HDINum = 0;
  if (MultiSpecies)
    if (this->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                    H2IINum, DINum, DIINum, HDINum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.");
    }

  fh = CoolData.HydrogenFractionByMass;

  /* Find Metallicity or SNColour field and set flag. */

  Eint SNColourNum, MetalNum, Metal2Num, MBHColourNum, Galaxy1ColourNum, Galaxy2ColourNum,
      MetalIaNum, MetalIINum;
  Eint MetallicityField = FALSE;

  if (this->IdentifyColourFields(SNColourNum, Metal2Num, MetalIaNum, MetalIINum, MBHColourNum,
                                 Galaxy1ColourNum, Galaxy2ColourNum) == FAIL)
    ENZO_FAIL("Error in grid->IdentifyColourFields.\n");

  MetalNum = enzo::max(Metal2Num, SNColourNum);
  MetallicityField = (MetalNum > 0) ? TRUE : FALSE;
  if (MetalNum > 0 && SNColourNum > 0 && cstar->type == PopIII)
    MetalNum = SNColourNum;

  const Eint ncolor = 7;
  Eint MetalNumArray[ncolor] = {SNColourNum,  Metal2Num,        MetalIaNum,      MetalIINum,
                                MBHColourNum, Galaxy1ColourNum, Galaxy2ColourNum};

  Real BubbleVolume = (4.0 * pi / 3.0) * radius * radius * radius;

  /***********************************************************************
                                SUPERNOVAE
  ************************************************************************/

  // Assume that the remnant is still in the free expansion stage and
  // hasn't had any radiative losses.  In this case, the ejecta will
  // be at 3/4 the radius of the shock front (see Ostriker & McKee
  // 1988 or Tenorio-Tagle 1996).

  //const float MetalRadius = 0.75;
  const Real MetalRadius = 1.0;
  Real ionizedFraction = 0.999;  // Assume supernova is ionized
  Real maxGE = 0.0, MetalRadius2 = radius * radius * MetalRadius * MetalRadius;
  Real metallicity = 0.0, fhz = 0.0, fhez = 0.0;
  Real outerRadius2 = 1.2 * 1.2 * radius * radius, delta_fz = 0.0;

  if (cstar->FeedbackFlag == SUPERNOVA || cstar->FeedbackFlag == CONT_SUPERNOVA) {
    // Correct for exaggerated influence radius for pair-instability supernovae
    if (cstar->FeedbackFlag == SUPERNOVA)
      radius /= 1.0;

    // Correct if the volume with 27 cells is larger than the energy bubble volume
#ifdef UNUSED
    Real BoxVolume = 27 * CellWidth[0][0] * CellWidth[0][0] * CellWidth[0][0];
    Real BubbleVolume = (4.0 * pi / 3.0) * radius * radius * radius;
    //printf("BoxVolume = %lg, BubbleVolume = %lg\n", BoxVolume, BubbleVolume);
    if (BoxVolume > BubbleVolume) {
      //printf("Reducing ejecta density by %g\n", BubbleVolume / BoxVolume);
      EjectaDensity *= BubbleVolume / BoxVolume;
      EjectaMetalDensity *= BubbleVolume / BoxVolume;
      EjectaThermalEnergy *= BubbleVolume / BoxVolume;
    }
#endif
    //  if (cstar->level > level) {
    //    printf("Reducing ejecta density and energy by 10%% on "
    //	   "level %" ISYM" to avoid crashing.\n", level);
    //    EjectaDensity *= 0.1;
    //    EjectaMetalDensity *= 0.1;
    //    EjectaThermalEnergy *= 0.1;
    //  }

    // Correct for smaller enrichment radius
    EjectaMetalDensity *= pow(MetalRadius, -3.0);
    MetalRadius2 = radius * radius * MetalRadius * MetalRadius;
    outerRadius2 = 1.2 * 1.2 * radius * radius;

    /* Remove mass from the star that will now be added to grids. 
       Also, because EjectaDensity will be added with zero net momentum, 
       increase the particle's velocity accordingly. - Ji-hoon Kim, Sep.2009 */

    //    printf("grid::AFS: before: cstar->Mass = %lf\n", cstar->Mass);
    if (cstar->FeedbackFlag != SUPERNOVA) {
      Real old_mass = (Real)(cstar->Mass);
      cstar->Mass -=
          EjectaDensity * DensityUnits * BubbleVolume * pow(LengthUnits, 3.0) / SolarMass;
      Real frac = old_mass / cstar->Mass;
      cstar->vel[0] *= frac;
      cstar->vel[1] *= frac;
      cstar->vel[2] *= frac;
    }  // ENDIF !Supernova

    maxGE = MAX_TEMPERATURE / (TemperatureUnits * (Gamma - 1.0) * 0.6);

    for (k = 0; k < GridDimension[2]; k++) {
      delz = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - cstar->pos[2];
      sz = enzo::sign(delz);
      delz = fabs(delz);
      delz = enzo::min(delz, DomainWidth[2] - delz);

      for (j = 0; j < GridDimension[1]; j++) {
        dely = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - cstar->pos[1];
        sy = enzo::sign(dely);
        dely = fabs(dely);
        dely = enzo::min(dely, DomainWidth[1] - dely);

        index = (k * GridDimension[1] + j) * GridDimension[0];
        for (i = 0; i < GridDimension[0]; i++, index++) {
          delx = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - cstar->pos[0];
          sx = enzo::sign(delx);
          delx = fabs(delx);
          delx = enzo::min(delx, DomainWidth[0] - delx);

          radius2 = delx * delx + dely * dely + delz * delz;
          if (radius2 <= outerRadius2) {
            r1 = sqrt(radius2) / radius;
            norm = 0.98;
            ramp = norm * (0.5 - 0.5 * tanh(10.0 * (r1 - 1.0)));
            //	    ramp = min(max(1.0 - (r1 - 0.8)/0.4, 0.01), 1.0);

            /* 1/1.2^3 factor to dilute the density since we're
	       depositing a uniform ejecta in a sphere of 1.2*radius
	       without a ramp.  The ramp is only applied to the
	       energy*density factor. */
            factor = 0.578704;

            OldDensity = BaryonField[DensNum][index];
            const Real oldGE = cell_old_ge(index, OldDensity);
            BaryonField[DensNum][index] += factor * EjectaDensity;

            /* Add thermal energies of spheres together, divide by new density,
               and reconstruct TotalEnergy at fixed B. */

            newGE = (OldDensity * oldGE + ramp * factor * EjectaDensity * EjectaThermalEnergy) /
                    BaryonField[DensNum][index];
            newGE = enzo::min(newGE, maxGE);
            cell_write_energy(index, BaryonField[DensNum][index], newGE);

            /* Update species and colour fields */

            if (MetallicityField == TRUE && radius2 <= MetalRadius2)
              delta_fz = EjectaMetalDensity / OldDensity;
            else
              delta_fz = 0.0;
            increase = BaryonField[DensNum][index] / OldDensity - delta_fz;

            if (MultiSpecies) {
              BaryonField[DeNum][index] *= increase;
              BaryonField[HINum][index] *= increase;
              BaryonField[HIINum][index] *= increase;
              BaryonField[HeINum][index] *= increase;
              BaryonField[HeIINum][index] *= increase;
              BaryonField[HeIIINum][index] *= increase;
            }
            if (MultiSpecies > 1) {
              BaryonField[HMNum][index] *= increase;
              BaryonField[H2INum][index] *= increase;
              BaryonField[H2IINum][index] *= increase;
            }
            if (MultiSpecies > 2) {
              BaryonField[DINum][index] *= increase;
              BaryonField[DIINum][index] *= increase;
              BaryonField[HDINum][index] *= increase;
            }

            if (MetallicityField == TRUE)
              BaryonField[MetalNum][index] += EjectaMetalDensity;

            CellsModified++;

          }  // END if inside radius
        }  // END i-direction
      }  // END j-direction
    }  // END k-direction

  }  // END Supernova

  /***********************************************************************
                                MBH_THERMAL
  ************************************************************************/

  // Similar to Supernova, but here we assume the followings:
  // EjectaDensity = 0.0
  // EjectaMetalDensity = 0.0
  // The unit of EjectaThermalEnergy = ergs/cm^3, not ergs/g

  if (cstar->FeedbackFlag == MBH_THERMAL) {
    EjectaMetalDensity *= pow(MetalRadius, -3.0);
    MetalRadius2 = radius * radius * MetalRadius * MetalRadius;
    outerRadius2 = 1.2 * 1.2 * radius * radius;
    maxGE = MAX_TEMPERATURE / (TemperatureUnits * (Gamma - 1.0) * 0.6);

    for (k = 0; k < GridDimension[2]; k++) {
      delz = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - cstar->pos[2];
      sz = enzo::sign(delz);
      delz = fabs(delz);
      delz = enzo::min(delz, DomainWidth[2] - delz);

      for (j = 0; j < GridDimension[1]; j++) {
        dely = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - cstar->pos[1];
        sy = enzo::sign(dely);
        dely = fabs(dely);
        dely = enzo::min(dely, DomainWidth[1] - dely);

        index = (k * GridDimension[1] + j) * GridDimension[0];
        for (i = 0; i < GridDimension[0]; i++, index++) {
          delx = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - cstar->pos[0];
          sx = enzo::sign(delx);
          delx = fabs(delx);
          delx = enzo::min(delx, DomainWidth[0] - delx);

          radius2 = delx * delx + dely * dely + delz * delz;
          if (radius2 <= outerRadius2) {
            r1 = sqrt(radius2) / radius;
            norm = 0.98;
            ramp = norm * (0.5 - 0.5 * tanh(10.0 * (r1 - 1.0)));
            //          ramp = min(max(1.0 - (r1 - 0.8)/0.4, 0.01), 1.0);

            /* 1/1.2^3 factor to dilute the density since we're
	       depositing a uniform ejecta in a sphere of 1.2*radius
	       without a ramp.  The ramp is only applied to the
	       energy*density factor. */
            factor = 0.578704;

            OldDensity = BaryonField[DensNum][index];
            const Real oldGE = cell_old_ge(index, OldDensity);
            BaryonField[DensNum][index] += factor * EjectaDensity;

            /* Get specific thermal energy and reconstruct TotalEnergy at fixed B */

            newGE = (OldDensity * oldGE + ramp * factor * EjectaThermalEnergy) /
                    BaryonField[DensNum][index];

#ifdef USE_ONE_OVER_RSQUARED
            /* When injected energy is proportional to 1/R^2;
               EjectaThermalEnergy in ergs/cm3/(1/cm^2) */
            newGE =
                (OldDensity * oldGE +
                 ramp * factor * EjectaThermalEnergy *
                     enzo::min(1.0 / radius2, 1.0 / (4.0 * CellWidth[0][0] * CellWidth[0][0]))) /
                BaryonField[DensNum][index];
#endif

#ifdef CONSTANT_SPECIFIC
            /* When injected energy is proportional to the cell mass;
               EjectaThermalEnergy in ergs/g = cm2/s2 */
            newGE = (oldGE + EjectaThermalEnergy) * OldDensity / BaryonField[DensNum][index];
#endif

            newGE = enzo::min(newGE, maxGE);
            cell_write_energy(index, BaryonField[DensNum][index], newGE);

            /* Update species and colour fields */

            if (MetallicityField == TRUE && radius2 <= MetalRadius2)
              delta_fz = EjectaMetalDensity / OldDensity;
            else
              delta_fz = 0.0;
            increase = BaryonField[DensNum][index] / OldDensity - delta_fz;

            if (MultiSpecies) {
              BaryonField[DeNum][index] *= increase;
              BaryonField[HINum][index] *= increase;
              BaryonField[HIINum][index] *= increase;
              BaryonField[HeINum][index] *= increase;
              BaryonField[HeIINum][index] *= increase;
              BaryonField[HeIIINum][index] *= increase;
            }
            if (MultiSpecies > 1) {
              BaryonField[HMNum][index] *= increase;
              BaryonField[H2INum][index] *= increase;
              BaryonField[H2IINum][index] *= increase;
            }
            if (MultiSpecies > 2) {
              BaryonField[DINum][index] *= increase;
              BaryonField[DIINum][index] *= increase;
              BaryonField[HDINum][index] *= increase;
            }

            if (MetallicityField == TRUE)
              BaryonField[MetalNum][index] += EjectaMetalDensity;

            /* MBHColour injected */
            if (MBHColourNum > 0)
              BaryonField[MBHColourNum][index] += factor * EjectaDensity;

            CellsModified++;

          }  // END if inside radius
        }  // END i-direction
      }  // END j-direction
    }  // END k-direction

  }  // END MBH_THERMAL

  /***********************************************************************
                                 MBH_JETS
  ************************************************************************/

  // Inject bipolar jets along the direction of the angular momentum
  // vector L of the MBH particle (angular momentum accreted thus far)
  // or along the z-axis  - Ji-hoon Kim, Nov.2009

#define MAX_SUPERCELL_NUMBER 1000
  Eint SUPERCELL = 2;  //2 for supercell of 5 cells wide = 5^3
  Eint ind_cell_edge[MAX_SUPERCELL_NUMBER];
  Real nx_cell_edge[MAX_SUPERCELL_NUMBER], ny_cell_edge[MAX_SUPERCELL_NUMBER],
      nz_cell_edge[MAX_SUPERCELL_NUMBER];
  Eint n_cell_edge = 0, ibuff = NumberOfGhostZones;
  Eint ii, jj, kk, r_s, ic, sign;
  Real m_cell_edge = 0.0, metal_cell_edge = 0.0, colour_cell_edge = 0.0, rho_jet, rho_metal_jet,
       rho_colour_jet;
  Real L_x, L_y, L_z, L_s, nx_L = 0.0, ny_L = 0.0, nz_L = 0.0, costheta = cos(pi / 3.9);
  Real EjectaMass, EjectaMetalMass, MBHJetsVelocity;

  if (cstar->FeedbackFlag == MBH_JETS) {
    /* Calculate star indicies */

    Real CellWidthTemp = Real(CellWidth[0][0]);
    i = (Eint)((cstar->pos[0] - CellLeftEdge[0][0]) / CellWidthTemp);
    j = (Eint)((cstar->pos[1] - CellLeftEdge[1][0]) / CellWidthTemp);
    k = (Eint)((cstar->pos[2] - CellLeftEdge[2][0]) / CellWidthTemp);

    /* Note that we need to inject feedback only for the finest grid the MBH belongs to */

    if (i < ibuff || i > GridDimension[0] - ibuff - 1 || j < ibuff ||
        j > GridDimension[1] - ibuff - 1 || k < ibuff || k > GridDimension[2] - ibuff - 1 ||
        cstar->ReturnCurrentGrid() == NULL || cstar->level > level) {
      //    fprintf(stdout, "grid::AddFS: MBH_JETS - MBH doesn't belong to this grid.\n");
      return SUCCESS;
    }

    /* Calculate mass that has accumulated thus far; since EjectaDensity is calculated 
       for isotropic MBH_THERMAL, we use it only to compute EjectaMass, not apply it directly. */

    cstar->NotEjectedMass +=
        EjectaDensity * DensityUnits * BubbleVolume * pow(LengthUnits, 3.0) / SolarMass;

    //    fprintf(stdout, "d1, d2, d3, i, j, k = %" ISYM " %" ISYM " %" ISYM " / %" ISYM " %" ISYM " %" ISYM "\n",
    //	    GridDimension[0], GridDimension[1], GridDimension[2], i,j,k);

    /* If NotEjectedMass is still smaller than the threshold, return */

    if (cstar->NotEjectedMass <= MBHFeedbackJetsThresholdMass) {
      enzo::print(stdout,
                  "grid::AddFS: MBH_JETS - accumulated mass ({:g} Ms) not passed threshold.\n",
                  cstar->NotEjectedMass);
      return SUCCESS;
    }

    /* If the current grid cannot contain the whole supercell, return */

    if (i < ibuff + SUPERCELL || i > GridDimension[0] - ibuff - SUPERCELL - 1 ||
        j < ibuff + SUPERCELL || j > GridDimension[1] - ibuff - SUPERCELL - 1 ||
        k < ibuff + SUPERCELL || k > GridDimension[2] - ibuff - SUPERCELL - 1) {
      enzo::print(stdout,
                  "grid::AddFS: MBH_JETS - supercell not contained; accumulated mass ({:g} Ms).\n",
                  cstar->NotEjectedMass);

      // if the supercell issue hasn't allowed the jet injection for too long,
      // issue an warning signal and output the current hierarchy at CheckForOutput
      if (cstar->NotEjectedMass > 2.0 * MBHFeedbackJetsThresholdMass) {
        enzo::print(stdout, "grid::AddFS: MBH_JETS - jets haven't been ejected for too long!\n");
        OutputWhenJetsHaveNotEjected = TRUE;
      }

      // otherwise, just proceed and do it later
      return SUCCESS;
    }

    /* Find ejecta mass */

    EjectaMass = cstar->NotEjectedMass * SolarMass / DensityUnits / pow(LengthUnits, 3.0);
    EjectaMetalMass = EjectaMass * MBHFeedbackMetalYield;
    OutputWhenJetsHaveNotEjected = FALSE;

    /* Find the directional vector n_L of angular momentum accreted thus far */

    L_x = cstar->accreted_angmom[0];
    L_y = cstar->accreted_angmom[1];
    L_z = cstar->accreted_angmom[2];
    L_s = sqrt(pow(L_x, 2) + pow(L_y, 2) + pow(L_z, 2));
    nx_L = L_x / L_s;  //normalized directional vector
    ny_L = L_y / L_s;
    nz_L = L_z / L_s;

    // if MBHFeedback = 3, direct the jets always along the z-axis
    if (MBHFeedback == 3) {
      nx_L = 0.0;
      ny_L = 0.0;
      nz_L = 1.0;
    }

    // if MBHFeedback = 4 or 5, provide the jet direction with a random noise
    if (MBHFeedback == 4 || MBHFeedback == 5) {
      Real theta, phi, MaximumNoiseAngle;
      if (MBHFeedback == 4)
        MaximumNoiseAngle = 10.0;
      if (MBHFeedback == 5)
        MaximumNoiseAngle = 90.0;  //launching in random direction

      //find angles in spherical coordinate; n_L's are already normalized
      theta = atan(ny_L / nx_L);
      phi = acos(nz_L);
      enzo::print("before: n_L = ({:g}, {:g}, {:g}) with theta,phi = ({:g}, {:g})\n", nx_L, ny_L,
                  nz_L, theta, phi);

      //add random noise to theta and phi
      srand(time(NULL));
      theta += MaximumNoiseAngle * pi / 180.0 *
               ((2.0 * (Real)rand() / ((Real)(RAND_MAX) + (Real)(1))) - 1.0);
      phi += MaximumNoiseAngle * pi / 180.0 *
             ((2.0 * (Real)rand() / ((Real)(RAND_MAX) + (Real)(1))) - 1.0);

      //get back to Cartesian coordinate; some tricks needed to preserve the signs of nx_L and ny_L
      nx_L = enzo::sign(nx_L) * fabs(cos(theta)) * sin(phi);
      ny_L = enzo::sign(ny_L) * fabs(sin(theta)) * sin(phi);
      nz_L = cos(phi);
      enzo::print(
          "after : n_L = ({:g}, {:g}, {:g}) with theta,phi = ({:g}, {:g}) and random angle example "
          "= {:g} deg\n",
          nx_L, ny_L, nz_L, theta, phi,
          MaximumNoiseAngle * ((2.0 * (Real)rand() / ((Real)(RAND_MAX) + (Real)(1))) - 1.0));
    }

    /* Loop over the supercell around the MBH particle (5 * 5 * 5 = 125 cells, 
       but only the edges), and record the cells eligible for jet injection */

    for (kk = -SUPERCELL; kk <= SUPERCELL; kk++) {
      for (jj = -SUPERCELL; jj <= SUPERCELL; jj++) {
        for (ii = -SUPERCELL; ii <= SUPERCELL; ii++) {
          if (enzo::abs(ii) == SUPERCELL || enzo::abs(jj) == SUPERCELL ||
              enzo::abs(kk) == SUPERCELL) {  //if on edges

            r_s = sqrt(pow(ii, 2) + pow(jj, 2) + pow(kk, 2));

            if (fabs((ii * nx_L + jj * ny_L + kk * nz_L) / r_s) > costheta) {
              ind_cell_edge[n_cell_edge] =
                  i + ii + (j + jj + (k + kk) * GridDimension[1]) * GridDimension[0];
              nx_cell_edge[n_cell_edge] = ii / r_s;  //directional vector
              ny_cell_edge[n_cell_edge] = jj / r_s;
              nz_cell_edge[n_cell_edge] = kk / r_s;
              m_cell_edge +=
                  BaryonField[DensNum][ind_cell_edge[n_cell_edge]] * pow(CellWidth[0][0], 3);
              if (MetallicityField == TRUE)
                metal_cell_edge +=
                    BaryonField[MetalNum][ind_cell_edge[n_cell_edge]] * pow(CellWidth[0][0], 3);
              if (MBHColourNum > 0)
                colour_cell_edge +=
                    BaryonField[MBHColourNum][ind_cell_edge[n_cell_edge]] * pow(CellWidth[0][0], 3);
              n_cell_edge++;
            }
          }

        }  // END ii-direction
      }  // END jj-direction
    }  // END kk-direction

    //    printf("EjectaM in SolarMass = %g, EjectaM = %g, EjectaMetalM = %g, m_cell_edge = %g, n_cell_edge = %" ISYM "\n",
    //	   cstar->NotEjectedMass, EjectaMass, EjectaMetalMass, m_cell_edge, n_cell_edge);

    /* Calculate the jet density */

    rho_jet = (m_cell_edge + EjectaMass) / (n_cell_edge * pow(CellWidth[0][0], 3));

    if (MetallicityField == TRUE) {
      rho_metal_jet = (metal_cell_edge + EjectaMetalMass) / (n_cell_edge * pow(CellWidth[0][0], 3));
    } else
      ;

    if (MBHColourNum > 0) {
      rho_colour_jet = (colour_cell_edge + EjectaMass) / (n_cell_edge * pow(CellWidth[0][0], 3));
    } else
      ;

    //    printf("rho_jet_prev = %g\n", m_cell_edge / (n_cell_edge * pow(CellWidth[0][0], 3)));
    //    printf("rho_jet =%g, rho_metal_jet = %g, rho_colour_jet = %g, metallicity_edge = %g\n",
    //	   rho_jet, rho_metal_jet, rho_colour_jet, metallicity_edge);

    /* Calculate MBHJetsVelocity using energy conservation below:

       MBHFeedbackEnergyCoupling * MBHFeedbackRadiativeEfficiency * Mdot * c^2 
       = 0.5 * MBHFeedbackMassEjectionFraction * Mdot * (MBHJetsVelocity)^2                
       
       Note that EjectaThermalEnergy is never used; MBHFeedbackEnergyCoupling 
       should now be calculated considering gravitational redshift (Kim et al. 2010) */

    MBHJetsVelocity = clight *
                      sqrt(2 * MBHFeedbackEnergyCoupling * MBHFeedbackRadiativeEfficiency /
                           MBHFeedbackMassEjectionFraction) /
                      VelocityUnits;

    if (MBHJetsVelocity * VelocityUnits > 0.99 * clight) {
      ENZO_VFAIL("grid::AddFS: MBHJetsVelocity is ultra-relativistic! ({:g}/ {:g}/ {:g}/ {:g} c)\n",
                 MBHFeedbackEnergyCoupling, MBHFeedbackRadiativeEfficiency,
                 MBHFeedbackMassEjectionFraction, MBHJetsVelocity * VelocityUnits / clight);
    }

    /* Finally, add the jet feedback at the edges (outer part of the supercell) */

    for (ic = 0; ic < n_cell_edge; ic++) {
      index = ind_cell_edge[ic];

      /* Extract pre-jet thermal energy, update velocities & density, and
         reconstruct TotalEnergy at fixed B so jet kinetic energy and magnetic
         energy are consistent for both DualEnergyFormalism == 0 and 1. */

      sign =
          enzo::sign(nx_cell_edge[ic] * nx_L + ny_cell_edge[ic] * ny_L + nz_cell_edge[ic] * nz_L);

      OldDensity = BaryonField[DensNum][index];
      const Real oldGE = cell_old_ge(index, OldDensity);

      /* Calculate grid velocity: the actual velocity injected in supercell edges.
	 This is different from MBHJetsVelocity because it is the mass-weighted average
	 between MBHJetsVelocity and the original velocity in grid */

      BaryonField[Vel1Num][index] =
          (OldDensity * BaryonField[Vel1Num][index] +
           EjectaMass / (n_cell_edge * pow(CellWidth[0][0], 3)) * sign * nx_L * MBHJetsVelocity) /
          (OldDensity + EjectaMass / (n_cell_edge * pow(CellWidth[0][0], 3)));
      BaryonField[Vel2Num][index] =
          (OldDensity * BaryonField[Vel2Num][index] +
           EjectaMass / (n_cell_edge * pow(CellWidth[0][0], 3)) * sign * ny_L * MBHJetsVelocity) /
          (OldDensity + EjectaMass / (n_cell_edge * pow(CellWidth[0][0], 3)));
      BaryonField[Vel3Num][index] =
          (OldDensity * BaryonField[Vel3Num][index] +
           EjectaMass / (n_cell_edge * pow(CellWidth[0][0], 3)) * sign * nz_L * MBHJetsVelocity) /
          (OldDensity + EjectaMass / (n_cell_edge * pow(CellWidth[0][0], 3)));

      /* Update density, energy, species and colour fields */

      BaryonField[DensNum][index] = rho_jet;
      cell_write_energy(index, rho_jet, oldGE);
      increase = rho_jet / OldDensity;
      //      printf("grid::AFS: increase = %lf\n", increase);

      if (MultiSpecies) {
        BaryonField[DeNum][index] *= increase;
        BaryonField[HINum][index] *= increase;
        BaryonField[HIINum][index] *= increase;
        BaryonField[HeINum][index] *= increase;
        BaryonField[HeIINum][index] *= increase;
        BaryonField[HeIIINum][index] *= increase;
      }
      if (MultiSpecies > 1) {
        BaryonField[HMNum][index] *= increase;
        BaryonField[H2INum][index] *= increase;
        BaryonField[H2IINum][index] *= increase;
      }
      if (MultiSpecies > 2) {
        BaryonField[DINum][index] *= increase;
        BaryonField[DIINum][index] *= increase;
        BaryonField[HIINum][index] *= increase;
        BaryonField[HDINum][index] *= increase;
      }

      if (MetallicityField == TRUE)
        BaryonField[MetalNum][index] = rho_metal_jet;

      if (MBHColourNum > 0)
        BaryonField[MBHColourNum][index] = rho_colour_jet;

      CellsModified++;

    }  // END ic in n_cell_edge

    /* Remove ejected mass from star; now that we injected the NotEjectedMass, set it to zero */

    double old_mass = cstar->Mass;
    cstar->Mass -= cstar->NotEjectedMass;
    cstar->NotEjectedMass = 0.0;

    cstar->vel[0] *= old_mass / cstar->Mass;
    cstar->vel[1] *= old_mass / cstar->Mass;
    cstar->vel[2] *= old_mass / cstar->Mass;
    //    fprintf(stdout, "grid::AFS:  Mass = %lf -> %lf, vel[1] = %f -> %f\n",
    //	    old_mass, cstar->Mass, old_vel1, cstar->vel[1]);

    enzo::print(stdout,
                "grid::AddFS: jets injected (EjectaM = {:g} Ms, JetsVelocity = {:g}, grid v = "
                "{:g}, rho_jet = {:g}) along n_L = ({:g}, {:g}, {:g})\n",
                EjectaMass * DensityUnits * pow(LengthUnits, 3.0) / SolarMass, MBHJetsVelocity,
                BaryonField[Vel3Num][n_cell_edge - 1], rho_jet, nx_L, ny_L, nz_L);

  }  // END MBH_JETS

  /***********************************************************************
          STROEMGREN SPHERE FROM A POP III STAR (WHALEN ET AL. 2004)
  ************************************************************************/

  if (cstar->FeedbackFlag == STROEMGREN) {
    maxVelocity = 1e5 * WhalenMaxVelocity / VelocityUnits;
    coef = maxVelocity / (0.8 * 0.8 + 2 * 0.8);
    index = 0;

    for (k = 0; k < GridDimension[2]; k++) {
      delz = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - cstar->pos[2];
      sz = enzo::sign(delz);
      delz = fabs(delz);
      delz = enzo::min(delz, DomainWidth[2] - delz);

      for (j = 0; j < GridDimension[1]; j++) {
        dely = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - cstar->pos[1];
        sy = enzo::sign(dely);
        dely = fabs(dely);
        dely = enzo::min(dely, DomainWidth[1] - dely);

        for (i = 0; i < GridDimension[0]; i++, index++) {
          delx = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - cstar->pos[0];
          sx = enzo::sign(delx);
          delx = fabs(delx);
          delx = enzo::min(delx, DomainWidth[0] - delx);

          radius2 = delx * delx + dely * dely + delz * delz;
          if (radius2 <= 1.2 * 1.2 * radius * radius) {
            Real r1 = sqrt(radius2) / radius;
            Real ramp = enzo::min(enzo::max(1.0 - (r1 - 0.8) / 0.4, 0.01), 1.0);

            BaryonField[DensNum][index] = EjectaDensity * ramp;

            // Estimate of velocity profile
            speed = coef * (r1 * r1 + 2 * r1) * ramp;
            Radius = sqrt(radius2);

            if (Radius > TOLERANCE) {
              BaryonField[Vel1Num][index] = sx * speed * delx / Radius + cstar->vel[0];
              BaryonField[Vel2Num][index] = sy * speed * dely / Radius + cstar->vel[1];
              BaryonField[Vel3Num][index] = sz * speed * delz / Radius + cstar->vel[2];
            } else {
              BaryonField[Vel1Num][index] = cstar->vel[0];
              BaryonField[Vel2Num][index] = cstar->vel[1];
              BaryonField[Vel3Num][index] = cstar->vel[2];
            }

            cell_write_energy(index, BaryonField[DensNum][index], EjectaThermalEnergy * ramp);

            CellsModified++;

          }  // END if inside radius

        }  // END i-direction
      }  // END j-direction
    }  // END k-direction
  }  // END Pop III sphere

  /***********************************************************************
          BARYON REMOVAL AFTER ACCRETION OR STAR PARTICLE CREATION
         -- Enforce a minimum temperature for cold gas accretion --
  ************************************************************************/

  Eint nc;
  Real rho_change;
  ionizedFraction = 0.999;  // Assume an initial HII region

  if (cstar->FeedbackFlag == FORMATION) {
    index = 0;
    //if (cstar->type == PopII)
    //MinimumTemperature = (MultiSpecies > 1) ? 1e3 : 1e4;

    /* For the initial Stroemgren sphere, pre-calculate the numerator
       of the photo-ionization and photo-heating terms and also absorb
       the unit conversions and (1/4pi) into the cross-section. */

    sigma_HI *= (double)TimeUnits / ((double)LengthUnits * (double)LengthUnits) / (4.0 * pi);

    /* Get photo-ionization fields */

    Eint kphHINum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
    Eint gammaNum;
    IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                    kphHMNum, kdissH2IINum);

    for (k = 0; k < GridDimension[2]; k++) {
      delz = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - cstar->pos[2];
      sz = enzo::sign(delz);
      delz = fabs(delz);
      delz = enzo::min(delz, DomainWidth[2] - delz);

      for (j = 0; j < GridDimension[1]; j++) {
        dely = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - cstar->pos[1];
        sy = enzo::sign(dely);
        dely = fabs(dely);
        dely = enzo::min(dely, DomainWidth[1] - dely);

        for (i = 0; i < GridDimension[0]; i++, index++) {
          delx = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - cstar->pos[0];
          sx = enzo::sign(delx);
          delx = fabs(delx);
          delx = enzo::min(delx, DomainWidth[0] - delx);

          radius2 = delx * delx + dely * dely + delz * delz;
          if (radius2 <= radius * radius) {
            radius2 =
                enzo::max(radius2, 0.0625 * CellWidth[0][i] * CellWidth[0][i]);  // (0.25*dx)^2

            if (MetallicityField == TRUE)
              metallicity = BaryonField[MetalNum][index] / BaryonField[DensNum][index];
            else
              metallicity = 0;

            fhz = fh * (1 - metallicity);
            fhez = (1 - fh) * (1 - metallicity);

            // Save ratio to adjust metal densities accordingly to keep the
            // metallicities unchanged, preserving volumetric 0.5*B^2 under MHD.
            OldDensity = BaryonField[DensNum][index];
            const Real oldGE = cell_old_ge(index, OldDensity);
            rho_change = EjectaDensity / OldDensity;
            BaryonField[DensNum][index] = EjectaDensity;
            if (is_mhd && !is_zeus) {
              cell_write_energy(index, EjectaDensity, oldGE);
            }

            if (MultiSpecies) {
              BaryonField[DeNum][index] = BaryonField[DensNum][index] * ionizedFraction;
              BaryonField[HINum][index] = BaryonField[DensNum][index] * (1 - ionizedFraction) * fhz;
              BaryonField[HIINum][index] = BaryonField[DensNum][index] * ionizedFraction * fhz;
              BaryonField[HeINum][index] =
                  BaryonField[DensNum][index] * (1 - ionizedFraction) * fhez;
              BaryonField[HeIINum][index] = BaryonField[DensNum][index] * (ionizedFraction)*fhez;
              BaryonField[HeIIINum][index] = 1e-10 * BaryonField[DensNum][index];
            }
            if (MultiSpecies > 1) {
              BaryonField[HMNum][index] = tiny_number;
              BaryonField[H2INum][index] = tiny_number;
              BaryonField[H2IINum][index] = tiny_number;
            }
            if (MultiSpecies > 2) {
              BaryonField[DINum][index] = BaryonField[DensNum][index] * fh *
                                          CoolData.DeuteriumToHydrogenRatio * (1 - ionizedFraction);
              BaryonField[DIINum][index] = BaryonField[DensNum][index] * fh *
                                           CoolData.DeuteriumToHydrogenRatio * ionizedFraction;
              BaryonField[HDINum][index] = tiny_number * BaryonField[DensNum][index];
            }

            for (nc = 0; nc < ncolor; nc++) {
              if (MetalNumArray[nc] > 0) {
                BaryonField[MetalNumArray[nc]][index] *= rho_change;
              }
            }

            CellsModified++;

          }  // END if inside radius

        }  // END i-direction
      }  // END j-direction
    }  // END k-direction
  }  // END star birth

  /***********************************************************************
                             POPIII - Color field
  ************************************************************************/

  if (cstar->FeedbackFlag == COLOR_FIELD) {
    Eint CellsModified2 = 0;

    Eint ColorField = FindField(ForbiddenRefinement, FieldType, NumberOfBaryonFields);
    if (ColorField < 0)
      ENZO_FAIL("Couldn't Find Color Field!");
    index = 0;

    for (k = 0; k < GridDimension[2]; k++) {
      delz = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k] - cstar->pos[2];
      sz = enzo::sign(delz);
      delz = fabs(delz);
      delz = enzo::min(delz, DomainWidth[2] - delz);

      for (j = 0; j < GridDimension[1]; j++) {
        dely = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j] - cstar->pos[1];
        sy = enzo::sign(dely);
        dely = fabs(dely);
        dely = enzo::min(dely, DomainWidth[1] - dely);

        for (i = 0; i < GridDimension[0]; i++, index++) {
          delx = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i] - cstar->pos[0];
          sx = enzo::sign(delx);
          delx = fabs(delx);
          delx = enzo::min(delx, DomainWidth[0] - delx);

          radius2 = delx * delx + dely * dely + delz * delz;
          if (radius2 <= radius * radius) {
            BaryonField[ColorField][index] = BaryonField[DensNum][index];

            CellsModified++;
            CellsModified2++;

          }  // END if inside radius

        }  // END i-direction
      }  // END j-direction
    }  // END k-direction
    enzo::print(stderr, "CellsModified: {}\n", CellsModified2);
  }

  /* Now it's done, unmark. */

  //cstar->FeedbackFlag = NO_FEEDBACK;

  return SUCCESS;
}
