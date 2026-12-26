#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "PhotonPackage.h"
#include "CosmologyParameters.h"
#include "EnzoProblemInitHelpers.h"
#include "EnzoEOS.h"

double Gaussian(double cs);
double BE(double r);

Real InitialFractionHII = 0.0;
Real InitialFractionHeII = 0.0;
Real InitialFractionHeIII = 0.0;

/*
 * Purpose:
 *   Initializes a 3D collapsing cloud embedded in a uniform ambient medium,
 *   with optional MultiSpecies chemistry, radiative transfer fields, and a
 *   central must-refine particle.
 *
 * Physics & Discretization:
 *   Evaluates cell-centered radius r from sphere_position[sphere] (floored at
 *   0.1 * CellWidth[0][0]) in code units. Inside r_sphere, sphere_type selects:
 *     (1) uniform sphere via EOS,
 *     (2) uniform rotating sphere with isothermal internal energy cs_sphere^2/(Gamma-1),
 *     (3) Bonnor-Ebert sphere interpolated from be.dat (ksi_e = 6.451), or
 *     (4) flattened 1/r^2 profile rho_sphere / (1 + (3*r/r_sphere)^2).
 *   When MultiSpecies > 0, sets charge-conserving H/He/H2/D species fractions
 *   from InitialFraction* globals and CoolData.DeuteriumToHydrogenRatio.
 *
 * Algorithm Steps:
 *   Step 1: Register schema, resolve units, allocate grids, and load be.dat.
 *   Step 2: Populate hydro and MultiSpecies fields across all grid cells.
 *   Step 3: Optionally create a central must-refine particle at level == 0.
 *
 * Residency & Invariants:
 *   Non-owning MPI ranks return after field schema registration. Requires
 *   MultiSpecies >= 1 when RadiativeTransfer is enabled.
 */
int grid::Collapse3DInitializeGrid(int n_sphere, FLOAT r_sphere[MAX_SPHERES],
                                   FLOAT rc_sphere[MAX_SPHERES], Real rho_sphere[MAX_SPHERES],
                                   Real p_sphere[MAX_SPHERES], Real cs_sphere[MAX_SPHERES],
                                   FLOAT sphere_position[MAX_SPHERES][MAX_DIMENSION],
                                   Real omega_sphere[MAX_SPHERES], int sphere_type[MAX_SPHERES],
                                   Real rho_medium, Real p_medium, int level) {
  /* declarations */

  int dim, i, j, k, sphere;
  int DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0, HMNum = 0,
      H2INum = 0, H2IINum = 0, DINum = 0, DIINum = 0, HDINum = 0;

#ifdef TRANSFER
  if (RadiativeTransfer && (MultiSpecies < 1)) {
    enzo::print(stderr, "Grid_Collapse3DInitialize: Radiative Transfer but not MultiSpecies set");
    return FAIL;
  }
#endif

  // Step 1: Register HydroRK/species/RT schema, allocate grids, and load be.dat.
  enzo::init::HydroRKSchemaOptions schema_opts;
  schema_opts.include_species = true;
  schema_opts.include_rt = true;
  const enzo::init::FieldSchema schema = enzo::init::BuildHydroRKFieldSchema(schema_opts);
  this->ApplyFieldSchema(schema);
  [[maybe_unused]] const int iden = schema.find_or_zero(Density);
  [[maybe_unused]] const int ivx = schema.find_or_zero(Velocity1);
  [[maybe_unused]] const int ivy = schema.find_or_zero(Velocity2);
  [[maybe_unused]] const int ivz = schema.find_or_zero(Velocity3);
  [[maybe_unused]] const int ietot = schema.find_or_zero(TotalEnergy);
  [[maybe_unused]] const int ieint = schema.find_or_zero(InternalEnergy);
  DeNum = schema.find_or_zero(ElectronDensity);
  HINum = schema.find_or_zero(HIDensity);
  HIINum = schema.find_or_zero(HIIDensity);
  HeINum = schema.find_or_zero(HeIDensity);
  HeIINum = schema.find_or_zero(HeIIDensity);
  HeIIINum = schema.find_or_zero(HeIIIDensity);
  HMNum = schema.find_or_zero(HMDensity);
  H2INum = schema.find_or_zero(H2IDensity);
  H2IINum = schema.find_or_zero(H2IIDensity);
  DINum = schema.find_or_zero(DIDensity);
  DIINum = schema.find_or_zero(DIIDensity);
  HDINum = schema.find_or_zero(HDIDensity);

  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }
#ifdef TRANSFER
  NumberOfPhotonPackages = 0;
  PhotonPackages.clear();
#endif

  Real rhou, lenu, tempu, tu, velu;
  GetUnits(&rhou, &lenu, &tempu, &tu, &velu, Time);
  double massu = rhou * pow(lenu, 3);

  this->AllocateGrids();

  /* Initialize radiation fields */
#ifdef TRANSFER
  if (this->InitializeRadiativeTransferFields() == FAIL) {
    enzo::print(stderr, "\nError in InitializeRadiativeTransferFields.\n");
    return FAIL;
  }
#endif

  enzo::print("rho_sphere={:g}, cs_sphere={:g}, rho_medium={:g}, p_medium={:g}\n", rho_sphere[0],
              cs_sphere[0], rho_medium, p_medium);

  // if use BE sphere, read in the BE sphere density profile

  const char *filename = "be.dat";
  constexpr int kBeBins = 6401;
  Real radius[kBeBins];
  Real rho_be[kBeBins];

  if (sphere_type[0] == 3 || sphere_type[0] == 4) {
    FILE *fptr = fopen(filename, "r");
    if (fptr == NULL) {
      ENZO_VFAIL("Grid_Collapse3DInitializeGrid: cannot open {}\n", filename);
    }
    char line[MAX_LINE_LENGTH];
    for (int i = 0; i < kBeBins; i++) {
      if (fgets(line, MAX_LINE_LENGTH, fptr) == NULL) {
        enzo::print("BE sphere data not enough\n");
        return FAIL;
      }
      enzo::scan_values(line, radius[i], rho_be[i]);
    }
    fclose(fptr);
  }

  // Step 2: Evaluate sphere profiles per cell and populate hydro/species fields.
  Real rho, vel[3], eint, h, cs, dpdrho, dpde, v2;
  FLOAT sinphi, cosphi;
  int n = 0;
  for (k = 0; k < GridDimension[2]; k++) {
    for (j = 0; j < GridDimension[1]; j++) {
      for (i = 0; i < GridDimension[0]; i++, n++) {
        FLOAT x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        FLOAT y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
        FLOAT z = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k];

        rho = rho_medium;
        EOS(p_medium, rho_medium, eint, h, cs, dpdrho, dpde, EOSType, 1);
        for (dim = 0; dim < 3; dim++) {
          vel[dim] = 0.0;
        }

        /* Loop over spheres. */
        for (sphere = 0; sphere < n_sphere; sphere++) {
          /* Find distance from center. */

          FLOAT r = sqrt(pow(fabs(x - sphere_position[sphere][0]), 2) +
                         pow(fabs(y - sphere_position[sphere][1]), 2) +
                         pow(fabs(z - sphere_position[sphere][2]), 2));
          r = enzo::max(r, 0.1 * CellWidth[0][0]);

          if (r < r_sphere[sphere]) {
            FLOAT xpos, ypos;

            /* Compute position. */

            xpos = x - sphere_position[sphere][0];
            ypos = y - sphere_position[sphere][1];

            // compute the azimuthal angle
            cosphi = xpos / sqrt(xpos * xpos + ypos * ypos);
            sinphi = ypos / sqrt(xpos * xpos + ypos * ypos);

            /* 1. Uniform density */

            if (sphere_type[sphere] == 1) {
              rho = rho_sphere[sphere];
              EOS(p_sphere[sphere], rho, eint, h, cs, dpdrho, dpde, EOSType, 1);
              /*float ps;
	      EOS(ps, rho, eint, 0, 2);
	      printf("ps=%" GSYM", pm=%" GSYM", eint=%" GSYM"\n", ps, p_medium, eint);*/
            }

            /* 2. Uniform, uniformly rotating */

            if (sphere_type[sphere] == 2) {
              rho = rho_sphere[sphere];
              //rho *= (1.0 + 0.5*cos2phi);
              //rho *= (1.0 + 0.5*cos3phi);
              //EOS(p_sphere[sphere], rho, eint, h, cs, dpdrho, dpde, EOSType, 1);
              eint = pow(cs_sphere[sphere], 2) / (Gamma - 1.0);
              vel[0] = -omega_sphere[sphere] * ypos;
              vel[1] = omega_sphere[sphere] * xpos;
              enzo::print("cs={:g}, vel[0]={:g} ", cs, vel[0]);
              double mach_turb = 0.0;
              vel[0] += mach_turb * Gaussian(cs);
              vel[1] += mach_turb * Gaussian(cs);
              vel[2] += mach_turb * Gaussian(cs);
              //printf("vel[0]=%" GSYM" \n", vel[0]);
            }

            /* 3. Bonnor-Ebert sphere */

            if (sphere_type[sphere] == 3) {
              double ksi_e = 6.451;  // critical radius of BE sphere
              FLOAT r_be = r * ksi_e / r_sphere[sphere];
              // find the position of r_be in rho_be
              FLOAT dis_old = 1e10, dis;
              int n;
              for (n = 0; n < kBeBins; n++) {
                dis = fabs(radius[n] - r_be);
                if (dis > dis_old) {
                  break;
                } else {
                  dis_old = dis;
                }
              }
              if (n == kBeBins) {
                n = kBeBins - 1;
              }
              rho = rho_sphere[sphere] * rho_be[n];
              eint = pow(cs_sphere[sphere], 2) / (Gamma - 1.0);
              FLOAT cos2phi = cosphi * cosphi - sinphi * sinphi;
              FLOAT omega2 = 0.0;  //omega_sphere[sphere]; // velocity perturbation
              FLOAT omega = omega_sphere[sphere] + omega2 * cos2phi;
              //rho *= (1.0 + 0.5*(cos2phi+cos3phi0));
              //rho *= (1.0 + 0.1*cos2phi);
              vel[0] = -omega * ypos;
              vel[1] = omega * xpos;
              double mach_turb = 0.0;
              vel[0] += mach_turb * Gaussian(cs_sphere[sphere]);
              vel[1] += mach_turb * Gaussian(cs_sphere[sphere]);
              vel[2] += mach_turb * Gaussian(cs_sphere[sphere]);
            }

            /* 4. Flattened 1/r^2 sphere */

            if (sphere_type[sphere] == 4) {
              rho = rho_sphere[sphere] / (1.0 + pow(3.0 * r / r_sphere[sphere], 2));
              eint = pow(cs_sphere[sphere], 2) / (Gamma - 1.0);
              vel[0] = -omega_sphere[sphere] * ypos;
              vel[1] = omega_sphere[sphere] * xpos;
            }

          }  // if (r < r_sphere)
        }  // end: loop over spheres

        v2 = vel[0] * vel[0] + vel[1] * vel[1] + vel[2] * vel[2];
        BaryonField[iden][n] = rho;
        BaryonField[ivx][n] = vel[0];
        BaryonField[ivy][n] = vel[1];
        BaryonField[ivz][n] = vel[2];
        BaryonField[ietot][n] = eint + 0.5 * v2;

        if (DualEnergyFormalism) {
          BaryonField[ieint][n] = eint;
        }

        if (MultiSpecies > 0) {
          BaryonField[HIINum][n] =
              InitialFractionHII * CoolData.HydrogenFractionByMass * BaryonField[0][n];
          BaryonField[HeIINum][n] = InitialFractionHeII * BaryonField[0][n] * 4.0 *
                                    (1.0 - CoolData.HydrogenFractionByMass);
          BaryonField[HeIIINum][n] = InitialFractionHeIII * BaryonField[0][n] * 4.0 *
                                     (1.0 - CoolData.HydrogenFractionByMass);
          BaryonField[HeINum][n] = (1.0 - CoolData.HydrogenFractionByMass) * BaryonField[0][n] -
                                   BaryonField[HeIINum][n] - BaryonField[HeIIINum][n];

          BaryonField[HINum][n] =
              CoolData.HydrogenFractionByMass * BaryonField[0][n] - BaryonField[HIINum][n];

          if (MultiSpecies > 1) {
            BaryonField[HINum][n] -=
                BaryonField[HMNum][n] + BaryonField[H2IINum][n] + BaryonField[H2INum][n];
          }

          // electron "density": n_e * m_p
          BaryonField[DeNum][n] = BaryonField[HIINum][n] + 0.25 * BaryonField[HeIINum][n] +
                                  0.5 * BaryonField[HeIIINum][n];
          if (MultiSpecies > 1) {
            BaryonField[DeNum][n] += 0.5 * BaryonField[H2IINum][n] - BaryonField[HMNum][n];
          }

          /* Set Deuterium species (assumed to be negligible). */

          if (MultiSpecies > 2) {
            BaryonField[DINum][n] = CoolData.DeuteriumToHydrogenRatio * BaryonField[HINum][n];
            BaryonField[DIINum][n] = CoolData.DeuteriumToHydrogenRatio * BaryonField[HIINum][n];
            BaryonField[HDINum][n] = CoolData.DeuteriumToHydrogenRatio * BaryonField[H2INum][n];
          }
        }  // if (MultiSpecies > 0)

      }  // end loop over grid
    }
  }

  /* If needed, set a radiation field in the cell where the                                                                  
     sources resides to flag the cells by optical depth */

  /*FLOAT pos[3];
  int ci[3];
  RadiationSourceEntry *Source = GlobalRadiationSources->NextSource;

  if (RefineByOpticalDepth) {

    while (Source != NULL) {
      for (dim = 0; dim < MAX_DIMENSION; dim++) {
        pos[dim] = Source->Position[dim];
        ci[dim] = int((pos[dim] - GridLeftEdge[dim]) / CellWidth[dim][0]);
      }

      printf("PhotonTest[%" ISYM"]: Left edge = %" FSYM" %" FSYM" %" FSYM"\n", level, GridLeftEdge[0],
             GridLeftEdge[1], GridLeftEdge[2]);
      printf("PhotonTest[%" ISYM"]: source (%" FSYM" %" FSYM" %" FSYM") in %" ISYM" %" ISYM" %" ISYM"\n",
             level, pos[0], pos[1], pos[2], ci[0], ci[1], ci[2]);

      if (pos[0] >= GridLeftEdge[0] && pos[0] <= GridRightEdge[0] &&
          pos[1] >= GridLeftEdge[1] && pos[1] <= GridRightEdge[1] &&
          pos[2] >= GridLeftEdge[2] && pos[2] <= GridRightEdge[2]) {

        index = GRIDINDEX(ci[0], ci[1], ci[2]);
        BaryonField[kphHINum][index] = 1;

        printf("PhotonTest[%" ISYM"]: set kphHI in %" ISYM" %" ISYM" %" ISYM" (%" ISYM")\n",
               level, ci[0], ci[1], ci[2], index);
      } 

      Source = Source->NextSource;

    } 

  } */
  // Step 3: Optionally place a central must-refine particle on root level.
  int SetStarParticle = 0;

  if (SetStarParticle && level == 0) {
    double mass_p = 10.0 * enzo::phys::SolarMass;
    mass_p /= massu;
    double dx = CellWidth[0][0];
    double den_p = mass_p / pow(dx, 3);
    double t_dyn = sqrt(3 * enzo::phys::pi / (enzo::phys::GravConst * den_p * rhou));
    t_dyn /= tu;

    NumberOfParticles = 1;
    NumberOfStarParticles = 1;
    this->AllocateNewParticles(NumberOfParticles);
    ParticleMass[0] = den_p;
    ParticleNumber[0] = 0;
    ParticleType[0] = PARTICLE_TYPE_MUST_REFINE;
    ParticlePosition[0][0] = 0.501;  // 0.6; // 0.55;
    ParticlePosition[1][0] = 0.501;
    ParticlePosition[2][0] = 0.501;

    ParticleVelocity[0][0] = 0.0;
    ParticleVelocity[1][0] = 0.0;
    ParticleVelocity[2][0] = 0.0;
    ParticleAttribute[0][0] = 0.001;  // creation time
    ParticleAttribute[1][0] = t_dyn;  // dynamical time
    ParticleAttribute[2][0] = 0.0;    //
    enzo::print("NumberOfParticles = {}\n", NumberOfParticles);
  }

  enzo::print("np={}\n", NumberOfParticles);

  return SUCCESS;
}

/* generate random number using gaussian distribution, based on Numerical Recipe */

double Gaussian(double cs) {
  double mean = 0;
  double stdev = cs;
  double u1 = rand();
  u1 = u1 / RAND_MAX;
  double u2 = rand();
  u2 = u2 / RAND_MAX;
  double x = mean + stdev * sqrt(-2 * log(u1)) * cos(2 * M_PI * u2);

  return x;
}
