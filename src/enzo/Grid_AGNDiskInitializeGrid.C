#include <stdio.h>
#include <stdlib.h>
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
#include "EnzoProblemInitHelpers.h"
#include "phys_constants.h"

Real gasdev();

/*
 * Purpose:
 *   Initializes a 3D circum-black-hole or circumbinary accretion disk with
 *   optional central black hole particles for the AGNDisk test problem.
 *
 * Physics & Discretization:
 *   Registers hydro/MHD, multi-species, radiative transfer, and potential
 *   fields, then converts input DiskDensity, DiskTemperature, DiskRadius, and
 *   DiskHeight (code units) and BlackHoleMass (solar masses) using GetUnits.
 *   Within R < DiskRadius and |Z| < 0.5 * DiskHeight, DiskType selects:
 *     (1) 1/(R + DiskHeight) radial disk with enclosed disk self-mass,
 *     (2) uniform circumbinary disk with solid-body core inside 0.5 * a, or
 *     (3) circumbinary disk with a 1000x central gap inside 1.6 * a,
 *   where a = ExternalGravityRadius / LengthUnits. Ambient cells outside the
 *   disk are initialized at DiskDensity / 1000 and DiskTemperature * 1000.
 *   TotalEnergy includes thermal energy, kinetic energy, and (under MHD_RK)
 *   vertical magnetic field energy (556.3 G converted via MagneticUnits).
 *
 * Algorithm Steps:
 *   Step 1: Apply HydroRK field schema, resolve CGS/code units, and allocate.
 *   Step 2: Populate disk/ambient density, rotation velocity, species, energy.
 *   Step 3: Create central single or binary BH particle(s) per BlackHoleType.
 *
 * Residency & Invariants:
 *   Non-owning MPI ranks return after field schema registration. Gas fields
 *   are initialized only when UseGas != 0, and BlackHoleType == 3 creates a
 *   must-refine particle only at level == MaximumRefinementLevel.
 */
int grid::AGNDiskInitializeGrid(Real BlackHoleMass, int BlackHoleType, int DiskType,
                                Real DiskDensity, Real DiskTemperature, FLOAT DiskRadius,
                                FLOAT DiskHeight, int UseGas, int level) {
  /* declarations */

  int dim, i, j, k;
  int DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0;

  // Step 1: Register HydroRK/MHD/species/RT fields, resolve units, and allocate.

  enzo::init::HydroRKSchemaOptions schema_opts;
  schema_opts.use_gas = (UseGas != 0);
  schema_opts.include_mhd = true;
  schema_opts.include_species = true;
  schema_opts.include_rt = true;
  schema_opts.include_grav_potential = true;
  const enzo::init::FieldSchema schema = enzo::init::BuildHydroRKFieldSchema(schema_opts);
  this->ApplyFieldSchema(schema);
  [[maybe_unused]] const int iden = schema.find_or_zero(Density);
  [[maybe_unused]] const int ietot = schema.find_or_zero(TotalEnergy);
  [[maybe_unused]] const int ieint = schema.find_or_zero(InternalEnergy);
  [[maybe_unused]] const int iBx = schema.find_or_zero(Bfield1);
  [[maybe_unused]] const int iBy = schema.find_or_zero(Bfield2);
  [[maybe_unused]] const int iBz = schema.find_or_zero(Bfield3);
  [[maybe_unused]] const int iPhi = schema.find_or_zero(PhiField);
  const int ivel = schema.find_or_zero(Velocity1);
  DeNum = schema.find_or_zero(ElectronDensity);
  HINum = schema.find_or_zero(HIDensity);
  HIINum = schema.find_or_zero(HIIDensity);
  HeINum = schema.find_or_zero(HeIDensity);
  HeIINum = schema.find_or_zero(HeIIDensity);
  HeIIINum = schema.find_or_zero(HeIIIDensity);

  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  Real CosmologySimulationInitialFractionHII = 1.2e-5;
  Real CosmologySimulationInitialFractionHeII = 1.0e-14;
  Real CosmologySimulationInitialFractionHeIII = 1.0e-17;

  /* Set various units. */

  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1, TimeUnits, VelocityUnits,
       MagneticUnits;
  double MassUnits;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
  MassUnits = DensityUnits * pow(LengthUnits, 3);
  MagneticUnits = sqrt(DensityUnits * 4.0 * M_PI) * VelocityUnits;

  /* Set up the baryon field. */

  this->AllocateGrids();

  // Step 2: Populate cylindrical disk and ambient gas, species, and energies.

  if (UseGas) {
    Real density, Velocity[MAX_DIMENSION], temperature;
    FLOAT x, y = 0, z = 0;
    int n = 0;
    FLOAT xpos, ypos, cosphi, sinphi, R, Z;
    double vrot;

    for (k = 0; k < GridDimension[2]; k++) {
      for (j = 0; j < GridDimension[1]; j++) {
        for (i = 0; i < GridDimension[0]; i++, n++) {
          x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
          y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];
          z = CellLeftEdge[2][k] + 0.5 * CellWidth[2][k];

          density = DiskDensity / 1000.0;
          temperature = DiskTemperature * 1000.0;

          for (dim = 0; dim < MAX_DIMENSION; dim++) {
            Velocity[dim] = 0;
          }

          /* Find cylindrical coordinates from center. */
          xpos = x - 0.5;
          ypos = y - 0.5;

          R = sqrt(xpos * xpos + ypos * ypos);
          R = enzo::max(R, 0.5 * CellWidth[0][0]);
          Z = z - 0.5;
          cosphi = xpos / sqrt(xpos * xpos + ypos * ypos);
          sinphi = ypos / sqrt(xpos * xpos + ypos * ypos);

          if (R < DiskRadius && fabs(Z) < 0.5 * DiskHeight) {
            /* 1) Uniform */

            if (DiskType == 1) {
              density = DiskDensity * DiskRadius / (R + DiskHeight);
              temperature = DiskTemperature;
              double DiskMass = 2.0 * M_PI * DiskDensity * DiskHeight * DiskRadius *
                                (R - DiskHeight * log(R / DiskHeight + 1)) * MassUnits;
              double Mass = BlackHoleMass * SolarMass + DiskMass;
              enzo::print("BH={:g}, Disk={:g}, r={}\n", BlackHoleMass, DiskMass / SolarMass,
                          enzo::full_prec(R));
              vrot = sqrt(GravConst * Mass / (enzo::max(R, 5 * CellWidth[0][0]) * LengthUnits)) /
                     VelocityUnits;
              Velocity[0] = -vrot * sinphi;
              Velocity[1] = vrot * cosphi;

              // Add thermal noise
              /*for (dim = 0; dim < GridRank; dim++) {
		Velocity[dim] += gasdev()*sqrt(Gamma*temperature/Mu);
		}*/
            }

            /* 2) Circumbinary disk */

            if (DiskType == 2) {
              density = DiskDensity;
              temperature = DiskTemperature;
              FLOAT a = ExternalGravityRadius / LengthUnits;
              double Mdisk = DiskDensity * M_PI * R * R * DiskHeight * MassUnits;
              if (R > 0.5 * a) {
                vrot = sqrt(GravConst * (2.0 * BlackHoleMass * SolarMass + Mdisk) /
                            (R * LengthUnits)) /
                       VelocityUnits;
              } else {
                vrot = sqrt(GravConst * (2.0 * BlackHoleMass * SolarMass + Mdisk) /
                            (0.5 * a * LengthUnits)) *
                       R / (0.5 * a) / VelocityUnits;
              }
              Velocity[0] = -vrot * sinphi;
              Velocity[1] = vrot * cosphi;
            }

            /* 3) Circumbinary disk with a central gap*/

            if (DiskType == 3) {
              FLOAT a = ExternalGravityRadius / LengthUnits;
              if (R > 1.6 * a) {
                density = DiskDensity;
                temperature = DiskTemperature;
              } else {
                density = DiskDensity / 1000.0;
                temperature = DiskTemperature * 1000.0;
              }

              if (R > 0.5 * a) {
                vrot = sqrt(GravConst * 2.0 * BlackHoleMass * SolarMass / (R * LengthUnits)) /
                       VelocityUnits;
              } else {
                vrot = sqrt(GravConst * 2.0 * BlackHoleMass * SolarMass / (0.5 * a * LengthUnits)) *
                       R / (0.5 * a) / VelocityUnits;
              }
              Velocity[0] = -vrot * sinphi;
              Velocity[1] = vrot * cosphi;
            }
          }

          /* Set density. */

          BaryonField[iden][n] = density;

          /* If doing multi-species (HI, etc.), set these. */

          if (MultiSpecies == 1) {
            BaryonField[HIINum][n] = CosmologySimulationInitialFractionHII *
                                     CoolData.HydrogenFractionByMass * BaryonField[0][n];
            BaryonField[HeIINum][n] = CosmologySimulationInitialFractionHeII * BaryonField[0][n] *
                                      4.0 * (1.0 - CoolData.HydrogenFractionByMass);
            BaryonField[HeIIINum][n] = CosmologySimulationInitialFractionHeIII * BaryonField[0][n] *
                                       4.0 * (1.0 - CoolData.HydrogenFractionByMass);
            BaryonField[HeINum][n] = (1.0 - CoolData.HydrogenFractionByMass) * BaryonField[0][n] -
                                     BaryonField[HeIINum][n] - BaryonField[HeIIINum][n];

            BaryonField[HINum][n] =
                CoolData.HydrogenFractionByMass * BaryonField[0][n] - BaryonField[HIINum][n];

            BaryonField[DeNum][n] = BaryonField[HIINum][n] + 0.25 * BaryonField[HeIINum][n] +
                                    0.5 * BaryonField[HeIIINum][n];
          }

          /* Set Velocities. */

          for (dim = 0; dim < GridRank; dim++)
            BaryonField[ivel + dim][n] = Velocity[dim];

          /* Set energy (thermal and then total if necessary). */

          BaryonField[ietot][n] = temperature / ((Gamma - 1.0) * Mu);

          if (DualEnergyFormalism)
            BaryonField[ieint][n] = BaryonField[ietot][n];

          for (dim = 0; dim < GridRank; dim++) {
            BaryonField[ietot][n] += 0.5 * pow(BaryonField[ivel + dim][n], 2);
          }

          if (HydroMethod == MHD_RK) {
            BaryonField[iBx][n] = 0.0;
            BaryonField[iBy][n] = 0.0;
            BaryonField[iBz][n] = 556.3 / MagneticUnits;
            BaryonField[iPhi][n] = 0.0;
            BaryonField[ietot][n] += 0.5 * pow(BaryonField[iBz][n], 2) / density;
          }

        }  // end for i
      }  // end for j
    }  // end for k
  }  // if (UseGas)

  // Step 3: Spawn central single or binary BH particles per BlackHoleType.
  if (BlackHoleType == 3 && level == MaximumRefinementLevel) {
    double mass_p = BlackHoleMass * enzo::phys::SolarMass;
    mass_p /= MassUnits;
    double dx = CellWidth[0][0];
    double den_p = mass_p / pow(dx, 3);

    NumberOfParticles = 1;
    NumberOfStars = 1;
    //    MaximumParticleNumber = 1;
    this->AllocateNewParticles(NumberOfParticles);
    ParticleMass[0] = den_p;
    ParticleNumber[0] = 0;
    ParticleType[0] = PARTICLE_TYPE_MUST_REFINE;
    ParticlePosition[0][0] = 0.5 + 0.5 * dx;
    ParticlePosition[1][0] = 0.5 + 0.5 * dx;
    ParticlePosition[2][0] = 0.5 + 0.5 * dx;

    ParticleVelocity[0][0] = 0.0;
    ParticleVelocity[1][0] = 0.0;
    ParticleVelocity[2][0] = 0.0;
    ParticleAttribute[0][0] = 0.0;  // creation time
    ParticleAttribute[1][0] = 0;
    ParticleAttribute[2][0] = mass_p;
  }

  if (BlackHoleType == 1) {
    double mass_p = BlackHoleMass * enzo::phys::SolarMass;
    mass_p /= MassUnits;
    double dx = CellWidth[0][0];
    double den_p = mass_p / pow(dx, 3);

    NumberOfParticles = 1;
    this->AllocateNewParticles(NumberOfParticles);
    ParticleMass[0] = den_p;
    ParticleNumber[0] = 0;
    ParticleType[0] = PARTICLE_TYPE_DARK_MATTER;
    ParticlePosition[0][0] = 0.501;  // 0.6; // 0.55;
    ParticlePosition[1][0] = 0.501;
    ParticlePosition[2][0] = 0.501;

    ParticleVelocity[0][0] = 0.0;
    ParticleVelocity[1][0] = 0.0;
    ParticleVelocity[2][0] = 0.0;
    //ParticleAttribute[0][0] = 0.0; // creation time
    //ParticleAttribute[1][0] = t_dyn; // dynamical time
    //ParticleAttribute[2][0] = 0.0; //
  }

  if (BlackHoleType == 2) {
    double mass_p = 1.0e8 * SolarMass;
    mass_p /= MassUnits;
    double dx = CellWidth[0][0];
    double den_p = mass_p / pow(dx, 3);

    NumberOfParticles = 2;
    this->AllocateNewParticles(NumberOfParticles);

    ParticleMass[0] = den_p;
    ParticleNumber[0] = 0;
    ParticleType[0] = PARTICLE_TYPE_DARK_MATTER;
    ParticlePosition[0][0] = 0.55;
    ParticlePosition[1][0] = 0.51;
    ParticlePosition[2][0] = 0.51;

    ParticleMass[1] = den_p;
    ParticleNumber[1] = 1;
    ParticleType[1] = PARTICLE_TYPE_DARK_MATTER;
    ParticlePosition[0][1] = 0.45;
    ParticlePosition[1][1] = 0.51;
    ParticlePosition[2][1] = 0.51;

    ParticleVelocity[0][0] = 0.0;
    ParticleVelocity[1][0] = sqrt(0.5 * mass_p / 0.1);
    ParticleVelocity[2][0] = 0.0;

    ParticleVelocity[0][1] = 0.0;
    ParticleVelocity[1][1] = -sqrt(0.5 * mass_p / 0.1);
    ParticleVelocity[2][1] = 0.0;
  }

  return SUCCESS;
}
