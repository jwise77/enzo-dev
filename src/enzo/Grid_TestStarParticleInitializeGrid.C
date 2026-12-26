/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE GRID FOR A STAR PARTICLE TEST)
/
/  written by: Greg Bryan
/  date:       June, 2012
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include "preincludes.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "phys_constants.h"
#include "EnzoEOS.h"
#include "ActiveParticle.h"
#include "ActiveParticle_SmartStar.h"

/* Initialize a single star or SmartStar test particle with optional isothermal sphere.

   Purpose: Configures either a standard star particle or an active SmartStar particle
   at TestStarParticleStarPosition with optional r^-2 density profile shaping for
   stellar feedback and accretion unit tests.

   Physics & Units: When TestStarParticleIsothermalSphere is enabled, density fields
   within radius box_w/2 (floored at 0.5*dx) are scaled by max_r2 / r^2 while updating
   thermal and total energy at fixed magnetic field via enzo::eos helpers. Star mass is
   converted from M_sun into code particle density units (M_sun / dx^3 / DensityUnits),
   and velocity is converted from km/s via 1e5 * TimeUnits / LengthUnits.

   Algorithm Steps:
     Step 1: Enforce NumberOfParticleAttributes >= 4 on all ranks and fetch code units.
     Step 2: Apply optional truncated r^-2 isothermal sphere scaling on active cells.
     Step 3: Convert central particle mass into code density units.
     Step 4: Allocate standard PARTICLE_TYPE_STAR or ActiveParticleType_SmartStar.

   MPI/Residency Invariants: Particle attribute count is synchronized across all MPI
   ranks before early exit on non-owning ranks; baryon fields are explicitly brought
   to host read-write residency before in-place profile modification. */
int grid::TestStarParticleInitializeGrid(Real TestStarParticleStarMass, Real *Initialdt,
                                         FLOAT TestStarParticleStarVelocity[],
                                         FLOAT TestStarParticleStarPosition[],
                                         int TestStarParticleIsothermalSphere,
                                         int TestStarParticleUseSmartStar,
                                         Real TestStarParticleSmartStarAge) {
  /* declarations */

  Real CentralMass = 1.0;
  int i, dim;

  // Step 1: Ensure consistent particle attribute count across ranks and fetch units.

  if (NumberOfParticleAttributes < 4)
    NumberOfParticleAttributes = 4;

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1;
  double MassUnits = 1;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               &MassUnits, Time) == FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  // Step 2: Superimpose truncated r^-2 isothermal sphere profile on host baryon fields.
  if (TestStarParticleIsothermalSphere) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    const bool is_mhd = enzo::eos::is_mhd_active();
    const bool is_zeus = enzo::eos::is_zeus_hydro();
    const bool use_dual = (DualEnergyFormalism != 0);
    int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0;
    int B1Num = 0, B2Num = 0, B3Num = 0;
    if (is_mhd) {
      if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                           B2Num, B3Num) == FAIL) {
        ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
      }
    }
    const FLOAT min_r2 = FLOAT(0.25) * CellWidth[0][0] * CellWidth[0][0];
    const FLOAT box_w = DomainRightEdge[0] - DomainLeftEdge[0];
    const FLOAT max_r2 = FLOAT(0.25) * box_w * box_w;
    for (int k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
      const FLOAT dz =
          TestStarParticleStarPosition[2] - (CellLeftEdge[2][k] + 0.5 * CellWidth[2][k]);
      const FLOAT dz2 = dz * dz;
      for (int j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        const FLOAT dy =
            TestStarParticleStarPosition[1] - (CellLeftEdge[1][j] + 0.5 * CellWidth[1][j]);
        const FLOAT dr2_0 = dy * dy + dz2;
        int index = GRIDINDEX_NOGHOST(GridStartIndex[0], j, k);
        for (int ii = GridStartIndex[0]; ii <= GridEndIndex[0]; ii++, index++) {
          const FLOAT dx =
              TestStarParticleStarPosition[0] - (CellLeftEdge[0][ii] + 0.5 * CellWidth[0][ii]);
          const FLOAT dr2 = enzo::max(dr2_0 + dx * dx, min_r2);
          if (dr2 < max_r2) {
            // Scale density species by (R_max/r)^2 and preserve B-field thermal energy under MHD.
            const Real factor = static_cast<Real>(max_r2 / dr2);
            Real old_ge = 0.0;
            Real vx = 0.0, vy = 0.0, vz = 0.0, bx = 0.0, by = 0.0, bz = 0.0;
            if (is_mhd) {
              vx = BaryonField[Vel1Num][index];
              vy = (GridRank > 1) ? BaryonField[Vel2Num][index] : Real(0);
              vz = (GridRank > 2) ? BaryonField[Vel3Num][index] : Real(0);
              bx = BaryonField[B1Num][index];
              by = BaryonField[B2Num][index];
              bz = BaryonField[B3Num][index];
              const Real ge_field = (use_dual && GENum >= 0) ? BaryonField[GENum][index] : Real(0);
              old_ge = enzo::eos::extract_internal_energy(
                  BaryonField[TENum][index], ge_field, BaryonField[DensNum][index], vx, vy, vz, bx,
                  by, bz, use_dual && GENum >= 0, true, is_zeus);
            }
            for (int field = 0; field < NumberOfBaryonFields; field++) {
              if (FieldTypeIsDensity(FieldType[field])) {
                BaryonField[field][index] *= factor;
              }
            }
            if (is_mhd) {
              Real *ge_ptr = (use_dual && GENum >= 0) ? &BaryonField[GENum][index] : nullptr;
              enzo::eos::update_mass_and_thermal_at_fixed_B(
                  BaryonField[DensNum][index], vx, vy, vz, bx, by, bz, old_ge,
                  BaryonField[TENum][index], ge_ptr, use_dual && GENum >= 0, true, is_zeus);
            }
          }
        }
      }
    }
  }

  // Step 3: Convert star mass from M_sun into code particle density units.

  CentralMass = TestStarParticleStarMass * SolarMass * pow(LengthUnits * CellWidth[0][0], -3.0) /
                DensityUnits;

  enzo::print("Central Mass: {:f} \n", CentralMass);

  // Step 4: Create either a standard star particle or an active SmartStar particle.

  if (TestStarParticleUseSmartStar == 0) {
    NumberOfParticles = 1;
    this->AllocateNewParticles(NumberOfParticles);
    for (int attr = 0; attr < NumberOfParticleAttributes; attr++)
      ParticleAttribute[attr][0] = 0.0;
    enzo::print("Allocated {} particles\n", NumberOfParticles);

    /* Set particle IDs and types */

    for (i = 0; i < NumberOfParticles; i++) {
      ParticleNumber[i] = i;
      ParticleType[i] = PARTICLE_TYPE_STAR;
    }

    /* Set central particle. */
    for (dim = 0; dim < GridRank; dim++) {
      ParticlePosition[dim][0] =
          TestStarParticleStarPosition[dim] * (DomainLeftEdge[dim] + DomainRightEdge[dim]) +
          0.5 * CellWidth[0][0];
      ParticleVelocity[dim][0] = TestStarParticleStarVelocity[dim] * 1e5 * TimeUnits / LengthUnits;
    }
    ParticleMass[0] = CentralMass;
    ParticleAttribute[0][0] = Time + 1e-7;

    if (STARFEED_METHOD(UNIGRID_STAR))
      ParticleAttribute[1][0] = 10.0 * Myr_s / TimeUnits;
    if (STARFEED_METHOD(MOM_STAR)) {
      if (StarMakerExplosionDelayTime >= 0.0)
        ParticleAttribute[1][0] = 1.0;
      else
        ParticleAttribute[1][0] = 10.0 * Myr_s / TimeUnits;
    }

    ParticleAttribute[2][0] = 0.0;  // Metal fraction
    ParticleAttribute[3][0] = 0.0;  // metalfSNIa
  } else {
    const Real AccretionRadiusCells = 3.0;
    ActiveParticleType_SmartStar *np = new ActiveParticleType_SmartStar();
    np->level = 0;
    np->GridID = 0;
    np->CurrentGrid = this;
    np->Mass = CentralMass;
    np->oldmass = CentralMass;
    np->BirthTime = Time - static_cast<FLOAT>(TestStarParticleSmartStarAge * Myr_s / TimeUnits);
    np->DynamicalTime = 0.0;
    np->type = np->GetEnabledParticleID();
    np->Metallicity = 0.0;
    for (dim = 0; dim < GridRank; dim++) {
      np->pos[dim] =
          TestStarParticleStarPosition[dim] * (DomainLeftEdge[dim] + DomainRightEdge[dim]) +
          0.5 * CellWidth[0][0];
      np->vel[dim] = TestStarParticleStarVelocity[dim] * 1e5 * TimeUnits / LengthUnits;
    }
    np->AccretionRadius = AccretionRadiusCells * CellWidth[0][0];
    np->InfluenceRadius = AccretionRadiusCells * static_cast<Real>(CellWidth[0][0]);
    np->RadiationLifetime = 20.0 * Myr_s / TimeUnits;
    np->StellarAge = np->RadiationLifetime;
    np->NotEjectedMass = 0.0;
    np->PushAccretionSample(Real(0.0), Time);
    np->PushAccretionSample(Real(0.0), Time + Real(1e-6));

    this->AddActiveParticle(np);
    delete np;
  }

  return SUCCESS;
}
