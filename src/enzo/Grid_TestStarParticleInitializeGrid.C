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
#include "ActiveParticle.h"
#include "ActiveParticle_SmartStar.h"

Eint grid::TestStarParticleInitializeGrid(Real TestStarParticleStarMass, Real *Initialdt,
                                          FLOAT TestStarParticleStarVelocity[],
                                          FLOAT TestStarParticleStarPosition[],
                                          Eint TestStarParticleIsothermalSphere,
                                          Eint TestStarParticleUseSmartStar,
                                          Real TestStarParticleSmartStarAge) {
  /* declarations */

  Real CentralMass = 1.0;
  Eint i, dim;

  /* Keep NumberOfParticleAttributes consistent across all MPI ranks. */

  if (NumberOfParticleAttributes < 4)
    NumberOfParticleAttributes = 4;

  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* Get Units. */

  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1;
  double MassUnits = 1;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               &MassUnits, Time) == FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  /* Set isothermal sphere density profile. Default diameter equals the box size. */
  if (TestStarParticleIsothermalSphere) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    const FLOAT min_r2 = FLOAT(0.25) * CellWidth[0][0] * CellWidth[0][0];
    const FLOAT box_w = DomainRightEdge[0] - DomainLeftEdge[0];
    const FLOAT max_r2 = FLOAT(0.25) * box_w * box_w;
    for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
      const FLOAT dz =
          TestStarParticleStarPosition[2] - (CellLeftEdge[2][k] + 0.5 * CellWidth[2][k]);
      const FLOAT dz2 = dz * dz;
      for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        const FLOAT dy =
            TestStarParticleStarPosition[1] - (CellLeftEdge[1][j] + 0.5 * CellWidth[1][j]);
        const FLOAT dr2_0 = dy * dy + dz2;
        Eint index = GRIDINDEX_NOGHOST(GridStartIndex[0], j, k);
        for (Eint ii = GridStartIndex[0]; ii <= GridEndIndex[0]; ii++, index++) {
          const FLOAT dx =
              TestStarParticleStarPosition[0] - (CellLeftEdge[0][ii] + 0.5 * CellWidth[0][ii]);
          const FLOAT dr2 = enzo::max(dr2_0 + dx * dx, min_r2);
          if (dr2 < max_r2) {
            const Real factor = static_cast<Real>(max_r2 / dr2);
            for (Eint field = 0; field < NumberOfBaryonFields; field++) {
              if (FieldTypeIsDensity(FieldType[field])) {
                BaryonField[field][index] *= factor;
              }
            }
          }
        }
      }
    }
  }

  /* Set Central Mass in simulation units */

  CentralMass = TestStarParticleStarMass * SolarMass * pow(LengthUnits * CellWidth[0][0], -3.0) /
                DensityUnits;

  enzo::print("Central Mass: {:f} \n", CentralMass);

  /* Set number of particles for this grid and allocate space. */

  if (TestStarParticleUseSmartStar == 0) {
    NumberOfParticles = 1;
    this->AllocateNewParticles(NumberOfParticles);
    for (Eint attr = 0; attr < NumberOfParticleAttributes; attr++)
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
    np->BirthTime = Time;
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
    np->StellarAge = TestStarParticleSmartStarAge * Myr_s / TimeUnits;
    np->NotEjectedMass = 0.0;
    np->PushAccretionSample(Real(0.0), Time);
    np->PushAccretionSample(Real(0.0), Time + Real(1e-6));
    np->RadiationLifetime = 20.0 * Myr_s / TimeUnits;

    this->AddActiveParticle(np);
    delete np;
  }

  return SUCCESS;
}
