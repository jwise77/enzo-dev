/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE GRID FOR A SPHERICAL INFALL TEST)
/
/  written by: Greg Bryan
/  date:       August, 1995
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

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
#include "CosmologyParameters.h"
#include "Grid.h"
#include "EnzoProblemInitHelpers.h"
#include "SphericalInfall.h"

/*
 * Purpose: Initializes the grid for the Bertschinger (1985, ApJS 58, 39)
 * self-similar spherical infall test in an Einstein-de Sitter universe.
 *
 * Governing physics & references: Requires OmegaMatterNow == 1 and
 * OmegaBaryon + OmegaCDM == 1. Applies a central point-like overdensity
 * perturbation (InitialPerturbation) to a cold dark-matter lattice (when
 * NumberOfParticles > 0) and/or a uniform cold baryon fluid (UseBaryons).
 *
 * Algorithm steps:
 *   Step 1: Validate flat Einstein-de Sitter cosmology, register hydro and
 *           Grav_Potential fields, and check grid ownership.
 *   Step 2: Initialize the dark-matter particle lattice if NumberOfParticles
 *           is positive (currently reset to 0) and perturb the central particle.
 *   Step 3: If UseBaryons is set, allocate grids, initialize uniform density
 *           and near-zero energy, and add the central baryon overdensity.
 *   Step 4: Record SubgridsAreStatic.
 *
 * Residency & invariants: Registers fields collectively via ApplyFieldSchema
 * before returning early when ProcessorNumber != MyProcessorNumber.
 */
int grid::SphericalInfallInitializeGrid(Real InitialPerturbation, int UseBaryons,
                                        Real SphericalInfallOmegaBaryonNow,
                                        Real SphericalInfallOmegaCDMNow, int SubgridIsStatic) {
  // Step 1: Validate cosmology parameters and register baryon/potential fields.
  int dim, i, j, k, n, size, vel = 0;
  int ParticleDimension[MAX_DIMENSION], ParticleCenter[MAX_DIMENSION];
  ;
  Real DelParticle[MAX_DIMENSION], DelCenter[MAX_DIMENSION];
  ;

  /* Error check. */

  if (fabs(SphericalInfallOmegaBaryonNow + SphericalInfallOmegaCDMNow - 1.0) > 1.0e-4 ||
      fabs(OmegaMatterNow - 1.0) > 1.0e-4) {
    ENZO_FAIL("SphericalInfall only works for Omega = 1");
  }

  enzo::init::FieldSchema schema;
  if (UseBaryons) {
    schema.add_hydro(GridRank, false, DualEnergyFormalism != 0);
  }
  schema.add_grav_potential(WritePotential != 0, "Grav_Potential");
  this->ApplyFieldSchema(schema);
  vel = schema.find_or_zero(Velocity1);

  NumberOfParticles = 0;

  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  // Step 2: Populate dark-matter lattice and central perturbation if enabled.
  if (NumberOfParticles > 0) {
    /* Allocate space. */

    this->AllocateNewParticles(NumberOfParticles);

    /* Error check number of particles. */

    if (enzo::pow(enzo::nint(enzo::pow(NumberOfParticles, 1.0 / Real(GridRank))), Real(GridRank)) !=
        NumberOfParticles) {
      ENZO_VFAIL("NumberOfParticles must be N^{}.\n", GridRank)
    }

    /* Set ParticleDimension to be the number of particle per dim. */

    for (dim = 0; dim < GridRank; dim++)
      ParticleDimension[dim] = enzo::nint(enzo::pow(NumberOfParticles, 1.0 / Real(GridRank)));
    for (dim = GridRank; dim < MAX_DIMENSION; dim++) {
      ParticleDimension[dim] = 1;
      ParticleCenter[dim] = 0;
    }

    /* Compute: DelParticle - the interval between particles.
                ParticleCenter - index of the particle at the center of pert.
		DelCenter   - the amount to shift all particles to insure
		              the center particle is exactly at center. */

    for (dim = 0; dim < GridRank; dim++) {
      DelParticle[dim] = (GridRightEdge[dim] - GridLeftEdge[dim]) / Real(ParticleDimension[dim]);
      ParticleCenter[dim] = int((SphericalInfallCenter[dim] / DelParticle[dim] - 0.5));
      DelCenter[dim] =
          ((SphericalInfallCenter[dim] / DelParticle[dim] - 0.5) - Real(ParticleCenter[dim])) *
          DelParticle[dim];
      DelCenter[dim] = 0.;  // <- TA make it uniform
    }
    if (debug) {
      enzo::print("SphericalInfallInitialize: DelCenter = {:f} {:f} {:f}\n", DelCenter[0],
                  DelCenter[1], DelCenter[2]);
      enzo::print("SphericalInfallInitialize: ParticleCenter = {} {} {}\n", ParticleCenter[0],
                  ParticleCenter[1], ParticleCenter[2]);
    }

    /* Compute the number of active cells. */

    size = 1;
    for (dim = 0; dim < GridRank; dim++)
      size *= GridEndIndex[dim] - GridStartIndex[dim] + 1;

    /* Set particle positions, velocities and masses. */

    n = 0;
    for (k = 0; k < ParticleDimension[2]; k++)
      for (j = 0; j < ParticleDimension[1]; j++)
        for (i = 0; i < ParticleDimension[0]; i++, n++) {
          ParticlePosition[0][n] =
              (Real(i) + 0.5) * DelParticle[0] + GridLeftEdge[0] + DelCenter[0];
          if (GridRank > 1)
            ParticlePosition[1][n] =
                (Real(j) + 0.5) * DelParticle[1] + GridLeftEdge[1] + DelCenter[1];
          if (GridRank > 2)
            ParticlePosition[2][n] =
                (Real(k) + 0.5) * DelParticle[2] + GridLeftEdge[2] + DelCenter[2];

          for (dim = 0; dim < GridRank; dim++)
            ParticleVelocity[dim][n] = 0.0;

          ParticleMass[n] = SphericalInfallOmegaCDMNow * Real(size) / Real(NumberOfParticles);

          if (SubgridIsStatic == TRUE && ParticlePosition[0][n] > 0.2 &&
              ParticlePosition[0][n] < 0.7 && ParticlePosition[1][n] > 0.2 &&
              ParticlePosition[1][n] < 0.7 && ParticlePosition[2][n] > 0.2 &&
              ParticlePosition[2][n] < 0.7)
            ParticleMass[n] = tiny_number;

          // if (( i % 2) == 0.)
          //   ParticleMass[n] = tiny_number;

          ParticleNumber[n] = n;
          ParticleType[n] = PARTICLE_TYPE_DARK_MATTER;
        }

    /* Give the central particle density it's perturbation. */

    ParticleMass[(ParticleCenter[2]) * ParticleDimension[0] * ParticleDimension[1] +
                 (ParticleCenter[1]) * ParticleDimension[0] + (ParticleCenter[0])] +=
        InitialPerturbation * SphericalInfallOmegaCDMNow;
  }

  // Step 3: Initialize uniform baryon background and central perturbation.
  if (UseBaryons) {
    /* compute size of fields */

    size = 1;
    for (dim = 0; dim < GridRank; dim++)
      size *= GridDimension[dim];

    /* allocate fields */

    this->AllocateGrids();

    /* set density to cosmic mean and total energy to near zero. */

    for (i = 0; i < size; i++) {
      BaryonField[0][i] = SphericalInfallOmegaBaryonNow;
      BaryonField[1][i] = 1.0e-10;
    }

    /* Set central density. */

    BaryonField[0][(GridDimension[2] / 2) * GridDimension[0] * GridDimension[1] +
                   (GridDimension[1] / 2) * GridDimension[0] + (GridDimension[0] / 2)] +=
        InitialPerturbation * SphericalInfallOmegaBaryonNow;

    /* set velocities */

    for (dim = 0; dim < GridRank; dim++)
      for (i = 0; i < size; i++)
        BaryonField[vel + dim][i] = 0.0;

    /* If open boundary conditions, make the density into a spherical
       top hat. */

    Real Center =
        0.5 * (DomainRightEdge[0] - DomainLeftEdge[0]) + DomainLeftEdge[0] + 0.5 * CellWidth[0][0];
    enzo::print("SphericalInfall: Center = {:g}\n", Center);
    n = 0;
#if 0
    Real xpos, ypos, zpos, radius;
    if (GravityBoundaryType == TopGridIsolated)
      for (k = 0; k < GridDimension[2]; k++) {
	zpos = CellLeftEdge[2][k] + 0.5*CellWidth[2][k];
	for (j = 0; j < GridDimension[1]; j++) {
	  ypos = CellLeftEdge[1][j] + 0.5*CellWidth[1][j];
	  for (i = 0; i < GridDimension[0]; i++, n++) {
	    xpos = CellLeftEdge[0][i] + 0.5*CellWidth[0][i];
	    radius = sqrt(enzo::pow((zpos - Center), 2) + enzo::pow((ypos - Center),2) +
			  enzo::pow((xpos - Center), 2));
	    if (radius > Center - DomainLeftEdge[0] - 4.1*CellWidth[0][0]) {
	      BaryonField[0][n] *= 1.0e-5;
	      BaryonField[1][n] *= 1.0e+5; // to keep pressure balance
	    }
	  }
	}
      }
#endif

    /* Set internal energy if necessary. */

    if (DualEnergyFormalism)

      for (i = 0; i < size; i++)
        BaryonField[2][i] = BaryonField[1][i];

    /* Add thermal part to kinetic energy. */

    for (dim = 0; dim < GridRank; dim++)
      for (i = 0; i < size; i++)
        BaryonField[1][i] += 0.5 * BaryonField[vel + dim][i] * BaryonField[vel + dim][i];
  }

  // Step 4: Propagate static subgrid flag to the grid state.
  SubgridsAreStatic = SubgridIsStatic;

  return SUCCESS;
}
