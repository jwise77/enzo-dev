/***********************************************************************
/
/  BUG-FIXED STATELESS INDIVIDUAL STAR FORMATION MAKER
/
/  PURPOSE:
/    Forms individual star particles (Pop I/II >= M_floor, Pop III via
/    Chiaki et al. 2017 C/Fe or total-Z threshold, and pooled passive
/    unresolved < M_floor particles) from cold, Jeans-unstable, converging
/    gas stencils while enforcing six conservation and determinism invariants:
/      1. Resets metal_mass & H2_mass before the 3^3 stencil sum (no
/         double-counting of the central cell).
/      2. Uses `continue` (not `break`) when a stencil lacks enough gas
/         to sample IndividualStarIMFUpperMassCutoff.
/      3. Uses stateless SplitMix64 RNG keyed by
/         (seed, grid_id, linear_cell_idx, root_cycle, draw_k) for 100%
/         MPI rank-count and decomposition invariance.
/      4. Removes gas mass consistently in solar-mass / code-density units
/         while preserving velocity, specific internal energy, fixed-B^2
/         magnetic energy, passive scalar fractions, and charge neutrality.
/      5. Assigns unresolved < M_floor pooled stars positive particle type
/         +PARTICLE_TYPE_INDIVIDUAL_STAR_UNRESOLVED so they remain strictly
/         passive in RankParticleStore (0 entries in RankStarTable).
/      6. Stages birth elemental & nucleosynthetic channel mass fractions
/         into RankStarChemicalTable via FIFO pre-ID grid birth records.
/
************************************************************************/

#ifndef ENZO_STAR_INDIVIDUAL_STAR_MAKER_H_
#define ENZO_STAR_INDIVIDUAL_STAR_MAKER_H_

#include "macros_and_parameters.h"

class grid;

namespace enzo::star {

int RunIndividualStarMakerOnGrid(grid &g, const Real *dmfield, const Real *temperature,
                                 Real time_step_code, int max_new_particles,
                                 int &num_new_particles_inout, grid &temp_particle_grid,
                                 bool color_fields_are_fractions = true, int level = 0);

}  // namespace enzo::star

#endif  // ENZO_STAR_INDIVIDUAL_STAR_MAKER_H_
