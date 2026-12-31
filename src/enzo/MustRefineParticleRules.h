/***********************************************************************
/
/  SINGLE-SOURCE MUST-REFINE PARTICLE (MRP) CLASSIFICATION HELPERS
/
/  PURPOSE:
/    Shared CPU/RankParticleStore classification rules for Method 8
/    must-refine particle flagging in nested cosmological zoom-in runs.
/    Ensures coarse root (L0) and intermediate nested DM particles
/    (e.g. L1 in an L2 zoom) are excluded from MRP flagging while
/    preserving finest-level high-resolution DM and explicit
/    PARTICLE_TYPE_MUST_REFINE / PARTICLE_TYPE_MBH particles.
/
************************************************************************/

#ifndef ENZO_MUST_REFINE_PARTICLE_RULES_H_
#define ENZO_MUST_REFINE_PARTICLE_RULES_H_

#include "EnzoTraits.h"
#include "EnzoTypes.h"
#include "macros_and_parameters.h"

namespace enzo::mrp {

// Resolves the finest nested IC generation level (e.g., 2 for an L0+L1+L2
// nested zoom) from StaticRefineRegionLevel, falling back to
// CosmologySimulationNumberOfInitialGrids - 1 or
// MustRefineParticlesRefineToLevel when static regions are unset.
inline int finest_nested_ic_level(const int *static_region_levels, int max_static_regions,
                                  int num_initial_grids, int mrp_refine_to_level) {
  int finest = 0;
  if (static_region_levels != nullptr) {
    for (int ireg = 0; ireg < max_static_regions; ++ireg) {
      if (static_region_levels[ireg] != INT_UNDEFINED) {
        finest = enzo::max(finest, static_region_levels[ireg] + 1);
      }
    }
  }
  if (finest == 0 && num_initial_grids > 1) {
    finest = num_initial_grids - 1;
  }
  if (finest == 0 && mrp_refine_to_level > 0) {
    finest = mrp_refine_to_level;
  }
  return finest;
}

// Computes the grid-level particle-mass-density upper bound for treating
// original PARTICLE_TYPE_DARK_MATTER particles as must-refine particles under
// MustRefineParticlesCreateParticles == 3 or 4.
//
// In Enzo, ParticleMass[i] is stored as mass density on its host grid:
//   m(g, level) = (OmegaDM / OmegaM) * RefineBy^(GridRank * (level - g))
// for a particle generated at IC level g. Only particles from the finest
// nested IC level (g >= finest_nested_level) qualify on levels strictly below
// finest_nested_level; root (g = 0) and intermediate coarse nested levels
// (0 < g < finest_nested_level, e.g. Level-1 coarse DM in an L2 zoom) are
// strictly excluded. On level >= finest_nested_level, returns 0 so only
// explicit PARTICLE_TYPE_MUST_REFINE (and PARTICLE_TYPE_MBH) particles qualify.
inline Real must_refine_dm_mass_threshold(int problem_type, int mrp_create, int level,
                                          int finest_nested_level, int grid_rank, int refine_by,
                                          Real omega_dm_now, Real omega_m_now) {
  if (problem_type != 30 || (mrp_create != 3 && mrp_create != 4)) {
    return Real(0.0);
  }
  if (level >= finest_nested_level || finest_nested_level <= 0 || grid_rank <= 0 ||
      refine_by <= 1 || omega_m_now <= Real(0.0)) {
    return Real(0.0);
  }

  Real cell_vol_ratio = Real(1.0);
  for (int d = 0; d < grid_rank; ++d) {
    cell_vol_ratio *= Real(refine_by);
  }

  const int coarse_delta = (finest_nested_level - 1) - level;
  Real coarse_scale = Real(1.0);
  for (int k = 0; k < coarse_delta; ++k) {
    coarse_scale *= cell_vol_ratio;
  }

  const Real uniform_l0 = omega_dm_now / omega_m_now;
  const Real m_next_coarse = uniform_l0 / coarse_scale;
  const Real m_finest = m_next_coarse / cell_vol_ratio;
  return Real(0.5) * (m_finest + m_next_coarse);
}

// Evaluates Method 8 primary eligibility (rule0) for a single particle.
inline bool is_must_refine_rule0(int ptype, Real pmass, bool original_particle,
                                 Real dm_mass_threshold) {
  return (ptype == PARTICLE_TYPE_MUST_REFINE || ptype == PARTICLE_TYPE_MBH) ||
         (pmass < dm_mass_threshold && ptype == PARTICLE_TYPE_DARK_MATTER && original_particle);
}

}  // namespace enzo::mrp

#endif  // ENZO_MUST_REFINE_PARTICLE_RULES_H_
