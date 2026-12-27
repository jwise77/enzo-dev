#ifndef ENZO_MUST_REFINE_PARTICLE_MASS_BINS_H_
#define ENZO_MUST_REFINE_PARTICLE_MASS_BINS_H_

#include "macros_and_parameters.h"
#include "global_data.h"

struct LevelHierarchyEntry;
struct TopGridData;

int DetectMustRefineParticleMassBins(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData);

// Returns the target AMR level for a dark-matter or must-refine particle given its
// integer IC grid level stored in ParticleAttribute[DM_BIRTH_GRID_LEVEL_ATTR_INDEX].
// Falls back to MustRefineParticlesRefineToLevel when mass-bin refinement is inactive,
// and to MaximumRefinementLevel if birth_ic_level is unrecognized (conservative).
inline int GetMustRefineParticleBinTargetLevel(int birth_ic_level) noexcept {
  if (MustRefineParticlesNumMassBins <= 0 || !MustRefineParticlesMassBinsDetected) {
    return MustRefineParticlesRefineToLevel;
  }
  for (int bin = 0; bin < MustRefineParticlesNumMassBins; ++bin) {
    if (MustRefineParticlesMassBinICLevel[bin] == birth_ic_level) {
      return MustRefineParticlesBinTargetLevel[bin];
    }
  }
  return MaximumRefinementLevel;
}

#endif  // ENZO_MUST_REFINE_PARTICLE_MASS_BINS_H_
