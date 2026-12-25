/***********************************************************************
/
/  DIRECT RANK-SLICE PARTICLE KERNELS (CPU OPENMP & GPU OFFLOAD)
/
/  PURPOSE:
/    Replaces O(G_local) per-grid BatchTile and recursive HierarchyEntry
/    particle sweeps with single-launch O(N_level) / O(N_suffix) kernels
/    streaming directly over RankParticleStore's contiguous SoA channels:
/      1. AdvanceRankParticlesLevel       (kick-drift-kick push)
/      2. DepositRankParticlesToLevel     (level + descendant CIC/NGP + NBX)
/      3. InterpolateRankParticleAccelerationsLevel (store-backed CIC gather)
/      4. DepositRankParticleFlaggingLevel (Method 4 + Method 8 + 1-bit GPU
/                                           PMFF cache + SparseExchangeNBX)
/      5. ComputeRankParticleCflTimestepLevel (unpadded particle CFL min)
/
************************************************************************/

#ifndef ENZO_PARTICLES_RANK_PARTICLE_KERNELS_H_
#define ENZO_PARTICLES_RANK_PARTICLE_KERNELS_H_

#include <cstdint>

#include "macros_and_parameters.h"

class grid;
struct HierarchyEntry;
struct LevelHierarchyEntry;

namespace enzo::particles {

bool AdvanceRankParticlesLevel(HierarchyEntry *Grids[], int NumberOfGrids, int level);

bool DepositRankParticlesToLevel(HierarchyEntry *Grids[], int StartGrid, int EndGrid, int level,
                                 FLOAT EvaluateTime);

bool CanInterpolateRankParticleAccelerationsLevel(grid *const *Grids, int NumberOfGrids, int level,
                                                  int DiffType = 0);

bool InterpolateRankParticleAccelerationsLevel(grid *const *Grids, int NumberOfGrids, int level,
                                               int DiffType = 0);

bool DepositRankParticleFlaggingLevel(LevelHierarchyEntry *LevelArray[], int level,
                                      int ParticleMassMethod, int MustRefineMethod, bool AllLocal,
                                      bool force_host = false);

bool ComputeRankParticleCflTimestepLevel(HierarchyEntry *Grids[], int NumberOfGrids, int level,
                                         FLOAT a_exp, Real &out_dt_particles);

bool TryConsumeRankPMFFBitmask(int level, grid *const *grids, int ngrids,
                               const std::uint32_t *&d_bits_out,
                               std::int64_t *per_grid_word_off_out);

void ReleaseRankPMFFBitmask() noexcept;

}  // namespace enzo::particles

#endif  // ENZO_PARTICLES_RANK_PARTICLE_KERNELS_H_
