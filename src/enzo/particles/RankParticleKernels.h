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
/      5. ExchangeAndDepositRefinementZones (shared distributed AMR refinement
/                                            zone NBX + CPU/GPU bitmask stamp)
/      6. ComputeRankParticleCflTimestepLevel (unpadded particle CFL min)
/
************************************************************************/

#ifndef ENZO_PARTICLES_RANK_PARTICLE_KERNELS_H_
#define ENZO_PARTICLES_RANK_PARTICLE_KERNELS_H_

#include <cstdint>
#include <vector>

#include "EnzoMpiTags.h"
#include "EnzoTarget.h"
#include "macros_and_parameters.h"

class grid;
struct HierarchyEntry;
struct LevelHierarchyEntry;

namespace enzo::particles {

ENZO_BEGIN_DECLARE_TARGET
enum class RefinementZoneShape : std::uint8_t {
  kBoxLinf = 0,   // Active-interior cubic zone: max_d |c_d - p_d| <= radius
  kSphereL2 = 1,  // Full-grid spherical zone: sum_d |c_d - p_d|^2 <= (radius + dx)^2
};

struct RefinementZonePOD {
  Coord pos[3];
  Coord radius;
  std::uint8_t shape;
  std::uint8_t include_ghost_reach;
  std::uint8_t pad[2];
};
ENZO_END_DECLARE_TARGET

bool AdvanceRankParticlesLevel(HierarchyEntry *Grids[], int NumberOfGrids, int level);

bool DepositRankParticlesToLevel(HierarchyEntry *Grids[], int StartGrid, int EndGrid, int level,
                                 FLOAT EvaluateTime);

bool CanInterpolateRankParticleAccelerationsLevel(grid *const *Grids, int NumberOfGrids, int level,
                                                  int DiffType = 0);

bool InterpolateRankParticleAccelerationsLevel(grid *const *Grids, int NumberOfGrids, int level,
                                               int DiffType = 0, bool do_sync = true,
                                               bool *used_direct_stream_out = nullptr);

bool DepositRankParticleFlaggingLevel(LevelHierarchyEntry *LevelArray[], int level,
                                      int ParticleMassMethod, int MustRefineMethod, bool AllLocal);

int DepositLocalGridRefinementZoneHost(grid &g, int level, const RefinementZonePOD &zone,
                                       int ParticleMassMethod = INT_UNDEFINED,
                                       int MustRefineMethod = INT_UNDEFINED, bool additive = false,
                                       bool allocate_pmff_if_missing = true);

int ExchangeAndDepositRefinementZones(LevelHierarchyEntry *LevelArray[], int level,
                                      const std::vector<RefinementZonePOD> &local_zones,
                                      int nbx_tag = enzo::mpi::Tag::kDepositPmFlagNbx,
                                      int ParticleMassMethod = INT_UNDEFINED,
                                      int MustRefineMethod = INT_UNDEFINED, bool additive = false,
                                      bool allocate_pmff_if_missing = true);

bool ComputeRankParticleCflTimestepLevel(HierarchyEntry *Grids[], int NumberOfGrids, int level,
                                         FLOAT a_exp, Real &out_dt_particles,
                                         Real *out_merged_mesh_dt = nullptr,
                                         bool *merged_mesh_done = nullptr);

bool TryConsumeRankPMFFBitmask(int level, grid *const *grids, int ngrids,
                               const std::uint32_t *&d_bits_out,
                               std::int64_t *per_grid_word_off_out);

void ReleaseRankPMFFBitmask() noexcept;

}  // namespace enzo::particles

#endif  // ENZO_PARTICLES_RANK_PARTICLE_KERNELS_H_
