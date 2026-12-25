/***********************************************************************
/
/  MONTE CARLO TRACER PARTICLE BARYONIC MASS-CYCLE ENGINE
/
/  PURPOSE:
/    Single-source stochastic baryonic mass-transfer primitives coupling
/    Eulerian gas cells, Star / RankParticleStore particles, and
/    ActiveParticle carriers (Genel et al. 2013, arXiv:1305.2195 Sec. 3.3;
/    Cadiou et al. 2019, arXiv:1810.11401 Sec. 2.3):
/      - Primitive A: Single-cell local formation & sink accretion
/      - Primitive B: Distributed multi-grid spherical sink & formation drain
/      - Primitive C: Local stencil & multi-grid spherical/jet mass return
/                     + optional supernova tagged-ejecta tracer injection
/      - Primitive D: Carrier-to-carrier mergers & true-deletion safety flush
/
************************************************************************/

#ifndef ENZO_MCTP_MC_TRACER_BARYON_CYCLE_H_
#define ENZO_MCTP_MC_TRACER_BARYON_CYCLE_H_

#include <cstddef>
#include <cstdint>
#include <vector>

#include "mctp/MonteCarloTracerTypes.h"

class grid;
struct LevelHierarchyEntry;

namespace enzo::mctp {

// Returns true when both Monte Carlo tracers and star/sink baryon coupling are enabled.
bool IsBaryonCycleActive() noexcept;

// Clears any uncommitted per-grid pending star / ActiveParticle baryon-cycle queues.
void ClearPendingBaryonCycleQueues() noexcept;

// ---------------------------------------------------------------------
// Primitive A: Single-cell / local grid gas -> carrier capture
// ---------------------------------------------------------------------

struct LocalCellSinkClaim {
  int cell_idx = -1;
  Real rho_pre = static_cast<Real>(0);
  Real drained_drho = static_cast<Real>(0);
  PINT existing_carrier_id = -1;  // >= 0 for existing sink, -1 for newborn ordinal
  int newborn_ordinal = -1;       // 0..num_newborn-1 when existing_carrier_id < 0
  Coord carrier_pos[3] = {Coord(0), Coord(0), Coord(0)};
};

struct LocalStencilSourceEvent {
  PINT existing_carrier_id = -1;  // >= 0 for existing particle, -1 for newborn ordinal
  int newborn_ordinal = -1;       // 0..num_newborn-1 when existing_carrier_id < 0
  Real pre_mass = static_cast<Real>(0);
  Real ejected_mass = static_cast<Real>(0);
  double ejected_code_mass = 0.0;
  int center_ijk[3] = {0, 0, 0};
  int dist_rad = 0;
  int dist_step = 0;
  int spawn_supernova_count = 0;
};

struct LocalExplicitCellSourceEvent {
  PINT carrier_id = -1;
  MCTracerCarrierType carrier_type = MCTracerCarrierType::kStarParticle;
  Real pre_mass = static_cast<Real>(0);
  Real ejected_mass = static_cast<Real>(0);
  std::vector<int> target_cells;
};

struct LocalSameGridMerger {
  PINT loser_id = -1;
  PINT winner_id = -1;
  Coord winner_pos[3] = {Coord(0), Coord(0), Coord(0)};
};

// Immediate single-cell capture onto an already-indexed local carrier (e.g. BlackHole).
void CaptureSingleCellTracersImmediate(grid *g, int cell_idx, Real rho_pre, Real drained_drho,
                                       MCTracerCarrierType carrier_type, PINT carrier_id,
                                       const Coord carrier_pos[3], int level, int cycle);

// Thread-safe per-grid event staging for Grid::StarParticleHandler and ActiveParticleHandler
// (flushed after CommunicationUpdate*ParticleCount assigns permanent 64-bit PINT IDs).
void RecordPendingGridStarEvents(grid *g, int num_newborn,
                                 std::vector<LocalCellSinkClaim> &&captures,
                                 std::vector<LocalStencilSourceEvent> &&releases,
                                 std::vector<LocalSameGridMerger> &&mergers = {});

void RecordPendingGridActiveParticleEvents(grid *g, int old_num_ap, int num_newborn,
                                           std::vector<LocalCellSinkClaim> &&captures,
                                           std::vector<LocalStencilSourceEvent> &&releases);

int FlushPendingLevelStarEvents(LevelHierarchyEntry *LevelArray[], int level, int cycle);
int FlushPendingLevelActiveParticleEvents(LevelHierarchyEntry *LevelArray[], int level, int cycle);

// Immediate local mass return onto an explicit list of grid cells (e.g. MBH_JETS / SmartStar jets).
void ReleaseExplicitCellListTracers(grid *g, const LocalExplicitCellSourceEvent &ev, int level,
                                    int cycle);

// ---------------------------------------------------------------------
// Primitive B: Distributed multi-grid spherical gas -> carrier capture
// ---------------------------------------------------------------------

struct DistributedCellClaimSlice {
  PINT sink_id = -1;
  std::int32_t home_rank = 0;
  std::uint8_t is_active_particle = 0u;
  Coord sink_pos[3] = {Coord(0), Coord(0), Coord(0)};
  Real drained_drho = static_cast<Real>(0);
};

struct DistributedCellSinkEvent {
  grid *grid_ptr = nullptr;
  int level = 0;
  int cell_idx = -1;
  Real rho_pre = static_cast<Real>(0);
  std::size_t claim_begin = 0;
  std::size_t claim_end = 0;
};

int ExecuteDistributedSinkCaptures(LevelHierarchyEntry *LevelArray[], int call_level,
                                   const std::vector<DistributedCellSinkEvent> &cell_events,
                                   const std::vector<DistributedCellClaimSlice> &claim_slices,
                                   int cycle);

// ---------------------------------------------------------------------
// Primitive C.2: Distributed multi-grid spherical mass return + SN tags
// ---------------------------------------------------------------------

struct SphereMassReturnEvent {
  PINT source_id = -1;
  MCTracerCarrierType carrier_type = MCTracerCarrierType::kStarParticle;
  Coord pos[3] = {Coord(0), Coord(0), Coord(0)};
  Real deposit_radius = static_cast<Real>(0);
  double pre_mass = 0.0;
  double ejected_mass = 0.0;
  double ejected_code_mass = 0.0;
  int min_level = 0;
  int max_level = MAX_DEPTH_OF_HIERARCHY - 1;
  int spawn_supernova_count = 0;
};

int ReleaseDistributedSphereTracers(LevelHierarchyEntry *LevelArray[], int call_level,
                                    const std::vector<SphereMassReturnEvent> &local_events,
                                    int cycle);

// ---------------------------------------------------------------------
// Primitive D: Carrier mergers (loser -> winner) & true-deletion flush
// ---------------------------------------------------------------------

struct CarrierLifecycleEvent {
  MCTracerCarrierType carrier_type = MCTracerCarrierType::kStarParticle;
  PINT carrier_id = -1;
  PINT merged_into_id = -1;
  bool force_release_to_gas = false;
};

int HandleCarrierRemovalsAndMergers(LevelHierarchyEntry *LevelArray[],
                                    const std::vector<CarrierLifecycleEvent> &local_events,
                                    Coord event_time);

}  // namespace enzo::mctp

#endif  // ENZO_MCTP_MC_TRACER_BARYON_CYCLE_H_
