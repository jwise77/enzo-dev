/***********************************************************************
/
/  AMR PROPER NESTING & CROSS-SIBLING FLAGGING HALO PLANNER
/
/  PURPOSE:
/    Shared single-source-of-truth geometry, margin computation, sibling
/    flagging-halo exchange, separable O(N) dilation, post-Berger-Rigoutsos
/    non-convex notch clipping, and nested cosmology initial-grid padding
/    validation used by both CPU and GPU subgrid-discovery pipelines.
/
************************************************************************/

#ifndef ENZO_PROPER_NESTING_H_
#define ENZO_PROPER_NESTING_H_

#include <cstddef>
#include <cstdint>
#include <vector>

#include "macros_and_parameters.h"
#include "typedefs.h"

struct HierarchyEntry;
struct TopGridData;
class grid;

namespace enzo::amr {

struct IntBox3D {
  std::int64_t lo[3] = {0, 0, 0};
  std::int64_t hi[3] = {0, 0, 0};
};

struct LocalBox3D {
  int lo[3] = {0, 0, 0};
  int hi[3] = {0, 0, 0};
};

struct FlagHaloCopyDesc {
  int dst_idx = 0;
  int src_idx = 0;
  int dst_local_ord = -1;
  int src_local_ord = -1;
  int src_lo[3] = {0, 0, 0};
  int dst_pad_lo[3] = {0, 0, 0};
  int ext[3] = {1, 1, 1};
  std::size_t buf_offset = 0;
  std::size_t count = 0;
  std::int64_t shift[3] = {0, 0, 0};
  int piece_ord = 0;
};

struct FlagHaloPeerSpan {
  int peer = 0;
  std::size_t offset = 0;
  std::size_t count = 0;
};

struct LevelFlaggingAndNestingPlan {
  int rank = 0;
  int level = 0;
  int b_eff = 0;
  int n_nest = 0;
  int total_grids = 0;
  std::int64_t dom_cells[3] = {1, 1, 1};
  bool is_periodic[3] = {false, false, false};

  std::vector<int> local_grid_indices;
  std::vector<int> global_to_local;
  std::vector<LocalBox3D> local_act_dims;
  std::vector<std::vector<LocalBox3D>> local_forbidden;

  std::vector<FlagHaloCopyDesc> local_copies;
  std::vector<FlagHaloCopyDesc> remote_sends;
  std::vector<FlagHaloCopyDesc> remote_recvs;
  std::vector<FlagHaloPeerSpan> send_spans;
  std::vector<FlagHaloPeerSpan> recv_spans;
  std::size_t total_send_bytes = 0;
  std::size_t total_recv_bytes = 0;

  bool has_any_halos() const noexcept {
    return !local_copies.empty() || !remote_sends.empty() || !remote_recvs.empty();
  }
  bool has_any_remote_halos() const noexcept {
    return !remote_sends.empty() || !remote_recvs.empty();
  }
};

// Subtracts box b from box a on an integer 3D lattice, appending up to 6 disjoint
// non-empty remainder boxes representing (a \ b) to out.
void SubtractBox3D(const IntBox3D &a, const IntBox3D &b, std::vector<IntBox3D> &out);

// Iteratively subtracts cut from every box currently in pieces.
void SubtractBoxesFromList(std::vector<IntBox3D> &pieces, const IntBox3D &cut);

// Computes the effective proper-nesting margin (in parent level-l active cells)
// from ProperNestingBufferZones, coupled to the active solver p-order when set to -1.
int EffectiveProperNestingMargin() noexcept;

// Same as EffectiveProperNestingMargin(), using a 1-cell automatic margin when
// has_baryons is false (DM-only nested cosmology runs) and ProperNestingBufferZones == -1.
int EffectiveProperNestingMarginForBaryonPresence(bool has_baryons) noexcept;

// Computes the effective flagging buffer dilation width on level, incorporating the
// geometric-series staircase floor when proper nesting is active.
int EffectiveFlaggingBufferZones(int level, bool has_baryons = true) noexcept;

// Builds the exact int64-lattice cross-sibling flagging halo schedule and per-grid
// proper-nesting forbidden boxes for Grids[0..count-1] on level. Zero MPI messages.
void BuildLevelFlaggingAndNestingPlan(HierarchyEntry *const Grids[], int count, int level,
                                      const TopGridData *MetaData,
                                      LevelFlaggingAndNestingPlan &plan);

// Packs local outbound cross-sibling border strips from active_raw into send_buf.
void PackLocalOutboundFlagHalosHost(const LevelFlaggingAndNestingPlan &plan,
                                    const std::vector<std::vector<std::uint8_t>> &active_raw,
                                    std::vector<std::uint8_t> &send_buf);

// Exchanges packed outbound cross-sibling flagging halo strips across MPI ranks on
// enzo::mpi::Tag::kFlaggingHalo. Safe on ranks with zero local grids.
int ExchangeLevelFlaggingHalos(const LevelFlaggingAndNestingPlan &plan,
                               const std::uint8_t *send_buf, std::uint8_t *recv_buf);

// Runs separable O(N) dilation by plan.b_eff (incorporating local and remote sibling
// halo strips, or legacy ghost-seeded padded flags when legacy_padded_raw != nullptr),
// RefineRegion masking, optional StaticRefineRegion ORing, and proper-nesting
// forbidden-box clearing for local grid index loc_ord.
int DilateAndMaskActiveFlagsHost(const LevelFlaggingAndNestingPlan &plan, int loc_ord, grid *g,
                                 const std::vector<std::vector<std::uint8_t>> &raw,
                                 const std::uint8_t *remote_recv_buf, bool do_static, int level,
                                 std::uint8_t *out_final,
                                 const std::uint8_t *legacy_padded_raw = nullptr);

// Post-filters Berger-Rigoutsos candidate child sub-boxes against forbidden notches.
// If any box intersects a forbidden box, replaces it with (box \ forbidden), shrinks
// each piece to its tightest nonzero active-flag bounding box, and sorts deterministically.
void ClipSubgridBoxesAgainstForbiddenRegions(const std::vector<LocalBox3D> &forbidden,
                                             const std::uint8_t *active_flags,
                                             const int act_dims[3], int rank,
                                             std::vector<LocalBox3D> &boxes);

// Validates that user-provided nested cosmology initial grids (when num_initial_grids > 2)
// and any multi-level StaticRefineRegion boxes satisfy the required proper-nesting margin.
// Aborts via ENZO_VFAIL with two-option remediation guidance on violation.
int ValidateNestedCosmologyProperNesting(int num_initial_grids, const int grid_levels[],
                                         const FLOAT grid_left[][MAX_DIMENSION],
                                         const FLOAT grid_right[][MAX_DIMENSION],
                                         const TopGridData &MetaData, bool has_baryons);

}  // namespace enzo::amr

// Level-wide subgrid discovery entrypoint (GPU fast path with rank-symmetric CPU fallback).
int FindSubgridsLevel(HierarchyEntry *Grids[], int count, int level, const TopGridData *MetaData,
                      std::int64_t &TotalFlaggedCells, int &FlaggedGrids);

#endif  // ENZO_PROPER_NESTING_H_
