/***********************************************************************
/
/  FIND SUBGRIDS FUNCTION
/
/  written by: Greg Bryan
/  date:       April, 1996
/  modified1:
/
/  PURPOSE:
/    Level-wide subgrid discovery using shared proper nesting,
/    cross-sibling flagging halo dilation, GPU fast path with
/    rank-symmetric CPU fallback, and post-Berger-Rigoutsos notch clipping.
/
************************************************************************/

#include <stdio.h>
#include <string.h>
#include <algorithm>
#include <cstdint>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoLevelPipeline.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ProtoSubgrid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "ProperNesting.h"

/* function prototypes */

int IdentifyNewSubgridsBySignature(std::vector<ProtoSubgrid *> &SubgridList, int &NumberOfSubgrids);

namespace {

// Extracts the active-cell raw flagging mask (0/1) from g->FlaggingField.
void extract_active_raw_mask(grid *g, int rank, const int act_dims[3],
                             std::vector<std::uint8_t> &raw_out) {
  const int nx = act_dims[0];
  const int ny = act_dims[1];
  const int nz = act_dims[2];
  raw_out.assign(
      static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) * static_cast<std::size_t>(nz),
      0);
  const int *ff = g->GetFlaggingFieldHost();
  if (ff == nullptr) {
    return;
  }
  const int gd0 = g->GetGridDimension(0);
  const int gd1 = g->GetGridDimension(1);
  const int gs0 = (rank > 0) ? g->GetGridStartIndex(0) : 0;
  const int gs1 = (rank > 1) ? g->GetGridStartIndex(1) : 0;
  const int gs2 = (rank > 2) ? g->GetGridStartIndex(2) : 0;
  for (int k = 0; k < nz; ++k) {
    const std::size_t fz =
        static_cast<std::size_t>((gs2 + k) * gd1) * static_cast<std::size_t>(gd0);
    const std::size_t oz = static_cast<std::size_t>(k * ny) * static_cast<std::size_t>(nx);
    for (int j = 0; j < ny; ++j) {
      const int *src_row =
          ff + fz + static_cast<std::size_t>(gs1 + j) * static_cast<std::size_t>(gd0) + gs0;
      std::uint8_t *dst_row = raw_out.data() + oz + static_cast<std::size_t>(j * nx);
      for (int i = 0; i < nx; ++i) {
        dst_row[i] = (src_row[i] != 0) ? std::uint8_t(1) : std::uint8_t(0);
      }
    }
  }
}

// Extracts the padded raw flagging mask (0/1) from g->FlaggingField including
// ghost-zone flags up to b cells outside [GridStartIndex .. GridEndIndex], matching
// legacy Grid::FlagBufferZones() when ProperNestingBufferZones == 0.
void extract_legacy_padded_raw_mask(grid *g, int rank, const int act_dims[3], int b,
                                    std::vector<std::uint8_t> &pad_out) {
  const int nx = act_dims[0];
  const int ny = act_dims[1];
  const int nz = act_dims[2];
  const int bx = (rank > 0) ? b : 0;
  const int by = (rank > 1) ? b : 0;
  const int bz = (rank > 2) ? b : 0;
  const int px = nx + 2 * bx;
  const int py = ny + 2 * by;
  const int pz = nz + 2 * bz;
  pad_out.assign(
      static_cast<std::size_t>(px) * static_cast<std::size_t>(py) * static_cast<std::size_t>(pz),
      0);
  const int *ff = g->GetFlaggingFieldHost();
  if (ff == nullptr) {
    return;
  }
  const int gd0 = g->GetGridDimension(0);
  const int gd1 = g->GetGridDimension(1);
  const int gd2 = g->GetGridDimension(2);
  const int gs0 = (rank > 0) ? g->GetGridStartIndex(0) : 0;
  const int gs1 = (rank > 1) ? g->GetGridStartIndex(1) : 0;
  const int gs2 = (rank > 2) ? g->GetGridStartIndex(2) : 0;
  const int k_lo = std::max(0, bz - gs2);
  const int k_hi = std::min(pz - 1, bz + (gd2 - 1 - gs2));
  const int j_lo = std::max(0, by - gs1);
  const int j_hi = std::min(py - 1, by + (gd1 - 1 - gs1));
  const int i_lo = std::max(0, bx - gs0);
  const int i_hi = std::min(px - 1, bx + (gd0 - 1 - gs0));
  const std::size_t p_plane = static_cast<std::size_t>(px) * static_cast<std::size_t>(py);
  for (int pk = k_lo; pk <= k_hi; ++pk) {
    const int gk = gs2 + (pk - bz);
    const std::size_t fz = static_cast<std::size_t>(gk * gd1) * static_cast<std::size_t>(gd0);
    const std::size_t oz = static_cast<std::size_t>(pk) * p_plane;
    for (int pj = j_lo; pj <= j_hi; ++pj) {
      const int gj = gs1 + (pj - by);
      const int *src_row = ff + fz + static_cast<std::size_t>(gj * gd0);
      std::uint8_t *dst_row = pad_out.data() + oz + static_cast<std::size_t>(pj * px);
      for (int pi = i_lo; pi <= i_hi; ++pi) {
        const int gi = gs0 + (pi - bx);
        dst_row[pi] = (src_row[gi] != 0) ? std::uint8_t(1) : std::uint8_t(0);
      }
    }
  }
}

// Materializes child HierarchyEntry and grid objects directly from unclipped ProtoSubgrid
// objects, preserving their exact recursive-split GridLeftEdge/GridRightEdge values.
void create_subgrids_from_protosubgrids(HierarchyEntry *parent_he,
                                        std::vector<ProtoSubgrid *> &subgrid_list) {
  grid *parent_g = parent_he->GridData;
  HierarchyEntry *prev = parent_he;
  for (ProtoSubgrid *ps : subgrid_list) {
    HierarchyEntry *this_grid = new HierarchyEntry;
    if (prev == parent_he) {
      parent_he->NextGridNextLevel = this_grid;
    } else {
      prev->NextGridThisLevel = this_grid;
    }
    this_grid->NextGridNextLevel = NULL;
    this_grid->NextGridThisLevel = NULL;
    this_grid->ParentGrid = parent_he;
    this_grid->GridData = new grid;
    this_grid->GridData->InheritProperties(parent_g);
    this_grid->GridData->PrepareGrid(ps->ReturnGridRank(), ps->ReturnGridDimension(),
                                     ps->ReturnGridLeftEdge(), ps->ReturnGridRightEdge(), 0);
    this_grid->GridData->SetProcessorNumber(MyProcessorNumber);
    prev = this_grid;
    delete ps;
  }
  subgrid_list.clear();
}

// Materializes child HierarchyEntry and grid objects from active-relative LocalBox3D list.
void create_subgrids_from_local_boxes(HierarchyEntry *parent_he, int rank, const int act_dims[3],
                                      const std::vector<enzo::amr::LocalBox3D> &boxes) {
  grid *parent_g = parent_he->GridData;
  HierarchyEntry *prev = parent_he;
  for (const enzo::amr::LocalBox3D &bx : boxes) {
    int refined_dims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT left_edge[MAX_DIMENSION] = {FLOAT(0), FLOAT(0), FLOAT(0)};
    FLOAT right_edge[MAX_DIMENSION] = {FLOAT(0), FLOAT(0), FLOAT(0)};
    for (int d = 0; d < rank; ++d) {
      const int box_dim = bx.hi[d] - bx.lo[d] + 1;
      const FLOAT parent_le = parent_g->GetGridLeftEdge(d);
      const FLOAT parent_re = parent_g->GetGridRightEdge(d);
      const FLOAT cw = (parent_re - parent_le) / static_cast<FLOAT>(act_dims[d]);
      refined_dims[d] = box_dim * RefineBy + 2 * NumberOfGhostZones;
      left_edge[d] = (bx.lo[d] == 0) ? parent_le : (parent_le + static_cast<FLOAT>(bx.lo[d]) * cw);
      right_edge[d] = (bx.hi[d] == act_dims[d] - 1)
                          ? parent_re
                          : (parent_le + static_cast<FLOAT>(bx.hi[d] + 1) * cw);
    }

    HierarchyEntry *this_grid = new HierarchyEntry;
    if (prev == parent_he) {
      parent_he->NextGridNextLevel = this_grid;
    } else {
      prev->NextGridThisLevel = this_grid;
    }
    this_grid->NextGridNextLevel = NULL;
    this_grid->NextGridThisLevel = NULL;
    this_grid->ParentGrid = parent_he;
    this_grid->GridData = new grid;
    this_grid->GridData->InheritProperties(parent_g);
    this_grid->GridData->PrepareGrid(rank, refined_dims, left_edge, right_edge, 0);
    this_grid->GridData->SetProcessorNumber(MyProcessorNumber);
    prev = this_grid;
  }
}

// Converts accepted ProtoSubgrid objects (post-CleanUp) to active-relative LocalBox3D bounds
// without freeing subgrid_list, and returns true iff any box intersects forbidden.
bool proto_subgrids_hit_forbidden(grid *parent_g, int rank, const int act_dims[3],
                                  const std::vector<ProtoSubgrid *> &subgrid_list,
                                  const std::vector<enzo::amr::LocalBox3D> &forbidden,
                                  std::vector<enzo::amr::LocalBox3D> &boxes) {
  boxes.clear();
  if (forbidden.empty()) {
    return false;
  }
  boxes.reserve(subgrid_list.size());
  bool any_hit = false;
  for (ProtoSubgrid *ps : subgrid_list) {
    enzo::amr::LocalBox3D bx;
    for (int d = 0; d < rank; ++d) {
      const FLOAT parent_le = parent_g->GetGridLeftEdge(d);
      const FLOAT parent_re = parent_g->GetGridRightEdge(d);
      const FLOAT cw = (parent_re - parent_le) / static_cast<FLOAT>(act_dims[d]);
      const int box_dim = (ps->ReturnGridDimension()[d] - 2 * NumberOfGhostZones) / RefineBy;
      const int lo = enzo::nint((ps->ReturnGridLeftEdge()[d] - parent_le) / cw);
      bx.lo[d] = std::clamp(lo, 0, act_dims[d] - 1);
      bx.hi[d] = std::clamp(bx.lo[d] + box_dim - 1, bx.lo[d], act_dims[d] - 1);
    }
    if (!any_hit) {
      for (const enzo::amr::LocalBox3D &fb : forbidden) {
        if (bx.lo[0] <= fb.hi[0] && bx.hi[0] >= fb.lo[0] && bx.lo[1] <= fb.hi[1] &&
            bx.hi[1] >= fb.lo[1] && bx.lo[2] <= fb.hi[2] && bx.hi[2] >= fb.lo[2]) {
          any_hit = true;
          break;
        }
      }
    }
    boxes.push_back(bx);
  }
  return any_hit;
}

}  // namespace

/*
 * Level-wide subgrid discovery across Grids[0..count-1] on AMR `level`.
 * Builds the exact int64-lattice LevelFlaggingAndNestingPlan once (0 MPI),
 * tries the rank-symmetric GPU fast path, and otherwise executes the 3-phase
 * host pipeline:
 *   Phase A: Parallel raw active-cell flagging (SetFlaggingField + MultiRefine).
 *   Phase B: Cross-sibling flagging halo exchange (MPI P2P on kFlaggingHalo).
 *   Phase C: Parallel separable O(N) dilation, RefineRegion/StaticRegion/forbidden
 *            masking, Berger-Rigoutsos splitting, non-convex notch clipping, and
 *            child HierarchyEntry/grid materialization.
 */
int FindSubgridsLevel(HierarchyEntry *Grids[], int count, int level, const TopGridData *MetaData,
                      std::int64_t &TotalFlaggedCells, int &FlaggedGrids) {
  TotalFlaggedCells = 0;
  FlaggedGrids = 0;
  if (count <= 0 || Grids == nullptr) {
    return SUCCESS;
  }
  if (level >= MaximumRefinementLevel) {
    for (int j = 0; j < count; ++j) {
      Grids[j]->NextGridNextLevel = NULL;
    }
    return SUCCESS;
  }

  // Build exact int64-lattice plan and try rank-symmetric GPU fast path first.
  // Bind via local reference so OpenMP fallback regions share the master thread's buffer.
  static thread_local enzo::amr::LevelFlaggingAndNestingPlan tls_plan;
  enzo::amr::LevelFlaggingAndNestingPlan &plan = tls_plan;
  enzo::amr::BuildLevelFlaggingAndNestingPlan(Grids, count, level, MetaData, plan);

  if (enzo::level::LevelPipeline::FindSubgridsLevelDevice(Grids, count, level, MetaData, plan,
                                                          TotalFlaggedCells, FlaggedGrids)) {
    return SUCCESS;
  }

  for (int j = 0; j < count; ++j) {
    Grids[j]->NextGridNextLevel = NULL;
  }

  const int nloc = static_cast<int>(plan.local_grid_indices.size());
  std::vector<int> fs_order(static_cast<std::size_t>(nloc));
  for (int k = 0; k < nloc; ++k) {
    fs_order[static_cast<std::size_t>(k)] = k;
  }
  if (nloc > 1) {
    std::sort(fs_order.begin(), fs_order.end(), [&](int a, int b) {
      grid *ga = Grids[plan.local_grid_indices[static_cast<std::size_t>(a)]]->GridData;
      grid *gb = Grids[plan.local_grid_indices[static_cast<std::size_t>(b)]]->GridData;
      return ga->GetActiveSize() > gb->GetActiveSize();
    });
    enzo::level::LevelPipeline::EnsureGridsOnHost(Grids, count, enzo::target::kBaryons,
                                                  enzo::target::AccessMode::kReadOnly);
  }

  // Phase A: Raw flagging on all local grids (OpenMP parallel). In legacy mode
  // (ProperNestingBufferZones == 0 && b_eff > 0), also extract ghost-zone flags into
  // legacy_padded_masks to match legacy Grid::FlagBufferZones() dilation exactly.
  const bool legacy_ghost_dilate = (ProperNestingBufferZones == 0 && plan.b_eff > 0);
  std::vector<std::vector<std::uint8_t>> raw_masks(static_cast<std::size_t>(nloc));
  std::vector<std::vector<std::uint8_t>> legacy_padded_masks(
      legacy_ghost_dilate ? static_cast<std::size_t>(nloc) : std::size_t(0));
  {
    enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (nloc > 1) schedule(dynamic, 1)
#endif
    for (int oi = 0; oi < nloc; ++oi) {
      const int loc_ord = fs_order[static_cast<std::size_t>(oi)];
      HierarchyEntry *he = Grids[plan.local_grid_indices[static_cast<std::size_t>(loc_ord)]];
      grid *g = he->GridData;
      exc_guard.run([&]() -> int {
        int raw_flagged = INT_UNDEFINED;
        g->ClearFlaggingField();
        if (g->SetFlaggingField(raw_flagged, level) == FAIL) {
          ENZO_FAIL("Error in grid->SetFlaggingField.");
        }
        if (g->SetFlaggingFieldMultiRefineRegions(level) == FAIL) {
          enzo::print(stderr, "Error in grid->SetFlaggingFieldMultiRefineRegions.\n");
          return FAIL;
        }
        const int *ad = plan.local_act_dims[static_cast<std::size_t>(loc_ord)].lo;
        if (legacy_ghost_dilate) {
          extract_legacy_padded_raw_mask(g, plan.rank, ad, plan.b_eff,
                                         legacy_padded_masks[static_cast<std::size_t>(loc_ord)]);
        } else {
          extract_active_raw_mask(g, plan.rank, ad, raw_masks[static_cast<std::size_t>(loc_ord)]);
        }
        g->DeleteFlaggingField();
        return SUCCESS;
      });
    }
    if (exc_guard.check_or_rethrow() == FAIL) {
      return FAIL;
    }
  }

  // Phase B: Cross-sibling flagging halo exchange (rank-symmetric across all MPI ranks).
  std::vector<std::uint8_t> send_buf;
  std::vector<std::uint8_t> recv_buf;
  if (plan.has_any_remote_halos()) {
    enzo::amr::PackLocalOutboundFlagHalosHost(plan, raw_masks, send_buf);
    recv_buf.resize(plan.total_recv_bytes);
    if (enzo::amr::ExchangeLevelFlaggingHalos(plan, send_buf.data(), recv_buf.data()) == FAIL) {
      return FAIL;
    }
  }

  // Phase C: Separable dilation, region/static/forbidden masking, BR splitting, notch clip.
  const bool do_static =
      (MustRefineParticlesCreateParticles != 3 && MustRefineParticlesCreateParticles != 4);
#ifdef MPI_INSTRUMENTATION
  int inst_flagging_count = 0;
  Real inst_flagging_pct = Real(0.0);
#endif
  {
    enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#ifdef MPI_INSTRUMENTATION
#pragma omp parallel for if (nloc > 1) schedule(dynamic, 1) \
    reduction(+ : TotalFlaggedCells, FlaggedGrids, inst_flagging_count, inst_flagging_pct)
#else
#pragma omp parallel for if (nloc > 1) schedule(dynamic, 1) \
    reduction(+ : TotalFlaggedCells, FlaggedGrids)
#endif
#endif
    for (int oi = 0; oi < nloc; ++oi) {
      const int loc_ord = fs_order[static_cast<std::size_t>(oi)];
      HierarchyEntry *he = Grids[plan.local_grid_indices[static_cast<std::size_t>(loc_ord)]];
      grid *g = he->GridData;
      const int *ad = plan.local_act_dims[static_cast<std::size_t>(loc_ord)].lo;
      const std::size_t nact = static_cast<std::size_t>(ad[0]) * static_cast<std::size_t>(ad[1]) *
                               static_cast<std::size_t>(ad[2]);
      int local_fc = 0;
      exc_guard.run([&]() -> int {
        std::vector<std::uint8_t> final_mask(nact, 0);
        const std::uint8_t *leg_pad =
            legacy_ghost_dilate ? legacy_padded_masks[static_cast<std::size_t>(loc_ord)].data()
                                : nullptr;
        local_fc = enzo::amr::DilateAndMaskActiveFlagsHost(
            plan, loc_ord, g, raw_masks, recv_buf.empty() ? nullptr : recv_buf.data(), do_static,
            level, final_mask.data(), leg_pad);
        if (debug1) {
          enzo::print("RebuildHierarchy[{}]: NumberOfFlaggedCells = {}.\n", level, local_fc);
        }
        if (local_fc > 0) {
          // Run Berger-Rigoutsos splitting; preserve exact ProtoSubgrid edges whenever
          // no child box intersects a forbidden notch, otherwise clip and materialize.
          std::vector<ProtoSubgrid *> subgrid_list;
          subgrid_list.reserve(64);
          ProtoSubgrid *root_ps = new ProtoSubgrid;
          root_ps->SetLevel(level + 1);
          enzo::level::LevelPipeline::InitProtoSubgridFromMask(root_ps, g, final_mask.data());
          subgrid_list.push_back(root_ps);
          int nsub = 1;
          if (IdentifyNewSubgridsBySignature(subgrid_list, nsub) == FAIL) {
            ENZO_FAIL("Error in IdentifyNewSubgridsBySignature.");
          }
          const auto &forb = plan.local_forbidden[static_cast<std::size_t>(loc_ord)];
          std::vector<enzo::amr::LocalBox3D> boxes;
          if (proto_subgrids_hit_forbidden(g, plan.rank, ad, subgrid_list, forb, boxes)) {
            for (ProtoSubgrid *ps : subgrid_list) {
              delete ps;
            }
            subgrid_list.clear();
            enzo::amr::ClipSubgridBoxesAgainstForbiddenRegions(forb, final_mask.data(), ad,
                                                               plan.rank, boxes);
            create_subgrids_from_local_boxes(he, plan.rank, ad, boxes);
          } else {
            create_subgrids_from_protosubgrids(he, subgrid_list);
          }
        }
        return SUCCESS;
      });
      TotalFlaggedCells += local_fc;
      if (local_fc > 0) {
        FlaggedGrids += 1;
      }
#ifdef MPI_INSTRUMENTATION
      inst_flagging_count += 1;
      if (nact > 0) {
        inst_flagging_pct += Real(local_fc) / Real(nact);
      }
#endif
    }
    if (exc_guard.check_or_rethrow() == FAIL) {
      return FAIL;
    }
  }
#ifdef MPI_INSTRUMENTATION
  flagging_count += inst_flagging_count;
  flagging_pct += inst_flagging_pct;
#endif

  return SUCCESS;
}
