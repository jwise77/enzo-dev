/***********************************************************************
/
/  COMMUNICATION ROUTINE: PRE-READ HIERARCHY MEMORY & LOCALITY BALANCER
/
/  PURPOSE:
/    Scans the .hierarchy file (ASCII or HDF5) BEFORE reading any grid
/    HDF5 data files, reconstructs the full AMR parent-child tree,
/    estimates per-grid memory (baryons + old baryons + gravity/accel +
/    particles using padded dimensions including ghost zones), and
/    computes a balanced GridID -> MPI rank assignment that equalizes
/    per-rank memory while minimizing cross-rank parent-child cuts.
/
/    Controlled by optional env var ENZO_INITIAL_HIERARCHY_LB:
/      - unset / "1" / "auto" (default): auto-trigger when
/        ResetLoadBalancing is set, dumped task imbalance > 1.05, or
/        restarting on a different rank count with imbalance > 1.02.
/      - "0" / "off" / "false": disabled (keep legacy assignment).
/      - "2" / "force": always recompute optimal assignment.
/
************************************************************************/

// Broadcast grid count and rank assignment array to all MPI ranks.
#ifdef USE_MPI
#include "mpi.h"
#endif

#include <hdf5.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "CommunicationUtilities.h"
#include "lb/EnzoLoadBalanceConfig.h"
#include "lb/EnzoRebuildLoadBalance.h"
#include "lb/EnzoTopology.h"

int HDF5_ReadAttribute(hid_t group_id, const char *AttributeName, int &Attribute, FILE *log_fptr);
int HDF5_ReadDataset(hid_t group_id, const char *DatasetName, int &Dataset, FILE *log_fptr);
int HDF5_ReadDataset(hid_t group_id, const char *DatasetName, int Dataset[], FILE *log_fptr);
int HDF5_ReadDataset(hid_t group_id, const char *DatasetName, FLOAT Dataset[], FILE *log_fptr);

namespace {

struct RawGridMeta {
  int raw_task = 0;
  int rank = 3;
  int dims[MAX_DIMENSION] = {1, 1, 1};
  FLOAT left_edge[MAX_DIMENSION] = {FLOAT(0), FLOAT(0), FLOAT(0)};
  FLOAT right_edge[MAX_DIMENSION] = {FLOAT(1), FLOAT(1), FLOAT(1)};
  int nbf = 0;
  int npart = 0;
  int next_sib = 0;
  int first_child = 0;
  bool has_left = false;
  bool has_right = false;
  bool present = false;
};

// Parses ENZO_INITIAL_HIERARCHY_LB: "0"/"off"/"false" -> 0 (disabled),
// "2"/"force" -> 2 (forced), unset/other -> 1 (auto-trigger).
int parse_initial_lb_mode() noexcept {
  const char *env = std::getenv("ENZO_INITIAL_HIERARCHY_LB");
  if (env == nullptr || env[0] == '\0') {
    return 1;  // auto
  }
  if (std::strcmp(env, "0") == 0 || std::strcmp(env, "off") == 0 ||
      std::strcmp(env, "false") == 0 || std::strcmp(env, "FALSE") == 0) {
    return 0;  // disabled
  }
  if (std::strcmp(env, "2") == 0 || std::strcmp(env, "force") == 0 ||
      std::strcmp(env, "FORCE") == 0) {
    return 2;  // forced
  }
  return 1;
}

// Estimates a grid's resident memory footprint (bytes, floored at 1024) from
// padded grid dimensions (including ghost zones), BaryonField + OldBaryonField
// (+2 RT fields when RadiativeTransfer is on), optional 6 SelfGravity slabs,
// and particle storage (`3*Coord + (4 + n_attr)*Real + PINT + int`).
double estimate_grid_memory_bytes(const RawGridMeta &g) noexcept {
  double padded_cells = 1.0;
  const int rank = std::max<int>(1, std::min<int>(g.rank, MAX_DIMENSION));
  for (int d = 0; d < rank; ++d) {
    padded_cells *= static_cast<double>(std::max<int>(1, g.dims[d]));
  }
  int nbf_eff = (g.nbf > 0) ? g.nbf : 1;
#ifdef TRANSFER
  if (RadiativeTransfer && g.nbf > 0) {
    nbf_eff += 2;
  }
#endif
  // BaryonField + OldBaryonField slabs (padded with ghost zones).
  double field_count = 2.0 * static_cast<double>(nbf_eff);
  if (SelfGravity) {
    // Potential + GravitatingMass + Accel(3) + OldAccel/boundary working slabs.
    field_count += 6.0;
  }
  double bytes = field_count * padded_cells * static_cast<double>(sizeof(Real));
  if (g.npart > 0) {
    const std::size_t n_attr =
        static_cast<std::size_t>(std::max<int>(0, NumberOfParticleAttributes));
    const std::size_t per_part =
        3u * sizeof(FLOAT) + (4u + n_attr) * sizeof(Real) + sizeof(PINT) + sizeof(int);
    bytes += static_cast<double>(g.npart) * static_cast<double>(per_part);
  }
  return std::max(bytes, 1024.0);
}

// ---------------------------------------------------------------------------
// scan_ascii_hierarchy
//
// Purpose: Pre-scans an open ASCII `.hierarchy` file (HierarchyFileInputFormat
//   == 1) into `grids[1..max_gid]`, capturing raw MPI task IDs, grid ranks,
//   padded dimensions, spatial edges, baryon/particle counts, and sibling/child
//   links before any HDF5 grid data is opened.
//
// Algorithm Steps:
//   Step 1: Rewind `fptr` and set up dynamic `ensure_grid` growth helper.
//   Step 2: Parse `Pointer: Grid[owner]->NextGridThisLevel|NextGridNextLevel`.
//   Step 3: Parse `Grid <gid>` headers and per-grid metadata attributes.
//   Step 4: Rewind `fptr` for downstream hierarchy loading; return `max_gid > 0`.
//
// Precondition: Called on ROOT_PROCESSOR only with a valid rewindable `fptr`.
// ---------------------------------------------------------------------------
bool scan_ascii_hierarchy(FILE *fptr, std::vector<RawGridMeta> &grids, int &max_gid,
                          int &max_raw_task) {
  if (fptr == nullptr) {
    return false;
  }
  // Step 1: Rewind hierarchy stream and prepare on-demand grid table growth.
  std::rewind(fptr);

  auto ensure_grid = [&](int gid) -> RawGridMeta & {
    if (gid >= static_cast<int>(grids.size())) {
      grids.resize(static_cast<std::size_t>(gid) + 1u);
    }
    if (gid > max_gid) {
      max_gid = gid;
    }
    return grids[static_cast<std::size_t>(gid)];
  };

  char line[MAX_LINE_LENGTH];
  int cur_gid = 0;
  while (std::fgets(line, MAX_LINE_LENGTH, fptr) != nullptr) {
    const char *p = line;
    while (*p == ' ' || *p == '\t') {
      ++p;
    }
    if (*p == '\0' || *p == '\n' || *p == '\r') {
      continue;
    }

    // Step 2: Parse tree linkage lines (`Pointer: Grid[owner]->...`).
    if (std::strncmp(p, "Pointer: Grid[", 14) == 0) {
      int owner = 0;
      const char *q = p + 14;
      if (enzo::scan_values(q, owner) == 1 && owner >= 1) {
        const char *arrow = std::strstr(q, "]->");
        if (arrow != nullptr) {
          const char *field = arrow + 3;
          int target_id = 0;
          if (std::strncmp(field, "NextGridThisLevel", 17) == 0) {
            const char *eq = std::strchr(field + 17, '=');
            if (eq != nullptr && enzo::scan_values(eq + 1, target_id) == 1) {
              ensure_grid(owner).next_sib = target_id;
            }
          } else if (std::strncmp(field, "NextGridNextLevel", 17) == 0) {
            const char *eq = std::strchr(field + 17, '=');
            if (eq != nullptr && enzo::scan_values(eq + 1, target_id) == 1) {
              ensure_grid(owner).first_child = target_id;
            }
          }
        }
      }
      continue;
    }

    // Step 3: Start a new grid record on `Grid <id>` and extract grid properties.
    int gid = 0;
    if (enzo::read_param(p, "Grid", gid) > 0 && gid >= 1) {
      cur_gid = gid;
      RawGridMeta &g = ensure_grid(cur_gid);
      g.present = true;
      continue;
    }

    if (cur_gid <= 0) {
      continue;
    }
    RawGridMeta &cur = grids[static_cast<std::size_t>(cur_gid)];

    int val = 0;
    if (enzo::read_param(p, "Task", val) > 0) {
      cur.raw_task = val;
      if (val > max_raw_task) {
        max_raw_task = val;
      }
    } else if (enzo::read_param(p, "GridRank", val) > 0) {
      cur.rank = std::max<int>(1, std::min<int>(val, MAX_DIMENSION));
    } else if (std::strncmp(p, "GridDimension", 13) == 0) {
      int dtmp[MAX_DIMENSION] = {1, 1, 1};
      const int nread =
          enzo::read_param_array(p, "GridDimension", dtmp, static_cast<std::size_t>(cur.rank));
      for (int d = 0; d < nread && d < MAX_DIMENSION; ++d) {
        cur.dims[d] = dtmp[d];
      }
    } else if (std::strncmp(p, "GridLeftEdge", 12) == 0) {
      // Parse spatial bounds and field/particle counts for memory estimation.
      FLOAT ltmp[MAX_DIMENSION] = {FLOAT(0), FLOAT(0), FLOAT(0)};
      const int nread =
          enzo::read_param_array(p, "GridLeftEdge", ltmp, static_cast<std::size_t>(cur.rank));
      if (nread > 0) {
        cur.has_left = true;
        for (int d = 0; d < nread && d < MAX_DIMENSION; ++d) {
          cur.left_edge[d] = ltmp[d];
        }
      }
    } else if (std::strncmp(p, "GridRightEdge", 13) == 0) {
      FLOAT rtmp[MAX_DIMENSION] = {FLOAT(1), FLOAT(1), FLOAT(1)};
      const int nread =
          enzo::read_param_array(p, "GridRightEdge", rtmp, static_cast<std::size_t>(cur.rank));
      if (nread > 0) {
        cur.has_right = true;
        for (int d = 0; d < nread && d < MAX_DIMENSION; ++d) {
          cur.right_edge[d] = rtmp[d];
        }
      }
    } else if (enzo::read_param(p, "NumberOfBaryonFields", val) > 0) {
      cur.nbf = val;
    } else if (enzo::read_param(p, "NumberOfParticles", val) > 0) {
      cur.npart = val;
    }
  }

  // Step 4: Rewind `fptr` so Group_ReadDataHierarchy reads from offset 0.
  std::rewind(fptr);
  return (max_gid > 0);
}

// Reads raw grid metadata (task, rank, field/particle counts, bounds, and
// sibling/child links) for `gid = 1..TotalNumberOfGrids` from an open HDF5
// hierarchy file using `LevelLookupTable`. Called on ROOT_PROCESSOR only.
bool scan_hdf5_hierarchy(hid_t Hfile_id, std::vector<RawGridMeta> &grids, int &max_gid,
                         int &max_raw_task) {
  if (Hfile_id < 0 || TotalNumberOfGrids <= 0 || LevelLookupTable == nullptr) {
    return false;
  }
  max_gid = TotalNumberOfGrids;
  grids.assign(static_cast<std::size_t>(max_gid) + 1u, RawGridMeta{});

  char group_name[MAX_LINE_LENGTH];
  for (int gid = 1; gid <= TotalNumberOfGrids; ++gid) {
    const int lvl = LevelLookupTable[gid - 1];
    enzo::format_to_buf(group_name, "Level{}/Grid{:08d}", lvl, gid);
    hid_t group_id = H5Gopen(Hfile_id, group_name);
    if (group_id < 0) {
      return false;
    }

    RawGridMeta &g = grids[static_cast<std::size_t>(gid)];
    g.present = true;
    HDF5_ReadAttribute(group_id, "Task", g.raw_task, nullptr);
    if (g.raw_task > max_raw_task) {
      max_raw_task = g.raw_task;
    }
    HDF5_ReadAttribute(group_id, "GridRank", g.rank, nullptr);
    g.rank = std::max<int>(1, std::min<int>(g.rank, MAX_DIMENSION));
    HDF5_ReadAttribute(group_id, "NumberOfBaryonFields", g.nbf, nullptr);
    HDF5_ReadAttribute(group_id, "NextGridThisLevelID", g.next_sib, nullptr);
    HDF5_ReadAttribute(group_id, "NextGridNextLevelID", g.first_child, nullptr);
    HDF5_ReadDataset(group_id, "GridDimension", g.dims, nullptr);
    HDF5_ReadDataset(group_id, "GridLeftEdge", g.left_edge, nullptr);
    HDF5_ReadDataset(group_id, "GridRightEdge", g.right_edge, nullptr);
    g.has_left = true;
    g.has_right = true;
    HDF5_ReadDataset(group_id, "NumberOfParticles", g.npart, nullptr);
    H5Gclose(group_id);
  }
  return true;
}

}  // namespace

// Collective pre-read hierarchy balancer called before Group_ReadDataHierarchy.
// Checks compile-time overrides and ENZO_INITIAL_HIERARCHY_LB mode, discovers
// hardware topology collectively across all MPI ranks, scans the ASCII or HDF5
// hierarchy on ROOT_PROCESSOR, solves for a memory-balanced and locality-aware
// GridID -> rank assignment via ComputeInitialHierarchyAssignment, and
// broadcasts `NumberOfGridsOut` and newly allocated `GridProcessorsOut` (caller
// owns `delete[]`) to all ranks.
int InitialLoadBalanceHierarchy(FILE *fptr, hid_t Hfile_id, int &NumberOfGridsOut,
                                int *&GridProcessorsOut) {
  NumberOfGridsOut = 0;
  GridProcessorsOut = nullptr;

#if defined(SINGLE_HDF5_OPEN_ON_INPUT) || defined(ENABLE_TASKMAP) || \
    defined(USE_CYCLIC_CPU_DISTRIBUTION) || defined(USE_PERMUTED_CPU_DISTRIBUTION)
  return SUCCESS;
#else
  const int mode = parse_initial_lb_mode();
  if (mode == 0 || NumberOfProcessors <= 1 || (LoadBalancing == 0 && mode != 2) ||
      !LoadGridDataAtStart) {
    return SUCCESS;
  }

  // Ensure hardware topology is discovered on ALL ranks before Rank 0 maps Level 0 roots / zoom
  // subtrees along `topo_to_mpi_rank[]` (DiscoverHardwareTopology is collective across MPI ranks).
  const auto &lb_cfg = enzo::lb::GlobalLoadBalanceConfig();
  const auto &hw_topo = enzo::topo::DiscoverHardwareTopology(
      lb_cfg.ranks_per_numa, lb_cfg.nodes_per_switch, lb_cfg.switches_per_group, false);

  int max_gid = 0;
  std::vector<int> assigned_proc;

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    // Scan hierarchy metadata on rank 0 and convert to solver grid descriptors.
    std::vector<RawGridMeta> grids;
    int max_raw_task = 0;
    bool ok = false;
    if (HierarchyFileInputFormat == 1) {
      ok = scan_ascii_hierarchy(fptr, grids, max_gid, max_raw_task);
    } else if (HierarchyFileInputFormat % 2 == 0) {
      ok = scan_hdf5_hierarchy(Hfile_id, grids, max_gid, max_raw_task);
    }

    if (ok && max_gid > 1) {
      std::vector<enzo::lb::InitialHierarchyGridMeta> solver_grids(
          static_cast<std::size_t>(max_gid) + 1u);
      for (int gid = 1; gid <= max_gid; ++gid) {
        const RawGridMeta &rg = grids[static_cast<std::size_t>(gid)];
        if (!rg.present) {
          continue;
        }
        enzo::lb::InitialHierarchyGridMeta &sg = solver_grids[static_cast<std::size_t>(gid)];
        sg.raw_task = rg.raw_task;
        sg.rank = rg.rank;
        for (int d = 0; d < MAX_DIMENSION; ++d) {
          sg.dims[d] = rg.dims[d];
          sg.left_edge[d] = rg.left_edge[d];
          sg.right_edge[d] = rg.right_edge[d];
        }
        sg.mem_bytes = estimate_grid_memory_bytes(rg);
        sg.next_sib = rg.next_sib;
        sg.first_child = rg.first_child;
        sg.has_bounds = (rg.has_left && rg.has_right);
        sg.present = true;
      }

      // Compute memory- and locality-balanced rank assignment and report summary.
      enzo::lb::InitialHierarchyAssignmentStats stats{};
      if (enzo::lb::ComputeInitialHierarchyAssignment(
              solver_grids, max_gid, max_raw_task, LoadBalancing, mode, ResetLoadBalancing == TRUE,
              hw_topo, DomainLeftEdge, DomainRightEdge, assigned_proc, &stats)) {
        const double inv_gib = 1.0 / (1024.0 * 1024.0 * 1024.0);
        const double cut_pct = (stats.parent_child_edges > 0)
                                   ? (100.0 * static_cast<double>(stats.parent_child_cuts) /
                                      static_cast<double>(stats.parent_child_edges))
                                   : 0.0;
        enzo::print(
            "InitialLoadBalanceHierarchy: redistributed {} grids across {} ranks "
            "(est mem {:.2f} GiB; imbalance {:.3f} -> {:.3f}, per-rank {:.2f}..{:.2f} GiB, "
            "parent-child cuts {}/{} = {:.2f}%, L0 grids {}..{}).\n",
            stats.num_present_grids, NumberOfProcessors, stats.total_mem_bytes * inv_gib,
            stats.old_imbalance, stats.new_imbalance, stats.min_rank_mem_bytes * inv_gib,
            stats.max_rank_mem_bytes * inv_gib, stats.parent_child_cuts, stats.parent_child_edges,
            cut_pct, stats.min_rank_l0, stats.max_rank_l0);
        NumberOfGridsOut = max_gid;
      }
    }
  }

  // Broadcast grid count and rank assignment array to all MPI ranks.
#ifdef USE_MPI
  MPI_Bcast(&NumberOfGridsOut, 1, enzo::mpi_type<int>(), ROOT_PROCESSOR, MPI_COMM_WORLD);
#endif

  if (NumberOfGridsOut > 0) {
    GridProcessorsOut = new int[static_cast<std::size_t>(NumberOfGridsOut)];
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      std::memcpy(GridProcessorsOut, assigned_proc.data(),
                  static_cast<std::size_t>(NumberOfGridsOut) * sizeof(int));
    }
    // Broadcast grid count and rank assignment array to all MPI ranks.
#ifdef USE_MPI
    MPI_Bcast(GridProcessorsOut, NumberOfGridsOut, enzo::mpi_type<int>(), ROOT_PROCESSOR,
              MPI_COMM_WORLD);
#endif
  }

  return SUCCESS;
#endif
}
