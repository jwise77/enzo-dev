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

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <hdf5.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "EnzoTarget.h"
#include "HilbertCurve3D.h"
#include "RepartitionRootGrids.h"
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

// ---------------------------------------------------------------------------
// try_brick_aligned_initial_assignment
//
// Purpose: Computes a zero-parent-child-cut initial MPI rank assignment aligned
//   to the target repartitioned Level-0 brick layout when restarting on GPU
//   with `RepartitionRootGridsOnRestart == TRUE` and `NumberOfProcessors >= 2`.
//
// Algorithm Steps:
//   Step 1: Walk Level-0 roots, infer `top_dims`, and query the optimal 3D
//           repartitioned brick layout (`ComputeOptimalRootGridLayout`).
//   Step 2: Map each root grid and its entire AMR subtree to its containing
//           target brick via DFS so parent-child edges stay co-located.
//   Step 3: Accumulate per-brick multi-level active-cell work (`L1..L5+`),
//           estimated memory, and halo-boundary touch counts.
//   Step 4: Partition bricks across ranks (exact balanced subset search for
//           `P == 2` with `n_bricks <= 16`, otherwise 63-bit 3D Hilbert curve
//           ordering with Painter's binary-search partition) mapped onto
//           `hw_topo.topo_to_mpi_rank`.
//   Step 5: Project brick owners onto `assigned_proc[0..max_gid-1]` and log
//           per-rank memory, multi-level imbalance, and cut-face diagnostics.
//
// Precondition: Called on ROOT_PROCESSOR only after collective topology setup.
// ---------------------------------------------------------------------------
bool try_brick_aligned_initial_assignment(const std::vector<RawGridMeta> &grids, int max_gid,
                                          const enzo::topo::TopologyInfo &hw_topo,
                                          std::vector<int> &assigned_proc) {
  if (RepartitionRootGridsOnRestart != TRUE || !enzo::target::gpu_active() ||
      NumberOfProcessors < 2 || max_gid <= 1) {
    return false;
  }

  // Collect Level-0 roots and infer TopGridDims from root grid bounds & active cells.
  std::vector<int> roots;
  std::vector<int> level(static_cast<std::size_t>(max_gid) + 1u, -1);
  std::vector<int> root_brick(static_cast<std::size_t>(max_gid) + 1u, -1);
  int top_dims[3] = {0, 0, 0};
  for (int g0 = 1; g0 >= 1 && g0 <= max_gid; g0 = grids[static_cast<std::size_t>(g0)].next_sib) {
    if (level[static_cast<std::size_t>(g0)] == 0) {
      break;
    }
    const RawGridMeta &rg = grids[static_cast<std::size_t>(g0)];
    if (!rg.present || rg.rank != 3 || !rg.has_left || !rg.has_right) {
      return false;
    }
    if (roots.empty()) {
      for (int d = 0; d < 3; ++d) {
        const int act = rg.dims[d] - 2 * NumberOfGhostZones;
        const double dom_w = static_cast<double>(DomainRightEdge[d] - DomainLeftEdge[d]);
        const double gw = static_cast<double>(rg.right_edge[d] - rg.left_edge[d]);
        if (act <= 0 || dom_w <= 0.0 || gw <= 0.0) {
          return false;
        }
        top_dims[d] = enzo::nint<int>(static_cast<double>(act) * dom_w / gw);
      }
    }
    level[static_cast<std::size_t>(g0)] = 0;
    roots.push_back(g0);
  }
  const int num_roots = static_cast<int>(roots.size());
  if (num_roots < 2 || max_gid <= num_roots || top_dims[0] <= 0 || top_dims[1] <= 0 ||
      top_dims[2] <= 0) {
    return false;
  }

  int layout[3] = {1, 1, 1};
  enzo::io::ComputeOptimalRootGridLayout(top_dims, /*gpu_mode=*/true, NumberOfProcessors,
                                         NumberOfCores, OptimalRootGridsPerComputeUnit, layout);
  const int n_bricks = layout[0] * layout[1] * layout[2];
  if (n_bricks < NumberOfProcessors) {
    return false;
  }

  // Assign each Level-0 grid to its target repartitioned brick and propagate down its AMR subtree.
  auto brick_of_center = [&](const RawGridMeta &rg) noexcept -> int {
    int idx3[3] = {0, 0, 0};
    for (int d = 0; d < 3; ++d) {
      const double dom_w = static_cast<double>(DomainRightEdge[d] - DomainLeftEdge[d]);
      const double c = 0.5 * static_cast<double>(rg.left_edge[d] + rg.right_edge[d]);
      const double u =
          (dom_w > 0.0)
              ? std::clamp((c - static_cast<double>(DomainLeftEdge[d])) / dom_w, 0.0, 1.0 - 1.0e-12)
              : 0.0;
      idx3[d] = std::clamp(static_cast<int>(std::floor(u * static_cast<double>(layout[d]))), 0,
                           layout[d] - 1);
    }
    return idx3[0] + layout[0] * (idx3[1] + layout[1] * idx3[2]);
  };

  // Traverse each root grid's AMR subtree via DFS so every descendant inherits
  // its root brick, guaranteeing zero cross-rank parent-child cuts.
  struct Frame {
    int gid;
    int lvl;
    int brick;
  };
  std::vector<Frame> stack;
  stack.reserve(static_cast<std::size_t>(max_gid));
  for (int g0 : roots) {
    const int b = brick_of_center(grids[static_cast<std::size_t>(g0)]);
    root_brick[static_cast<std::size_t>(g0)] = b;
    const int fc = grids[static_cast<std::size_t>(g0)].first_child;
    if (fc >= 1 && fc <= max_gid) {
      stack.push_back({fc, 1, b});
    }
  }
  while (!stack.empty()) {
    const Frame fr = stack.back();
    stack.pop_back();
    if (fr.gid < 1 || fr.gid > max_gid) {
      continue;
    }
    const std::size_t idx = static_cast<std::size_t>(fr.gid);
    if (!grids[idx].present || root_brick[idx] >= 0) {
      continue;
    }
    level[idx] = fr.lvl;
    root_brick[idx] = fr.brick;
    const int ns = grids[idx].next_sib;
    const int fc = grids[idx].first_child;
    if (ns >= 1 && ns <= max_gid) {
      stack.push_back({ns, fr.lvl, fr.brick});
    }
    if (fc >= 1 && fc <= max_gid) {
      stack.push_back({fc, fr.lvl + 1, fr.brick});
    }
  }

  // Accumulate per-brick active cells across AMR levels (L1..L6+, subcycle-weighted on
  // deep levels L6+), memory, and per-brick boundary-face touch counts predicting
  // cross-rank halo cuts.
  constexpr int kBuckets = 6;  // L1, L2, L3, L4, L5, L6+
  std::vector<std::array<double, kBuckets>> b_work(static_cast<std::size_t>(n_bricks),
                                                   std::array<double, kBuckets>{});
  std::array<double, kBuckets> tot_work{};
  std::vector<double> b_mem(static_cast<std::size_t>(n_bricks), 0.0);
  // face_touch[(b * 3 + d) * kBuckets + bk] counts grids in brick b near its boundary along axis d.
  std::vector<int> face_touch(static_cast<std::size_t>(n_bricks * 3 * kBuckets), 0);
  int n_present = 0;
  for (int gid = 1; gid <= max_gid; ++gid) {
    const std::size_t idx = static_cast<std::size_t>(gid);
    const RawGridMeta &rg = grids[idx];
    if (!rg.present) {
      continue;
    }
    ++n_present;
    int b = root_brick[idx];
    if (b < 0) {
      b = (rg.has_left && rg.has_right) ? brick_of_center(rg) : 0;
      root_brick[idx] = b;
    }
    b_mem[static_cast<std::size_t>(b)] += estimate_grid_memory_bytes(rg);
    const int l = level[idx];
    if (l >= 1) {
      double act = 1.0;
      for (int d = 0; d < 3; ++d) {
        act *= static_cast<double>(std::max<int>(1, rg.dims[d] - 2 * NumberOfGhostZones));
      }
      const int bk = std::min(l - 1, kBuckets - 1);
      // Weight deep levels (L6+) by capped subcycle multiplicity so dense multi-halo
      // cores and ionizing sources distribute evenly across GPUs without breaking L1..L5.
      const double sub_mult = (l >= 6) ? static_cast<double>(1 << std::min(l - 6, 4)) : 1.0;
      b_work[static_cast<std::size_t>(b)][static_cast<std::size_t>(bk)] += act * sub_mult;
      tot_work[static_cast<std::size_t>(bk)] += act * sub_mult;

      if (rg.has_left && rg.has_right) {
        const int ix[3] = {b % layout[0], (b / layout[0]) % layout[1], b / (layout[0] * layout[1])};
        for (int d = 0; d < 3; ++d) {
          if (layout[d] <= 1) {
            continue;
          }
          const double dom_w = static_cast<double>(DomainRightEdge[d] - DomainLeftEdge[d]);
          if (dom_w <= 0.0) {
            continue;
          }
          const double b_left = static_cast<double>(DomainLeftEdge[d]) +
                                dom_w * static_cast<double>(ix[d]) / static_cast<double>(layout[d]);
          const double b_right =
              static_cast<double>(DomainLeftEdge[d]) +
              dom_w * static_cast<double>(ix[d] + 1) / static_cast<double>(layout[d]);
          // 4 cells of ghost/potential halo reach at level l
          const double dx_l = dom_w / static_cast<double>(top_dims[d] << std::min(l, 10));
          const double tol = 4.5 * dx_l;
          if (static_cast<double>(rg.left_edge[d]) <= b_left + tol ||
              static_cast<double>(rg.right_edge[d]) >= b_right - tol) {
            face_touch[static_cast<std::size_t>((b * 3 + d) * kBuckets + bk)] += 1;
          }
        }
      }
    }
  }
  if (tot_work[0] <= 0.0) {
    return false;
  }

  // Subcycle-aware level balance weights (L4..L6+ dominate GPU step time due to 20-400x
  // subcycling and RT ray-tracing; L1 runs once per root step).
  constexpr double kWeights[kBuckets] = {0.35, 0.35, 0.45, 0.70, 0.85, 1.00};
  const bool per_axis[3] = {
      IsDomainPeriodicAxis(0),
      IsDomainPeriodicAxis(1),
      IsDomainPeriodicAxis(2),
  };
  auto brick_pos_nbr = [&](int b, int d) noexcept -> int {
    const int ix = b % layout[0];
    const int iy = (b / layout[0]) % layout[1];
    const int iz = b / (layout[0] * layout[1]);
    if (d == 0) {
      if (layout[0] <= 1 || (ix + 1 >= layout[0] && !per_axis[0])) {
        return -1;
      }
      return ((ix + 1) % layout[0]) + layout[0] * (iy + layout[1] * iz);
    }
    if (d == 1) {
      if (layout[1] <= 1 || (iy + 1 >= layout[1] && !per_axis[1])) {
        return -1;
      }
      return ix + layout[0] * (((iy + 1) % layout[1]) + layout[1] * iz);
    }
    if (layout[2] <= 1 || (iz + 1 >= layout[2] && !per_axis[2])) {
      return -1;
    }
    return ix + layout[0] * (iy + layout[1] * ((iz + 1) % layout[2]));
  };

  // Step 4: Partition target bricks across MPI ranks minimizing multi-level
  // work imbalance and cross-rank boundary cuts.
  std::vector<int> brick_proc(static_cast<std::size_t>(n_bricks), 0);
  double best_imb[kBuckets] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
  int best_cuts = 0;

  if (NumberOfProcessors == 2 && n_bricks <= 16 && (n_bricks % 2) == 0) {
    // Exact search over balanced (n_bricks/2 vs n_bricks/2) brick partitions with brick 0 on
    // rank 0.
    const int half = n_bricks / 2;
    double best_score = std::numeric_limits<double>::infinity();
    std::uint32_t best_mask = 0u;
    const std::uint32_t limit = 1u << static_cast<unsigned>(n_bricks);
    for (std::uint32_t mask = 1u; mask < limit; mask += 2u) {
      if (__builtin_popcount(mask) != half) {
        continue;
      }
      double score = 0.0;
      double imb[kBuckets] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
      for (int bk = 0; bk < kBuckets; ++bk) {
        if (tot_work[static_cast<std::size_t>(bk)] <= 0.0) {
          continue;
        }
        double s0 = 0.0;
        for (int b = 0; b < n_bricks; ++b) {
          if ((mask & (1u << static_cast<unsigned>(b))) != 0u) {
            s0 += b_work[static_cast<std::size_t>(b)][static_cast<std::size_t>(bk)];
          }
        }
        const double s1 = tot_work[static_cast<std::size_t>(bk)] - s0;
        imb[bk] = std::max(s0, s1) / (0.5 * tot_work[static_cast<std::size_t>(bk)]);
        score += kWeights[bk] * imb[bk];
      }
      // Smoothly penalize cross-rank brick cut faces and level-weighted boundary touches
      // without discontinuous step cliffs that trap multi-halo workloads onto one GPU.
      int cut_faces = 0;
      int cut_touch[kBuckets] = {0, 0, 0, 0, 0, 0};
      for (int b = 0; b < n_bricks; ++b) {
        if ((mask & (1u << static_cast<unsigned>(b))) == 0u) {
          continue;
        }
        for (int d = 0; d < 3; ++d) {
          const int nb = brick_pos_nbr(b, d);
          if (nb >= 0 && nb != b && (mask & (1u << static_cast<unsigned>(nb))) == 0u) {
            ++cut_faces;
            for (int bk = 0; bk < kBuckets; ++bk) {
              cut_touch[bk] += face_touch[static_cast<std::size_t>((b * 3 + d) * kBuckets + bk)] +
                               face_touch[static_cast<std::size_t>((nb * 3 + d) * kBuckets + bk)];
            }
          }
        }
      }
      const double comm_pen =
          0.015 * static_cast<double>(cut_faces) + 0.00003 * static_cast<double>(cut_touch[0]) +
          0.00010 * static_cast<double>(cut_touch[1]) + 0.00030 * static_cast<double>(cut_touch[2]) +
          0.00060 * static_cast<double>(cut_touch[3]) + 0.00100 * static_cast<double>(cut_touch[4]) +
          0.00200 * static_cast<double>(cut_touch[5]);
      score += comm_pen;
      if (score < best_score) {
        best_score = score;
        best_mask = mask;
        best_cuts = cut_faces;
        for (int bk = 0; bk < kBuckets; ++bk) {
          best_imb[bk] = imb[bk];
        }
      }
    }
    if (best_mask == 0u) {
      return false;
    }
    const int r0 = (hw_topo.topo_to_mpi_rank.size() >= 2u) ? hw_topo.topo_to_mpi_rank[0] : 0;
    const int r1 = (hw_topo.topo_to_mpi_rank.size() >= 2u) ? hw_topo.topo_to_mpi_rank[1] : 1;
    for (int b = 0; b < n_bricks; ++b) {
      brick_proc[static_cast<std::size_t>(b)] =
          ((best_mask & (1u << static_cast<unsigned>(b))) != 0u) ? r0 : r1;
    }
  } else {
    // General P >= 3 brick partitioner: multi-start (Hilbert equal-count, Painter's Hilbert,
    // greedy LPT, and deterministic spatial/seeded starts) refined by steepest-descent 2-opt
    // swaps and 1-brick moves minimizing the exact multi-level AMR imbalance + VRAM balance +
    // boundary-cut objective. Preserves locality and unlocks LB5 [anchored] zero-migration
    // across L1..L7 on 4x and 8x GPUs.
    const int P = NumberOfProcessors;
    std::vector<std::pair<std::uint64_t, int>> h_bricks(static_cast<std::size_t>(n_bricks));
    std::vector<double> b_scalar_w(static_cast<std::size_t>(n_bricks), 0.0);
    double tot_mem = 0.0;
    for (int b = 0; b < n_bricks; ++b) {
      const int ix = b % layout[0];
      const int iy = (b / layout[0]) % layout[1];
      const int iz = b / (layout[0] * layout[1]);
      const double uc[3] = {
          (static_cast<double>(ix) + 0.5) / static_cast<double>(layout[0]),
          (static_cast<double>(iy) + 0.5) / static_cast<double>(layout[1]),
          (static_cast<double>(iz) + 0.5) / static_cast<double>(layout[2]),
      };
      h_bricks[static_cast<std::size_t>(b)] = {HilbertKey3D_UnitU64(uc), b};
      double w = 1.0e-3;
      for (int bk = 0; bk < kBuckets; ++bk) {
        if (tot_work[static_cast<std::size_t>(bk)] > 0.0) {
          w += kWeights[bk] * (b_work[static_cast<std::size_t>(b)][static_cast<std::size_t>(bk)] /
                               tot_work[static_cast<std::size_t>(bk)]);
        }
      }
      b_scalar_w[static_cast<std::size_t>(b)] = w;
      tot_mem += b_mem[static_cast<std::size_t>(b)];
    }
    std::sort(h_bricks.begin(), h_bricks.end());

    // Precompute neighbor list for fast objective evaluation.
    struct FaceEdge {
      int a;
      int b;
      double pen;
    };
    constexpr double kTouchW[kBuckets] = {0.00003, 0.00010, 0.00030, 0.00060, 0.00100, 0.00200};
    std::vector<FaceEdge> face_edges;
    face_edges.reserve(static_cast<std::size_t>(n_bricks * 3));
    for (int b = 0; b < n_bricks; ++b) {
      for (int d = 0; d < 3; ++d) {
        const int nb = brick_pos_nbr(b, d);
        if (nb >= 0 && nb != b) {
          double pen = 0.015;
          for (int bk = 0; bk < kBuckets; ++bk) {
            const int tch = face_touch[static_cast<std::size_t>((b * 3 + d) * kBuckets + bk)] +
                            face_touch[static_cast<std::size_t>((nb * 3 + d) * kBuckets + bk)];
            pen += kTouchW[bk] * static_cast<double>(tch);
          }
          face_edges.push_back({b, nb, pen});
        }
      }
    }

    // On P >= 3 discrete GPUs with LoadBalancing == 5 and a concentrated deep AMR core
    // (one brick carrying > 35% of subcycle-weighted L6+ work plus consolidated L8..Lmax),
    // deduct coarse L1..L5 load from the deep-core owner so it sheds non-core coarse bricks
    // onto the other P-1 GPUs (reducing deep-owner MG/Hydro/Cooling/RT straggler waits).
    int deep_core_brick = -1;
    double deep_core_share = 1.0;
    if (LoadBalancing == 5 && P >= 3 && n_bricks >= 2 * P && enzo::target::gpu_active() &&
        !enzo::target::unified_memory_compiled() && tot_work[kBuckets - 1] > 0.0) {
      int best_db = 0;
      for (int b = 1; b < n_bricks; ++b) {
        if (b_work[static_cast<std::size_t>(b)][kBuckets - 1] >
            b_work[static_cast<std::size_t>(best_db)][kBuckets - 1]) {
          best_db = b;
        }
      }
      if (b_work[static_cast<std::size_t>(best_db)][kBuckets - 1] >
          0.35 * tot_work[kBuckets - 1]) {
        deep_core_brick = best_db;
        // Synchronous AMR executes global MPI barriers at every level (L0..L5), so shedding
        // coarse bricks off the deep-core owner creates L1..L5 peer stragglers without
        // overlapping L6+ work. Default to balanced 1.0 share (override via env var).
        deep_core_share = 1.0;
        if (const char *env = std::getenv("ENZO_LB_DEEP_COARSE_SHARE");
            env != nullptr && env[0] != '\0') {
          char *end = nullptr;
          const double v = std::strtod(env, &end);
          if (end != env && v >= 0.10 && v <= 1.0) {
            deep_core_share = v;
          }
        }
      }
    }

    auto eval_assign = [&](const std::vector<int> &asgn, double out_imb[kBuckets],
                           int &out_cuts) -> double {
      std::vector<std::array<double, kBuckets>> rw(static_cast<std::size_t>(P),
                                                   std::array<double, kBuckets>{});
      std::vector<double> rm(static_cast<std::size_t>(P), 0.0);
      for (int b = 0; b < n_bricks; ++b) {
        const int p = asgn[static_cast<std::size_t>(b)];
        rm[static_cast<std::size_t>(p)] += b_mem[static_cast<std::size_t>(b)];
        for (int bk = 0; bk < kBuckets; ++bk) {
          rw[static_cast<std::size_t>(p)][static_cast<std::size_t>(bk)] +=
              b_work[static_cast<std::size_t>(b)][static_cast<std::size_t>(bk)];
        }
      }
      const int deep_p = (deep_core_brick >= 0 && deep_core_share < 0.999)
                             ? asgn[static_cast<std::size_t>(deep_core_brick)]
                             : -1;
      const double other_share =
          (deep_p >= 0) ? ((static_cast<double>(P) - deep_core_share) / static_cast<double>(P - 1))
                        : 1.0;
      double score = 0.0;
      for (int bk = 0; bk < kBuckets; ++bk) {
        if (tot_work[static_cast<std::size_t>(bk)] <= 0.0) {
          out_imb[bk] = 1.0;
          continue;
        }
        const double mean_w = tot_work[static_cast<std::size_t>(bk)] / static_cast<double>(P);
        double max_r = 0.0;
        double max_norm = 0.0;
        for (int p = 0; p < P; ++p) {
          const double w = rw[static_cast<std::size_t>(p)][static_cast<std::size_t>(bk)];
          max_r = std::max(max_r, w);
          const double sh = (deep_p >= 0 && bk < kBuckets - 1)
                                ? ((p == deep_p) ? deep_core_share : other_share)
                                : 1.0;
          max_norm = std::max(max_norm, w / (mean_w * sh));
        }
        out_imb[bk] = max_r / mean_w;
        score += kWeights[bk] * max_norm;
      }
      if (tot_mem > 0.0) {
        const double mean_m = tot_mem / static_cast<double>(P);
        double max_m_norm = 0.0;
        for (int p = 0; p < P; ++p) {
          const double sh = (deep_p >= 0) ? ((p == deep_p) ? deep_core_share : other_share) : 1.0;
          max_m_norm = std::max(max_m_norm, rm[static_cast<std::size_t>(p)] / (mean_m * sh));
        }
        score += 0.25 * max_m_norm;
      }
      int cuts = 0;
      for (const FaceEdge &fe : face_edges) {
        if (asgn[static_cast<std::size_t>(fe.a)] != asgn[static_cast<std::size_t>(fe.b)]) {
          ++cuts;
          score += fe.pen;
        }
      }
      out_cuts = cuts;
      return score;
    };

    // Build Painter's Hilbert baseline first (fallback for very large n_bricks > 256 too).
    std::vector<int> best_asgn(static_cast<std::size_t>(n_bricks), 0);
    {
      double lo = 0.0;
      double hi = 0.0;
      for (int i = 0; i < n_bricks; ++i) {
        const double w =
            b_scalar_w[static_cast<std::size_t>(h_bricks[static_cast<std::size_t>(i)].second)];
        lo = std::max(lo, w);
        hi += w;
      }
      auto can_split = [&](double cap) noexcept -> bool {
        int segs = 1;
        double cur = 0.0;
        for (int i = 0; i < n_bricks; ++i) {
          const double w =
              b_scalar_w[static_cast<std::size_t>(h_bricks[static_cast<std::size_t>(i)].second)];
          if (cur > 0.0 && cur + w > cap) {
            ++segs;
            cur = w;
          } else {
            cur += w;
          }
        }
        return segs <= P;
      };
      for (int it = 0; it < 50; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (can_split(mid)) {
          hi = mid;
        } else {
          lo = mid;
        }
      }
      int cur_seg = 0;
      double cur_w = 0.0;
      for (int i = 0; i < n_bricks; ++i) {
        const int rem_bricks = n_bricks - i;
        const int rem_segs = P - cur_seg;
        const int b = h_bricks[static_cast<std::size_t>(i)].second;
        const double w = b_scalar_w[static_cast<std::size_t>(b)];
        if (cur_w > 0.0 && cur_seg + 1 < P && (cur_w + w > hi || rem_bricks < rem_segs)) {
          ++cur_seg;
          cur_w = 0.0;
        }
        best_asgn[static_cast<std::size_t>(b)] = cur_seg;
        cur_w += w;
      }
    }
    double best_score = eval_assign(best_asgn, best_imb, best_cuts);

    // Multi-start steepest-descent 2-opt swap + 1-move refinement for n_bricks <= 256.
    if (n_bricks >= P && n_bricks <= 256) {
      const int max_per_rank =
          (deep_core_brick >= 0 && deep_core_share < 0.999)
              ? ((n_bricks - 1 + (P - 1) - 1) / (P - 1) + 1)
              : ((n_bricks + P - 1) / P + 1);
      auto refine = [&](std::vector<int> asgn) {
        double cur_imb[kBuckets] = {};
        int cur_cuts = 0;
        double cur_sc = eval_assign(asgn, cur_imb, cur_cuts);
        std::vector<int> rcnt(static_cast<std::size_t>(P), 0);
        for (int b = 0; b < n_bricks; ++b) {
          ++rcnt[static_cast<std::size_t>(asgn[static_cast<std::size_t>(b)])];
        }
        for (int sweep = 0; sweep < 64; ++sweep) {
          double best_delta_sc = cur_sc;
          int best_kind = 0;  // 1 = swap(a,b), 2 = move(a -> p)
          int best_a = -1;
          int best_b = -1;
          double tmp_imb[kBuckets] = {};
          int tmp_cuts = 0;
          // Evaluate pairwise swaps across different partitions.
          for (int a = 0; a < n_bricks; ++a) {
            for (int b = a + 1; b < n_bricks; ++b) {
              const int pa = asgn[static_cast<std::size_t>(a)];
              const int pb = asgn[static_cast<std::size_t>(b)];
              if (pa == pb) {
                continue;
              }
              asgn[static_cast<std::size_t>(a)] = pb;
              asgn[static_cast<std::size_t>(b)] = pa;
              const double sc = eval_assign(asgn, tmp_imb, tmp_cuts);
              if (sc + 1.0e-9 < best_delta_sc) {
                best_delta_sc = sc;
                best_kind = 1;
                best_a = a;
                best_b = b;
              }
              asgn[static_cast<std::size_t>(a)] = pa;
              asgn[static_cast<std::size_t>(b)] = pb;
            }
          }
          // Evaluate single-brick moves keeping every rank non-empty and bounded.
          for (int a = 0; a < n_bricks; ++a) {
            const int pa = asgn[static_cast<std::size_t>(a)];
            if (rcnt[static_cast<std::size_t>(pa)] <= 1) {
              continue;
            }
            for (int np = 0; np < P; ++np) {
              if (np == pa || rcnt[static_cast<std::size_t>(np)] >= max_per_rank) {
                continue;
              }
              asgn[static_cast<std::size_t>(a)] = np;
              const double sc = eval_assign(asgn, tmp_imb, tmp_cuts);
              if (sc + 1.0e-9 < best_delta_sc) {
                best_delta_sc = sc;
                best_kind = 2;
                best_a = a;
                best_b = np;
              }
            }
            asgn[static_cast<std::size_t>(a)] = pa;
          }
          if (best_kind == 0) {
            break;
          }
          if (best_kind == 1) {
            std::swap(asgn[static_cast<std::size_t>(best_a)],
                      asgn[static_cast<std::size_t>(best_b)]);
          } else {
            const int old_p = asgn[static_cast<std::size_t>(best_a)];
            --rcnt[static_cast<std::size_t>(old_p)];
            ++rcnt[static_cast<std::size_t>(best_b)];
            asgn[static_cast<std::size_t>(best_a)] = best_b;
          }
          cur_sc = best_delta_sc;
        }
        cur_sc = eval_assign(asgn, cur_imb, cur_cuts);
        if (cur_sc + 1.0e-9 < best_score) {
          best_score = cur_sc;
          best_asgn = std::move(asgn);
          best_cuts = cur_cuts;
          for (int bk = 0; bk < kBuckets; ++bk) {
            best_imb[bk] = cur_imb[bk];
          }
        }
      };

      // Seed 0: Painter's Hilbert baseline.
      refine(best_asgn);

      // Seed 1: Equal-count contiguous Hilbert segments.
      {
        std::vector<int> seed(static_cast<std::size_t>(n_bricks), 0);
        for (int i = 0; i < n_bricks; ++i) {
          const int b = h_bricks[static_cast<std::size_t>(i)].second;
          seed[static_cast<std::size_t>(b)] = (i * P) / n_bricks;
        }
        refine(std::move(seed));
      }

      // Seed 2: Greedy LPT heaviest-first on scalar AMR work.
      {
        std::vector<int> order(static_cast<std::size_t>(n_bricks));
        for (int b = 0; b < n_bricks; ++b) {
          order[static_cast<std::size_t>(b)] = b;
        }
        std::sort(order.begin(), order.end(), [&](int a, int b) {
          return b_scalar_w[static_cast<std::size_t>(a)] > b_scalar_w[static_cast<std::size_t>(b)];
        });
        std::vector<int> seed(static_cast<std::size_t>(n_bricks), 0);
        std::vector<double> rw(static_cast<std::size_t>(P), 0.0);
        std::vector<int> rcnt(static_cast<std::size_t>(P), 0);
        for (int b : order) {
          int best_p = 0;
          for (int p = 1; p < P; ++p) {
            if (rcnt[static_cast<std::size_t>(p)] < max_per_rank &&
                (rcnt[static_cast<std::size_t>(best_p)] >= max_per_rank ||
                 rw[static_cast<std::size_t>(p)] < rw[static_cast<std::size_t>(best_p)])) {
              best_p = p;
            }
          }
          seed[static_cast<std::size_t>(b)] = best_p;
          rw[static_cast<std::size_t>(best_p)] += b_scalar_w[static_cast<std::size_t>(b)];
          ++rcnt[static_cast<std::size_t>(best_p)];
        }
        refine(std::move(seed));
      }

      // Seeds 3..18: Deterministic xorshift-shuffled equal-count starts to escape local minima.
      std::uint64_t rng = 0x9e3779b97f4a7c15ULL ^ static_cast<std::uint64_t>(n_bricks * 131 + P);
      auto next_u64 = [&]() noexcept -> std::uint64_t {
        rng ^= rng >> 12;
        rng ^= rng << 25;
        rng ^= rng >> 27;
        return rng * 0x2545F4914F6CDD1DULL;
      };
      for (int s = 0; s < 16; ++s) {
        std::vector<int> perm(static_cast<std::size_t>(n_bricks));
        for (int i = 0; i < n_bricks; ++i) {
          perm[static_cast<std::size_t>(i)] = i;
        }
        for (int i = n_bricks - 1; i > 0; --i) {
          const int j = static_cast<int>(next_u64() % static_cast<std::uint64_t>(i + 1));
          std::swap(perm[static_cast<std::size_t>(i)], perm[static_cast<std::size_t>(j)]);
        }
        std::vector<int> seed(static_cast<std::size_t>(n_bricks), 0);
        for (int i = 0; i < n_bricks; ++i) {
          seed[static_cast<std::size_t>(perm[static_cast<std::size_t>(i)])] = (i * P) / n_bricks;
        }
        refine(std::move(seed));
      }
    }

    // Order partitions so the partition carrying the heaviest L6+ deep-core work maps to
    // topology rank 0, and map partition IDs onto hardware-topology MPI ranks.
    std::vector<int> part_order(static_cast<std::size_t>(P));
    std::vector<double> part_deep(static_cast<std::size_t>(P), 0.0);
    for (int p = 0; p < P; ++p) {
      part_order[static_cast<std::size_t>(p)] = p;
    }
    for (int b = 0; b < n_bricks; ++b) {
      part_deep[static_cast<std::size_t>(best_asgn[static_cast<std::size_t>(b)])] +=
          b_work[static_cast<std::size_t>(b)][kBuckets - 1];
    }
    std::stable_sort(part_order.begin(), part_order.end(), [&](int a, int b) {
      return part_deep[static_cast<std::size_t>(a)] > part_deep[static_cast<std::size_t>(b)];
    });
    std::vector<int> part_to_rank(static_cast<std::size_t>(P), 0);
    for (int slot = 0; slot < P; ++slot) {
      const int dst_p = (static_cast<std::size_t>(slot) < hw_topo.topo_to_mpi_rank.size())
                            ? hw_topo.topo_to_mpi_rank[static_cast<std::size_t>(slot)]
                            : slot;
      part_to_rank[static_cast<std::size_t>(part_order[static_cast<std::size_t>(slot)])] = dst_p;
    }
    for (int b = 0; b < n_bricks; ++b) {
      brick_proc[static_cast<std::size_t>(b)] =
          part_to_rank[static_cast<std::size_t>(best_asgn[static_cast<std::size_t>(b)])];
    }
  }

  // Step 5: Project brick owners to all grids and report balance metrics.
  assigned_proc.assign(static_cast<std::size_t>(max_gid), 0);
  std::vector<double> rmem(static_cast<std::size_t>(NumberOfProcessors), 0.0);
  for (int b = 0; b < n_bricks; ++b) {
    const int p = brick_proc[static_cast<std::size_t>(b)];
    rmem[static_cast<std::size_t>(p)] += b_mem[static_cast<std::size_t>(b)];
  }
  for (int gid = 1; gid <= max_gid; ++gid) {
    const int b = root_brick[static_cast<std::size_t>(gid)];
    const int p = (b >= 0) ? brick_proc[static_cast<std::size_t>(b)] : 0;
    assigned_proc[static_cast<std::size_t>(gid - 1)] = p;
  }

  // Step 5b (LB=5 discrete GPU): Pre-consolidate small deep levels (`level >= l_cons`,
  // active cells < GpuConsolidateCellThreshold()) onto their dominant owner rank and pull
  // only the sibling-overlap connected islands of `l_cons - 1` parents that have children on
  // `l_cons` so deep levels start at 100% parent co-location and unlock Host-Free W-cycles.
  int deep_pull_level = -1;
  int deep_pull_cnt = 0;
  int deep_cons_level = -1;
  int deep_cons_owner = -1;
  if (LoadBalancing == 5 && NumberOfProcessors > 1 && enzo::target::gpu_active() &&
      !enzo::target::unified_memory_compiled() && enzo::lb::GpuPullDeepParentsEnabled()) {
    const std::int64_t cons_thresh = enzo::lb::GpuConsolidateCellThreshold();
    if (cons_thresh > 0) {
      std::array<std::int64_t, MAX_DEPTH_OF_HIERARCHY> lvl_act{};
      for (int gid = 1; gid <= max_gid; ++gid) {
        const std::size_t idx = static_cast<std::size_t>(gid);
        if (!grids[idx].present) {
          continue;
        }
        const int lv = level[idx];
        if (lv >= 0 && lv < MAX_DEPTH_OF_HIERARCHY) {
          std::int64_t act = 1;
          for (int d = 0; d < 3; ++d) {
            act *= static_cast<std::int64_t>(
                std::max<int>(1, grids[idx].dims[d] - 2 * NumberOfGhostZones));
          }
          lvl_act[static_cast<std::size_t>(lv)] += act;
        }
      }
      int l_cons = -1;
      for (int lv = 2; lv < MAX_DEPTH_OF_HIERARCHY; ++lv) {
        if (lvl_act[static_cast<std::size_t>(lv)] > 0 &&
            lvl_act[static_cast<std::size_t>(lv)] < cons_thresh) {
          l_cons = lv;
          break;
        }
      }
      if (l_cons >= 2) {
        std::vector<std::int64_t> owner_w(static_cast<std::size_t>(NumberOfProcessors), 0);
        for (int gid = 1; gid <= max_gid; ++gid) {
          const std::size_t idx = static_cast<std::size_t>(gid);
          if (!grids[idx].present || level[idx] != l_cons) {
            continue;
          }
          std::int64_t act = 1;
          for (int d = 0; d < 3; ++d) {
            act *= static_cast<std::int64_t>(
                std::max<int>(1, grids[idx].dims[d] - 2 * NumberOfGhostZones));
          }
          const int p = assigned_proc[static_cast<std::size_t>(gid - 1)];
          if (p >= 0 && p < NumberOfProcessors) {
            owner_w[static_cast<std::size_t>(p)] += act;
          }
        }
        int cons_owner = 0;
        for (int p = 1; p < NumberOfProcessors; ++p) {
          if (owner_w[static_cast<std::size_t>(p)] >
              owner_w[static_cast<std::size_t>(cons_owner)]) {
            cons_owner = p;
          }
        }
        deep_cons_level = l_cons;
        deep_cons_owner = cons_owner;
        for (int gid = 1; gid <= max_gid; ++gid) {
          const std::size_t idx = static_cast<std::size_t>(gid);
          if (grids[idx].present && level[idx] >= l_cons) {
            const int old_p = assigned_proc[static_cast<std::size_t>(gid - 1)];
            if (old_p != cons_owner) {
              const double gm = estimate_grid_memory_bytes(grids[idx]);
              rmem[static_cast<std::size_t>(old_p)] -= gm;
              rmem[static_cast<std::size_t>(cons_owner)] += gm;
              assigned_proc[static_cast<std::size_t>(gid - 1)] = cons_owner;
            }
          }
        }
        const int l_par = l_cons - 1;
        std::vector<int> par_gids;
        for (int gid = 1; gid <= max_gid; ++gid) {
          const std::size_t idx = static_cast<std::size_t>(gid);
          if (grids[idx].present && level[idx] == l_par) {
            par_gids.push_back(gid);
          }
        }
        const std::size_t npar = par_gids.size();
        if (npar > 0 && npar <= 4096u) {
          std::vector<std::uint8_t> pull(npar, 0);
          std::vector<std::size_t> bfs;
          for (std::size_t i = 0; i < npar; ++i) {
            if (grids[static_cast<std::size_t>(par_gids[i])].first_child >= 1) {
              pull[i] = 1;
              bfs.push_back(i);
            }
          }
          // Expand across full two-sided gravity PotentialField overlap reach so pulling a
          // deep-parent island never introduces a cross-rank gravity boundary seam on `l_par`.
          const int ng_pad =
              2 * (std::max<int>(RefineBy * GRAVITY_BUFFER_SIZE, NumberOfGhostZones) +
                   NumberOfGhostZones);
          for (std::size_t qi = 0; qi < bfs.size(); ++qi) {
            const RawGridMeta &ga = grids[static_cast<std::size_t>(par_gids[bfs[qi]])];
            if (!ga.has_left || !ga.has_right) {
              continue;
            }
            double pad[3] = {0.0, 0.0, 0.0};
            for (int d = 0; d < 3; ++d) {
              const int nact = std::max<int>(1, ga.dims[d] - 2 * NumberOfGhostZones);
              pad[d] = static_cast<double>(ng_pad) *
                       (static_cast<double>(ga.right_edge[d] - ga.left_edge[d]) /
                        static_cast<double>(nact));
            }
            for (std::size_t j = 0; j < npar; ++j) {
              if (pull[j] != 0) {
                continue;
              }
              const RawGridMeta &gb = grids[static_cast<std::size_t>(par_gids[j])];
              if (!gb.has_left || !gb.has_right) {
                continue;
              }
              bool ov = true;
              for (int d = 0; d < 3; ++d) {
                if (static_cast<double>(ga.right_edge[d]) + pad[d] <=
                        static_cast<double>(gb.left_edge[d]) ||
                    static_cast<double>(gb.right_edge[d]) + pad[d] <=
                        static_cast<double>(ga.left_edge[d])) {
                  ov = false;
                  break;
                }
              }
              if (ov) {
                pull[j] = 1;
                bfs.push_back(j);
              }
            }
          }
          std::int64_t pulled_act = 0;
          int moved_p = 0;
          for (std::size_t i = 0; i < npar; ++i) {
            const int gid = par_gids[i];
            if (pull[i] != 0 && assigned_proc[static_cast<std::size_t>(gid - 1)] != cons_owner) {
              std::int64_t act = 1;
              for (int d = 0; d < 3; ++d) {
                act *= static_cast<std::int64_t>(
                    std::max<int>(1, grids[static_cast<std::size_t>(gid)].dims[d] -
                                         2 * NumberOfGhostZones));
              }
              pulled_act += act;
              ++moved_p;
            }
          }
          const double env_pull_frac = []() noexcept -> double {
            if (const char *env = std::getenv("ENZO_LB5_GPU_PULL_MAX_FRAC");
                env != nullptr && env[0] != '\0') {
              char *end = nullptr;
              const double v = std::strtod(env, &end);
              if (end != env && v > 0.0 && v <= 1.0) {
                return v;
              }
            }
            return -1.0;
          }();
          const double max_pull_frac =
              (env_pull_frac > 0.0)
                  ? env_pull_frac
                  : ((lvl_act[static_cast<std::size_t>(l_par)] <= 4 * cons_thresh) ? 0.70 : 0.35);
          if (moved_p > 0 && lvl_act[static_cast<std::size_t>(l_par)] > 0 &&
              static_cast<double>(pulled_act) <=
                  max_pull_frac * static_cast<double>(lvl_act[static_cast<std::size_t>(l_par)])) {
            deep_pull_level = l_par;
            deep_pull_cnt = moved_p;
            for (std::size_t i = 0; i < npar; ++i) {
              if (pull[i] != 0) {
                const int gid = par_gids[i];
                const int old_p = assigned_proc[static_cast<std::size_t>(gid - 1)];
                if (old_p != cons_owner) {
                  const double gm =
                      estimate_grid_memory_bytes(grids[static_cast<std::size_t>(gid)]);
                  rmem[static_cast<std::size_t>(old_p)] -= gm;
                  rmem[static_cast<std::size_t>(cons_owner)] += gm;
                  assigned_proc[static_cast<std::size_t>(gid - 1)] = cons_owner;
                }
              }
            }
          }
        }
      }
    }

    // Small-cut periodic gravity/sibling island co-location on GPU fine levels (`level >= 4`,
    // `lv_tot_act <= 12M`, e.g., L4..L7): snaps tiny rank-straddling periodic sibling islands onto
    // their least-loaded participating rank so fine levels run 100% in single-rank CUDA WHILE
    // graphs without overloading the deep-core rank.
    const int sib_min_lvl = enzo::lb::GpuSibIslandMinLevel();
    if (sib_min_lvl < MAX_DEPTH_OF_HIERARCHY) {
      const int ng_pad =
          2 * (std::max<int>(RefineBy * GRAVITY_BUFFER_SIZE, NumberOfGhostZones) +
               NumberOfGhostZones);
      const double dom_le[3] = {static_cast<double>(DomainLeftEdge[0]),
                                static_cast<double>(DomainLeftEdge[1]),
                                static_cast<double>(DomainLeftEdge[2])};
      const double dom_re[3] = {static_cast<double>(DomainRightEdge[0]),
                                static_cast<double>(DomainRightEdge[1]),
                                static_cast<double>(DomainRightEdge[2])};
      for (int lv = std::max(4, sib_min_lvl); lv < MAX_DEPTH_OF_HIERARCHY; ++lv) {
        std::vector<int> lv_gids;
        std::vector<enzo::lb::SiblingIslandGrid> island_grids;
        std::int64_t lv_tot_act = 0;
        for (int gid = 1; gid <= max_gid; ++gid) {
          const std::size_t idx = static_cast<std::size_t>(gid);
          if (grids[idx].present && level[idx] == lv && grids[idx].has_left &&
              grids[idx].has_right) {
            enzo::lb::SiblingIslandGrid ig{};
            std::int64_t act = 1;
            for (int d = 0; d < 3; ++d) {
              const int nact = std::max<int>(1, grids[idx].dims[d] - 2 * NumberOfGhostZones);
              act *= static_cast<std::int64_t>(nact);
              ig.le[d] = static_cast<double>(grids[idx].left_edge[d]);
              ig.re[d] = static_cast<double>(grids[idx].right_edge[d]);
              ig.pad[d] = static_cast<double>(ng_pad) *
                          ((ig.re[d] - ig.le[d]) / static_cast<double>(nact));
            }
            ig.act = act;
            ig.proc = assigned_proc[static_cast<std::size_t>(gid - 1)];
            lv_tot_act += act;
            lv_gids.push_back(gid);
            island_grids.push_back(ig);
          }
        }
        if (island_grids.size() < 2u || lv_tot_act <= 0 || lv_tot_act > 12000000) {
          continue;
        }
        int snapped_islands = 0;
        const int snapped_grids = enzo::lb::SnapSmallCutSiblingIslands(
            island_grids, NumberOfProcessors, dom_le, dom_re, 0.25, &snapped_islands);
        if (snapped_grids > 0) {
          for (std::size_t i = 0; i < lv_gids.size(); ++i) {
            const int gid = lv_gids[i];
            const int old_p = assigned_proc[static_cast<std::size_t>(gid - 1)];
            const int new_p = island_grids[i].proc;
            if (old_p != new_p) {
              const double gm = estimate_grid_memory_bytes(grids[static_cast<std::size_t>(gid)]);
              rmem[static_cast<std::size_t>(old_p)] -= gm;
              rmem[static_cast<std::size_t>(new_p)] += gm;
              assigned_proc[static_cast<std::size_t>(gid - 1)] = new_p;
            }
          }
          enzo::print(
              "InitialLoadBalanceHierarchy(gpu-sib-island): L{} snapped {} grids ({} islands) "
              "to eliminate tiny cross-rank gravity seams.\n",
              lv, snapped_grids, snapped_islands);
        }
      }
    }
  }

  double min_rmem = rmem[0];
  double max_rmem = rmem[0];
  for (int p = 1; p < NumberOfProcessors; ++p) {
    min_rmem = std::min(min_rmem, rmem[static_cast<std::size_t>(p)]);
    max_rmem = std::max(max_rmem, rmem[static_cast<std::size_t>(p)]);
  }
  const double inv_gib = 1.0 / (1024.0 * 1024.0 * 1024.0);
  enzo::print(
      "InitialLoadBalanceHierarchy(brick-aligned {}x{}x{}): redistributed {} grids across {} ranks "
      "(est mem {:.2f}..{:.2f} GiB, parent-child cuts 0%, L1..L6+ imb "
      "{:.3f}/{:.3f}/{:.3f}/{:.3f}/{:.3f}/{:.3f}, cut_faces={}).\n",
      layout[0], layout[1], layout[2], n_present, NumberOfProcessors, min_rmem * inv_gib,
      max_rmem * inv_gib, best_imb[0], best_imb[1], best_imb[2], best_imb[3], best_imb[4],
      best_imb[5], best_cuts);
  if (deep_cons_level >= 0) {
    enzo::print(
        "InitialLoadBalanceHierarchy(gpu-deep-pull): L{}+ -> P{}, pulled {} L{} parent-island "
        "grids -> P{}.\n",
        deep_cons_level, deep_cons_owner, deep_pull_cnt, deep_pull_level, deep_cons_owner);
  }
  return true;
}

}  // namespace

// Collective pre-read hierarchy balancer called before Group_ReadDataHierarchy.
// Checks compile-time overrides and ENZO_INITIAL_HIERARCHY_LB mode, discovers
// hardware topology collectively across all MPI ranks, scans the ASCII or HDF5
// hierarchy on ROOT_PROCESSOR, tries GPU brick-aligned subtree assignment first
// before falling back to ComputeInitialHierarchyAssignment, and broadcasts
// `NumberOfGridsOut` and newly allocated `GridProcessorsOut` (caller owns
// `delete[]`) to all ranks.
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
    // Scan hierarchy metadata on rank 0 before choosing brick-aligned or
    // general memory/locality initial rank assignment.
    std::vector<RawGridMeta> grids;
    int max_raw_task = 0;
    bool ok = false;
    if (HierarchyFileInputFormat == 1) {
      ok = scan_ascii_hierarchy(fptr, grids, max_gid, max_raw_task);
    } else if (HierarchyFileInputFormat % 2 == 0) {
      ok = scan_hdf5_hierarchy(Hfile_id, grids, max_gid, max_raw_task);
    }

    if (ok && max_gid > 1) {
      if (try_brick_aligned_initial_assignment(grids, max_gid, hw_topo, assigned_proc)) {
        NumberOfGridsOut = max_gid;
      } else {
        // Fallback: convert scanned metadata into solver descriptors and run
        // the general memory- and locality-balanced initial assignment.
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

        enzo::lb::InitialHierarchyAssignmentStats stats{};
        if (enzo::lb::ComputeInitialHierarchyAssignment(
                solver_grids, max_gid, max_raw_task, LoadBalancing, mode,
                ResetLoadBalancing == TRUE, hw_topo, DomainLeftEdge, DomainRightEdge, assigned_proc,
                &stats)) {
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
#ifdef USE_MPI
    MPI_Bcast(GridProcessorsOut, NumberOfGridsOut, enzo::mpi_type<int>(), ROOT_PROCESSOR,
              MPI_COMM_WORLD);
#endif
  }

  return SUCCESS;
#endif
}
