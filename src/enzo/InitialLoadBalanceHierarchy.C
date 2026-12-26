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

bool scan_ascii_hierarchy(FILE *fptr, std::vector<RawGridMeta> &grids, int &max_gid,
                          int &max_raw_task) {
  if (fptr == nullptr) {
    return false;
  }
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

  std::rewind(fptr);
  return (max_gid > 0);
}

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

bool try_brick_aligned_initial_assignment(const std::vector<RawGridMeta> &grids, int max_gid,
                                          std::vector<int> &assigned_proc) {
  if (RepartitionRootGridsOnRestart != TRUE || !enzo::target::gpu_active() ||
      NumberOfProcessors != 2 || max_gid <= 1) {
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
  if (n_bricks < 2 || n_bricks > 16 || (n_bricks % 2) != 0) {
    return false;
  }

  // Assign each Level-0 grid to its target repartitioned brick and propagate down its AMR subtree.
  auto brick_of_center = [&](const RawGridMeta &rg) noexcept -> int {
    int idx3[3] = {0, 0, 0};
    for (int d = 0; d < 3; ++d) {
      const double dom_w = static_cast<double>(DomainRightEdge[d] - DomainLeftEdge[d]);
      const double c = 0.5 * static_cast<double>(rg.left_edge[d] + rg.right_edge[d]);
      const double u =
          (dom_w > 0.0) ? std::clamp((c - static_cast<double>(DomainLeftEdge[d])) / dom_w, 0.0,
                                     1.0 - 1.0e-12)
                        : 0.0;
      idx3[d] = std::clamp(static_cast<int>(std::floor(u * static_cast<double>(layout[d]))), 0,
                           layout[d] - 1);
    }
    return idx3[0] + layout[0] * (idx3[1] + layout[1] * idx3[2]);
  };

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

  // Accumulate per-brick active cells across AMR levels (L1, L2, L3, L4, L5+), memory,
  // and per-brick boundary-face touch counts (grids touching each brick's +/- face along
  // each axis, which directly predict cross-rank sibling/potential communication and whether
  // fine levels lose single-launch persistent Schwarz multigrid across a cut face).
  constexpr int kBuckets = 5;  // L1, L2, L3, L4, L5+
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
      b_work[static_cast<std::size_t>(b)][static_cast<std::size_t>(bk)] += act;
      tot_work[static_cast<std::size_t>(bk)] += act;

      if (rg.has_left && rg.has_right) {
        const int ix[3] = {b % layout[0], (b / layout[0]) % layout[1],
                           b / (layout[0] * layout[1])};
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
          const double b_right = static_cast<double>(DomainLeftEdge[d]) +
                                 dom_w * static_cast<double>(ix[d] + 1) /
                                     static_cast<double>(layout[d]);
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

  // Exact search over balanced (n_bricks/2 vs n_bricks/2) brick partitions with brick 0 on rank 0.
  // Strongly prioritize L1 balance (so L1 stays within LB5's anchor gate with 0 migrations and
  // 100% L0->L1 co-location) while avoiding L4+ halo boundary cuts (which disable persistent
  // single-launch Schwarz multigrid on deep subcycled levels).
  const int half = n_bricks / 2;
  constexpr double kWeights[kBuckets] = {2.00, 0.25, 0.15, 0.12, 0.10};
  double best_score = std::numeric_limits<double>::infinity();
  std::uint32_t best_mask = 0u;
  double best_imb[kBuckets] = {1.0, 1.0, 1.0, 1.0, 1.0};
  int best_cuts = 0;

  const std::uint32_t limit = 1u << static_cast<unsigned>(n_bricks);
  for (std::uint32_t mask = 1u; mask < limit; mask += 2u) {
    if (__builtin_popcount(mask) != half) {
      continue;
    }
    double score = 0.0;
    double imb[kBuckets] = {1.0, 1.0, 1.0, 1.0, 1.0};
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
    int cut_faces = 0;
    int cut_touch[kBuckets] = {0, 0, 0, 0, 0};
    for (int b = 0; b < n_bricks; ++b) {
      if ((mask & (1u << static_cast<unsigned>(b))) == 0u) {
        continue;
      }
      const int ix = b % layout[0];
      const int iy = (b / layout[0]) % layout[1];
      const int iz = b / (layout[0] * layout[1]);
      const int nbrs[3] = {
          ((ix + 1) % layout[0]) + layout[0] * (iy + layout[1] * iz),
          ix + layout[0] * (((iy + 1) % layout[1]) + layout[1] * iz),
          ix + layout[0] * (iy + layout[1] * ((iz + 1) % layout[2])),
      };
      for (int d = 0; d < 3; ++d) {
        const int nb = nbrs[d];
        if (nb != b && (mask & (1u << static_cast<unsigned>(nb))) == 0u) {
          ++cut_faces;
          for (int bk = 0; bk < kBuckets; ++bk) {
            cut_touch[bk] +=
                face_touch[static_cast<std::size_t>((b * 3 + d) * kBuckets + bk)] +
                face_touch[static_cast<std::size_t>((nb * 3 + d) * kBuckets + bk)];
          }
        }
      }
    }
    const double comm_pen = 0.010 * static_cast<double>(cut_faces) +
                            0.00003 * static_cast<double>(cut_touch[0]) +
                            0.0003 * static_cast<double>(cut_touch[1]) +
                            0.0015 * static_cast<double>(cut_touch[2]) +
                            ((cut_touch[3] > 0) ? 0.15 : 0.0) +
                            ((cut_touch[4] > 0) ? 0.20 : 0.0);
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

  assigned_proc.assign(static_cast<std::size_t>(max_gid), 0);
  double rmem[2] = {0.0, 0.0};
  for (int b = 0; b < n_bricks; ++b) {
    const int p = ((best_mask & (1u << static_cast<unsigned>(b))) != 0u) ? 0 : 1;
    rmem[p] += b_mem[static_cast<std::size_t>(b)];
  }
  for (int gid = 1; gid <= max_gid; ++gid) {
    const int b = root_brick[static_cast<std::size_t>(gid)];
    const int p = (b >= 0 && (best_mask & (1u << static_cast<unsigned>(b))) != 0u) ? 0 : 1;
    assigned_proc[static_cast<std::size_t>(gid - 1)] = p;
  }

  const double inv_gib = 1.0 / (1024.0 * 1024.0 * 1024.0);
  enzo::print(
      "InitialLoadBalanceHierarchy(brick-aligned {}x{}x{}): redistributed {} grids across 2 ranks "
      "(est mem {:.2f}..{:.2f} GiB, parent-child cuts 0%, L1..L5+ imb "
      "{:.3f}/{:.3f}/{:.3f}/{:.3f}/{:.3f}, cut_faces={}).\n",
      layout[0], layout[1], layout[2], n_present, std::min(rmem[0], rmem[1]) * inv_gib,
      std::max(rmem[0], rmem[1]) * inv_gib, best_imb[0], best_imb[1], best_imb[2], best_imb[3],
      best_imb[4], best_cuts);
  return true;
}

}  // namespace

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
    std::vector<RawGridMeta> grids;
    int max_raw_task = 0;
    bool ok = false;
    if (HierarchyFileInputFormat == 1) {
      ok = scan_ascii_hierarchy(fptr, grids, max_gid, max_raw_task);
    } else if (HierarchyFileInputFormat % 2 == 0) {
      ok = scan_hdf5_hierarchy(Hfile_id, grids, max_gid, max_raw_task);
    }

    if (ok && max_gid > 1) {
      if (try_brick_aligned_initial_assignment(grids, max_gid, assigned_proc)) {
        NumberOfGridsOut = max_gid;
      } else {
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
