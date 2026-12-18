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
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "CommunicationUtilities.h"
#include "ErrorExceptions.h"
#include "global_data.h"
#include "macros_and_parameters.h"
#include "typedefs.h"

Eint HDF5_ReadAttribute(hid_t group_id, const char *AttributeName, Eint &Attribute,
                        FILE *log_fptr);
Eint HDF5_ReadDataset(hid_t group_id, const char *DatasetName, Eint &Dataset, FILE *log_fptr);
Eint HDF5_ReadDataset(hid_t group_id, const char *DatasetName, Eint Dataset[], FILE *log_fptr);

namespace {

struct RawGridMeta {
  Eint raw_task = 0;
  Eint rank = 3;
  Eint dims[MAX_DIMENSION] = {1, 1, 1};
  Eint nbf = 0;
  Eint npart = 0;
  Eint next_sib = 0;
  Eint first_child = 0;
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
  const Eint rank = std::max<Eint>(1, std::min<Eint>(g.rank, MAX_DIMENSION));
  for (Eint d = 0; d < rank; ++d) {
    padded_cells *= static_cast<double>(std::max<Eint>(1, g.dims[d]));
  }
  Eint nbf_eff = (g.nbf > 0) ? g.nbf : 1;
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
        static_cast<std::size_t>(std::max<Eint>(0, NumberOfParticleAttributes));
    const std::size_t per_part = 3u * sizeof(FLOAT) + (4u + n_attr) * sizeof(Real) +
                                 sizeof(PINT) + sizeof(Eint);
    bytes += static_cast<double>(g.npart) * static_cast<double>(per_part);
  }
  return std::max(bytes, 1024.0);
}

bool scan_ascii_hierarchy(FILE *fptr, std::vector<RawGridMeta> &grids, Eint &max_gid,
                          Eint &max_raw_task) {
  if (fptr == nullptr) {
    return false;
  }
  std::rewind(fptr);

  auto ensure_grid = [&](Eint gid) -> RawGridMeta & {
    if (gid >= static_cast<Eint>(grids.size())) {
      grids.resize(static_cast<std::size_t>(gid) + 1u);
    }
    if (gid > max_gid) {
      max_gid = gid;
    }
    return grids[static_cast<std::size_t>(gid)];
  };

  char line[MAX_LINE_LENGTH];
  Eint cur_gid = 0;
  while (std::fgets(line, MAX_LINE_LENGTH, fptr) != nullptr) {
    const char *p = line;
    while (*p == ' ' || *p == '\t') {
      ++p;
    }
    if (*p == '\0' || *p == '\n' || *p == '\r') {
      continue;
    }

    if (std::strncmp(p, "Pointer: Grid[", 14) == 0) {
      Eint owner = 0;
      const char *q = p + 14;
      if (enzo::scan_values(q, owner) == 1 && owner >= 1) {
        const char *arrow = std::strstr(q, "]->");
        if (arrow != nullptr) {
          const char *field = arrow + 3;
          Eint target_id = 0;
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

    Eint gid = 0;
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

    Eint val = 0;
    if (enzo::read_param(p, "Task", val) > 0) {
      cur.raw_task = val;
      if (val > max_raw_task) {
        max_raw_task = val;
      }
    } else if (enzo::read_param(p, "GridRank", val) > 0) {
      cur.rank = std::max<Eint>(1, std::min<Eint>(val, MAX_DIMENSION));
    } else if (std::strncmp(p, "GridDimension", 13) == 0) {
      Eint dtmp[MAX_DIMENSION] = {1, 1, 1};
      const int nread = enzo::read_param_array(p, "GridDimension", dtmp,
                                               static_cast<std::size_t>(cur.rank));
      for (int d = 0; d < nread && d < MAX_DIMENSION; ++d) {
        cur.dims[d] = dtmp[d];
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

bool scan_hdf5_hierarchy(hid_t Hfile_id, std::vector<RawGridMeta> &grids, Eint &max_gid,
                         Eint &max_raw_task) {
  if (Hfile_id < 0 || TotalNumberOfGrids <= 0 || LevelLookupTable == nullptr) {
    return false;
  }
  max_gid = TotalNumberOfGrids;
  grids.assign(static_cast<std::size_t>(max_gid) + 1u, RawGridMeta{});

  char group_name[MAX_LINE_LENGTH];
  for (Eint gid = 1; gid <= TotalNumberOfGrids; ++gid) {
    const Eint lvl = LevelLookupTable[gid - 1];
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
    g.rank = std::max<Eint>(1, std::min<Eint>(g.rank, MAX_DIMENSION));
    HDF5_ReadAttribute(group_id, "NumberOfBaryonFields", g.nbf, nullptr);
    HDF5_ReadAttribute(group_id, "NextGridThisLevelID", g.next_sib, nullptr);
    HDF5_ReadAttribute(group_id, "NextGridNextLevelID", g.first_child, nullptr);
    HDF5_ReadDataset(group_id, "GridDimension", g.dims, nullptr);
    HDF5_ReadDataset(group_id, "NumberOfParticles", g.npart, nullptr);
    H5Gclose(group_id);
  }
  return true;
}

}  // namespace

Eint InitialLoadBalanceHierarchy(FILE *fptr, hid_t Hfile_id, Eint &NumberOfGridsOut,
                                 Eint *&GridProcessorsOut) {
  NumberOfGridsOut = 0;
  GridProcessorsOut = nullptr;

#if defined(SINGLE_HDF5_OPEN_ON_INPUT) || defined(ENABLE_TASKMAP) || \
    defined(USE_CYCLIC_CPU_DISTRIBUTION) || defined(USE_PERMUTED_CPU_DISTRIBUTION)
  return SUCCESS;
#else
  const int mode = parse_initial_lb_mode();
  if (mode == 0 || NumberOfProcessors <= 1 || LoadBalancing == 0 || !LoadGridDataAtStart) {
    return SUCCESS;
  }

  Eint max_gid = 0;
  std::vector<Eint> assigned_proc;

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::vector<RawGridMeta> grids;
    Eint max_raw_task = 0;
    bool ok = false;
    if (HierarchyFileInputFormat == 1) {
      ok = scan_ascii_hierarchy(fptr, grids, max_gid, max_raw_task);
    } else if (HierarchyFileInputFormat % 2 == 0) {
      ok = scan_hdf5_hierarchy(Hfile_id, grids, max_gid, max_raw_task);
    }

    if (ok && max_gid > 1) {
      const std::size_t n_slots = static_cast<std::size_t>(max_gid) + 1u;
      std::vector<Eint> parent(n_slots, 0);
      std::vector<Eint> level(n_slots, -1);
      std::vector<Eint> roots;
      std::vector<Eint> dfs_order;
      dfs_order.reserve(n_slots);

      struct Frame {
        Eint gid;
        Eint par;
        Eint lvl;
      };
      std::vector<Frame> stack;
      stack.reserve(1024);

      auto traverse_from = [&](Eint start_gid) {
        stack.push_back({start_gid, 0, 0});
        while (!stack.empty()) {
          const Frame fr = stack.back();
          stack.pop_back();
          if (fr.gid < 1 || fr.gid > max_gid) {
            continue;
          }
          const std::size_t idx = static_cast<std::size_t>(fr.gid);
          if (!grids[idx].present || level[idx] >= 0) {
            continue;
          }
          parent[idx] = fr.par;
          level[idx] = fr.lvl;
          if (fr.par == 0) {
            roots.push_back(fr.gid);
          }
          dfs_order.push_back(fr.gid);
          const Eint ns = grids[idx].next_sib;
          const Eint fc = grids[idx].first_child;
          if (ns >= 1 && ns <= max_gid) {
            stack.push_back({ns, fr.par, fr.lvl});
          }
          if (fc >= 1 && fc <= max_gid) {
            stack.push_back({fc, fr.gid, fr.lvl + 1});
          }
        }
      };

      if (grids[1].present) {
        traverse_from(1);
      }
      for (Eint gid = 1; gid <= max_gid; ++gid) {
        if (grids[static_cast<std::size_t>(gid)].present &&
            level[static_cast<std::size_t>(gid)] < 0) {
          traverse_from(gid);
        }
      }

      // Compute per-grid and bottom-up subtree memory estimates.
      std::vector<double> mem(n_slots, 0.0);
      std::vector<double> sub_mem(n_slots, 0.0);
      double total_mem = 0.0;
      Eint num_present = 0;

      for (Eint gid : dfs_order) {
        const std::size_t idx = static_cast<std::size_t>(gid);
        mem[idx] = estimate_grid_memory_bytes(grids[idx]);
        sub_mem[idx] = mem[idx];
        total_mem += mem[idx];
        ++num_present;
      }

      // Sort by descending level for exact bottom-up accumulation.
      std::vector<Eint> bottom_up = dfs_order;
      std::sort(bottom_up.begin(), bottom_up.end(), [&](Eint a, Eint b) {
        return level[static_cast<std::size_t>(a)] > level[static_cast<std::size_t>(b)];
      });
      for (Eint gid : bottom_up) {
        const Eint par = parent[static_cast<std::size_t>(gid)];
        if (par >= 1) {
          sub_mem[static_cast<std::size_t>(par)] += sub_mem[static_cast<std::size_t>(gid)];
        }
      }

      const Eint P = NumberOfProcessors;
      const double target = (total_mem > 0.0) ? (total_mem / static_cast<double>(P)) : 1.0;

      // Measure existing Task % P memory imbalance.
      std::vector<double> cur_rank_mem(static_cast<std::size_t>(P), 0.0);
      for (Eint gid : dfs_order) {
        const std::size_t idx = static_cast<std::size_t>(gid);
        Eint t = grids[idx].raw_task % P;
        if (t < 0) {
          t += P;
        }
        cur_rank_mem[static_cast<std::size_t>(t)] += mem[idx];
      }
      double cur_max_mem = 0.0;
      for (double v : cur_rank_mem) {
        if (v > cur_max_mem) {
          cur_max_mem = v;
        }
      }
      const double cur_imb = cur_max_mem / target;
      const bool proc_count_changed = (max_raw_task + 1 != P);
      const bool should_redistribute = (mode == 2) || (ResetLoadBalancing == TRUE) ||
                                       (cur_imb > 1.05) ||
                                       (proc_count_changed && cur_imb > 1.02);

      if (should_redistribute && num_present > 1) {
        const double cap = 1.03 * target;
        std::vector<double> rank_mem(static_cast<std::size_t>(P), 0.0);
        std::vector<Eint> rank_l0(static_cast<std::size_t>(P), 0);
        std::vector<Eint> proc(n_slots, 0);
        std::vector<bool> root_uncut(n_slots, false);

        auto pick_min_rank = [&]() -> Eint {
          Eint best = 0;
          for (Eint p = 1; p < P; ++p) {
            const std::size_t pi = static_cast<std::size_t>(p);
            const std::size_t bi = static_cast<std::size_t>(best);
            if (rank_mem[pi] < rank_mem[bi] ||
                (rank_mem[pi] == rank_mem[bi] && rank_l0[pi] < rank_l0[bi])) {
              best = p;
            }
          }
          return best;
        };

        std::vector<Eint> sub_stack;
        sub_stack.reserve(1024);
        auto assign_subtree = [&](Eint u, Eint p) {
          sub_stack.clear();
          sub_stack.push_back(u);
          while (!sub_stack.empty()) {
            const Eint x = sub_stack.back();
            sub_stack.pop_back();
            const std::size_t xi = static_cast<std::size_t>(x);
            proc[xi] = p;
            for (Eint c = grids[xi].first_child; c >= 1 && c <= max_gid;
                 c = grids[static_cast<std::size_t>(c)].next_sib) {
              if (parent[static_cast<std::size_t>(c)] == x) {
                sub_stack.push_back(c);
              }
            }
          }
          rank_mem[static_cast<std::size_t>(p)] += sub_mem[static_cast<std::size_t>(u)];
          if (level[static_cast<std::size_t>(u)] == 0) {
            rank_l0[static_cast<std::size_t>(p)] += 1;
            root_uncut[static_cast<std::size_t>(u)] = true;
          }
        };

        auto place_node = [&](auto &&self, Eint u, Eint pref_p) -> void {
          const std::size_t ui = static_cast<std::size_t>(u);
          const Eint p_min = pick_min_rank();
          const bool has_children = (grids[ui].first_child >= 1 && grids[ui].first_child <= max_gid);

          if (pref_p >= 0 && rank_mem[static_cast<std::size_t>(pref_p)] + sub_mem[ui] <= cap) {
            assign_subtree(u, pref_p);
            return;
          }
          if (rank_mem[static_cast<std::size_t>(p_min)] + sub_mem[ui] <= cap || !has_children) {
            assign_subtree(u, p_min);
            return;
          }

          // Split u: place u itself on pref_p if within cap, else on lightest rank p_min.
          const Eint pu = (pref_p >= 0 && rank_mem[static_cast<std::size_t>(pref_p)] + mem[ui] <= cap)
                              ? pref_p
                              : p_min;
          proc[ui] = pu;
          rank_mem[static_cast<std::size_t>(pu)] += mem[ui];
          if (level[ui] == 0) {
            rank_l0[static_cast<std::size_t>(pu)] += 1;
          }

          std::vector<Eint> kids;
          for (Eint c = grids[ui].first_child; c >= 1 && c <= max_gid;
               c = grids[static_cast<std::size_t>(c)].next_sib) {
            if (parent[static_cast<std::size_t>(c)] == u) {
              kids.push_back(c);
            }
          }
          std::sort(kids.begin(), kids.end(), [&](Eint a, Eint b) {
            return sub_mem[static_cast<std::size_t>(a)] > sub_mem[static_cast<std::size_t>(b)];
          });
          for (Eint c : kids) {
            self(self, c, pu);
          }
        };

        std::sort(roots.begin(), roots.end(), [&](Eint a, Eint b) {
          return sub_mem[static_cast<std::size_t>(a)] > sub_mem[static_cast<std::size_t>(b)];
        });
        for (Eint r : roots) {
          place_node(place_node, r, -1);
        }

        // Phase 2 polish: if still >4% imbalanced, move uncut root subtrees from p_max -> p_min
        // (zero new parent-child cuts).
        for (Eint iter = 0; iter < 4 * P; ++iter) {
          Eint p_max = 0, p_min = 0;
          for (Eint p = 1; p < P; ++p) {
            if (rank_mem[static_cast<std::size_t>(p)] > rank_mem[static_cast<std::size_t>(p_max)]) {
              p_max = p;
            }
            if (rank_mem[static_cast<std::size_t>(p)] < rank_mem[static_cast<std::size_t>(p_min)]) {
              p_min = p;
            }
          }
          if (p_max == p_min || rank_mem[static_cast<std::size_t>(p_max)] <= 1.04 * target) {
            break;
          }
          const double cur_hi = rank_mem[static_cast<std::size_t>(p_max)];
          Eint best_r = -1;
          double best_hi = cur_hi;
          for (Eint r : roots) {
            const std::size_t ri = static_cast<std::size_t>(r);
            if (!root_uncut[ri] || proc[ri] != p_max) {
              continue;
            }
            const double new_hi =
                std::max(rank_mem[static_cast<std::size_t>(p_max)] - sub_mem[ri],
                         rank_mem[static_cast<std::size_t>(p_min)] + sub_mem[ri]);
            if (new_hi < best_hi) {
              best_hi = new_hi;
              best_r = r;
            }
          }
          if (best_r < 0) {
            break;
          }
          const std::size_t ri = static_cast<std::size_t>(best_r);
          rank_mem[static_cast<std::size_t>(p_max)] -= sub_mem[ri];
          rank_l0[static_cast<std::size_t>(p_max)] -= 1;
          assign_subtree(best_r, p_min);
        }

        // Summarize quality metrics on Rank 0.
        double new_min_mem = rank_mem[0], new_max_mem = rank_mem[0];
        Eint min_l0 = rank_l0[0], max_l0 = rank_l0[0];
        for (Eint p = 1; p < P; ++p) {
          const std::size_t pi = static_cast<std::size_t>(p);
          new_min_mem = std::min(new_min_mem, rank_mem[pi]);
          new_max_mem = std::max(new_max_mem, rank_mem[pi]);
          min_l0 = std::min(min_l0, rank_l0[pi]);
          max_l0 = std::max(max_l0, rank_l0[pi]);
        }
        Eint cuts = 0, child_edges = 0;
        for (Eint gid : dfs_order) {
          const std::size_t idx = static_cast<std::size_t>(gid);
          const Eint par = parent[idx];
          if (par >= 1) {
            ++child_edges;
            if (proc[idx] != proc[static_cast<std::size_t>(par)]) {
              ++cuts;
            }
          }
        }
        const double inv_gib = 1.0 / (1024.0 * 1024.0 * 1024.0);
        const double cut_pct =
            (child_edges > 0) ? (100.0 * static_cast<double>(cuts) / static_cast<double>(child_edges))
                              : 0.0;
        enzo::print(
            "InitialLoadBalanceHierarchy: redistributed {} grids across {} ranks "
            "(est mem {:.2f} GiB; imbalance {:.3f} -> {:.3f}, per-rank {:.2f}..{:.2f} GiB, "
            "parent-child cuts {}/{} = {:.2f}%, L0 grids {}..{}).\n",
            num_present, P, total_mem * inv_gib, cur_imb, new_max_mem / target,
            new_min_mem * inv_gib, new_max_mem * inv_gib, cuts, child_edges, cut_pct, min_l0,
            max_l0);

        assigned_proc.assign(static_cast<std::size_t>(max_gid), 0);
        for (Eint gid = 1; gid <= max_gid; ++gid) {
          assigned_proc[static_cast<std::size_t>(gid - 1)] = proc[static_cast<std::size_t>(gid)];
        }
        NumberOfGridsOut = max_gid;
      }
    }
  }

#ifdef USE_MPI
  MPI_Bcast(&NumberOfGridsOut, 1, enzo::mpi_type<Eint>(), ROOT_PROCESSOR, MPI_COMM_WORLD);
#endif

  if (NumberOfGridsOut > 0) {
    GridProcessorsOut = new Eint[static_cast<std::size_t>(NumberOfGridsOut)];
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      std::memcpy(GridProcessorsOut, assigned_proc.data(),
                  static_cast<std::size_t>(NumberOfGridsOut) * sizeof(Eint));
    }
#ifdef USE_MPI
    MPI_Bcast(GridProcessorsOut, NumberOfGridsOut, enzo::mpi_type<Eint>(), ROOT_PROCESSOR,
              MPI_COMM_WORLD);
#endif
  }

  return SUCCESS;
#endif
}
