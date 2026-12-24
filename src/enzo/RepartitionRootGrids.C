/***********************************************************************
/
/  RESTART-TIME LEVEL-0 ROOT GRID REPARTITIONING (HDF5 HYPERSLABS)
/
************************************************************************/

#include "RepartitionRootGrids.h"

#include <hdf5.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>

#include "EnzoFormat.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"

namespace enzo::io {

namespace {

inline constexpr int kMinRootEdgeCells = 16;
inline constexpr int kDefaultGpuRootGridsPerUnit = 4;
inline constexpr int kDefaultCpuRootGridsPerUnit = 2;

std::vector<DiskRootGridMeta> &DiskRootMetaCache() {
  static std::vector<DiskRootGridMeta> cache;
  return cache;
}

std::vector<int> ExactDivisors(int n, int min_tile) {
  std::vector<int> divs;
  if (n <= 0) {
    divs.push_back(1);
    return divs;
  }
  for (int d = 1; d <= n; ++d) {
    if (n % d == 0 && (n / d) >= min_tile) {
      divs.push_back(d);
    }
  }
  if (divs.empty()) {
    divs.push_back(1);
  }
  return divs;
}

bool LayoutMatchesDisk(const std::vector<DiskRootGridMeta> &disk_meta, const int layout[3],
                       const int top_dims[3], const FLOAT domain_left[3],
                       const FLOAT domain_right[3]) {
  const int n_new = layout[0] * layout[1] * layout[2];
  if (static_cast<int>(disk_meta.size()) != n_new) {
    return false;
  }
  const double dx_new[3] = {
      static_cast<double>(domain_right[0] - domain_left[0]) / static_cast<double>(layout[0]),
      static_cast<double>(domain_right[1] - domain_left[1]) / static_cast<double>(layout[1]),
      static_cast<double>(domain_right[2] - domain_left[2]) / static_cast<double>(layout[2]),
  };
  const int active_new[3] = {
      top_dims[0] / layout[0],
      top_dims[1] / layout[1],
      top_dims[2] / layout[2],
  };
  for (const auto &m : disk_meta) {
    for (int d = 0; d < 3; ++d) {
      const int act = m.end[d] - m.start[d] + 1;
      if (act != active_new[d]) {
        return false;
      }
      const double rel =
          std::fabs(static_cast<double>(m.right[d] - m.left[d]) - dx_new[d]) / dx_new[d];
      if (rel > 1.0e-5) {
        return false;
      }
    }
  }
  return true;
}

const char *FieldLabelByType(int field_type) {
  for (int i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; ++i) {
    if (DataLabel[i] != nullptr && FieldType[i] == field_type) {
      return DataLabel[i];
    }
  }
  return nullptr;
}

bool ReadBaryonHyperslab(const char *filename, int grid_id, const char *dset_name,
                         const int src_dims[3], const int src_start[3], const int count[3],
                         const int dst_dims[3], const int dst_start[3], Real *dst_buf) {
  if (filename == nullptr || filename[0] == '\0' || dset_name == nullptr || dst_buf == nullptr) {
    return false;
  }
  hid_t file_id = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);
  if (file_id < 0) {
    return false;
  }
  char grp_name[64];
  enzo::format_to_buf(grp_name, sizeof(grp_name), "/Grid{:08d}", grid_id);
  hid_t grp_id = H5Gopen(file_id, grp_name, H5P_DEFAULT);
  if (grp_id < 0) {
    H5Fclose(file_id);
    return false;
  }
  hid_t dset_id = H5Dopen(grp_id, dset_name, H5P_DEFAULT);
  if (dset_id < 0) {
    H5Gclose(grp_id);
    H5Fclose(file_id);
    return false;
  }

  // Enzo HDF5 datasets are stored in (z, y, x) C-order.
  hsize_t f_dims[3] = {static_cast<hsize_t>(src_dims[2]), static_cast<hsize_t>(src_dims[1]),
                       static_cast<hsize_t>(src_dims[0])};
  hsize_t f_off[3] = {static_cast<hsize_t>(src_start[2]), static_cast<hsize_t>(src_start[1]),
                      static_cast<hsize_t>(src_start[0])};
  hsize_t slab_cnt[3] = {static_cast<hsize_t>(count[2]), static_cast<hsize_t>(count[1]),
                         static_cast<hsize_t>(count[0])};
  hsize_t m_dims[3] = {static_cast<hsize_t>(dst_dims[2]), static_cast<hsize_t>(dst_dims[1]),
                       static_cast<hsize_t>(dst_dims[0])};
  hsize_t m_off[3] = {static_cast<hsize_t>(dst_start[2]), static_cast<hsize_t>(dst_start[1]),
                      static_cast<hsize_t>(dst_start[0])};

  hid_t fspace = H5Dget_space(dset_id);
  hid_t mspace = H5Screate_simple(3, m_dims, nullptr);
  bool ok = false;
  if (fspace >= 0 && mspace >= 0) {
    int f_ndims = H5Sget_simple_extent_ndims(fspace);
    hsize_t actual_dims[3] = {0, 0, 0};
    if (f_ndims == 3 && H5Sget_simple_extent_dims(fspace, actual_dims, nullptr) == 3 &&
        actual_dims[0] == f_dims[0] && actual_dims[1] == f_dims[1] && actual_dims[2] == f_dims[2]) {
      if (H5Sselect_hyperslab(fspace, H5S_SELECT_SET, f_off, nullptr, slab_cnt, nullptr) >= 0 &&
          H5Sselect_hyperslab(mspace, H5S_SELECT_SET, m_off, nullptr, slab_cnt, nullptr) >= 0) {
        ok = (H5Dread(dset_id, enzo::hdf5_mem_type<Real>(), mspace, fspace, H5P_DEFAULT, dst_buf) >=
              0);
      }
    }
  }
  if (mspace >= 0) {
    H5Sclose(mspace);
  }
  if (fspace >= 0) {
    H5Sclose(fspace);
  }
  H5Dclose(dset_id);
  H5Gclose(grp_id);
  H5Fclose(file_id);
  return ok;
}

// Clip a single L1 grid along axis `axis` at cell-edge coordinate `cut_pos`
// (corresponding to active cell index `cut_idx` in [1, nact-1]).
// Returns two newly allocated HierarchyEntry nodes; caller deletes `entry`.
bool SplitSingleGridAlongAxis(HierarchyEntry *entry, int axis, FLOAT cut_pos, int cut_idx,
                              const TopGridData &MetaData, HierarchyEntry *&left_out,
                              HierarchyEntry *&right_out) {
  grid *src = entry->GridData;
  const int rank = src->GetGridRank();
  if (rank != 3 || axis < 0 || axis >= 3) {
    return false;
  }
  int s_dims[MAX_DIMENSION] = {0, 0, 0};
  int s_start[MAX_DIMENSION] = {0, 0, 0};
  int s_end[MAX_DIMENSION] = {0, 0, 0};
  FLOAT s_left[MAX_DIMENSION] = {0, 0, 0};
  FLOAT s_right[MAX_DIMENSION] = {0, 0, 0};
  src->GetGridDimensions(s_dims, s_start, s_end);
  for (int d = 0; d < 3; ++d) {
    s_left[d] = src->GetGridLeftEdge(d);
    s_right[d] = src->GetGridRightEdge(d);
  }
  const int nact = s_end[axis] - s_start[axis] + 1;
  if (cut_idx <= 0 || cut_idx >= nact) {
    return false;
  }

  auto make_half = [&](int lo_act, int hi_act, FLOAT h_left, FLOAT h_right) -> HierarchyEntry * {
    HierarchyEntry *h = new HierarchyEntry;
    h->NextGridThisLevel = nullptr;
    h->NextGridNextLevel = nullptr;
    h->ParentGrid = nullptr;
    h->GridData = new grid;

    int dims[MAX_DIMENSION] = {s_dims[0], s_dims[1], s_dims[2]};
    FLOAT left[MAX_DIMENSION] = {s_left[0], s_left[1], s_left[2]};
    FLOAT right[MAX_DIMENSION] = {s_right[0], s_right[1], s_right[2]};
    dims[axis] = (hi_act - lo_act + 1) + 2 * NumberOfGhostZones;
    left[axis] = h_left;
    right[axis] = h_right;

    h->GridData->PrepareGrid(rank, dims, left, right, src->ReturnNumberOfParticles());
    h->GridData->SetTime(src->ReturnTime());
    h->GridData->SetTimeStep(src->ReturnTimeStep());
    h->GridData->SetProcessorNumber(src->ReturnProcessorNumber());
    h->GridData->SetHydroParameters(MetaData.CourantSafetyNumber, MetaData.PPMFlatteningParameter,
                                    MetaData.PPMDiffusionParameter,
                                    MetaData.PPMSteepeningParameter);
    if (SelfGravity) {
      h->GridData->SetGravityParameters(SubGridIsolated);
    }

    // Copy active baryon fields directly if owned locally.
    if (src->ReturnProcessorNumber() == MyProcessorNumber) {
      FLOAT edge_offset[MAX_DIMENSION] = {0, 0, 0};
      h->GridData->CopyZonesFromGrid(src, edge_offset);
    }
    return h;
  };

  left_out = make_half(0, cut_idx - 1, s_left[axis], cut_pos);
  right_out = make_half(cut_idx, nact - 1, cut_pos, s_right[axis]);

  // Re-attach any L2+ child grids to the clipped L1 half containing their center.
  HierarchyEntry *child = entry->NextGridNextLevel;
  while (child != nullptr) {
    HierarchyEntry *next_c = child->NextGridThisLevel;
    const FLOAT c_mid =
        FLOAT(0.5) * (child->GridData->GetGridLeftEdge(axis) +
                      child->GridData->GetGridRightEdge(axis));
    HierarchyEntry *target = (c_mid < cut_pos) ? left_out : right_out;
    child->ParentGrid = target;
    child->NextGridThisLevel = target->NextGridNextLevel;
    target->NextGridNextLevel = child;
    child = next_c;
  }
  entry->NextGridNextLevel = nullptr;
  return true;
}

void AttachOrSplitL1(HierarchyEntry *l1, const std::vector<HierarchyEntry *> &new_l0,
                     const TopGridData &MetaData, int &n_attached, int &n_split) {
  grid *g = l1->GridData;
  std::vector<HierarchyEntry *> overlaps;
  for (HierarchyEntry *r : new_l0) {
    bool ov = true;
    for (int d = 0; d < 3; ++d) {
      if (g->GetGridRightEdge(d) <= r->GridData->GetGridLeftEdge(d) ||
          g->GetGridLeftEdge(d) >= r->GridData->GetGridRightEdge(d)) {
        ov = false;
        break;
      }
    }
    if (ov) {
      overlaps.push_back(r);
    }
  }
  if (overlaps.empty()) {
    // Fallback: attach to first root grid to avoid losing hierarchy nodes.
    l1->ParentGrid = new_l0[0];
    l1->NextGridThisLevel = new_l0[0]->NextGridNextLevel;
    new_l0[0]->NextGridNextLevel = l1;
    n_attached++;
    return;
  }
  if (overlaps.size() == 1) {
    l1->ParentGrid = overlaps[0];
    l1->NextGridThisLevel = overlaps[0]->NextGridNextLevel;
    overlaps[0]->NextGridNextLevel = l1;
    n_attached++;
    return;
  }

  // Find a cut plane from overlapping root grids that strictly cuts `l1`.
  for (int d = 0; d < 3; ++d) {
    const FLOAT g_l = g->GetGridLeftEdge(d);
    const FLOAT g_r = g->GetGridRightEdge(d);
    int dims[MAX_DIMENSION] = {0, 0, 0};
    int start[MAX_DIMENSION] = {0, 0, 0};
    int end[MAX_DIMENSION] = {0, 0, 0};
    g->GetGridDimensions(dims, start, end);
    const int nact = end[d] - start[d] + 1;
    const FLOAT dx = (g_r - g_l) / static_cast<FLOAT>(nact);

    for (HierarchyEntry *r : overlaps) {
      const FLOAT cand[2] = {r->GridData->GetGridLeftEdge(d), r->GridData->GetGridRightEdge(d)};
      for (FLOAT cut_pos : cand) {
        if (cut_pos > g_l + FLOAT(0.25) * dx && cut_pos < g_r - FLOAT(0.25) * dx) {
          const int cut_idx =
              enzo::nint<int>(static_cast<double>(cut_pos - g_l) / static_cast<double>(dx));
          if (cut_idx > 0 && cut_idx < nact) {
            HierarchyEntry *left_h = nullptr;
            HierarchyEntry *right_h = nullptr;
            if (SplitSingleGridAlongAxis(l1, d, cut_pos, cut_idx, MetaData, left_h, right_h)) {
              n_split++;
              delete l1->GridData;
              delete l1;
              AttachOrSplitL1(left_h, new_l0, MetaData, n_attached, n_split);
              AttachOrSplitL1(right_h, new_l0, MetaData, n_attached, n_split);
              return;
            }
          }
        }
      }
    }
  }

  // Should not happen for grid-aligned root cuts; attach to first overlap.
  l1->ParentGrid = overlaps[0];
  l1->NextGridThisLevel = overlaps[0]->NextGridNextLevel;
  overlaps[0]->NextGridNextLevel = l1;
  n_attached++;
}

}  // namespace

void ClearDiskRootGridMetadata() noexcept {
  DiskRootMetaCache().clear();
}

void RecordDiskRootGridMetadata(int grid_id, int old_task, const grid *g,
                                const char *data_filename) {
  if (g == nullptr) {
    return;
  }
  DiskRootGridMeta m{};
  m.grid_id = grid_id;
  m.old_task = old_task;
  m.rank = g->GetGridRank();
  g->GetGridDimensions(m.dims, m.start, m.end);
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    m.left[d] = g->GetGridLeftEdge(d);
    m.right[d] = g->GetGridRightEdge(d);
  }
  m.nbf = g->ReturnNumberOfBaryonFields();
  m.npart = g->ReturnNumberOfParticles();
  if (data_filename != nullptr) {
    m.data_filename = data_filename;
  }
  DiskRootMetaCache().push_back(std::move(m));
}

void ComputeOptimalRootGridLayout(const int top_dims[3], bool gpu_mode, int nprocs, int ncores,
                                  int optimal_per_unit, int out_layout[3]) noexcept {
  const int grids_per_unit =
      (optimal_per_unit > 0) ? optimal_per_unit
                             : (gpu_mode ? kDefaultGpuRootGridsPerUnit
                                         : kDefaultCpuRootGridsPerUnit);
  const int units = gpu_mode ? enzo::max(1, nprocs) : enzo::max(nprocs, enzo::max(1, ncores / 8));
  const double target_n = static_cast<double>(enzo::max(1, units * grids_per_unit));

  const std::vector<int> dx = ExactDivisors(top_dims[0], kMinRootEdgeCells);
  const std::vector<int> dy = ExactDivisors(top_dims[1], kMinRootEdgeCells);
  const std::vector<int> dz = ExactDivisors(top_dims[2], kMinRootEdgeCells);

  double best_score = std::numeric_limits<double>::infinity();
  out_layout[0] = 1;
  out_layout[1] = 1;
  out_layout[2] = 1;

  for (int nx : dx) {
    const double sx = static_cast<double>(top_dims[0]) / static_cast<double>(nx);
    for (int ny : dy) {
      const double sy = static_cast<double>(top_dims[1]) / static_cast<double>(ny);
      for (int nz : dz) {
        const double sz = static_cast<double>(top_dims[2]) / static_cast<double>(nz);
        const double total = static_cast<double>(nx) * static_cast<double>(ny) *
                             static_cast<double>(nz);
        const double count_pen = std::fabs(std::log(total / target_n));
        const double smin = std::min({sx, sy, sz});
        const double smax = std::max({sx, sy, sz});
        const double aspect_pen = (smin > 0.0) ? std::log(smax / smin) : 0.0;
        const double score = count_pen + 0.5 * aspect_pen;
        if (score < best_score) {
          best_score = score;
          out_layout[0] = nx;
          out_layout[1] = ny;
          out_layout[2] = nz;
        }
      }
    }
  }
}

int RepartitionRootGridsFromDiskMetadata(HierarchyEntry *TopGrid, TopGridData &MetaData,
                                          ExternalBoundary * /*Exterior*/) {
  auto &disk_meta = DiskRootMetaCache();
  if (disk_meta.empty() || TopGrid == nullptr || MetaData.TopGridRank != 3) {
    return SUCCESS;
  }

  const bool gpu_mode = enzo::target::gpu_active();
  int layout[3] = {1, 1, 1};
  ComputeOptimalRootGridLayout(MetaData.TopGridDims, gpu_mode, NumberOfProcessors, NumberOfCores,
                               OptimalRootGridsPerComputeUnit, layout);

  const int n_new = layout[0] * layout[1] * layout[2];
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print("RepartitionRootGrids({}): old={} -> new={} ({}x{}x{} = {}x{}x{} cells/grid)\n",
                gpu_mode ? "gpu" : "cpu", disk_meta.size(), n_new, layout[0], layout[1], layout[2],
                MetaData.TopGridDims[0] / layout[0], MetaData.TopGridDims[1] / layout[1],
                MetaData.TopGridDims[2] / layout[2]);
  }

  if (LayoutMatchesDisk(disk_meta, layout, MetaData.TopGridDims, DomainLeftEdge, DomainRightEdge)) {
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print("RepartitionRootGrids: on-disk L0 layout already matches target.\n");
    }
    ClearDiskRootGridMetadata();
    return SUCCESS;
  }

  // 1. Collect all existing L1 child chains from old L0 grids.
  std::vector<HierarchyEntry *> l1_nodes;
  for (HierarchyEntry *r = TopGrid; r != nullptr; r = r->NextGridThisLevel) {
    HierarchyEntry *c = r->NextGridNextLevel;
    while (c != nullptr) {
      HierarchyEntry *nc = c->NextGridThisLevel;
      c->NextGridThisLevel = nullptr;
      c->ParentGrid = nullptr;
      l1_nodes.push_back(c);
      c = nc;
    }
    r->NextGridNextLevel = nullptr;
  }

  // 2. Construct new L0 grids in isotropic layout.
  const int act_dims[3] = {
      MetaData.TopGridDims[0] / layout[0],
      MetaData.TopGridDims[1] / layout[1],
      MetaData.TopGridDims[2] / layout[2],
  };
  const int g_dims[3] = {
      act_dims[0] + 2 * NumberOfGhostZones,
      act_dims[1] + 2 * NumberOfGhostZones,
      act_dims[2] + 2 * NumberOfGhostZones,
  };
  const double dx_root[3] = {
      static_cast<double>(DomainRightEdge[0] - DomainLeftEdge[0]) /
          static_cast<double>(MetaData.TopGridDims[0]),
      static_cast<double>(DomainRightEdge[1] - DomainLeftEdge[1]) /
          static_cast<double>(MetaData.TopGridDims[1]),
      static_cast<double>(DomainRightEdge[2] - DomainLeftEdge[2]) /
          static_cast<double>(MetaData.TopGridDims[2]),
  };

  std::vector<HierarchyEntry *> new_l0(static_cast<std::size_t>(n_new), nullptr);
  int idx = 0;
  for (int kz = 0; kz < layout[2]; ++kz) {
    for (int ky = 0; ky < layout[1]; ++ky) {
      for (int kx = 0; kx < layout[0]; ++kx, ++idx) {
        HierarchyEntry *entry = new HierarchyEntry;
        entry->ParentGrid = nullptr;
        entry->NextGridThisLevel = nullptr;
        entry->NextGridNextLevel = nullptr;
        entry->GridData = new grid;

        FLOAT left[MAX_DIMENSION] = {
            DomainLeftEdge[0] + static_cast<FLOAT>(kx * act_dims[0] * dx_root[0]),
            DomainLeftEdge[1] + static_cast<FLOAT>(ky * act_dims[1] * dx_root[1]),
            DomainLeftEdge[2] + static_cast<FLOAT>(kz * act_dims[2] * dx_root[2]),
        };
        FLOAT right[MAX_DIMENSION] = {
            (kx + 1 == layout[0])
                ? DomainRightEdge[0]
                : DomainLeftEdge[0] + static_cast<FLOAT>((kx + 1) * act_dims[0] * dx_root[0]),
            (ky + 1 == layout[1])
                ? DomainRightEdge[1]
                : DomainLeftEdge[1] + static_cast<FLOAT>((ky + 1) * act_dims[1] * dx_root[1]),
            (kz + 1 == layout[2])
                ? DomainRightEdge[2]
                : DomainLeftEdge[2] + static_cast<FLOAT>((kz + 1) * act_dims[2] * dx_root[2]),
        };
        int dims_arr[MAX_DIMENSION] = {g_dims[0], g_dims[1], g_dims[2]};
        entry->GridData->PrepareGrid(3, dims_arr, left, right, 0);
        entry->GridData->SetTime(MetaData.Time);
        entry->GridData->SetProcessorNumber(idx % enzo::max(1, NumberOfProcessors));
        entry->GridData->SetHydroParameters(
            MetaData.CourantSafetyNumber, MetaData.PPMFlatteningParameter,
            MetaData.PPMDiffusionParameter, MetaData.PPMSteepeningParameter);
        if (SelfGravity) {
          entry->GridData->SetGravityParameters(MetaData.GravityBoundary);
        }

        // 3. On owning rank, allocate and read baryon hyperslabs from overlapping disk L0 files.
        if (entry->GridData->ReturnProcessorNumber() == MyProcessorNumber &&
            NumberOfBaryonFields > 0) {
          entry->GridData->AllocateGrids();
          const int g_i0 = kx * act_dims[0];
          const int g_j0 = ky * act_dims[1];
          const int g_k0 = kz * act_dims[2];
          for (const auto &dm : disk_meta) {
            const int d_i0 =
                enzo::nint<int>(static_cast<double>(dm.left[0] - DomainLeftEdge[0]) / dx_root[0]);
            const int d_j0 =
                enzo::nint<int>(static_cast<double>(dm.left[1] - DomainLeftEdge[1]) / dx_root[1]);
            const int d_k0 =
                enzo::nint<int>(static_cast<double>(dm.left[2] - DomainLeftEdge[2]) / dx_root[2]);
            const int d_ni = dm.end[0] - dm.start[0] + 1;
            const int d_nj = dm.end[1] - dm.start[1] + 1;
            const int d_nk = dm.end[2] - dm.start[2] + 1;

            const int ov_i0 = enzo::max(g_i0, d_i0);
            const int ov_j0 = enzo::max(g_j0, d_j0);
            const int ov_k0 = enzo::max(g_k0, d_k0);
            const int ov_i1 = enzo::min(g_i0 + act_dims[0], d_i0 + d_ni);
            const int ov_j1 = enzo::min(g_j0 + act_dims[1], d_j0 + d_nj);
            const int ov_k1 = enzo::min(g_k0 + act_dims[2], d_k0 + d_nk);
            if (ov_i0 >= ov_i1 || ov_j0 >= ov_j1 || ov_k0 >= ov_k1) {
              continue;
            }

            const int src_st[3] = {
                dm.start[0] + (ov_i0 - d_i0),
                dm.start[1] + (ov_j0 - d_j0),
                dm.start[2] + (ov_k0 - d_k0),
            };
            const int dst_st[3] = {
                NumberOfGhostZones + (ov_i0 - g_i0),
                NumberOfGhostZones + (ov_j0 - g_j0),
                NumberOfGhostZones + (ov_k0 - g_k0),
            };
            const int cnt[3] = {ov_i1 - ov_i0, ov_j1 - ov_j0, ov_k1 - ov_k0};

            for (int f = 0; f < NumberOfBaryonFields; ++f) {
              const char *label = FieldLabelByType(FieldType[f]);
              if (label == nullptr) {
                continue;
              }
              Real *dst = entry->GridData->AccessBaryonField(f);
              if (!ReadBaryonHyperslab(dm.data_filename.c_str(), dm.grid_id, label, dm.dims, src_st,
                                       cnt, g_dims, dst_st, dst)) {
                ENZO_VFAIL("RepartitionRootGrids: failed hyperslab read for {} in grid {}\n",
                           label, dm.grid_id);
              }
            }
          }
        }
        new_l0[static_cast<std::size_t>(idx)] = entry;
      }
    }
  }

  for (int i = 0; i + 1 < n_new; ++i) {
    new_l0[static_cast<std::size_t>(i)]->NextGridThisLevel =
        new_l0[static_cast<std::size_t>(i + 1)];
  }

  // 4. Re-attach or split any L1 grids straddling new L0 cut planes.
  int n_attached = 0;
  int n_split = 0;
  for (HierarchyEntry *l1 : l1_nodes) {
    AttachOrSplitL1(l1, new_l0, MetaData, n_attached, n_split);
  }

  // 5. Replace TopGrid contents with new_l0[0], fix L1 parent pointers, and free old L0 entries.
  HierarchyEntry *old_next = TopGrid->NextGridThisLevel;
  delete TopGrid->GridData;
  *TopGrid = *new_l0[0];
  for (HierarchyEntry *c = TopGrid->NextGridNextLevel; c != nullptr; c = c->NextGridThisLevel) {
    c->ParentGrid = TopGrid;
  }
  delete new_l0[0];
  for (HierarchyEntry *old_r = old_next; old_r != nullptr;) {
    HierarchyEntry *nr = old_r->NextGridThisLevel;
    delete old_r->GridData;
    delete old_r;
    old_r = nr;
  }

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print("RepartitionRootGrids: L1 re-attached={}, splits={}\n", n_attached, n_split);
  }
  ClearDiskRootGridMetadata();
  return SUCCESS;
}

}  // namespace enzo::io
