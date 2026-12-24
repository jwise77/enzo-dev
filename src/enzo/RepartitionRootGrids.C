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
#include <string>
#include <unordered_map>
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

std::string &PendingRootFilename() {
  static std::string fname;
  return fname;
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

bool ReadBaryonHyperslabOpenGroup(hid_t grp_id, const char *dset_name, const int src_dims[3],
                                  const int src_act_dims[3], const int src_start[3],
                                  const int src_act_start[3], const int count[3],
                                  const int dst_dims[3], const int dst_start[3], Real *dst_buf) {
  if (grp_id < 0 || dset_name == nullptr || dst_buf == nullptr) {
    return false;
  }
  hid_t dset_id = H5Dopen(grp_id, dset_name);
  if (dset_id < 0) {
    return false;
  }

  // Enzo HDF5 datasets are stored in (z, y, x) C-order.
  // NEW_GRID_IO writes active-only dims; legacy IO may write padded dims.
  hsize_t padded_dims[3] = {static_cast<hsize_t>(src_dims[2]), static_cast<hsize_t>(src_dims[1]),
                            static_cast<hsize_t>(src_dims[0])};
  hsize_t act_dims[3] = {static_cast<hsize_t>(src_act_dims[2]),
                         static_cast<hsize_t>(src_act_dims[1]),
                         static_cast<hsize_t>(src_act_dims[0])};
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
    if (f_ndims == 3 && H5Sget_simple_extent_dims(fspace, actual_dims, nullptr) == 3) {
      hsize_t f_off[3] = {0, 0, 0};
      bool dims_ok = false;
      if (actual_dims[0] == act_dims[0] && actual_dims[1] == act_dims[1] &&
          actual_dims[2] == act_dims[2]) {
        f_off[0] = static_cast<hsize_t>(src_act_start[2]);
        f_off[1] = static_cast<hsize_t>(src_act_start[1]);
        f_off[2] = static_cast<hsize_t>(src_act_start[0]);
        dims_ok = true;
      } else if (actual_dims[0] == padded_dims[0] && actual_dims[1] == padded_dims[1] &&
                 actual_dims[2] == padded_dims[2]) {
        f_off[0] = static_cast<hsize_t>(src_start[2]);
        f_off[1] = static_cast<hsize_t>(src_start[1]);
        f_off[2] = static_cast<hsize_t>(src_start[0]);
        dims_ok = true;
      }
      if (dims_ok &&
          H5Sselect_hyperslab(fspace, H5S_SELECT_SET, f_off, nullptr, slab_cnt, nullptr) >= 0 &&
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
  return ok;
}

template <typename T>
bool ReadParticleDataset(hid_t grp_id, const char *name, int count, T *out, bool optional = false) {
  if (count <= 0) {
    return true;
  }
  hid_t dset_id = -1;
  H5E_BEGIN_TRY {
    dset_id = H5Dopen(grp_id, name);
  }
  H5E_END_TRY
  if (dset_id < 0) {
    return optional;
  }
  const herr_t rc = H5Dread(dset_id, enzo::hdf5_mem_type<T>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, out);
  H5Dclose(dset_id);
  return (rc >= 0);
}

// Clip a single L1 grid along axis `axis` at cell-edge coordinate `cut_pos`
// (corresponding to active cell index `cut_idx` in [1, nact-1]).
// Returns two newly allocated HierarchyEntry nodes; caller deletes `entry`.
bool SplitSingleGridAlongAxis(HierarchyEntry *entry, int axis, FLOAT cut_pos, int cut_idx,
                              const TopGridData &MetaData, int ref_nbf, int *ref_field_types,
                              HierarchyEntry *&left_out, HierarchyEntry *&right_out) {
  grid *src = entry->GridData;
  const int rank = src->GetGridRank();
  if (rank != 3 || axis < 0 || axis >= 3) {
    return false;
  }
  if (src->ReturnNumberOfParticles() > 0) {
    ENZO_VFAIL("RepartitionRootGrids: splitting particle-bearing L1 grid ({} particles) is not "
               "yet supported.\n",
               src->ReturnNumberOfParticles());
  }
  int s_dims[MAX_DIMENSION] = {0, 0, 0};
  int s_start[MAX_DIMENSION] = {0, 0, 0};
  int s_end[MAX_DIMENSION] = {0, 0, 0};
  FLOAT s_left[MAX_DIMENSION] = {0, 0, 0};
  FLOAT s_right[MAX_DIMENSION] = {0, 0, 0};
  for (int d = 0; d < 3; ++d) {
    s_dims[d] = src->GetGridDimension(d);
    s_start[d] = src->GetGridStartIndex(d);
    s_end[d] = src->GetGridEndIndex(d);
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

    h->GridData->PrepareGrid(rank, dims, left, right, 0);
    h->GridData->SetTime(src->ReturnTime());
    h->GridData->SetTimeStep(src->ReturnTimeStep());
    h->GridData->SetProcessorNumber(src->ReturnProcessorNumber());
    h->GridData->SetHydroParameters(MetaData.CourantSafetyNumber, MetaData.PPMFlatteningParameter,
                                    MetaData.PPMDiffusionParameter,
                                    MetaData.PPMSteepeningParameter);
    if (SelfGravity) {
      h->GridData->SetGravityParameters(SubGridIsolated);
    }

    if (ref_nbf > 0) {
      h->GridData->AddFields(ref_field_types, ref_nbf);
      h->GridData->PrepareGridDerivedQuantities();
    }

    // Copy active baryon fields directly if owned locally.
    if (src->ReturnProcessorNumber() == MyProcessorNumber) {
      h->GridData->AllocateGrids();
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
    const FLOAT c_mid = FLOAT(0.5) * (child->GridData->GetGridLeftEdge(axis) +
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
                     const TopGridData &MetaData, int ref_nbf, int *ref_field_types,
                     int &n_attached, int &n_split) {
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
    const int nact = g->GetGridEndIndex(d) - g->GetGridStartIndex(d) + 1;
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
            if (SplitSingleGridAlongAxis(l1, d, cut_pos, cut_idx, MetaData, ref_nbf,
                                         ref_field_types, left_h, right_h)) {
              n_split++;
              delete l1->GridData;
              delete l1;
              AttachOrSplitL1(left_h, new_l0, MetaData, ref_nbf, ref_field_types, n_attached,
                              n_split);
              AttachOrSplitL1(right_h, new_l0, MetaData, ref_nbf, ref_field_types, n_attached,
                              n_split);
              return;
            }
          }
        }
      }
    }
  }

  l1->ParentGrid = overlaps[0];
  l1->NextGridThisLevel = overlaps[0]->NextGridNextLevel;
  overlaps[0]->NextGridNextLevel = l1;
  n_attached++;
}

struct ParticleBucket {
  std::vector<FLOAT> pos[3];
  std::vector<Real> vel[3];
  std::vector<Real> mass;
  std::vector<PINT> id;
  std::vector<int> type;
  std::vector<Real> attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];

  std::size_t size() const noexcept { return mass.size(); }
};

}  // namespace

void ClearDiskRootGridMetadata() noexcept {
  DiskRootMetaCache().clear();
  PendingRootFilename().clear();
}

void SetPendingRootGridFilename(const char *filename) {
  if (filename != nullptr) {
    PendingRootFilename() = filename;
  } else {
    PendingRootFilename().clear();
  }
}

void RecordDiskRootGridMetadata(int grid_id, int old_task, grid *g, const char *data_filename) {
  if (g == nullptr) {
    return;
  }
  DiskRootGridMeta m{};
  m.grid_id = grid_id;
  m.old_task = old_task;
  m.rank = g->GetGridRank();
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    m.dims[d] = g->GetGridDimension(d);
    m.start[d] = g->GetGridStartIndex(d);
    m.end[d] = g->GetGridEndIndex(d);
    m.left[d] = g->GetGridLeftEdge(d);
    m.right[d] = g->GetGridRightEdge(d);
  }
  m.nbf = g->ReturnNumberOfBaryonFields();
  if (m.nbf > 0) {
    g->ReturnFieldType(m.field_type);
  }
  m.npart = g->ReturnNumberOfParticles();
  if (data_filename != nullptr && data_filename[0] != '\0') {
    m.data_filename = data_filename;
  } else if (!PendingRootFilename().empty()) {
    m.data_filename = PendingRootFilename();
  }
  PendingRootFilename().clear();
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
        const double total =
            static_cast<double>(nx) * static_cast<double>(ny) * static_cast<double>(nz);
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

  const int ref_nbf = disk_meta[0].nbf;
  int ref_field_types[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  for (int f = 0; f < ref_nbf; ++f) {
    ref_field_types[f] = disk_meta[0].field_type[f];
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
  const double box_w[3] = {
      static_cast<double>(DomainRightEdge[0] - DomainLeftEdge[0]) / static_cast<double>(layout[0]),
      static_cast<double>(DomainRightEdge[1] - DomainLeftEdge[1]) / static_cast<double>(layout[1]),
      static_cast<double>(DomainRightEdge[2] - DomainLeftEdge[2]) / static_cast<double>(layout[2]),
  };

  std::vector<HierarchyEntry *> new_l0(static_cast<std::size_t>(n_new), nullptr);
  std::vector<ParticleBucket> part_buckets(static_cast<std::size_t>(n_new));

  // Keep unique open HDF5 file handles per filename to avoid reopening per grid/field.
  std::unordered_map<std::string, hid_t> open_files;
  auto get_file_id = [&](const std::string &fname) -> hid_t {
    auto it = open_files.find(fname);
    if (it != open_files.end()) {
      return it->second;
    }
    hid_t fid = H5Fopen(fname.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    if (fid >= 0) {
      open_files[fname] = fid;
    }
    return fid;
  };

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
        if (ref_nbf > 0) {
          entry->GridData->AddFields(ref_field_types, ref_nbf);
          entry->GridData->PrepareGridDerivedQuantities();
        }

        // 3. On owning rank, allocate and read baryon hyperslabs from overlapping disk L0 grids.
        if (entry->GridData->ReturnProcessorNumber() == MyProcessorNumber && ref_nbf > 0) {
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

            hid_t fid = get_file_id(dm.data_filename);
            if (fid < 0) {
              ENZO_VFAIL("RepartitionRootGrids: failed to open {} for grid {}\n", dm.data_filename,
                         dm.grid_id);
            }
            char grp_name[64];
            enzo::format_to_buf(grp_name, sizeof(grp_name), "/Grid{:08d}", dm.grid_id);
            hid_t grp_id = H5Gopen(fid, grp_name);
            if (grp_id < 0) {
              ENZO_VFAIL("RepartitionRootGrids: failed to open {} in {}\n", grp_name,
                         dm.data_filename);
            }

            const int src_act_dims[3] = {d_ni, d_nj, d_nk};
            const int src_act_st[3] = {ov_i0 - d_i0, ov_j0 - d_j0, ov_k0 - d_k0};
            const int src_st[3] = {
                dm.start[0] + src_act_st[0],
                dm.start[1] + src_act_st[1],
                dm.start[2] + src_act_st[2],
            };
            const int dst_st[3] = {
                NumberOfGhostZones + (ov_i0 - g_i0),
                NumberOfGhostZones + (ov_j0 - g_j0),
                NumberOfGhostZones + (ov_k0 - g_k0),
            };
            const int cnt[3] = {ov_i1 - ov_i0, ov_j1 - ov_j0, ov_k1 - ov_k0};

            for (int f = 0; f < ref_nbf; ++f) {
              const char *label = (f < MAX_NUMBER_OF_BARYON_FIELDS) ? DataLabel[f] : nullptr;
              if (label == nullptr) {
                continue;
              }
              Real *dst = entry->GridData->AccessBaryonField(f);
              if (dst == nullptr ||
                  !ReadBaryonHyperslabOpenGroup(grp_id, label, dm.dims, src_act_dims, src_st,
                                                src_act_st, cnt, g_dims, dst_st, dst)) {
                H5Gclose(grp_id);
                for (auto &kv : open_files) {
                  H5Fclose(kv.second);
                }
                ENZO_VFAIL("RepartitionRootGrids: failed hyperslab read for {} in grid {}\n", label,
                           dm.grid_id);
              }
            }
            H5Gclose(grp_id);
          }
        }
        new_l0[static_cast<std::size_t>(idx)] = entry;
      }
    }
  }

  // 3b. Route L0 particles from overlapping disk root grids into owned new L0 grids.
  std::int64_t local_routed_particles = 0;
  for (const auto &dm : disk_meta) {
    if (dm.npart <= 0) {
      continue;
    }
    const int d_i0 =
        enzo::nint<int>(static_cast<double>(dm.left[0] - DomainLeftEdge[0]) / dx_root[0]);
    const int d_j0 =
        enzo::nint<int>(static_cast<double>(dm.left[1] - DomainLeftEdge[1]) / dx_root[1]);
    const int d_k0 =
        enzo::nint<int>(static_cast<double>(dm.left[2] - DomainLeftEdge[2]) / dx_root[2]);
    const int d_ni = dm.end[0] - dm.start[0] + 1;
    const int d_nj = dm.end[1] - dm.start[1] + 1;
    const int d_nk = dm.end[2] - dm.start[2] + 1;

    const int kx0 = std::clamp(d_i0 / act_dims[0], 0, layout[0] - 1);
    const int kx1 = std::clamp((d_i0 + d_ni - 1) / act_dims[0], 0, layout[0] - 1);
    const int ky0 = std::clamp(d_j0 / act_dims[1], 0, layout[1] - 1);
    const int ky1 = std::clamp((d_j0 + d_nj - 1) / act_dims[1], 0, layout[1] - 1);
    const int kz0 = std::clamp(d_k0 / act_dims[2], 0, layout[2] - 1);
    const int kz1 = std::clamp((d_k0 + d_nk - 1) / act_dims[2], 0, layout[2] - 1);

    bool overlaps_mine = false;
    for (int kz = kz0; kz <= kz1 && !overlaps_mine; ++kz) {
      for (int ky = ky0; ky <= ky1 && !overlaps_mine; ++ky) {
        for (int kx = kx0; kx <= kx1; ++kx) {
          const int tidx = (kz * layout[1] + ky) * layout[0] + kx;
          if (new_l0[static_cast<std::size_t>(tidx)]->GridData->ReturnProcessorNumber() ==
              MyProcessorNumber) {
            overlaps_mine = true;
            break;
          }
        }
      }
    }
    if (!overlaps_mine) {
      continue;
    }

    hid_t fid = get_file_id(dm.data_filename);
    if (fid < 0) {
      ENZO_VFAIL("RepartitionRootGrids: failed to open {} for L0 particles grid {}\n",
                 dm.data_filename, dm.grid_id);
    }
    char grp_name[64];
    enzo::format_to_buf(grp_name, sizeof(grp_name), "/Grid{:08d}", dm.grid_id);
    hid_t grp_id = H5Gopen(fid, grp_name);
    if (grp_id < 0) {
      ENZO_VFAIL("RepartitionRootGrids: failed to open {} for L0 particles\n", grp_name);
    }

    const int np = dm.npart;
    std::vector<FLOAT> pos[3];
    std::vector<Real> vel[3];
    std::vector<Real> mass(static_cast<std::size_t>(np));
    std::vector<PINT> pid(static_cast<std::size_t>(np));
    std::vector<int> ptype(static_cast<std::size_t>(np), PARTICLE_TYPE_DARK_MATTER);
    std::vector<Real> attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];

    const char *pos_lbl[3] = {"particle_position_x", "particle_position_y", "particle_position_z"};
    const char *vel_lbl[3] = {"particle_velocity_x", "particle_velocity_y", "particle_velocity_z"};
#ifdef WINDS
    const char *attr_lbl[] = {"creation_time",  "dynamical_time", "metallicity_fraction",
                              "particle_jet_x", "particle_jet_y", "particle_jet_z",
                              "typeia_fraction"};
#else
    const char *attr_lbl[] = {"creation_time", "dynamical_time", "metallicity_fraction",
                              "typeia_fraction"};
#endif
    const int n_attr_lbl = static_cast<int>(sizeof(attr_lbl) / sizeof(attr_lbl[0]));
    bool ok = true;
    for (int d = 0; d < 3; ++d) {
      pos[d].resize(static_cast<std::size_t>(np));
      vel[d].resize(static_cast<std::size_t>(np));
      ok = ok && ReadParticleDataset(grp_id, pos_lbl[d], np, pos[d].data());
      ok = ok && ReadParticleDataset(grp_id, vel_lbl[d], np, vel[d].data());
    }
    ok = ok && ReadParticleDataset(grp_id, "particle_mass", np, mass.data());
    ok = ok && ReadParticleDataset(grp_id, "particle_index", np, pid.data());
    if (ParticleTypeInFile == TRUE) {
      ok = ok && ReadParticleDataset(grp_id, "particle_type", np, ptype.data(), true);
    }
    for (int a = 0; a < NumberOfParticleAttributes; ++a) {
      attr[a].assign(static_cast<std::size_t>(np), static_cast<Real>(0));
      if (!AddParticleAttributes && a < n_attr_lbl) {
        ok = ok && ReadParticleDataset(grp_id, attr_lbl[a], np, attr[a].data(), true);
      }
    }
    H5Gclose(grp_id);
    if (!ok) {
      for (auto &kv : open_files) {
        H5Fclose(kv.second);
      }
      ENZO_VFAIL("RepartitionRootGrids: failed reading L0 particles in grid {}\n", dm.grid_id);
    }

    for (int p = 0; p < np; ++p) {
      const std::size_t ps = static_cast<std::size_t>(p);
      const int tx = std::clamp(
          static_cast<int>((static_cast<double>(pos[0][ps] - DomainLeftEdge[0])) / box_w[0]), 0,
          layout[0] - 1);
      const int ty = std::clamp(
          static_cast<int>((static_cast<double>(pos[1][ps] - DomainLeftEdge[1])) / box_w[1]), 0,
          layout[1] - 1);
      const int tz = std::clamp(
          static_cast<int>((static_cast<double>(pos[2][ps] - DomainLeftEdge[2])) / box_w[2]), 0,
          layout[2] - 1);
      const int tidx = (tz * layout[1] + ty) * layout[0] + tx;
      if (new_l0[static_cast<std::size_t>(tidx)]->GridData->ReturnProcessorNumber() !=
          MyProcessorNumber) {
        continue;
      }
      ParticleBucket &b = part_buckets[static_cast<std::size_t>(tidx)];
      for (int d = 0; d < 3; ++d) {
        b.pos[d].push_back(pos[d][ps]);
        b.vel[d].push_back(vel[d][ps]);
      }
      b.mass.push_back(mass[ps]);
      b.id.push_back(pid[ps]);
      b.type.push_back(ptype[ps]);
      for (int a = 0; a < NumberOfParticleAttributes; ++a) {
        b.attr[a].push_back(attr[a][ps]);
      }
      local_routed_particles++;
    }
  }

  for (auto &kv : open_files) {
    H5Fclose(kv.second);
  }
  open_files.clear();

  for (int i = 0; i < n_new; ++i) {
    ParticleBucket &b = part_buckets[static_cast<std::size_t>(i)];
    const int n = static_cast<int>(b.size());
    if (n <= 0) {
      continue;
    }
    grid *g = new_l0[static_cast<std::size_t>(i)]->GridData;
    g->AllocateNewParticles(n);
    for (int d = 0; d < 3; ++d) {
      std::copy(b.pos[d].begin(), b.pos[d].end(), g->GetParticlePositionHost(d));
      std::copy(b.vel[d].begin(), b.vel[d].end(), g->GetParticleVelocityHost(d));
    }
    std::copy(b.mass.begin(), b.mass.end(), g->GetParticleMassHost());
    std::copy(b.id.begin(), b.id.end(), g->GetParticleNumberHost());
    std::copy(b.type.begin(), b.type.end(), g->GetParticleTypeHost());
    for (int a = 0; a < NumberOfParticleAttributes; ++a) {
      std::copy(b.attr[a].begin(), b.attr[a].end(), g->GetParticleAttributeHost(a));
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
    AttachOrSplitL1(l1, new_l0, MetaData, ref_nbf, ref_field_types, n_attached, n_split);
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
    enzo::print("RepartitionRootGrids: L1 re-attached={}, splits={}, rank0_L0_particles={}\n",
                n_attached, n_split, local_routed_particles);
  }
  ClearDiskRootGridMetadata();
  return SUCCESS;
}

}  // namespace enzo::io
