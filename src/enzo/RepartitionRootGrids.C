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
#include <map>
#include <string>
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
inline constexpr int kDefaultCpuRootGridsPerUnit = 8;

inline constexpr const char *kParticlePositionLabel[] = {
    "particle_position_x", "particle_position_y", "particle_position_z"};
inline constexpr const char *kParticleVelocityLabel[] = {
    "particle_velocity_x", "particle_velocity_y", "particle_velocity_z"};
#ifdef WINDS
inline constexpr const char *kParticleAttributeLabel[] = {
    "creation_time",  "dynamical_time", "metallicity_fraction", "particle_jet_x",
    "particle_jet_y", "particle_jet_z", "typeia_fraction"};
#else
inline constexpr const char *kParticleAttributeLabel[] = {
    "creation_time", "dynamical_time", "metallicity_fraction", "typeia_fraction"};
#endif

std::vector<DiskRootGridMeta> &DiskRootMetaCache() {
  static std::vector<DiskRootGridMeta> cache;
  return cache;
}

std::string &PendingRootGridFilename() {
  static std::string pending;
  return pending;
}

class FileHandleCache {
 public:
  ~FileHandleCache() {
    for (auto &kv : handles_) {
      if (kv.second >= 0) {
        H5Fclose(kv.second);
      }
    }
  }

  hid_t get(const std::string &path) {
    auto it = handles_.find(path);
    if (it != handles_.end()) {
      return it->second;
    }
    hid_t fid = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    handles_[path] = fid;
    return fid;
  }

 private:
  std::map<std::string, hid_t> handles_;
};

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

bool ReadBaryonHyperslab(FileHandleCache &fcache, const std::string &filename, int grid_id,
                         const char *dset_name, const int src_full_dims[3],
                         const int src_act_dims[3], const int src_ghost_start[3],
                         const int rel_start[3], const int count[3], const int dst_dims[3],
                         const int dst_start[3], Real *dst_buf) {
  if (filename.empty() || dset_name == nullptr || dst_buf == nullptr) {
    enzo::print(stderr, "ReadBaryonHyperslab: empty fn={} dset={} buf={} (grid {})\n",
                filename.empty(), dset_name == nullptr, dst_buf == nullptr, grid_id);
    return false;
  }
  hid_t file_id = fcache.get(filename);
  if (file_id < 0) {
    enzo::print(stderr, "ReadBaryonHyperslab: H5Fopen failed for '{}' (grid {}, dset {})\n",
                filename, grid_id, dset_name);
    return false;
  }
  char grp_name[64];
  enzo::format_to_buf(grp_name, sizeof(grp_name), "/Grid{:08d}", grid_id);
  hid_t grp_id = H5Gopen(file_id, grp_name);
  if (grp_id < 0) {
    enzo::print(stderr, "ReadBaryonHyperslab: H5Gopen failed for '{}:{}'\n", filename, grp_name);
    return false;
  }
  hid_t dset_id = H5Dopen(grp_id, dset_name);
  if (dset_id < 0) {
    enzo::print(stderr, "ReadBaryonHyperslab: H5Dopen failed for '{}:{}/{}'\n", filename, grp_name,
                dset_name);
    H5Gclose(grp_id);
    return false;
  }

  // Enzo HDF5 datasets are stored in (z, y, x) C-order (typically active-only,
  // but accept ghost-padded files too).
  hsize_t f_act[3] = {static_cast<hsize_t>(src_act_dims[2]), static_cast<hsize_t>(src_act_dims[1]),
                      static_cast<hsize_t>(src_act_dims[0])};
  hsize_t f_full[3] = {static_cast<hsize_t>(src_full_dims[2]),
                       static_cast<hsize_t>(src_full_dims[1]),
                       static_cast<hsize_t>(src_full_dims[0])};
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
      const bool is_act = (actual_dims[0] == f_act[0] && actual_dims[1] == f_act[1] &&
                           actual_dims[2] == f_act[2]);
      const bool is_full = (actual_dims[0] == f_full[0] && actual_dims[1] == f_full[1] &&
                            actual_dims[2] == f_full[2]);
      if (is_act || is_full) {
        hsize_t f_off[3] = {
            static_cast<hsize_t>(rel_start[2] + (is_full ? src_ghost_start[2] : 0)),
            static_cast<hsize_t>(rel_start[1] + (is_full ? src_ghost_start[1] : 0)),
            static_cast<hsize_t>(rel_start[0] + (is_full ? src_ghost_start[0] : 0)),
        };
        if (H5Sselect_hyperslab(fspace, H5S_SELECT_SET, f_off, nullptr, slab_cnt, nullptr) >= 0 &&
            H5Sselect_hyperslab(mspace, H5S_SELECT_SET, m_off, nullptr, slab_cnt, nullptr) >= 0) {
          ok = (H5Dread(dset_id, enzo::hdf5_mem_type<Real>(), mspace, fspace, H5P_DEFAULT,
                        dst_buf) >= 0);
          if (!ok) {
            enzo::print(stderr, "ReadBaryonHyperslab: H5Dread failed for {}/{}\n", grp_name,
                        dset_name);
          }
        } else {
          enzo::print(stderr, "ReadBaryonHyperslab: H5Sselect_hyperslab failed for {}/{}\n",
                      grp_name, dset_name);
        }
      } else {
        enzo::print(stderr,
                    "ReadBaryonHyperslab: dim mismatch {}/{}: file=({},{},{}) act=({},{},{}) "
                    "full=({},{},{})\n",
                    grp_name, dset_name, actual_dims[0], actual_dims[1], actual_dims[2], f_act[0],
                    f_act[1], f_act[2], f_full[0], f_full[1], f_full[2]);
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
  return ok;
}

template <typename T>
bool ReadParticleDataset(hid_t grp_id, const char *dset_name, int npart, std::vector<T> &out,
                         bool required = true) {
  out.assign(static_cast<std::size_t>(npart), static_cast<T>(0));
  if (dset_name == nullptr || npart <= 0) {
    return true;
  }
  hid_t dset_id = H5Dopen(grp_id, dset_name);
  if (dset_id < 0) {
    return !required;
  }
  herr_t st = H5Dread(dset_id, enzo::hdf5_mem_type<T>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, out.data());
  H5Dclose(dset_id);
  return (st >= 0);
}

struct RoutedParticle {
  FLOAT pos[MAX_DIMENSION] = {0, 0, 0};
  Real vel[MAX_DIMENSION] = {0, 0, 0};
  Real mass = 0;
  PINT num = 0;
  int type = 0;
  Real attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {};
};

void GetGridDims(grid *g, int dims[MAX_DIMENSION], int start[MAX_DIMENSION],
                 int end[MAX_DIMENSION]) {
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    dims[d] = g->GetGridDimension(d);
    start[d] = g->GetGridStartIndex(d);
    end[d] = g->GetGridEndIndex(d);
  }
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
  GetGridDims(src, s_dims, s_start, s_end);
  for (int d = 0; d < 3; ++d) {
    s_left[d] = src->GetGridLeftEdge(d);
    s_right[d] = src->GetGridRightEdge(d);
  }
  const int nact = s_end[axis] - s_start[axis] + 1;
  if (cut_idx <= 0 || cut_idx >= nact) {
    return false;
  }

  const int src_nbf = src->ReturnNumberOfBaryonFields();
  int src_ftypes[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  if (src_nbf > 0) {
    src->ReturnFieldType(src_ftypes);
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
    if (src_nbf > 0) {
      h->GridData->SetFieldTypes(src_nbf, src_ftypes);
    }

    // Copy active baryon fields directly if owned locally.
    if (src->ReturnProcessorNumber() == MyProcessorNumber && src_nbf > 0) {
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

  for (int d = 0; d < 3; ++d) {
    const FLOAT g_l = g->GetGridLeftEdge(d);
    const FLOAT g_r = g->GetGridRightEdge(d);
    int dims[MAX_DIMENSION] = {0, 0, 0};
    int start[MAX_DIMENSION] = {0, 0, 0};
    int end[MAX_DIMENSION] = {0, 0, 0};
    GetGridDims(g, dims, start, end);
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

  l1->ParentGrid = overlaps[0];
  l1->NextGridThisLevel = overlaps[0]->NextGridNextLevel;
  overlaps[0]->NextGridNextLevel = l1;
  n_attached++;
}

}  // namespace

void ClearDiskRootGridMetadata() noexcept {
  DiskRootMetaCache().clear();
  PendingRootGridFilename().clear();
}

void SetPendingRootGridFilename(const char *filename) {
  if (filename != nullptr) {
    PendingRootGridFilename() = filename;
  } else {
    PendingRootGridFilename().clear();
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
  GetGridDims(g, m.dims, m.start, m.end);
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    m.left[d] = g->GetGridLeftEdge(d);
    m.right[d] = g->GetGridRightEdge(d);
  }
  m.nbf = g->ReturnNumberOfBaryonFields();
  if (m.nbf > 0) {
    g->ReturnFieldType(m.field_type);
  }
  m.npart = g->ReturnNumberOfParticles();
  std::string &pending = PendingRootGridFilename();
  if (!pending.empty()) {
    m.data_filename = pending;
    pending.clear();
  } else if (data_filename != nullptr) {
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
      enzo::print("RepartitionRootGrids: on-disk L0 layout already matches target; "
                  "loading deferred L0 data directly.\n");
    }
    // Group_ReadDataHierarchy deferred L0 data reads (ReadData = FALSE). Load
    // baryon fields and particles directly into the existing TopGrid chain so
    // InitialLoadBalanceHierarchy's spatial ownership is preserved 100%.
    FileHandleCache fcache_match;
    std::size_t mi = 0;
    for (HierarchyEntry *r = TopGrid; r != nullptr && mi < disk_meta.size();
         r = r->NextGridThisLevel, ++mi) {
      grid *g = r->GridData;
      if (g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      const DiskRootGridMeta &dm = disk_meta[mi];
      if (dm.nbf > 0) {
        g->AllocateGrids();
        const int d_act[3] = {
            dm.end[0] - dm.start[0] + 1,
            dm.end[1] - dm.start[1] + 1,
            dm.end[2] - dm.start[2] + 1,
        };
        const int zero3[3] = {0, 0, 0};
        for (int f = 0; f < dm.nbf; ++f) {
          const char *label = DataLabel[f];
          if (label == nullptr) {
            continue;
          }
          Real *dst = g->AccessBaryonField(f);
          if (!ReadBaryonHyperslab(fcache_match, dm.data_filename, dm.grid_id, label, dm.dims,
                                   d_act, dm.start, zero3, d_act, dm.dims, dm.start, dst)) {
            ENZO_VFAIL("RepartitionRootGrids: failed direct load for {} in grid {}\n", label,
                       dm.grid_id);
          }
        }
      }
      if (dm.npart > 0) {
        hid_t fid = fcache_match.get(dm.data_filename);
        if (fid < 0) {
          ENZO_VFAIL("RepartitionRootGrids: failed opening {} for particles in grid {}\n",
                     dm.data_filename, dm.grid_id);
        }
        char grp_name[64];
        enzo::format_to_buf(grp_name, sizeof(grp_name), "/Grid{:08d}", dm.grid_id);
        hid_t gid = H5Gopen(fid, grp_name);
        if (gid < 0) {
          ENZO_VFAIL("RepartitionRootGrids: failed opening {} in {}\n", grp_name, dm.data_filename);
        }
        std::vector<FLOAT> px, py, pz;
        std::vector<Real> vx, vy, vz, pm;
        std::vector<PINT> pid;
        std::vector<int> ptype;
        std::vector<Real> pattr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
        bool ok = ReadParticleDataset(gid, kParticlePositionLabel[0], dm.npart, px) &&
                  ReadParticleDataset(gid, kParticlePositionLabel[1], dm.npart, py) &&
                  ReadParticleDataset(gid, kParticlePositionLabel[2], dm.npart, pz) &&
                  ReadParticleDataset(gid, kParticleVelocityLabel[0], dm.npart, vx) &&
                  ReadParticleDataset(gid, kParticleVelocityLabel[1], dm.npart, vy) &&
                  ReadParticleDataset(gid, kParticleVelocityLabel[2], dm.npart, vz) &&
                  ReadParticleDataset(gid, "particle_mass", dm.npart, pm) &&
                  ReadParticleDataset(gid, "particle_index", dm.npart, pid) &&
                  ReadParticleDataset(gid, "particle_type", dm.npart, ptype, false);
        for (int a = 0; ok && a < NumberOfParticleAttributes; ++a) {
          ok = ReadParticleDataset(gid, kParticleAttributeLabel[a], dm.npart, pattr[a], false);
        }
        H5Gclose(gid);
        if (!ok) {
          ENZO_VFAIL("RepartitionRootGrids: failed reading particles for grid {}\n", dm.grid_id);
        }
        g->SetNumberOfParticles(dm.npart);
        g->AllocateNewParticles(dm.npart);
        for (int p = 0; p < dm.npart; ++p) {
          const std::size_t sp = static_cast<std::size_t>(p);
          const FLOAT pos[MAX_DIMENSION] = {px[sp], py[sp], pz[sp]};
          const Real vel[MAX_DIMENSION] = {vx[sp], vy[sp], vz[sp]};
          Real attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {};
          for (int a = 0; a < NumberOfParticleAttributes; ++a) {
            attr[a] = pattr[a][sp];
          }
          g->SetParticleAt(p, pm[sp], pid[sp], ptype[sp], pos, vel, attr,
                           NumberOfParticleAttributes);
        }
      }
    }
    ClearDiskRootGridMetadata();
    return SUCCESS;
  }

  const int ref_nbf = disk_meta[0].nbf;
  const int *ref_ftypes = disk_meta[0].field_type;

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
  const double grid_width[3] = {
      static_cast<double>(DomainRightEdge[0] - DomainLeftEdge[0]) / static_cast<double>(layout[0]),
      static_cast<double>(DomainRightEdge[1] - DomainLeftEdge[1]) / static_cast<double>(layout[1]),
      static_cast<double>(DomainRightEdge[2] - DomainLeftEdge[2]) / static_cast<double>(layout[2]),
  };

  // Precompute overlap volumes of each new L0 grid against InitialLoadBalanceHierarchy's
  // disk root grid ownership, then assign balanced per-rank quotas (floor/ceil(n_new/P))
  // in descending preference-margin order so L0 cells/particles stay balanced while
  // preserving maximal spatial colocation with L1+ subtrees.
  const int nprocs = enzo::max(1, NumberOfProcessors);
  std::vector<int> l0_owner(static_cast<std::size_t>(n_new), 0);
  if (nprocs > 1) {
    struct GridPref {
      int idx = 0;
      std::vector<std::int64_t> vol;
      std::int64_t margin = 0;
    };
    std::vector<GridPref> prefs(static_cast<std::size_t>(n_new));
    int gidx_pre = 0;
    for (int kz = 0; kz < layout[2]; ++kz) {
      for (int ky = 0; ky < layout[1]; ++ky) {
        for (int kx = 0; kx < layout[0]; ++kx, ++gidx_pre) {
          auto &gp = prefs[static_cast<std::size_t>(gidx_pre)];
          gp.idx = gidx_pre;
          gp.vol.assign(static_cast<std::size_t>(nprocs), 0);
          const int g_i0 = kx * act_dims[0];
          const int g_j0 = ky * act_dims[1];
          const int g_k0 = kz * act_dims[2];
          for (const auto &dm : disk_meta) {
            if (dm.old_task < 0 || dm.old_task >= nprocs) {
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
            const int ov_i = enzo::min(g_i0 + act_dims[0], d_i0 + d_ni) - enzo::max(g_i0, d_i0);
            const int ov_j = enzo::min(g_j0 + act_dims[1], d_j0 + d_nj) - enzo::max(g_j0, d_j0);
            const int ov_k = enzo::min(g_k0 + act_dims[2], d_k0 + d_nk) - enzo::max(g_k0, d_k0);
            if (ov_i > 0 && ov_j > 0 && ov_k > 0) {
              gp.vol[static_cast<std::size_t>(dm.old_task)] +=
                  static_cast<std::int64_t>(ov_i) * static_cast<std::int64_t>(ov_j) *
                  static_cast<std::int64_t>(ov_k);
            }
          }
          std::int64_t top1 = -1;
          std::int64_t top2 = -1;
          for (int p = 0; p < nprocs; ++p) {
            const std::int64_t v = gp.vol[static_cast<std::size_t>(p)];
            if (v > top1) {
              top2 = top1;
              top1 = v;
            } else if (v > top2) {
              top2 = v;
            }
          }
          gp.margin = top1 - enzo::max<std::int64_t>(0, top2);
        }
      }
    }
    std::vector<int> order(static_cast<std::size_t>(n_new));
    for (int i = 0; i < n_new; ++i) {
      order[static_cast<std::size_t>(i)] = i;
    }
    std::sort(order.begin(), order.end(), [&](int a, int b) {
      const auto &pa = prefs[static_cast<std::size_t>(a)];
      const auto &pb = prefs[static_cast<std::size_t>(b)];
      if (pa.margin != pb.margin) {
        return pa.margin > pb.margin;
      }
      return a < b;
    });
    const int base_cap = n_new / nprocs;
    const int extra_cap = n_new % nprocs;
    std::vector<int> cap(static_cast<std::size_t>(nprocs), base_cap);
    for (int p = 0; p < extra_cap; ++p) {
      cap[static_cast<std::size_t>(p)] += 1;
    }
    std::vector<int> assigned(static_cast<std::size_t>(nprocs), 0);
    for (int gi : order) {
      const auto &gp = prefs[static_cast<std::size_t>(gi)];
      int best_p = -1;
      std::int64_t best_v = -1;
      for (int p = 0; p < nprocs; ++p) {
        if (assigned[static_cast<std::size_t>(p)] >= cap[static_cast<std::size_t>(p)]) {
          continue;
        }
        const std::int64_t v = gp.vol[static_cast<std::size_t>(p)];
        if (best_p < 0 || v > best_v ||
            (v == best_v &&
             assigned[static_cast<std::size_t>(p)] < assigned[static_cast<std::size_t>(best_p)])) {
          best_v = v;
          best_p = p;
        }
      }
      if (best_p < 0) {
        best_p = gi % nprocs;
      }
      l0_owner[static_cast<std::size_t>(gi)] = best_p;
      assigned[static_cast<std::size_t>(best_p)] += 1;
    }
  }

  FileHandleCache fcache;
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
        const int g_i0 = kx * act_dims[0];
        const int g_j0 = ky * act_dims[1];
        const int g_k0 = kz * act_dims[2];
        const int owner_proc = l0_owner[static_cast<std::size_t>(idx)];
        entry->GridData->SetProcessorNumber(owner_proc);
        entry->GridData->SetHydroParameters(
            MetaData.CourantSafetyNumber, MetaData.PPMFlatteningParameter,
            MetaData.PPMDiffusionParameter, MetaData.PPMSteepeningParameter);
        if (SelfGravity) {
          entry->GridData->SetGravityParameters(MetaData.GravityBoundary);
        }
        if (ref_nbf > 0) {
          entry->GridData->SetFieldTypes(ref_nbf, ref_ftypes);
        }

        // 3. On owning rank, allocate and read baryon hyperslabs from overlapping disk L0 files.
        if (entry->GridData->ReturnProcessorNumber() == MyProcessorNumber && ref_nbf > 0) {
          entry->GridData->AllocateGrids();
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

            const int d_act[3] = {d_ni, d_nj, d_nk};
            const int rel_st[3] = {
                ov_i0 - d_i0,
                ov_j0 - d_j0,
                ov_k0 - d_k0,
            };
            const int dst_st[3] = {
                NumberOfGhostZones + (ov_i0 - g_i0),
                NumberOfGhostZones + (ov_j0 - g_j0),
                NumberOfGhostZones + (ov_k0 - g_k0),
            };
            const int cnt[3] = {ov_i1 - ov_i0, ov_j1 - ov_j0, ov_k1 - ov_k0};

            for (int f = 0; f < ref_nbf; ++f) {
              const char *label = DataLabel[f];
              if (label == nullptr) {
                continue;
              }
              Real *dst = entry->GridData->AccessBaryonField(f);
              if (!ReadBaryonHyperslab(fcache, dm.data_filename, dm.grid_id, label, dm.dims, d_act,
                                       dm.start, rel_st, cnt, g_dims, dst_st, dst)) {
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

  // 3b. Route on-disk Level-0 particles to owning new Level-0 grids.
  std::vector<std::vector<RoutedParticle>> routed_parts(static_cast<std::size_t>(n_new));
  std::int64_t total_l0_parts = 0;
  std::int64_t local_l0_parts = 0;
  for (const auto &dm : disk_meta) {
    if (dm.npart <= 0) {
      continue;
    }
    total_l0_parts += dm.npart;
    // Skip disk grids that cannot overlap any new L0 grid owned by this rank.
    const int d_i0 =
        enzo::nint<int>(static_cast<double>(dm.left[0] - DomainLeftEdge[0]) / dx_root[0]);
    const int d_j0 =
        enzo::nint<int>(static_cast<double>(dm.left[1] - DomainLeftEdge[1]) / dx_root[1]);
    const int d_k0 =
        enzo::nint<int>(static_cast<double>(dm.left[2] - DomainLeftEdge[2]) / dx_root[2]);
    const int d_ni = dm.end[0] - dm.start[0] + 1;
    const int d_nj = dm.end[1] - dm.start[1] + 1;
    const int d_nk = dm.end[2] - dm.start[2] + 1;
    const int kx0 = enzo::max(0, d_i0 / act_dims[0]);
    const int ky0 = enzo::max(0, d_j0 / act_dims[1]);
    const int kz0 = enzo::max(0, d_k0 / act_dims[2]);
    const int kx1 = enzo::min(layout[0] - 1, (d_i0 + d_ni - 1) / act_dims[0]);
    const int ky1 = enzo::min(layout[1] - 1, (d_j0 + d_nj - 1) / act_dims[1]);
    const int kz1 = enzo::min(layout[2] - 1, (d_k0 + d_nk - 1) / act_dims[2]);
    bool any_local = false;
    for (int kz = kz0; kz <= kz1 && !any_local; ++kz) {
      for (int ky = ky0; ky <= ky1 && !any_local; ++ky) {
        for (int kx = kx0; kx <= kx1 && !any_local; ++kx) {
          const int gidx = (kz * layout[1] + ky) * layout[0] + kx;
          if (new_l0[static_cast<std::size_t>(gidx)]->GridData->ReturnProcessorNumber() ==
              MyProcessorNumber) {
            any_local = true;
          }
        }
      }
    }
    if (!any_local) {
      continue;
    }

    hid_t file_id = fcache.get(dm.data_filename);
    if (file_id < 0) {
      ENZO_VFAIL("RepartitionRootGrids: failed opening {} for particles in grid {}\n",
                 dm.data_filename, dm.grid_id);
    }
    char grp_name[64];
    enzo::format_to_buf(grp_name, sizeof(grp_name), "/Grid{:08d}", dm.grid_id);
    hid_t grp_id = H5Gopen(file_id, grp_name);
    if (grp_id < 0) {
      ENZO_VFAIL("RepartitionRootGrids: failed opening {} in {}\n", grp_name, dm.data_filename);
    }

    std::vector<FLOAT> px, py, pz;
    std::vector<Real> vx, vy, vz, pm;
    std::vector<PINT> pid;
    std::vector<int> ptype;
    std::vector<Real> pattr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
    bool ok = ReadParticleDataset(grp_id, kParticlePositionLabel[0], dm.npart, px) &&
              ReadParticleDataset(grp_id, kParticlePositionLabel[1], dm.npart, py) &&
              ReadParticleDataset(grp_id, kParticlePositionLabel[2], dm.npart, pz) &&
              ReadParticleDataset(grp_id, kParticleVelocityLabel[0], dm.npart, vx) &&
              ReadParticleDataset(grp_id, kParticleVelocityLabel[1], dm.npart, vy) &&
              ReadParticleDataset(grp_id, kParticleVelocityLabel[2], dm.npart, vz) &&
              ReadParticleDataset(grp_id, "particle_mass", dm.npart, pm) &&
              ReadParticleDataset(grp_id, "particle_index", dm.npart, pid) &&
              ReadParticleDataset(grp_id, "particle_type", dm.npart, ptype, false);
    for (int a = 0; ok && a < NumberOfParticleAttributes; ++a) {
      ok = ReadParticleDataset(grp_id, kParticleAttributeLabel[a], dm.npart, pattr[a], false);
    }
    H5Gclose(grp_id);
    if (!ok) {
      ENZO_VFAIL("RepartitionRootGrids: failed reading particles for grid {}\n", dm.grid_id);
    }

    for (int i = 0; i < dm.npart; ++i) {
      const std::size_t si = static_cast<std::size_t>(i);
      const double rx = static_cast<double>(px[si] - DomainLeftEdge[0]) / grid_width[0];
      const double ry = static_cast<double>(py[si] - DomainLeftEdge[1]) / grid_width[1];
      const double rz = static_cast<double>(pz[si] - DomainLeftEdge[2]) / grid_width[2];
      const int kx = enzo::max(0, enzo::min(layout[0] - 1, static_cast<int>(std::floor(rx))));
      const int ky = enzo::max(0, enzo::min(layout[1] - 1, static_cast<int>(std::floor(ry))));
      const int kz = enzo::max(0, enzo::min(layout[2] - 1, static_cast<int>(std::floor(rz))));
      const int gidx = (kz * layout[1] + ky) * layout[0] + kx;
      if (new_l0[static_cast<std::size_t>(gidx)]->GridData->ReturnProcessorNumber() !=
          MyProcessorNumber) {
        continue;
      }
      RoutedParticle rp{};
      rp.pos[0] = px[si];
      rp.pos[1] = py[si];
      rp.pos[2] = pz[si];
      rp.vel[0] = vx[si];
      rp.vel[1] = vy[si];
      rp.vel[2] = vz[si];
      rp.mass = pm[si];
      rp.num = pid[si];
      rp.type = ptype[si];
      for (int a = 0; a < NumberOfParticleAttributes; ++a) {
        rp.attr[a] = pattr[a][si];
      }
      routed_parts[static_cast<std::size_t>(gidx)].push_back(rp);
      local_l0_parts++;
    }
  }

  for (int i = 0; i < n_new; ++i) {
    grid *g = new_l0[static_cast<std::size_t>(i)]->GridData;
    const auto &plist = routed_parts[static_cast<std::size_t>(i)];
    if (g->ReturnProcessorNumber() == MyProcessorNumber) {
      const int np = static_cast<int>(plist.size());
      g->SetNumberOfParticles(np);
      if (np > 0) {
        g->AllocateNewParticles(np);
        for (int p = 0; p < np; ++p) {
          const auto &rp = plist[static_cast<std::size_t>(p)];
          g->SetParticleAt(p, rp.mass, rp.num, rp.type, rp.pos, rp.vel, rp.attr,
                           NumberOfParticleAttributes);
        }
      }
    }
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
    enzo::print("RepartitionRootGrids: L1 re-attached={}, splits={}, L0_parts_total={} "
                "(rank0_local={})\n",
                n_attached, n_split, total_l0_parts, local_l0_parts);
  }
  ClearDiskRootGridMetadata();
  return SUCCESS;
}

}  // namespace enzo::io