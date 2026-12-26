/***********************************************************************
/
/  RESTART-TIME LEVEL-0 ROOT GRID REPARTITIONING (HDF5 HYPERSLABS)
/
************************************************************************/

#include "RepartitionRootGrids.h"

#include <fcntl.h>
#include <hdf5.h>
#include <unistd.h>

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>

#include "EnzoFormat.h"
#include "EnzoOpenMP.h"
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

bool PreadAll(int fd, void *buf, std::size_t nbytes, std::uint64_t offset) noexcept {
  auto *p = static_cast<std::uint8_t *>(buf);
  std::size_t done = 0;
  while (done < nbytes) {
    const ssize_t rc = ::pread(fd, p + done, nbytes - done, static_cast<off_t>(offset + done));
    if (rc > 0) {
      done += static_cast<std::size_t>(rc);
    } else if (rc < 0 && errno == EINTR) {
      continue;
    } else {
      return false;
    }
  }
  return true;
}

template <typename T>
bool QueryContiguous1D(hid_t grp_id, const char *dset_name, int npart, bool required,
                       bool &present_out, std::uint64_t &offset_out) noexcept {
  present_out = false;
  offset_out = 0;
  if (dset_name == nullptr || npart <= 0) {
    return true;
  }
  const hid_t dset_id = H5Dopen(grp_id, dset_name);
  if (dset_id < 0) {
    return !required;
  }
  bool ok = false;
  const haddr_t off = H5Dget_offset(dset_id);
  const std::size_t expected = static_cast<std::size_t>(npart) * sizeof(T);
  if (off != HADDR_UNDEF && H5Dget_storage_size(dset_id) == static_cast<hsize_t>(expected)) {
    const hid_t dtype = H5Dget_type(dset_id);
    if (dtype >= 0) {
      if (H5Tequal(dtype, enzo::hdf5_mem_type<T>()) > 0) {
        present_out = true;
        offset_out = static_cast<std::uint64_t>(off);
        ok = true;
      }
      H5Tclose(dtype);
    }
  }
  H5Dclose(dset_id);
  return ok;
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
  struct BrickMeta {
    int g_i0 = 0;
    int g_j0 = 0;
    int g_k0 = 0;
    bool local = false;
  };
  std::vector<BrickMeta> brick_meta(static_cast<std::size_t>(n_new));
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
        const bool is_local = (owner_proc == MyProcessorNumber);
        if (is_local && ref_nbf > 0) {
          entry->GridData->AllocateGrids();
        }
        brick_meta[static_cast<std::size_t>(idx)] = {g_i0, g_j0, g_k0, is_local};
        new_l0[static_cast<std::size_t>(idx)] = entry;
      }
    }
  }

  // Unique POSIX file table for OpenMP-parallel pread of contiguous HDF5 datasets.
  std::vector<std::string> pread_paths;
  std::unordered_map<std::string, int> path_to_fidx;
  auto intern_pread_path = [&](const std::string &path) -> int {
    auto it = path_to_fidx.find(path);
    if (it != path_to_fidx.end()) {
      return it->second;
    }
    const int fi = static_cast<int>(pread_paths.size());
    pread_paths.push_back(path);
    path_to_fidx.emplace(path, fi);
    return fi;
  };

  // 3a. On owning rank, read baryon hyperslabs from overlapping disk L0 files (parallel pread
  // for contiguous native datasets, with H5Dread fallback for chunked/compressed/converted data).
  if (ref_nbf > 0) {
    struct BaryonScatterTarget {
      Real *dst = nullptr;
      int rel_st[3] = {0, 0, 0};
      int dst_st[3] = {0, 0, 0};
      int cnt[3] = {0, 0, 0};
    };
    struct PreadBaryonJob {
      int file_idx = -1;
      std::uint64_t offset = 0;
      std::size_t total_bytes = 0;
      int src_dims[3] = {0, 0, 0};
      int src_ghost[3] = {0, 0, 0};
      std::vector<BaryonScatterTarget> targets;
    };
    std::vector<PreadBaryonJob> baryon_jobs;
    baryon_jobs.reserve(disk_meta.size() * static_cast<std::size_t>(ref_nbf));

    struct BrickOv {
      int bidx = 0;
      int rel_st[3] = {0, 0, 0};
      int dst_st[3] = {0, 0, 0};
      int cnt[3] = {0, 0, 0};
    };
    std::vector<BrickOv> ovs;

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
      const int d_act[3] = {d_ni, d_nj, d_nk};

      ovs.clear();
      for (int bi = 0; bi < n_new; ++bi) {
        const BrickMeta &bm = brick_meta[static_cast<std::size_t>(bi)];
        if (!bm.local) {
          continue;
        }
        const int ov_i0 = enzo::max(bm.g_i0, d_i0);
        const int ov_j0 = enzo::max(bm.g_j0, d_j0);
        const int ov_k0 = enzo::max(bm.g_k0, d_k0);
        const int ov_i1 = enzo::min(bm.g_i0 + act_dims[0], d_i0 + d_ni);
        const int ov_j1 = enzo::min(bm.g_j0 + act_dims[1], d_j0 + d_nj);
        const int ov_k1 = enzo::min(bm.g_k0 + act_dims[2], d_k0 + d_nk);
        if (ov_i0 >= ov_i1 || ov_j0 >= ov_j1 || ov_k0 >= ov_k1) {
          continue;
        }
        BrickOv bo{};
        bo.bidx = bi;
        bo.rel_st[0] = ov_i0 - d_i0;
        bo.rel_st[1] = ov_j0 - d_j0;
        bo.rel_st[2] = ov_k0 - d_k0;
        bo.dst_st[0] = NumberOfGhostZones + (ov_i0 - bm.g_i0);
        bo.dst_st[1] = NumberOfGhostZones + (ov_j0 - bm.g_j0);
        bo.dst_st[2] = NumberOfGhostZones + (ov_k0 - bm.g_k0);
        bo.cnt[0] = ov_i1 - ov_i0;
        bo.cnt[1] = ov_j1 - ov_j0;
        bo.cnt[2] = ov_k1 - ov_k0;
        ovs.push_back(bo);
      }
      if (ovs.empty()) {
        continue;
      }

      hid_t file_id = fcache.get(dm.data_filename);
      if (file_id < 0) {
        ENZO_VFAIL("RepartitionRootGrids: H5Fopen failed for '{}' (grid {})\n", dm.data_filename,
                   dm.grid_id);
      }
      char grp_name[64];
      enzo::format_to_buf(grp_name, sizeof(grp_name), "/Grid{:08d}", dm.grid_id);
      hid_t grp_id = H5Gopen(file_id, grp_name);
      if (grp_id < 0) {
        ENZO_VFAIL("RepartitionRootGrids: H5Gopen failed for '{}:{}'\n", dm.data_filename,
                   grp_name);
      }

      const hsize_t f_act[3] = {static_cast<hsize_t>(d_act[2]), static_cast<hsize_t>(d_act[1]),
                                static_cast<hsize_t>(d_act[0])};
      const hsize_t f_full[3] = {static_cast<hsize_t>(dm.dims[2]), static_cast<hsize_t>(dm.dims[1]),
                                 static_cast<hsize_t>(dm.dims[0])};
      const hid_t mem_real_t = enzo::hdf5_mem_type<Real>();

      for (int f = 0; f < ref_nbf; ++f) {
        const char *label = DataLabel[f];
        if (label == nullptr) {
          continue;
        }
        bool queued_pread = false;
        hid_t dset_id = H5Dopen(grp_id, label);
        if (dset_id >= 0) {
          const haddr_t off = H5Dget_offset(dset_id);
          if (off != HADDR_UNDEF) {
            hid_t fspace = H5Dget_space(dset_id);
            hid_t dtype = H5Dget_type(dset_id);
            hsize_t actual_dims[3] = {0, 0, 0};
            if (fspace >= 0 && dtype >= 0 && H5Tequal(dtype, mem_real_t) > 0 &&
                H5Sget_simple_extent_ndims(fspace) == 3 &&
                H5Sget_simple_extent_dims(fspace, actual_dims, nullptr) == 3) {
              const bool is_act = (actual_dims[0] == f_act[0] && actual_dims[1] == f_act[1] &&
                                   actual_dims[2] == f_act[2]);
              const bool is_full = (actual_dims[0] == f_full[0] && actual_dims[1] == f_full[1] &&
                                    actual_dims[2] == f_full[2]);
              const std::size_t n_elems = static_cast<std::size_t>(actual_dims[0]) *
                                          static_cast<std::size_t>(actual_dims[1]) *
                                          static_cast<std::size_t>(actual_dims[2]);
              const std::size_t tot_bytes = n_elems * sizeof(Real);
              if ((is_act || is_full) &&
                  H5Dget_storage_size(dset_id) == static_cast<hsize_t>(tot_bytes)) {
                PreadBaryonJob job{};
                job.file_idx = intern_pread_path(dm.data_filename);
                job.offset = static_cast<std::uint64_t>(off);
                job.total_bytes = tot_bytes;
                job.src_dims[0] = static_cast<int>(actual_dims[2]);
                job.src_dims[1] = static_cast<int>(actual_dims[1]);
                job.src_dims[2] = static_cast<int>(actual_dims[0]);
                for (int d = 0; d < 3; ++d) {
                  job.src_ghost[d] = is_full ? dm.start[d] : 0;
                }
                job.targets.reserve(ovs.size());
                for (const BrickOv &bo : ovs) {
                  BaryonScatterTarget t{};
                  t.dst = new_l0[static_cast<std::size_t>(bo.bidx)]->GridData->AccessBaryonField(f);
                  for (int d = 0; d < 3; ++d) {
                    t.rel_st[d] = bo.rel_st[d];
                    t.dst_st[d] = bo.dst_st[d];
                    t.cnt[d] = bo.cnt[d];
                  }
                  job.targets.push_back(t);
                }
                baryon_jobs.push_back(std::move(job));
                queued_pread = true;
              }
            }
            if (dtype >= 0) {
              H5Tclose(dtype);
            }
            if (fspace >= 0) {
              H5Sclose(fspace);
            }
          }
          H5Dclose(dset_id);
        }

        if (!queued_pread) {
          for (const BrickOv &bo : ovs) {
            Real *dst = new_l0[static_cast<std::size_t>(bo.bidx)]->GridData->AccessBaryonField(f);
            if (!ReadBaryonHyperslab(fcache, dm.data_filename, dm.grid_id, label, dm.dims, d_act,
                                     dm.start, bo.rel_st, bo.cnt, g_dims, bo.dst_st, dst)) {
              H5Gclose(grp_id);
              ENZO_VFAIL("RepartitionRootGrids: failed hyperslab read for {} in grid {}\n", label,
                         dm.grid_id);
            }
          }
        }
      }
      H5Gclose(grp_id);
    }

    if (!baryon_jobs.empty()) {
      std::sort(baryon_jobs.begin(), baryon_jobs.end(),
                [](const PreadBaryonJob &a, const PreadBaryonJob &b) {
                  return (a.file_idx != b.file_idx) ? (a.file_idx < b.file_idx)
                                                    : (a.offset < b.offset);
                });
      std::vector<int> fds(pread_paths.size(), -1);
      for (std::size_t i = 0; i < pread_paths.size(); ++i) {
        fds[i] = ::open(pread_paths[i].c_str(), O_RDONLY);
        if (fds[i] < 0) {
          for (std::size_t j = 0; j < i; ++j) {
            if (fds[j] >= 0) {
              ::close(fds[j]);
            }
          }
          ENZO_VFAIL("RepartitionRootGrids: failed opening '{}' for parallel pread\n",
                     pread_paths[i]);
        }
      }

      int io_err = 0;
      const int njobs = static_cast<int>(baryon_jobs.size());
#ifdef _OPENMP
#pragma omp parallel if (njobs > 1)
#endif
      {
        std::vector<Real> t_buf;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 4)
#endif
        for (int ji = 0; ji < njobs; ++ji) {
          if (io_err != 0) {
            continue;
          }
          const PreadBaryonJob &job = baryon_jobs[static_cast<std::size_t>(ji)];
          const std::size_t n_elems = job.total_bytes / sizeof(Real);
          if (t_buf.size() < n_elems) {
            t_buf.resize(n_elems);
          }
          if (!PreadAll(fds[static_cast<std::size_t>(job.file_idx)], t_buf.data(), job.total_bytes,
                        job.offset)) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            io_err = 1;
            continue;
          }
          const std::size_t sx = static_cast<std::size_t>(job.src_dims[0]);
          const std::size_t sy = static_cast<std::size_t>(job.src_dims[1]);
          const std::size_t dx = static_cast<std::size_t>(g_dims[0]);
          const std::size_t dy = static_cast<std::size_t>(g_dims[1]);
          for (const BaryonScatterTarget &t : job.targets) {
            const std::size_t row_bytes = static_cast<std::size_t>(t.cnt[0]) * sizeof(Real);
            const std::size_t s_i0 = static_cast<std::size_t>(t.rel_st[0] + job.src_ghost[0]);
            const std::size_t s_j0 = static_cast<std::size_t>(t.rel_st[1] + job.src_ghost[1]);
            const std::size_t s_k0 = static_cast<std::size_t>(t.rel_st[2] + job.src_ghost[2]);
            const std::size_t d_i0 = static_cast<std::size_t>(t.dst_st[0]);
            const std::size_t d_j0 = static_cast<std::size_t>(t.dst_st[1]);
            const std::size_t d_k0 = static_cast<std::size_t>(t.dst_st[2]);
            for (int kk = 0; kk < t.cnt[2]; ++kk) {
              const std::size_t sk_off = (s_k0 + static_cast<std::size_t>(kk)) * sy;
              const std::size_t dk_off = (d_k0 + static_cast<std::size_t>(kk)) * dy;
              for (int jj = 0; jj < t.cnt[1]; ++jj) {
                const Real *src_row =
                    t_buf.data() + (sk_off + s_j0 + static_cast<std::size_t>(jj)) * sx + s_i0;
                Real *dst_row =
                    t.dst + (dk_off + d_j0 + static_cast<std::size_t>(jj)) * dx + d_i0;
                std::memcpy(dst_row, src_row, row_bytes);
              }
            }
          }
        }
      }
      for (int fd : fds) {
        if (fd >= 0) {
          ::close(fd);
        }
      }
      if (io_err != 0) {
        ENZO_FAIL("RepartitionRootGrids: parallel pread failed during L0 baryon read.\n");
      }
    }
  }

  for (int i = 0; i + 1 < n_new; ++i) {
    new_l0[static_cast<std::size_t>(i)]->NextGridThisLevel =
        new_l0[static_cast<std::size_t>(i + 1)];
  }

  // 3b. Route on-disk Level-0 particles to owning new Level-0 grids (parallel pread + routing
  // for contiguous native datasets, preserving exact disk-grid order).
  struct PreadPartJob {
    int dm_order = 0;
    int file_idx = -1;
    int npart = 0;
    std::uint64_t pos_off[3] = {0, 0, 0};
    std::uint64_t vel_off[3] = {0, 0, 0};
    std::uint64_t mass_off = 0;
    std::uint64_t pid_off = 0;
    bool has_type = false;
    std::uint64_t type_off = 0;
    bool has_attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {};
    std::uint64_t attr_off[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {};
  };
  std::vector<PreadPartJob> part_jobs;
  std::vector<std::vector<std::vector<RoutedParticle>>> routed_by_dm;
  std::int64_t total_l0_parts = 0;
  std::int64_t local_l0_parts = 0;
  const int n_attr = NumberOfParticleAttributes;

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
          if (brick_meta[static_cast<std::size_t>(gidx)].local) {
            any_local = true;
          }
        }
      }
    }
    if (!any_local) {
      continue;
    }

    const int dm_order = static_cast<int>(routed_by_dm.size());
    routed_by_dm.emplace_back(static_cast<std::size_t>(n_new));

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

    PreadPartJob pj{};
    pj.dm_order = dm_order;
    pj.npart = dm.npart;
    bool dummy_p = false;
    bool all_contig =
        QueryContiguous1D<FLOAT>(grp_id, kParticlePositionLabel[0], dm.npart, true, dummy_p,
                                 pj.pos_off[0]) &&
        QueryContiguous1D<FLOAT>(grp_id, kParticlePositionLabel[1], dm.npart, true, dummy_p,
                                 pj.pos_off[1]) &&
        QueryContiguous1D<FLOAT>(grp_id, kParticlePositionLabel[2], dm.npart, true, dummy_p,
                                 pj.pos_off[2]) &&
        QueryContiguous1D<Real>(grp_id, kParticleVelocityLabel[0], dm.npart, true, dummy_p,
                                pj.vel_off[0]) &&
        QueryContiguous1D<Real>(grp_id, kParticleVelocityLabel[1], dm.npart, true, dummy_p,
                                pj.vel_off[1]) &&
        QueryContiguous1D<Real>(grp_id, kParticleVelocityLabel[2], dm.npart, true, dummy_p,
                                pj.vel_off[2]) &&
        QueryContiguous1D<Real>(grp_id, "particle_mass", dm.npart, true, dummy_p, pj.mass_off) &&
        QueryContiguous1D<PINT>(grp_id, "particle_index", dm.npart, true, dummy_p, pj.pid_off) &&
        QueryContiguous1D<int>(grp_id, "particle_type", dm.npart, false, pj.has_type, pj.type_off);
    for (int a = 0; all_contig && a < n_attr; ++a) {
      all_contig = QueryContiguous1D<Real>(grp_id, kParticleAttributeLabel[a], dm.npart, false,
                                           pj.has_attr[a], pj.attr_off[a]);
    }
    if (all_contig) {
      H5Gclose(grp_id);
      pj.file_idx = intern_pread_path(dm.data_filename);
      part_jobs.push_back(pj);
      continue;
    }

    // Fallback: H5Dread for non-contiguous/converted particle datasets.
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
    for (int a = 0; ok && a < n_attr; ++a) {
      ok = ReadParticleDataset(grp_id, kParticleAttributeLabel[a], dm.npart, pattr[a], false);
    }
    H5Gclose(grp_id);
    if (!ok) {
      ENZO_VFAIL("RepartitionRootGrids: failed reading particles for grid {}\n", dm.grid_id);
    }

    auto &dst_bins = routed_by_dm[static_cast<std::size_t>(dm_order)];
    for (int i = 0; i < dm.npart; ++i) {
      const std::size_t si = static_cast<std::size_t>(i);
      const double rx = static_cast<double>(px[si] - DomainLeftEdge[0]) / grid_width[0];
      const double ry = static_cast<double>(py[si] - DomainLeftEdge[1]) / grid_width[1];
      const double rz = static_cast<double>(pz[si] - DomainLeftEdge[2]) / grid_width[2];
      const int kx = enzo::max(0, enzo::min(layout[0] - 1, static_cast<int>(std::floor(rx))));
      const int ky = enzo::max(0, enzo::min(layout[1] - 1, static_cast<int>(std::floor(ry))));
      const int kz = enzo::max(0, enzo::min(layout[2] - 1, static_cast<int>(std::floor(rz))));
      const int gidx = (kz * layout[1] + ky) * layout[0] + kx;
      if (!brick_meta[static_cast<std::size_t>(gidx)].local) {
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
      for (int a = 0; a < n_attr; ++a) {
        rp.attr[a] = pattr[a][si];
      }
      dst_bins[static_cast<std::size_t>(gidx)].push_back(rp);
    }
  }

  if (!part_jobs.empty()) {
    std::vector<int> fds(pread_paths.size(), -1);
    for (std::size_t i = 0; i < pread_paths.size(); ++i) {
      fds[i] = ::open(pread_paths[i].c_str(), O_RDONLY);
      if (fds[i] < 0) {
        for (std::size_t j = 0; j < i; ++j) {
          if (fds[j] >= 0) {
            ::close(fds[j]);
          }
        }
        ENZO_VFAIL("RepartitionRootGrids: failed opening '{}' for particle pread\n",
                   pread_paths[i]);
      }
    }
    int io_err = 0;
    const int npj = static_cast<int>(part_jobs.size());
#ifdef _OPENMP
#pragma omp parallel if (npj > 1)
#endif
    {
      std::vector<FLOAT> px, py, pz;
      std::vector<Real> vx, vy, vz, pm;
      std::vector<PINT> pid;
      std::vector<int> ptype;
      std::vector<Real> pattr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
      for (int ji = 0; ji < npj; ++ji) {
        if (io_err != 0) {
          continue;
        }
        const PreadPartJob &pj = part_jobs[static_cast<std::size_t>(ji)];
        const int fd = fds[static_cast<std::size_t>(pj.file_idx)];
        const std::size_t n = static_cast<std::size_t>(pj.npart);
        px.resize(n);
        py.resize(n);
        pz.resize(n);
        vx.resize(n);
        vy.resize(n);
        vz.resize(n);
        pm.resize(n);
        pid.resize(n);
        ptype.assign(n, 0);
        bool ok = PreadAll(fd, px.data(), n * sizeof(FLOAT), pj.pos_off[0]) &&
                  PreadAll(fd, py.data(), n * sizeof(FLOAT), pj.pos_off[1]) &&
                  PreadAll(fd, pz.data(), n * sizeof(FLOAT), pj.pos_off[2]) &&
                  PreadAll(fd, vx.data(), n * sizeof(Real), pj.vel_off[0]) &&
                  PreadAll(fd, vy.data(), n * sizeof(Real), pj.vel_off[1]) &&
                  PreadAll(fd, vz.data(), n * sizeof(Real), pj.vel_off[2]) &&
                  PreadAll(fd, pm.data(), n * sizeof(Real), pj.mass_off) &&
                  PreadAll(fd, pid.data(), n * sizeof(PINT), pj.pid_off) &&
                  (!pj.has_type || PreadAll(fd, ptype.data(), n * sizeof(int), pj.type_off));
        for (int a = 0; ok && a < n_attr; ++a) {
          if (pj.has_attr[a]) {
            pattr[a].resize(n);
            ok = PreadAll(fd, pattr[a].data(), n * sizeof(Real), pj.attr_off[a]);
          } else {
            pattr[a].assign(n, static_cast<Real>(0));
          }
        }
        if (!ok) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
          io_err = 1;
          continue;
        }
        auto &dst_bins = routed_by_dm[static_cast<std::size_t>(pj.dm_order)];
        for (std::size_t si = 0; si < n; ++si) {
          const double rx = static_cast<double>(px[si] - DomainLeftEdge[0]) / grid_width[0];
          const double ry = static_cast<double>(py[si] - DomainLeftEdge[1]) / grid_width[1];
          const double rz = static_cast<double>(pz[si] - DomainLeftEdge[2]) / grid_width[2];
          const int kx = enzo::max(0, enzo::min(layout[0] - 1, static_cast<int>(std::floor(rx))));
          const int ky = enzo::max(0, enzo::min(layout[1] - 1, static_cast<int>(std::floor(ry))));
          const int kz = enzo::max(0, enzo::min(layout[2] - 1, static_cast<int>(std::floor(rz))));
          const int gidx = (kz * layout[1] + ky) * layout[0] + kx;
          if (!brick_meta[static_cast<std::size_t>(gidx)].local) {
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
          for (int a = 0; a < n_attr; ++a) {
            rp.attr[a] = pattr[a][si];
          }
          dst_bins[static_cast<std::size_t>(gidx)].push_back(rp);
        }
      }
    }
    for (int fd : fds) {
      if (fd >= 0) {
        ::close(fd);
      }
    }
    if (io_err != 0) {
      ENZO_FAIL("RepartitionRootGrids: parallel pread failed during L0 particle read.\n");
    }
  }

  const int n_dm_routed = static_cast<int>(routed_by_dm.size());
  for (int i = 0; i < n_new; ++i) {
    if (!brick_meta[static_cast<std::size_t>(i)].local) {
      continue;
    }
    grid *g = new_l0[static_cast<std::size_t>(i)]->GridData;
    std::vector<int> dm_offs(static_cast<std::size_t>(n_dm_routed) + 1u, 0);
    for (int d = 0; d < n_dm_routed; ++d) {
      dm_offs[static_cast<std::size_t>(d + 1)] =
          dm_offs[static_cast<std::size_t>(d)] +
          static_cast<int>(
              routed_by_dm[static_cast<std::size_t>(d)][static_cast<std::size_t>(i)].size());
    }
    const int np = dm_offs.back();
    local_l0_parts += np;
    g->SetNumberOfParticles(np);
    if (np > 0) {
      g->AllocateNewParticles(np);
#ifdef _OPENMP
#pragma omp parallel for if (n_dm_routed > 1) schedule(dynamic, 1)
#endif
      for (int d = 0; d < n_dm_routed; ++d) {
        const auto &plist = routed_by_dm[static_cast<std::size_t>(d)][static_cast<std::size_t>(i)];
        const int base = dm_offs[static_cast<std::size_t>(d)];
        const int cnt = static_cast<int>(plist.size());
        for (int p = 0; p < cnt; ++p) {
          const auto &rp = plist[static_cast<std::size_t>(p)];
          g->SetParticleAt(base + p, rp.mass, rp.num, rp.type, rp.pos, rp.vel, rp.attr, n_attr);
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