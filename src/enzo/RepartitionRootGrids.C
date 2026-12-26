/***********************************************************************
/
/  RESTART-TIME LEVEL-0 ROOT GRID REPARTITIONING (HDF5 HYPERSLABS)
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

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
#include "EnzoHydroConfig.h"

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
  static constexpr std::size_t kMaxOpen = 64;

  ~FileHandleCache() {
    for (auto &kv : entries_) {
      if (kv.second >= 0) {
        H5Fclose(kv.second);
      }
    }
  }

  // Return a cached read-only HDF5 file handle for `path`, evicting the oldest entry
  // once kMaxOpen handles are open (FIFO). Failed opens return a negative hid_t and
  // are not cached.
  hid_t get(const std::string &path) {
    for (const auto &kv : entries_) {
      if (kv.first == path) {
        return kv.second;
      }
    }
    if (entries_.size() >= kMaxOpen) {
      if (entries_.front().second >= 0) {
        H5Fclose(entries_.front().second);
      }
      entries_.erase(entries_.begin());
    }
    const hid_t fid = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    if (fid >= 0) {
      entries_.emplace_back(path, fid);
    }
    return fid;
  }

 private:
  std::vector<std::pair<std::string, hid_t>> entries_;
};

// Return exact divisors d of n preserving n / d >= min_tile cells per tile,
// falling back to {1} when n <= 0 or no divisor meets min_tile.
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

// Return true iff cached on-disk Level-0 metadata already matches the uniform
// `layout` tile grid in count, active cell dimensions, and box widths (1e-5 tol).
// Inputs `domain_left`/`domain_right` are code-unit domain bounds; pure read-only.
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

// Read one 3D baryon hyperslab from `/Grid{:08d}/<dset_name>` into `dst_buf`.
// Index inputs (`src_full_dims`, `src_act_dims`, `src_ghost_start`, `rel_start`,
// `count`, `dst_dims`, `dst_start`) are in Enzo (x, y, z) order and transposed to
// HDF5 (z, y, x) C-order; `rel_start` is relative to the source active region.
// Accepts active-only or ghost-padded datasets via `fcache` (host-only, no MPI).
// Returns false with a stderr diagnostic on open, extent, selection, or read error.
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

  // Match on-disk extents against active-only or full ghost-padded 3D dimensions.
  hid_t fspace = H5Dget_space(dset_id);
  hid_t mspace = H5Screate_simple(3, m_dims, nullptr);
  bool ok = false;
  if (fspace >= 0 && mspace >= 0) {
    int f_ndims = H5Sget_simple_extent_ndims(fspace);
    hsize_t actual_dims[3] = {0, 0, 0};
    if (f_ndims == 3 && H5Sget_simple_extent_dims(fspace, actual_dims, nullptr) == 3) {
      const bool is_act =
          (actual_dims[0] == f_act[0] && actual_dims[1] == f_act[1] && actual_dims[2] == f_act[2]);
      const bool is_full = (actual_dims[0] == f_full[0] && actual_dims[1] == f_full[1] &&
                            actual_dims[2] == f_full[2]);
      if (is_act || is_full) {
        // Offset file coordinates by src_ghost_start only when the dataset is padded.
        hsize_t f_off[3] = {
            static_cast<hsize_t>(rel_start[2] + (is_full ? src_ghost_start[2] : 0)),
            static_cast<hsize_t>(rel_start[1] + (is_full ? src_ghost_start[1] : 0)),
            static_cast<hsize_t>(rel_start[0] + (is_full ? src_ghost_start[0] : 0)),
        };
        if (H5Sselect_hyperslab(fspace, H5S_SELECT_SET, f_off, nullptr, slab_cnt, nullptr) >= 0 &&
            H5Sselect_hyperslab(mspace, H5S_SELECT_SET, m_off, nullptr, slab_cnt, nullptr) >= 0) {
          // Use independent H5P_DEFAULT read into the active Enzo Real memory type.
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

// Read a 1D particle dataset of length `npart` from open HDF5 group `grp_id`
// into `out`, pre-zeroing `out` to length `npart`. Optional datasets (`required`
// false) suppress HDF5 error stacks on missing names and report presence through
// `found_out` when non-null. Returns true if `npart <= 0`, absent-and-optional, or
// read successfully (host-only, no MPI).
template <typename T>
bool ReadParticleDataset(hid_t grp_id, const char *dset_name, int npart, std::vector<T> &out,
                         bool required = true, bool *found_out = nullptr) {
  out.assign(static_cast<std::size_t>(npart), static_cast<T>(0));
  if (found_out != nullptr) {
    *found_out = false;
  }
  if (dset_name == nullptr || npart <= 0) {
    return true;
  }
  hid_t dset_id = -1;
  if (required) {
    dset_id = H5Dopen(grp_id, dset_name);
  } else {
    H5E_BEGIN_TRY {
      dset_id = H5Dopen(grp_id, dset_name);
    }
    H5E_END_TRY
  }
  if (dset_id < 0) {
    return !required;
  }
  if (found_out != nullptr) {
    *found_out = true;
  }
  herr_t st = H5Dread(dset_id, enzo::hdf5_mem_type<T>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, out.data());
  H5Dclose(dset_id);
  return (st >= 0);
}

struct LoadedGridParticles {
  std::vector<FLOAT> px, py, pz;
  std::vector<Real> vx, vy, vz, pm;
  std::vector<PINT> pid;
  std::vector<int> ptype;
  std::vector<Real> pattr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
};

// Load all particle positions (code FLOAT), velocities, masses, 64-bit IDs, types,
// and up to NumberOfParticleAttributes attributes for on-disk grid `dm` into `out`
// using cached handle `fcache`. Aborts via ENZO_VFAIL if the file or `/Grid{:08d}`
// group cannot be opened; returns false if any required dataset read fails.
// Falls back to star vs dark-matter typing when `particle_type` is absent on disk.
bool LoadGridParticlesFromDisk(FileHandleCache &fcache, const DiskRootGridMeta &dm,
                               LoadedGridParticles &out) {
  hid_t fid = fcache.get(dm.data_filename);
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
  bool has_ptype = false;
  bool ok = ReadParticleDataset(gid, kParticlePositionLabel[0], dm.npart, out.px) &&
            ReadParticleDataset(gid, kParticlePositionLabel[1], dm.npart, out.py) &&
            ReadParticleDataset(gid, kParticlePositionLabel[2], dm.npart, out.pz) &&
            ReadParticleDataset(gid, kParticleVelocityLabel[0], dm.npart, out.vx) &&
            ReadParticleDataset(gid, kParticleVelocityLabel[1], dm.npart, out.vy) &&
            ReadParticleDataset(gid, kParticleVelocityLabel[2], dm.npart, out.vz) &&
            ReadParticleDataset(gid, "particle_mass", dm.npart, out.pm) &&
            ReadParticleDataset(gid, "particle_index", dm.npart, out.pid) &&
            ReadParticleDataset(gid, "particle_type", dm.npart, out.ptype, false, &has_ptype);
  for (int a = 0; ok && a < NumberOfParticleAttributes; ++a) {
    ok = ReadParticleDataset(gid, kParticleAttributeLabel[a], dm.npart, out.pattr[a], false);
  }
  H5Gclose(gid);
  if (ok && (!has_ptype || ParticleTypeInFile == FALSE)) {
    // Match grid::ReturnParticleType fallback on legacy checkpoints without particle_type.
    for (int i = 0; i < dm.npart; ++i) {
      const std::size_t si = static_cast<std::size_t>(i);
      const bool is_star = (NumberOfParticleAttributes > 0 && StarParticleCreation > 0 &&
                            out.pattr[0][si] > Real(0));
      out.ptype[si] = is_star ? PARTICLE_TYPE_STAR : PARTICLE_TYPE_DARK_MATTER;
    }
  }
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

// Split one 3D Level-1 grid along `axis` at cell-edge coordinate `cut_pos`
// (active cell index `cut_idx` in [1, nact - 1], code units) into two newly
// allocated HierarchyEntry halves `left_out` and `right_out`.
//
// Refuses grids that are non-3D, carry active particles, or use face-centered
// MHD-CT fields. Only the owning MPI rank copies baryon zones and partitions
// normal particles; all ranks allocate shell metadata so hierarchy topology stays
// synchronized. Caller deletes `entry` after a true return.
//
// Steps:
//   Step 1: Construct left/right half grids with matching hydro/gravity metadata.
//   Step 2: Partition normal particles across `cut_pos` on the owning rank.
//   Step 3: Re-attach L2+ child grids to the half containing each child center.
bool SplitSingleGridAlongAxis(HierarchyEntry *entry, int axis, FLOAT cut_pos, int cut_idx,
                              const TopGridData &MetaData, HierarchyEntry *&left_out,
                              HierarchyEntry *&right_out) {
  grid *src = entry->GridData;
  const int rank = src->GetGridRank();
  if (rank != 3 || axis < 0 || axis >= 3) {
    return false;
  }
  // Refuse splitting L1 grids that carry active particles or face-centered MHD-CT magnetic fields.
  if (src->ReturnNumberOfActiveParticles() > 0 || enzo::hydro::is_mhd_ct(HydroMethod)) {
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

  // Step 1: Allocate one clipped half with subgrid isolated gravity and field types.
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

  // Step 2: Partition normal particles across the cut plane on the owning rank.
  const int src_np = src->ReturnNumberOfParticles();
  if (src->ReturnProcessorNumber() == MyProcessorNumber && src_np > 0) {
    src->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
    const FLOAT *px = src->GetParticlePositionHost(0);
    const FLOAT *py = src->GetParticlePositionHost(1);
    const FLOAT *pz = src->GetParticlePositionHost(2);
    const Real *vx = src->GetParticleVelocityHost(0);
    const Real *vy = src->GetParticleVelocityHost(1);
    const Real *vz = src->GetParticleVelocityHost(2);
    const Real *pm = src->GetParticleMassHost();
    const PINT *pid = src->GetParticleNumberHost();
    const int *ptype = src->GetParticleTypeHost();

    // Route particles into [left, cut_pos) and [cut_pos, right) to avoid duplication.
    std::vector<RoutedParticle> left_parts;
    std::vector<RoutedParticle> right_parts;
    left_parts.reserve(static_cast<std::size_t>(src_np));
    right_parts.reserve(static_cast<std::size_t>(src_np));
    const int n_attr =
        enzo::min<int>(enzo::max(0, NumberOfParticleAttributes), MAX_NUMBER_OF_PARTICLE_ATTRIBUTES);
    for (int i = 0; i < src_np; ++i) {
      RoutedParticle rp{};
      rp.pos[0] = px[i];
      rp.pos[1] = py[i];
      rp.pos[2] = pz[i];
      rp.vel[0] = vx[i];
      rp.vel[1] = vy[i];
      rp.vel[2] = vz[i];
      rp.mass = pm[i];
      rp.num = pid[i];
      rp.type = (ptype != nullptr) ? ptype[i] : PARTICLE_TYPE_DARK_MATTER;
      for (int a = 0; a < n_attr; ++a) {
        const Real *pa = src->GetParticleAttributeHost(a);
        rp.attr[a] = (pa != nullptr) ? pa[i] : Real(0);
      }
      if (rp.pos[axis] < cut_pos) {
        left_parts.push_back(rp);
      } else {
        right_parts.push_back(rp);
      }
    }

    // Materialize particle arrays on each half; empty halves stay unallocated.
    auto assign_half_particles = [](grid *dst_g, const std::vector<RoutedParticle> &plist) {
      const int np = static_cast<int>(plist.size());
      dst_g->SetNumberOfParticles(np);
      if (np > 0) {
        dst_g->AllocateNewParticles(np);
        for (int p = 0; p < np; ++p) {
          const auto &rp = plist[static_cast<std::size_t>(p)];
          dst_g->SetParticleAt(p, rp.mass, rp.num, rp.type, rp.pos, rp.vel, rp.attr,
                               NumberOfParticleAttributes);
        }
      }
    };
    assign_half_particles(left_out->GridData, left_parts);
    assign_half_particles(right_out->GridData, right_parts);
  }

  // Step 3: Re-attach L2+ child grids to the clipped L1 half containing their center.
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

// Attach Level-1 entry `l1` to its unique overlapping parent in `new_l0`, or
// recursively split `l1` along new L0 face planes (code units) that do not cut
// any L2 child within `1e-4 * dx`. On a successful split, deletes `l1` and its
// grid, increments `n_split`, and recurses on both halves; otherwise increments
// `n_attached`. All MPI ranks execute identically so L1 topology stays consistent.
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
    // Fall back to first overlapping L0 parent if no unstraddled cut could be split.
    l1->ParentGrid = overlaps[0];
    l1->NextGridThisLevel = overlaps[0]->NextGridNextLevel;
    overlaps[0]->NextGridNextLevel = l1;
    n_attached++;
    return;
  }

  // Search overlapping L0 face planes strictly inside l1 along each axis.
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
            // Skip cuts straddling any L2 child (1e-4*dx tolerance) to keep nesting valid.
            const FLOAT tol = FLOAT(1.0e-4) * dx;
            bool l2_straddles = false;
            for (HierarchyEntry *c2 = l1->NextGridNextLevel; c2 != nullptr;
                 c2 = c2->NextGridThisLevel) {
              if (c2->GridData != nullptr && c2->GridData->GetGridLeftEdge(d) < cut_pos - tol &&
                  c2->GridData->GetGridRightEdge(d) > cut_pos + tol) {
                l2_straddles = true;
                break;
              }
            }
            if (l2_straddles) {
              continue;
            }
            // Free the original L1 node only after splitting succeeds, then recurse.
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

  // Fall back to first overlapping L0 parent if no unstraddled cut could be split.
  l1->ParentGrid = overlaps[0];
  l1->NextGridThisLevel = overlaps[0]->NextGridNextLevel;
  overlaps[0]->NextGridNextLevel = l1;
  n_attached++;
}

struct Box3D {
  FLOAT lo[3];
  FLOAT hi[3];
};

// Pure geometric dry-run matching AttachOrSplitL1: returns true iff box
// `[b_lo, b_hi]` (code units, active cell counts `nact[0..2]`) can be recursively
// split along faces of `l0_boxes` aligned within `1e-4 * dx` without cutting any
// box in `l2_boxes`. Rejects non-3D boxes, active particles, and MHD-CT fields.
bool CanSplitBoxAlongCuts(int rank, const int nact[3], const FLOAT b_lo[3], const FLOAT b_hi[3],
                          int n_active_particles, const std::vector<Box3D> &l0_boxes,
                          const std::vector<Box3D> &l2_boxes) {
  std::vector<const Box3D *> overlaps;
  for (const Box3D &r : l0_boxes) {
    if (b_hi[0] > r.lo[0] && b_lo[0] < r.hi[0] && b_hi[1] > r.lo[1] && b_lo[1] < r.hi[1] &&
        b_hi[2] > r.lo[2] && b_lo[2] < r.hi[2]) {
      overlaps.push_back(&r);
    }
  }
  if (overlaps.size() <= 1) {
    return true;
  }
  if (rank != 3 || n_active_particles > 0 || enzo::hydro::is_mhd_ct(HydroMethod)) {
    return false;
  }
  // Test candidate L0 faces aligned to interior active-cell edges (1e-4*dx tol).
  for (int d = 0; d < 3; ++d) {
    if (nact[d] <= 1) {
      continue;
    }
    const FLOAT dx = (b_hi[d] - b_lo[d]) / static_cast<FLOAT>(nact[d]);
    for (const Box3D *r : overlaps) {
      const FLOAT cand[2] = {r->lo[d], r->hi[d]};
      for (FLOAT cut_pos : cand) {
        if (cut_pos > b_lo[d] + FLOAT(0.25) * dx && cut_pos < b_hi[d] - FLOAT(0.25) * dx) {
          const int cut_idx =
              enzo::nint<int>(static_cast<double>(cut_pos - b_lo[d]) / static_cast<double>(dx));
          const FLOAT aligned_pos = b_lo[d] + static_cast<FLOAT>(cut_idx) * dx;
          if (cut_idx > 0 && cut_idx < nact[d] &&
              enzo::abs(aligned_pos - cut_pos) <= FLOAT(1.0e-4) * dx) {
            // Reject cuts straddling any L2 box and sort grandchildren by midpoint.
            const FLOAT tol = FLOAT(1.0e-4) * dx;
            bool l2_straddles = false;
            std::vector<Box3D> left_l2, right_l2;
            for (const Box3D &c2 : l2_boxes) {
              if (c2.lo[d] < cut_pos - tol && c2.hi[d] > cut_pos + tol) {
                l2_straddles = true;
                break;
              }
              ((FLOAT(0.5) * (c2.lo[d] + c2.hi[d]) < cut_pos) ? left_l2 : right_l2).push_back(c2);
            }
            if (l2_straddles) {
              continue;
            }
            int left_nact[3] = {nact[0], nact[1], nact[2]};
            int right_nact[3] = {nact[0], nact[1], nact[2]};
            left_nact[d] = cut_idx;
            right_nact[d] = nact[d] - cut_idx;
            FLOAT left_hi[3] = {b_hi[0], b_hi[1], b_hi[2]};
            FLOAT right_lo[3] = {b_lo[0], b_lo[1], b_lo[2]};
            left_hi[d] = cut_pos;
            right_lo[d] = cut_pos;
            return CanSplitBoxAlongCuts(rank, left_nact, b_lo, left_hi, n_active_particles,
                                        l0_boxes, left_l2) &&
                   CanSplitBoxAlongCuts(rank, right_nact, right_lo, b_hi, n_active_particles,
                                        l0_boxes, right_l2);
          }
        }
      }
    }
  }
  return false;
}

// Load deferred on-disk Level-0 baryon fields and particles directly into the
// existing `TopGrid` chain when the target layout matches disk (or after global
// fallback). Reads only grids owned by `MyProcessorNumber`, aborts via ENZO_VFAIL
// on HDF5 errors, clears cached disk metadata, and returns SUCCESS.
int LoadDeferredDiskLayoutDirectly(HierarchyEntry *TopGrid,
                                   const std::vector<DiskRootGridMeta> &disk_meta) {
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
      // Pass dm.start for both source ghost offset and destination active start.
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
        if (!ReadBaryonHyperslab(fcache_match, dm.data_filename, dm.grid_id, label, dm.dims, d_act,
                                 dm.start, zero3, d_act, dm.dims, dm.start, dst)) {
          ENZO_VFAIL("RepartitionRootGrids: failed direct load for {} in grid {}\n", label,
                     dm.grid_id);
        }
      }
    }
    // Read full particle arrays on the owning rank and populate grid storage.
    if (dm.npart > 0) {
      // Read disk particles only if at least one padded candidate tile is local.
      LoadedGridParticles lp;
      if (!LoadGridParticlesFromDisk(fcache_match, dm, lp)) {
        ENZO_VFAIL("RepartitionRootGrids: failed reading particles for grid {}\n", dm.grid_id);
      }
      g->SetNumberOfParticles(dm.npart);
      g->AllocateNewParticles(dm.npart);
      const int n_attr = enzo::min<int>(enzo::max(0, NumberOfParticleAttributes),
                                        MAX_NUMBER_OF_PARTICLE_ATTRIBUTES);
      for (int p = 0; p < dm.npart; ++p) {
        const std::size_t sp = static_cast<std::size_t>(p);
        const FLOAT pos[MAX_DIMENSION] = {lp.px[sp], lp.py[sp], lp.pz[sp]};
        const Real vel[MAX_DIMENSION] = {lp.vx[sp], lp.vy[sp], lp.vz[sp]};
        Real attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {};
        for (int a = 0; a < n_attr; ++a) {
          attr[a] = lp.pattr[a][sp];
        }
        g->SetParticleAt(p, lp.pm[sp], lp.pid[sp], lp.ptype[sp], pos, vel, attr, n_attr);
      }
    }
  }
  ClearDiskRootGridMetadata();
  return SUCCESS;
}

}  // namespace

// Abort via ENZO_VFAIL if restart-time root-grid repartitioning is combined with
// CheckpointRestart, MHD-CT face fields, active particles (global or on `g`), or
// non-default ParticleIOFormat.
void ValidateRepartitionRootGridsConfig(grid *g) {
  const int grid_nap = (g != nullptr) ? g->ReturnNumberOfActiveParticles() : 0;
  if (CheckpointRestart == TRUE || enzo::hydro::is_mhd_ct(HydroMethod) ||
      EnabledActiveParticlesCount > 0 || NumberOfActiveParticles > 0 || grid_nap > 0 ||
      ParticleIOFormat != 0) {
    ENZO_VFAIL(
        "RepartitionRootGridsOnRestart = 1 is not supported with CheckpointRestart = {}, "
        "MHD-CT (HydroMethod = {}), active particles (EnabledActiveParticlesCount = {}, "
        "NumberOfActiveParticles = {}, grid active particles = {}), or ParticleIOFormat = {}.\n",
        CheckpointRestart, HydroMethod, EnabledActiveParticlesCount, NumberOfActiveParticles,
        grid_nap, ParticleIOFormat);
  }
}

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

// Snapshot one on-disk Level-0 grid's geometry (code units), field layout,
// particle count, pre-restart MPI rank (`old_task`), and HDF5 data path into
// `DiskRootMetaCache()`, consuming `PendingRootGridFilename()` first if set.
// `grid_id` is 1-based matching `/Grid{:08d}` HDF5 group names; no-op if `g == nullptr`.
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

// Choose an isotropic (nx, ny, nz) factorization of `top_dims[0..2]` with tile
// edges >= kMinRootEdgeCells (16) when possible, minimizing
// `|log(nx*ny*nz / target_n)| + 0.5 * log(smax / smin)`.
// Uses `units = max(1, nprocs)` in GPU mode or `max(nprocs, max(1, ncores / 8))`
// in CPU mode, with `target_n = units * grids_per_unit`. Deterministic, no MPI.
void ComputeOptimalRootGridLayout(const int top_dims[3], bool gpu_mode, int nprocs, int ncores,
                                  int optimal_per_unit, int out_layout[3]) noexcept {
  const int grids_per_unit = (optimal_per_unit > 0) ? optimal_per_unit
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

// Repartition Level-0 root grids during restart from cached on-disk metadata.
//
// Role: Called after hierarchy metadata is read with ReadData = FALSE (leaving L0
// baryon/particle reads deferred) and L1+ grids are loaded. Either fast-paths to
// direct loading when the on-disk layout matches or no safe cut exists, or rebuilds
// the L0 chain in place with hyperslab reads, particle routing, and L1 splits.
//
// Layout & Ownership Rules:
//   - Target layout minimizes |log(n_new / target_n)| + 0.5 * log(smax / smin)
//     via ComputeOptimalRootGridLayout; outer edges snap to DomainRightEdge.
//   - Each new L0 grid belongs to the overlap-volume-weighted majority `old_task`
//     (round-robin fallback), preserving spatial locality from initial load balance.
//   - L1 cut safety requires cell-aligned faces within 1e-4 * dx with no straddled L2.
//
// Algorithm Steps:
//   Step 1: Validate config, pick optimal layout, and fast-path exact disk matches.
//   Step 2: Globally verify all straddling L1 grids can split cleanly; else fall back.
//   Step 3: Detach existing L1 child chains from old L0 grids.
//   Step 4: Build new L0 grids, assign owners, and read intersecting baryon slabs.
//   Step 5: Route L0 particles with periodic wrapping, check conservation, sync counts.
//   Step 6: Re-attach or split L1 grids, sync L1 counts, and verify conservation.
//   Step 7: Replace TopGrid with new_l0[0], fix L1 parents, free old L0, clear cache.
//
// MPI / Residency / Conservation Invariants:
//   All MPI ranks execute topology steps together; collective MPI_Allreduce gates
//   enforce unanimous L1-split fallback and exact global L0/L1 particle conservation.
//   HDF5 I/O and particle routing run host-only on owning ranks; TopGrid is replaced
//   in place so external pointers to the root HierarchyEntry remain valid.
int RepartitionRootGridsFromDiskMetadata(HierarchyEntry *TopGrid, TopGridData &MetaData,
                                         ExternalBoundary * /*Exterior*/) {
  // Step 1: Validate config, choose the optimal layout, and fast-path disk matches.
  ValidateRepartitionRootGridsConfig(TopGrid != nullptr ? TopGrid->GridData : nullptr);
  auto &disk_meta = DiskRootMetaCache();
  if (disk_meta.empty() || TopGrid == nullptr || MetaData.TopGridRank != 3) {
    return SUCCESS;
  }
  for (HierarchyEntry *r = TopGrid; r != nullptr; r = r->NextGridThisLevel) {
    ValidateRepartitionRootGridsConfig(r->GridData);
    for (HierarchyEntry *c = r->NextGridNextLevel; c != nullptr; c = c->NextGridThisLevel) {
      ValidateRepartitionRootGridsConfig(c->GridData);
    }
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
      enzo::print(
          "RepartitionRootGrids: on-disk L0 layout already matches target; "
          "loading deferred L0 data directly.\n");
    }
    return LoadDeferredDiskLayoutDirectly(TopGrid, disk_meta);
  }

  // Step 2: Pre-verify globally that every L1 grid straddling a new L0 cut plane can
  // split cleanly along cell edges; otherwise fall back globally to the disk layout.
  const int act_dims[3] = {
      MetaData.TopGridDims[0] / layout[0],
      MetaData.TopGridDims[1] / layout[1],
      MetaData.TopGridDims[2] / layout[2],
  };
  const double dx_root[3] = {
      static_cast<double>(DomainRightEdge[0] - DomainLeftEdge[0]) /
          static_cast<double>(MetaData.TopGridDims[0]),
      static_cast<double>(DomainRightEdge[1] - DomainLeftEdge[1]) /
          static_cast<double>(MetaData.TopGridDims[1]),
      static_cast<double>(DomainRightEdge[2] - DomainLeftEdge[2]) /
          static_cast<double>(MetaData.TopGridDims[2]),
  };
  // Build candidate L0 boxes in code units; snap outer faces to DomainRightEdge.
  std::vector<Box3D> candidate_l0_boxes;
  candidate_l0_boxes.reserve(static_cast<std::size_t>(n_new));
  for (int kz = 0; kz < layout[2]; ++kz) {
    for (int ky = 0; ky < layout[1]; ++ky) {
      for (int kx = 0; kx < layout[0]; ++kx) {
        Box3D bx{};
        bx.lo[0] = DomainLeftEdge[0] + static_cast<FLOAT>(kx * act_dims[0] * dx_root[0]);
        bx.lo[1] = DomainLeftEdge[1] + static_cast<FLOAT>(ky * act_dims[1] * dx_root[1]);
        bx.lo[2] = DomainLeftEdge[2] + static_cast<FLOAT>(kz * act_dims[2] * dx_root[2]);
        bx.hi[0] =
            (kx + 1 == layout[0])
                ? DomainRightEdge[0]
                : DomainLeftEdge[0] + static_cast<FLOAT>((kx + 1) * act_dims[0] * dx_root[0]);
        bx.hi[1] =
            (ky + 1 == layout[1])
                ? DomainRightEdge[1]
                : DomainLeftEdge[1] + static_cast<FLOAT>((ky + 1) * act_dims[1] * dx_root[1]);
        bx.hi[2] =
            (kz + 1 == layout[2])
                ? DomainRightEdge[2]
                : DomainLeftEdge[2] + static_cast<FLOAT>((kz + 1) * act_dims[2] * dx_root[2]);
        candidate_l0_boxes.push_back(bx);
      }
    }
  }
  // Check every locally visible L1 grid against all candidate L0 cut planes.
  int can_split_all_l1 = 1;
  for (HierarchyEntry *r = TopGrid; r != nullptr && can_split_all_l1 != 0;
       r = r->NextGridThisLevel) {
    for (HierarchyEntry *c = r->NextGridNextLevel; c != nullptr; c = c->NextGridThisLevel) {
      grid *cg = c->GridData;
      if (cg == nullptr) {
        continue;
      }
      int c_dims[MAX_DIMENSION] = {0, 0, 0};
      int c_start[MAX_DIMENSION] = {0, 0, 0};
      int c_end[MAX_DIMENSION] = {0, 0, 0};
      GetGridDims(cg, c_dims, c_start, c_end);
      const int c_nact[3] = {c_end[0] - c_start[0] + 1, c_end[1] - c_start[1] + 1,
                             c_end[2] - c_start[2] + 1};
      const FLOAT c_lo[3] = {cg->GetGridLeftEdge(0), cg->GetGridLeftEdge(1),
                             cg->GetGridLeftEdge(2)};
      const FLOAT c_hi[3] = {cg->GetGridRightEdge(0), cg->GetGridRightEdge(1),
                             cg->GetGridRightEdge(2)};
      // Gather direct L2 child boxes so candidate L1 splits never bisect a grandchild.
      std::vector<Box3D> l2_boxes;
      for (HierarchyEntry *c2 = c->NextGridNextLevel; c2 != nullptr; c2 = c2->NextGridThisLevel) {
        if (c2->GridData != nullptr) {
          Box3D b2{};
          for (int d = 0; d < 3; ++d) {
            b2.lo[d] = c2->GridData->GetGridLeftEdge(d);
            b2.hi[d] = c2->GridData->GetGridRightEdge(d);
          }
          l2_boxes.push_back(b2);
        }
      }
      if (!CanSplitBoxAlongCuts(cg->GetGridRank(), c_nact, c_lo, c_hi,
                                cg->ReturnNumberOfActiveParticles(), candidate_l0_boxes,
                                l2_boxes)) {
        can_split_all_l1 = 0;
        break;
      }
    }
  }
// Require unanimous agreement across MPI ranks before mutating the hierarchy.
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(MPI_IN_PLACE, &can_split_all_l1, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  }
#endif
  if (can_split_all_l1 == 0) {
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(
          "RepartitionRootGrids: straddling L1 grid cannot be split cleanly; "
          "falling back globally to on-disk L0 layout.\n");
    }
    return LoadDeferredDiskLayoutDirectly(TopGrid, disk_meta);
  }

  const int ref_nbf = disk_meta[0].nbf;
  const int *ref_ftypes = disk_meta[0].field_type;

  // Step 3: Detach existing L1 child chains from old L0 grids before replacing them.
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

  // Step 4: Construct new isotropic L0 grids, assign owners, and read local slabs.
  const int g_dims[3] = {
      act_dims[0] + 2 * NumberOfGhostZones,
      act_dims[1] + 2 * NumberOfGhostZones,
      act_dims[2] + 2 * NumberOfGhostZones,
  };
  const double grid_width[3] = {
      static_cast<double>(DomainRightEdge[0] - DomainLeftEdge[0]) / static_cast<double>(layout[0]),
      static_cast<double>(DomainRightEdge[1] - DomainLeftEdge[1]) / static_cast<double>(layout[1]),
      static_cast<double>(DomainRightEdge[2] - DomainLeftEdge[2]) / static_cast<double>(layout[2]),
  };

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

        // Pin outer-face coordinates to DomainRightEdge to prevent seam drift.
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
        // Preserve InitialLoadBalanceHierarchy's spatial domain decomposition by
        // assigning each new L0 grid to the overlap-volume-weighted majority owner
        // of the on-disk L0 grids it covers (falling back to round-robin if none).
        const int g_i0 = kx * act_dims[0];
        const int g_j0 = ky * act_dims[1];
        const int g_k0 = kz * act_dims[2];
        int owner_proc = idx % enzo::max(1, NumberOfProcessors);
        if (NumberOfProcessors > 1) {
          std::vector<std::int64_t> vol_by_proc(static_cast<std::size_t>(NumberOfProcessors), 0);
          for (const auto &dm : disk_meta) {
            if (dm.old_task < 0 || dm.old_task >= NumberOfProcessors) {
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
              vol_by_proc[static_cast<std::size_t>(dm.old_task)] +=
                  static_cast<std::int64_t>(ov_i) * static_cast<std::int64_t>(ov_j) *
                  static_cast<std::int64_t>(ov_k);
            }
          }
          // Select the rank with largest overlap volume; ties keep the lower rank.
          std::int64_t best_vol = 0;
          for (int p = 0; p < NumberOfProcessors; ++p) {
            if (vol_by_proc[static_cast<std::size_t>(p)] > best_vol) {
              best_vol = vol_by_proc[static_cast<std::size_t>(p)];
              owner_proc = p;
            }
          }
        }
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

        // Allocate and read intersecting baryon hyperslabs on the owning rank.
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

            // Map global active overlap to source-relative and ghost-padded dst offsets.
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
                ENZO_VFAIL("RepartitionRootGrids: failed hyperslab read for {} in grid {}\n", label,
                           dm.grid_id);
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

  // Step 5: Route on-disk Level-0 particles to owning new Level-0 grids and sync.
  const bool per_axis[3] = {
      (MetaData.LeftFaceBoundaryCondition[0] == periodic) || IsDomainPeriodicAxis(0),
      (MetaData.LeftFaceBoundaryCondition[1] == periodic) || IsDomainPeriodicAxis(1),
      (MetaData.LeftFaceBoundaryCondition[2] == periodic) || IsDomainPeriodicAxis(2),
  };
  const FLOAT dom_width[3] = {
      DomainRightEdge[0] - DomainLeftEdge[0],
      DomainRightEdge[1] - DomainLeftEdge[1],
      DomainRightEdge[2] - DomainLeftEdge[2],
  };
  auto map_tile_index = [](int k, int n_tiles, bool is_per) noexcept -> int {
    if (n_tiles <= 1) {
      return 0;
    }
    if (is_per) {
      int m = k % n_tiles;
      if (m < 0) {
        m += n_tiles;
      }
      return m;
    }
    return enzo::max(0, enzo::min(n_tiles - 1, k));
  };

  std::vector<std::vector<RoutedParticle>> routed_parts(static_cast<std::size_t>(n_new));
  std::int64_t total_l0_parts = 0;
  std::int64_t local_l0_parts = 0;
  for (const auto &dm : disk_meta) {
    if (dm.npart <= 0) {
      continue;
    }
    total_l0_parts += dm.npart;
    // Pad the candidate tile range by +/-1 (with periodic wrapping) so particles slightly
    // outside their on-disk L0 active box are always read by the rank owning their new tile.
    const int d_i0 =
        enzo::nint<int>(static_cast<double>(dm.left[0] - DomainLeftEdge[0]) / dx_root[0]);
    const int d_j0 =
        enzo::nint<int>(static_cast<double>(dm.left[1] - DomainLeftEdge[1]) / dx_root[1]);
    const int d_k0 =
        enzo::nint<int>(static_cast<double>(dm.left[2] - DomainLeftEdge[2]) / dx_root[2]);
    const int d_ni = dm.end[0] - dm.start[0] + 1;
    const int d_nj = dm.end[1] - dm.start[1] + 1;
    const int d_nk = dm.end[2] - dm.start[2] + 1;
    const int kx0 = (d_i0 / act_dims[0]) - 1;
    const int ky0 = (d_j0 / act_dims[1]) - 1;
    const int kz0 = (d_k0 / act_dims[2]) - 1;
    const int kx1 = ((d_i0 + d_ni - 1) / act_dims[0]) + 1;
    const int ky1 = ((d_j0 + d_nj - 1) / act_dims[1]) + 1;
    const int kz1 = ((d_k0 + d_nk - 1) / act_dims[2]) + 1;
    bool any_local = false;
    for (int kz_raw = kz0; kz_raw <= kz1 && !any_local; ++kz_raw) {
      const int kz = map_tile_index(kz_raw, layout[2], per_axis[2]);
      for (int ky_raw = ky0; ky_raw <= ky1 && !any_local; ++ky_raw) {
        const int ky = map_tile_index(ky_raw, layout[1], per_axis[1]);
        for (int kx_raw = kx0; kx_raw <= kx1 && !any_local; ++kx_raw) {
          const int kx = map_tile_index(kx_raw, layout[0], per_axis[0]);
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

    // Read disk particles only if at least one padded candidate tile is local.
    LoadedGridParticles lp;
    if (!LoadGridParticlesFromDisk(fcache, dm, lp)) {
      ENZO_VFAIL("RepartitionRootGrids: failed reading particles for grid {}\n", dm.grid_id);
    }

    const int n_attr =
        enzo::min<int>(enzo::max(0, NumberOfParticleAttributes), MAX_NUMBER_OF_PARTICLE_ATTRIBUTES);
    // Wrap periodic positions into [DomainLeftEdge, DomainRightEdge) before binning.
    for (int i = 0; i < dm.npart; ++i) {
      const std::size_t si = static_cast<std::size_t>(i);
      FLOAT ppos[3] = {lp.px[si], lp.py[si], lp.pz[si]};
      for (int d = 0; d < 3; ++d) {
        if (per_axis[d] && dom_width[d] > FLOAT(0)) {
          while (ppos[d] < DomainLeftEdge[d]) {
            ppos[d] += dom_width[d];
          }
          while (ppos[d] >= DomainRightEdge[d]) {
            ppos[d] -= dom_width[d];
          }
        }
      }
      // Bin wrapped position to its target tile; retain only locally owned particles.
      const double rx = static_cast<double>(ppos[0] - DomainLeftEdge[0]) / grid_width[0];
      const double ry = static_cast<double>(ppos[1] - DomainLeftEdge[1]) / grid_width[1];
      const double rz = static_cast<double>(ppos[2] - DomainLeftEdge[2]) / grid_width[2];
      const int kx = map_tile_index(static_cast<int>(std::floor(rx)), layout[0], per_axis[0]);
      const int ky = map_tile_index(static_cast<int>(std::floor(ry)), layout[1], per_axis[1]);
      const int kz = map_tile_index(static_cast<int>(std::floor(rz)), layout[2], per_axis[2]);
      const int gidx = (kz * layout[1] + ky) * layout[0] + kx;
      if (new_l0[static_cast<std::size_t>(gidx)]->GridData->ReturnProcessorNumber() !=
          MyProcessorNumber) {
        continue;
      }
      RoutedParticle rp{};
      rp.pos[0] = ppos[0];
      rp.pos[1] = ppos[1];
      rp.pos[2] = ppos[2];
      rp.vel[0] = lp.vx[si];
      rp.vel[1] = lp.vy[si];
      rp.vel[2] = lp.vz[si];
      rp.mass = lp.pm[si];
      rp.num = lp.pid[si];
      rp.type = lp.ptype[si];
      for (int a = 0; a < n_attr; ++a) {
        rp.attr[a] = lp.pattr[a][si];
      }
      routed_parts[static_cast<std::size_t>(gidx)].push_back(rp);
      local_l0_parts++;
    }
  }

  // Verify global L0 particle conservation and broadcast counts to non-owning ranks.
  std::int64_t global_routed_l0_parts = local_l0_parts;
  std::vector<int> l0_part_counts(static_cast<std::size_t>(n_new), 0);
  for (int i = 0; i < n_new; ++i) {
    if (new_l0[static_cast<std::size_t>(i)]->GridData->ReturnProcessorNumber() ==
        MyProcessorNumber) {
      l0_part_counts[static_cast<std::size_t>(i)] =
          static_cast<int>(routed_parts[static_cast<std::size_t>(i)].size());
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(MPI_IN_PLACE, &global_routed_l0_parts, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, l0_part_counts.data(), n_new, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  if (global_routed_l0_parts != total_l0_parts) {
    ENZO_VFAIL(
        "RepartitionRootGrids: Level-0 particle conservation check failed "
        "(routed {} of {} on-disk particles).\n",
        global_routed_l0_parts, total_l0_parts);
  }

  // Materialize particle arrays on owners; non-owners record only synced counts.
  for (int i = 0; i < n_new; ++i) {
    grid *g = new_l0[static_cast<std::size_t>(i)]->GridData;
    const int synced_np = l0_part_counts[static_cast<std::size_t>(i)];
    g->SetNumberOfParticles(synced_np);
    if (g->ReturnProcessorNumber() == MyProcessorNumber && synced_np > 0) {
      const auto &plist = routed_parts[static_cast<std::size_t>(i)];
      g->AllocateNewParticles(synced_np);
      for (int p = 0; p < synced_np; ++p) {
        const auto &rp = plist[static_cast<std::size_t>(p)];
        g->SetParticleAt(p, rp.mass, rp.num, rp.type, rp.pos, rp.vel, rp.attr,
                         NumberOfParticleAttributes);
      }
    }
  }

  // Step 6: Re-attach or split straddling L1 grids and verify L1 particle conservation.
  std::int64_t initial_l1_parts = 0;
  for (HierarchyEntry *l1 : l1_nodes) {
    if (l1->GridData != nullptr && l1->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      initial_l1_parts += l1->GridData->ReturnNumberOfParticles();
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(MPI_IN_PLACE, &initial_l1_parts, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
  }
#endif

  int n_attached = 0;
  int n_split = 0;
  for (HierarchyEntry *l1 : l1_nodes) {
    AttachOrSplitL1(l1, new_l0, MetaData, n_attached, n_split);
  }

  // Collect post-split L1 grids and reduce owner particle counts across all ranks.
  std::vector<grid *> final_l1_grids;
  for (int i = 0; i < n_new; ++i) {
    for (HierarchyEntry *c = new_l0[static_cast<std::size_t>(i)]->NextGridNextLevel; c != nullptr;
         c = c->NextGridThisLevel) {
      if (c->GridData != nullptr) {
        final_l1_grids.push_back(c->GridData);
      }
    }
  }
  if (!final_l1_grids.empty()) {
    std::vector<int> l1_part_counts(final_l1_grids.size(), 0);
    for (std::size_t j = 0; j < final_l1_grids.size(); ++j) {
      if (final_l1_grids[j]->ReturnProcessorNumber() == MyProcessorNumber) {
        l1_part_counts[j] = final_l1_grids[j]->ReturnNumberOfParticles();
      }
    }
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(MPI_IN_PLACE, l1_part_counts.data(), static_cast<int>(l1_part_counts.size()),
                    MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    }
#endif
    // Sync non-owner L1 counts and fail if splitting dropped or duplicated particles.
    std::int64_t final_l1_parts = 0;
    for (std::size_t j = 0; j < final_l1_grids.size(); ++j) {
      final_l1_parts += l1_part_counts[j];
      if (final_l1_grids[j]->ReturnProcessorNumber() != MyProcessorNumber) {
        final_l1_grids[j]->SetNumberOfParticles(l1_part_counts[j]);
      }
    }
    if (final_l1_parts != initial_l1_parts) {
      ENZO_VFAIL(
          "RepartitionRootGrids: Level-1 particle conservation check failed "
          "(retained {} of {} L1 particles across splits).\n",
          final_l1_parts, initial_l1_parts);
    }
  }

  // Step 7: Replace TopGrid with new_l0[0], fix L1 parents, and free old L0 entries.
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
    enzo::print(
        "RepartitionRootGrids: L1 re-attached={}, splits={}, L0_parts_total={} "
        "(rank0_local={})\n",
        n_attached, n_split, total_l0_parts, local_l0_parts);
  }
  ClearDiskRootGridMetadata();
  return SUCCESS;
}

}  // namespace enzo::io
