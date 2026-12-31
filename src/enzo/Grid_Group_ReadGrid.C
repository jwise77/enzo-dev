/***********************************************************************
/
/  GRID CLASS (READ GRID)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Robert Harkness, July 2002
/  modified2:  Alexei Kritsuk, Jan 2004   a trick for RandomForcing //AK
/  modified3:  Robert Harkness, Jan 2007 for HDF5 memory buffering
/  modified4:  Robert Harkness, April 2008
/  modified5:  Matthew Turk, September 2009 for refactoring and removing IO_TYPE
/  modified6:  Michael Kuhlen, October 2010, HDF5 hierarchy
/  modified7:  Nathan Goldbaum, November 2011, Active Particle Support
/
/  PURPOSE:
/
************************************************************************/

//  Input a grid from file pointer fpt

#include <fcntl.h>
#include <hdf5.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <math.h>
#include <assert.h>
#include <algorithm>
#include <cerrno>
#include <cstring>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#include "h5utilities.h"

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoChemicalRegistry.h"
#include "RepartitionRootGrids.h"
#include "particles/RankParticleStore.h"
#include "ActiveParticle.h"
#include "mctp/RankMCTracerStore.h"

void my_exit(int status);

#ifdef PROTO /* Remove troublesome HDF PROTO declaration. */
#undef PROTO
#endif

// HDF5 function prototypes

// function prototypes

int ReadListOfFloats(FILE *fptr, int N, FLOAT floats[]);
int ReadListOfInts(FILE *fptr, int N, int nums[]);

namespace {

struct DeferredBaryonRead {
  int file_idx = -1;
  std::uint64_t offset = 0;
  std::size_t active_bytes = 0;
  Real *dst_base = nullptr;
  std::uint64_t *zero_mask_ptr = nullptr;
  int field = 0;
  int gs0 = 0, gs1 = 0, gs2 = 0;
  int ge0 = 0, ge1 = 0, ge2 = 0;
  std::size_t row_bytes = 0;
  std::size_t dst_stride_y = 0;
  std::size_t dst_stride_z = 0;
  std::size_t src_stride_y = 0;
  std::size_t src_stride_z = 0;
};

struct DeferredFlatRead {
  int file_idx = -1;
  std::uint64_t offset = 0;
  std::size_t nbytes = 0;
  void *dst = nullptr;
  int validate_ptype_count = 0;
};

struct DeferredReadBatch {
  bool active = false;
  std::vector<std::string> files;
  std::unordered_map<std::string, int> file_map;
  std::vector<std::pair<void *, std::size_t>> zero_slabs;
  std::vector<DeferredBaryonRead> baryons;
  std::vector<DeferredFlatRead> flats;

  // Map a file path to a dense batch index used for fd-window sorting and I/O grouping.
  int get_file_idx(const char *path) {
    auto it = file_map.find(path);
    if (it != file_map.end()) {
      return it->second;
    }
    const int idx = static_cast<int>(files.size());
    files.emplace_back(path);
    file_map.emplace(files.back(), idx);
    return idx;
  }

  // Reset batch state and drop queued read descriptors without freeing caller buffers.
  void clear() {
    active = false;
    files.clear();
    file_map.clear();
    zero_slabs.clear();
    baryons.clear();
    flats.clear();
  }
};

DeferredReadBatch &deferred_read_batch() {
  static DeferredReadBatch batch;
  return batch;
}

// Strict-aliasing-safe, alignment-safe bit-exact all-zero scan (handles FP32 Real
// buffers whose byte offset or length is only 4-byte aligned).
bool buffer_all_zero_bytes(const void *buf, std::size_t nbytes) noexcept {
  const auto *raw = static_cast<const std::uint8_t *>(buf);
  const std::size_t n_u64 = nbytes / sizeof(std::uint64_t);
  std::uint64_t word = 0;
  for (std::size_t u = 0; u < n_u64; ++u) {
    std::memcpy(&word, raw + u * sizeof(std::uint64_t), sizeof(word));
    if (word != 0) {
      return false;
    }
  }
  for (std::size_t b = n_u64 * sizeof(std::uint64_t); b < nbytes; ++b) {
    if (raw[b] != 0) {
      return false;
    }
  }
  return true;
}

}  // namespace

void BeginDeferredGroupReads() noexcept {
  auto &b = deferred_read_batch();
  b.clear();
  b.active = true;
}

// Execute all deferred host baryon and flat particle reads collected since
// BeginDeferredGroupReads() using direct parallel pread() into slab/particle buffers.
//
// Protocol & Rationale:
//   Contiguous HDF5 datasets whose byte length and native datatype match memory layout
//   are read directly by file offset to bypass serialized HDF5 library locking and
//   per-grid open/close overhead during large multi-file restarts.
//
// Algorithm Steps:
//   Step 1: Sort queued baryon and flat descriptors by (file_idx, offset) for locality.
//   Step 2: First-touch zero deferred host baryon slabs in parallel before scatter.
//   Step 3: Iterate over sorted descriptors in bounded file-descriptor windows.
//   Step 4: Read baryon slabs into thread-local staging buffers (recording all-zero
//           fields in ZeroBaryonFieldMask_) and flat particle arrays directly in place.
//   Step 5: Close window fds and report deferred I/O or particle_type failures.
//
// Residency & Threading:
//   Host-only; throws ENZO_FAIL/ENZO_VFAIL after releasing all open descriptors. OpenMP
//   loops run when work >= 64 items and track errors atomically/critically inside parallel.
int FlushDeferredGroupReads() {
  auto &b = deferred_read_batch();
  if (!b.active) {
    return SUCCESS;
  }
  if (b.zero_slabs.empty() && b.baryons.empty() && b.flats.empty()) {
    b.clear();
    return SUCCESS;
  }

  // Step 1: Sort queued baryon and flat reads by (file_idx, byte offset) for locality.
  std::sort(b.baryons.begin(), b.baryons.end(),
            [](const DeferredBaryonRead &a, const DeferredBaryonRead &c) {
              return (a.file_idx != c.file_idx) ? (a.file_idx < c.file_idx) : (a.offset < c.offset);
            });
  std::sort(b.flats.begin(), b.flats.end(),
            [](const DeferredFlatRead &a, const DeferredFlatRead &c) {
              return (a.file_idx != c.file_idx) ? (a.file_idx < c.file_idx) : (a.offset < c.offset);
            });

  int io_err = 0;
  int bad_ptype = 0;
  int bad_ptype_idx = -1;
  const std::size_t nz = b.zero_slabs.size();
  const std::size_t nb = b.baryons.size();
  const std::size_t nf = b.flats.size();

  /* Step 2: Parallel first-touch zeroing of deferred host baryon slabs before pread scatter. */
#ifdef _OPENMP
#pragma omp parallel for if (nz >= 64) schedule(dynamic, 16)
#endif
  for (std::size_t idx = 0; idx < nz; ++idx) {
    if (b.zero_slabs[idx].first != nullptr && b.zero_slabs[idx].second > 0) {
      std::memset(b.zero_slabs[idx].first, 0, b.zero_slabs[idx].second);
    }
  }

  // Step 3: Process sorted reads in bounded file-descriptor windows so restarting checkpoints
  // with >1024 .cpuXXXX files never exhausts process RLIMIT_NOFILE (EMFILE).
  constexpr std::size_t kMaxOpenFds = 256;
  std::size_t b_lo = 0;
  std::size_t fl_lo = 0;
  const std::size_t n_files = b.files.size();
  for (std::size_t f_lo = 0; f_lo < n_files; f_lo += kMaxOpenFds) {
    const std::size_t f_hi = std::min(f_lo + kMaxOpenFds, n_files);
    std::size_t b_hi = b_lo;
    while (b_hi < nb && static_cast<std::size_t>(b.baryons[b_hi].file_idx) < f_hi) {
      ++b_hi;
    }
    std::size_t fl_hi = fl_lo;
    while (fl_hi < nf && static_cast<std::size_t>(b.flats[fl_hi].file_idx) < f_hi) {
      ++fl_hi;
    }
    if (b_lo == b_hi && fl_lo == fl_hi) {
      continue;
    }

    // Open read-only descriptors for this window; roll back already-open fds on failure.
    const std::size_t win_files = f_hi - f_lo;
    std::vector<int> fds(win_files, -1);
    for (std::size_t i = 0; i < win_files; ++i) {
      fds[i] = ::open(b.files[f_lo + i].c_str(), O_RDONLY);
      if (fds[i] < 0) {
        for (std::size_t j = 0; j < i; ++j) {
          if (fds[j] >= 0) {
            ::close(fds[j]);
          }
        }
        const std::string bad_path = b.files[f_lo + i];
        b.clear();
        ENZO_VFAIL("FlushDeferredGroupReads: failed to open {} for parallel pread.\n", bad_path);
      }
    }

    // Step 4: Parallel pread scatter for baryon slabs and direct reads for flat arrays.
    // Thread-local t_buf is reused across datasets to avoid per-field heap churn.
#ifdef _OPENMP
    const std::size_t win_work = (b_hi - b_lo) + (fl_hi - fl_lo);
#pragma omp parallel if (win_work >= 64)
#endif
    {
      std::vector<Real> t_buf;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 32)
#endif
      for (std::size_t idx = b_lo; idx < b_hi; ++idx) {
        if (io_err != 0) {
          continue;
        }
        const DeferredBaryonRead &r = b.baryons[idx];
        const std::size_t nelems = (r.active_bytes + sizeof(Real) - 1) / sizeof(Real);
        if (nelems > t_buf.size()) {
          t_buf.resize(nelems);
        }
        if (!enzo::h5::pread_all(fds[static_cast<std::size_t>(r.file_idx) - f_lo], t_buf.data(),
                                 r.active_bytes, r.offset)) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
          io_err = 1;
          continue;
        }
        // Flag bit-exact zero baryon datasets with a relaxed atomic OR so the first GPU
        // RequireOnDevice issues cuMemsetD8 instead of a host-to-device transfer.
        if (buffer_all_zero_bytes(t_buf.data(), r.active_bytes)) {
          if (r.zero_mask_ptr != nullptr && r.field < 64) {
            __atomic_fetch_or(r.zero_mask_ptr, std::uint64_t(1) << r.field, __ATOMIC_RELAXED);
          }
          continue;
        }
        const Real *src_base = t_buf.data();
        Real *dst_base = r.dst_base;
        for (int kk = r.gs2; kk <= r.ge2; ++kk) {
          const std::size_t dst_z =
              static_cast<std::size_t>(kk) * r.dst_stride_z + static_cast<std::size_t>(r.gs0);
          const std::size_t src_z = static_cast<std::size_t>(kk - r.gs2) * r.src_stride_z;
          for (int jj = r.gs1; jj <= r.ge1; ++jj) {
            const std::size_t dst_off = dst_z + static_cast<std::size_t>(jj) * r.dst_stride_y;
            const std::size_t src_off =
                src_z + static_cast<std::size_t>(jj - r.gs1) * r.src_stride_y;
            std::memcpy(dst_base + dst_off, src_base + src_off, r.row_bytes);
          }
        }
      }

      // Read contiguous flat particle arrays straight into destination host pointers.
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 32)
#endif
      for (std::size_t idx = fl_lo; idx < fl_hi; ++idx) {
        if (io_err != 0) {
          continue;
        }
        const DeferredFlatRead &r = b.flats[idx];
        if (!enzo::h5::pread_all(fds[static_cast<std::size_t>(r.file_idx) - f_lo], r.dst, r.nbytes,
                                 r.offset)) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
          io_err = 1;
          continue;
        }
        // Reject unknown signed particle_type values; capture only the first offender.
        if (r.validate_ptype_count > 0) {
          const int *pt = static_cast<const int *>(r.dst);
          for (int i = 0; i < r.validate_ptype_count; ++i) {
            const int abs_type = enzo::abs(pt[i]);
            if (abs_type < PARTICLE_TYPE_GAS || abs_type > NUM_PARTICLE_TYPES - 1) {
#ifdef _OPENMP
#pragma omp critical(deferred_ptype_err)
#endif
              {
                if (bad_ptype_idx < 0) {
                  bad_ptype_idx = i;
                  bad_ptype = pt[i];
                }
              }
              break;
            }
          }
        }
      }
    }

    // Release all descriptors in this window before advancing or aborting on error.
    for (int fd : fds) {
      if (fd >= 0) {
        ::close(fd);
      }
    }
    b_lo = b_hi;
    fl_lo = fl_hi;
    if (io_err != 0 || bad_ptype_idx >= 0) {
      break;
    }
  }
  b.clear();

  // Step 5: Report deferred I/O or particle-type validation failures after closing fds.
  if (io_err != 0) {
    ENZO_FAIL("FlushDeferredGroupReads: pread failed during parallel HDF5 restart read.\n");
  }
  if (bad_ptype_idx >= 0) {
    ENZO_VFAIL("FlushDeferredGroupReads: particle {} has unknown type {}\n", bad_ptype_idx,
               bad_ptype);
  }
  return SUCCESS;
}

void MHDCTSetupFieldLabels(void);

namespace enzo::io {

namespace {
struct ReadH5FileCache {
  static constexpr std::size_t kMaxOpen = 8;
  bool active = false;
  std::vector<std::pair<std::string, hid_t>> entries;

  // Return a cached read-only HDF5 handle for path; evicts the oldest FIFO entry at
  // kMaxOpen. When caching is inactive, opens a fresh uncached handle via H5Fopen.
  hid_t open_or_get(const char *path) {
    if (!active) {
      return H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
    }
    for (std::size_t i = 0; i < entries.size(); ++i) {
      if (entries[i].first == path) {
        return entries[i].second;
      }
    }
    if (entries.size() >= kMaxOpen) {
      H5Fclose(entries.front().second);
      entries.erase(entries.begin());
    }
    const hid_t fid = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (fid >= 0) {
      entries.emplace_back(path, fid);
    }
    return fid;
  }

  void close_if_uncached(hid_t fid) {
    if (!active && fid >= 0) {
      if (H5Fclose(fid) < 0) {
        ENZO_FAIL("Error in IO");
      }
    }
  }

  // Close every cached HDF5 file handle and clear the table (host-only teardown).
  void close_all() {
    for (auto &kv : entries) {
      if (kv.second >= 0) {
        H5Fclose(kv.second);
      }
    }
    entries.clear();
  }
};

ReadH5FileCache &read_h5_cache() noexcept {
  static ReadH5FileCache cache;
  return cache;
}
}  // namespace

void BeginGroupReadH5Cache() noexcept {
  read_h5_cache().active = true;
}

void EndGroupReadH5Cache() noexcept {
  ReadH5FileCache &c = read_h5_cache();
  c.close_all();
  c.active = false;
}

}  // namespace enzo::io

// Read grid metadata, baryon fields, MHD-CT faces, particles, active particles, and
// optional checkpoint state from the hierarchy file stream and HDF5 data file.
//
// Format & Conventions:
//   HDF5 datasets are written with reversed (Fortran-order) dimensions relative to Enzo's
//   C-order axis numbering; active-only restarts copy active cells into ghost-padded
//   slabs while leaving ghost zones zero until boundary exchange. Floating-point arrays
//   are read in code units matching native Real/Coord memory precision.
//
// Algorithm Steps:
//   Step 1: Parse hierarchy text metadata (when HierarchyFileInputFormat == 1) and adjust
//           ghost-zone dimensions if the checkpoint differs from NumberOfGhostZones.
//   Step 2: Initialize MHD-CT field labels and staggered dimensions when is_mhd_ct holds.
//   Step 3: Open the owning rank's HDF5 grid group, load OldFields/ObservedCost, allocate
//           baryon slabs (reserving pending RT/feedback slots), read or defer baryon
//           datasets, and load staggered MHD-CT MagneticField faces.
//   Step 4: Append missing Dedner Phi/Phi_p or Grav_Potential fields required on restart
//           and compute derived grid geometry via PrepareGridDerivedQuantities().
//   Step 5: Load standard particle arrays (or register /RankParticles source for
//           ParticleIOFormat == 1), deferring contiguous reads when batching is active.
//   Step 6: Load enabled active particles via per-type callbacks and bind grid/level.
//   Step 7: Load Monte Carlo tracer state when MCTracerParams.Enabled is set.
//   Step 8: Read optional extra fields on ReadEverything, then close HDF5 handles.
//
// Residency & MPI:
//   Metadata steps execute on all ranks; HDF5 reads execute only on the owning rank
//   (MyProcessorNumber == ProcessorNumber) into host-resident slabs/particle arrays.
int grid::Group_ReadGrid(FILE *fptr, int GridID, hid_t file_id, char DataFilename[], int ReadText,
                         int ReadData, bool ReadParticlesOnly, int ReadEverything) {
  int i, j, field, size, active_size;
  char name[MAX_LINE_LENGTH];
  char unused_string[MAX_LINE_LENGTH];
  char procfilename[MAX_LINE_LENGTH];
  procfilename[0] = '\0';

  int ActiveDim[MAX_DIMENSION];

  hid_t group_id = -1, dset_id = -1, old_fields = -1, attr_id = -1;

  hsize_t OutDims[MAX_DIMENSION];
  hsize_t FullOutDims[MAX_DIMENSION];
  hsize_t TempIntArray[MAX_DIMENSION];

  herr_t h5_status = 0;
  herr_t h5_error = -1;

  const char *ParticlePositionLabel[] = {"particle_position_x", "particle_position_y",
                                         "particle_position_z"};
  const char *ParticleVelocityLabel[] = {"particle_velocity_x", "particle_velocity_y",
                                         "particle_velocity_z"};
#ifdef WINDS
  const char *ParticleAttributeLabel[] = {
      "creation_time",  "dynamical_time", "metallicity_fraction", "particle_jet_x",
      "particle_jet_y", "particle_jet_z", "typeia_fraction"};
#else
  const char *ParticleAttributeLabel[] = {"creation_time", "dynamical_time", "metallicity_fraction",
                                          "typeia_fraction"};
#endif

  int ReadOnlyActive = TRUE;
  if ((ReadEverything == TRUE) || (ReadGhostZones == TRUE)) {
    ReadOnlyActive = FALSE;
  }

  if (ReadText && HierarchyFileInputFormat == 1) {
    /* Step 1: Read general grid class metadata from ASCII hierarchy file. */

    if (enzo::fscan_param_line(fptr, "GridRank", GridRank) != 1) {
      ENZO_FAIL("Error reading GridRank.");
    }

    /* make sure quantities defined at least for 3d */

    for (int dim = GridRank; dim < 3; dim++) {
      GridDimension[dim] = 1;
      GridStartIndex[dim] = 0;
      GridEndIndex[dim] = 0;
    }

    if (fscanf(fptr, "GridDimension = ") != 0) {
      ENZO_FAIL("Error reading GridDimension(0).");
    }

    if (ReadListOfInts(fptr, GridRank, GridDimension) == FAIL) {
      ENZO_FAIL("Error reading GridDimension(1).");
    }

    if (fscanf(fptr, "GridStartIndex = ") != 0) {
      ENZO_FAIL("Error reading GridStartIndex(0).");
    }

    if (ReadListOfInts(fptr, GridRank, GridStartIndex) == FAIL) {
      ENZO_FAIL("Error reading GridStartIndex.");
    }

    if (fscanf(fptr, "GridEndIndex = ") != 0) {
      ENZO_FAIL("Error reading GridEndIndex(0).");
    }

    if (ReadListOfInts(fptr, GridRank, GridEndIndex) == FAIL) {
      ENZO_FAIL("Error reading GridEndIndex.");
    }

    if (fscanf(fptr, "GridLeftEdge = ") != 0) {
      ENZO_FAIL("Error reading GridLeftEdge(0).");
    }

    if (ReadListOfFloats(fptr, GridRank, GridLeftEdge) == FAIL) {
      ENZO_FAIL("Error reading GridLeftEdge.");
    }

    if (fscanf(fptr, "GridRightEdge = ") != 0) {
      ENZO_FAIL("Error reading GridRightEdge(0).");
    }

    if (ReadListOfFloats(fptr, GridRank, GridRightEdge) == FAIL) {
      ENZO_FAIL("Error reading GridRightEdge.");
    }

    if (enzo::fscan_param_line(fptr, "Time", Time) != 1) {
      ENZO_FAIL("Error reading Time.");
    }
    if (ReadEverything == TRUE && (enzo::fscan_param_line(fptr, "OldTime", OldTime) != 1)) {
      ENZO_FAIL("Error reading OldTime.");
    }

    if (enzo::fscan_param_line(fptr, "SubgridsAreStatic", SubgridsAreStatic) != 1) {
      ENZO_FAIL("Error reading SubgridsAreStatic.");
    }

    /* Read baryon field quantities. */

    if (enzo::fscan_param_line(fptr, "NumberOfBaryonFields", NumberOfBaryonFields) != 1) {
      ENZO_FAIL("Error reading NumberOfBaryonFields.");
    }
    if (NumberOfBaryonFields > 0) {
      if (NumberOfBaryonFields >= MAX_NUMBER_OF_BARYON_FIELDS) {
        enzo::chem::ValidateBaryonFieldCapacity(NumberOfBaryonFields, nullptr, 0,
                                                "grid::Group_ReadGrid");
      }
      if (fscanf(fptr, "FieldType = ") != 0) {
        ENZO_FAIL("Error reading FieldType(0).");
      }

      if (ReadListOfInts(fptr, NumberOfBaryonFields, FieldType) == FAIL) {
        ENZO_FAIL("Error reading FieldType.");
      }

      fgetpos(fptr, &BaryonFileNamePosition);  //AK

      if (enzo::fscan_param_str(fptr, "BaryonFileName", procfilename, MAX_LINE_LENGTH) != 1) {
        ENZO_FAIL("Error reading BaryonFileName.");
      }

      // Read in hydro parameters but set to NULL since these should
      // come from the simulation parameter file.
      enzo::fscan_param_str(fptr, "CourantSafetyNumber", unused_string, MAX_LINE_LENGTH);
      enzo::fscan_param_str(fptr, "PPMFlatteningParameter", unused_string, MAX_LINE_LENGTH);
      enzo::fscan_param_str(fptr, "PPMDiffusionParameter", unused_string, MAX_LINE_LENGTH);
      enzo::fscan_param_str(fptr, "PPMSteepeningParameter", unused_string, MAX_LINE_LENGTH);
    }

    /* 3) Read particle info */

    if (enzo::fscan_param_line(fptr, "NumberOfParticles", NumberOfParticles) != 1) {
      ENZO_FAIL("error reading NumberOfParticles.");
    }

    /* Read in the number of active particles from the next line. If fscanf returns 1, we have a
       dataset from after active particles were added and thus we have a couple of extra lines of
       text that need to be read (currently unused). Otherwise this line lacks active-particle
       metadata, so set NumberOfActiveParticles = 0 manually. */
    if (enzo::fscan_param_line(fptr, "NumberOfActiveParticles", NumberOfActiveParticles) == 1) {
      // read but unused
      if (fgets(unused_string, MAX_LINE_LENGTH, fptr) == NULL ||
          fgets(unused_string, MAX_LINE_LENGTH, fptr) == NULL) {
        ENZO_FAIL("Error reading active particle header lines.");
      }
    } else {
      // manually set number of active particles to zero (for simulations from the pre-AP era)
      NumberOfActiveParticles = 0;
    }

    if ((NumberOfParticles > 0) || (NumberOfActiveParticles > 0)) {
      /* Read particle file name. */

      if (enzo::fscan_param_str(fptr, "ParticleFileName", procfilename, MAX_LINE_LENGTH) != 1) {
        ENZO_FAIL("Error reading ParticleFileName.");
      }
    }

    /* 4) Read gravity info */

    if (SelfGravity) {
      // Don't fail if not there because self-gravity may be turned on during restart. In that
      // case, we set the gravity boundary in Group_ReadDataHierarchy().
      enzo::fscan_param_line(fptr, "GravityBoundaryType", GravityBoundaryType);
    }

    // If HierarchyFile has different Ghostzones (which should be a parameter not a macro ...)
    // (useful in a restart with different hydro/mhd solvers)
    int ghosts = NumberOfGhostZones;
    if (GridStartIndex[0] != ghosts) {
      if (GridID < 2)
        enzo::print(stderr,
                    "Grid_Group_ReadGrid: Adjusting Ghostzones which in the hierarchy file did not "
                    "match the selected HydroMethod.\n");
      for (int dim = 0; dim < GridRank; dim++) {
        GridDimension[dim] = GridEndIndex[dim] - GridStartIndex[dim] + 1 + 2 * ghosts;
        GridStartIndex[dim] = ghosts;
        GridEndIndex[dim] = GridStartIndex[dim] + GridDimension[dim] - 1 - 2 * ghosts;
        if (GridID < 2)
          enzo::print(stderr, "dim: GridStart,GridEnd,GridDim:  {}: {} {} {}\n", dim,
                      GridStartIndex[dim], GridEndIndex[dim], GridDimension[dim]);
      }
    }

  }  // (if (ReadText && HierarchyFileInputFormat == 1) )

  // if HDF5 Hierarchy file, then copy DataFilename (read in
  // Grid::ReadHierarchyInformationHDF5.C) to procfilename
  if (HierarchyFileInputFormat % 2 == 0) {
    enzo::copy_str(procfilename, DataFilename);
  }
  if (!ReadData && procfilename[0] != '\0') {
    enzo::io::SetPendingRootGridFilename(procfilename);
  }

  enzo::format_to_buf(name, MAX_LINE_LENGTH - 1, "/Grid{:08d}", GridID);

  if (enzo::hydro::is_mhd_ct(HydroMethod)) {
    // Step 2: Set up staggered labels and dimensions for MHD-CT.
    MHDCTSetupFieldLabels();
    this->MHD_SetupDims();
  }

  // Step 3: Read owned baryon fields, OldFields, ObservedCost, and MHD-CT faces from HDF5.
  if (NumberOfBaryonFields > 0 && ReadData && !ReadParticlesOnly &&
      (MyProcessorNumber == ProcessorNumber)) {
#ifndef SINGLE_HDF5_OPEN_ON_INPUT
    file_id = enzo::io::read_h5_cache().open_or_get(procfilename);
    if (file_id == h5_error)
      ENZO_VFAIL("Error opening {}", procfilename)
#endif

    group_id = H5Gopen(file_id, name);
    if (group_id == h5_error)
      ENZO_VFAIL("Error opening group {}", name)

    /* fill in ActiveDim for dims up to 3d */

    for (int dim = 0; dim < 3; dim++)
      ActiveDim[dim] = GridEndIndex[dim] - GridStartIndex[dim] + 1;

    /* check dimensions of HDF file against this grid
       (note: we don't bother to check the coordinate arrays)  */

    size = 1;
    active_size = 1;

    for (int dim = 0; dim < GridRank; dim++) {
      size *= GridDimension[dim];
      active_size *= ActiveDim[dim];
    }

    //  CAUTION - are the coordinates reversed?

    for (int dim = 0; dim < GridRank; dim++) {
      OutDims[GridRank - dim - 1] = ActiveDim[dim];
      FullOutDims[GridRank - dim - 1] = GridDimension[dim];
    }

    /* reuse temporary active-zone read buffer across grids */

    thread_local std::vector<Real> active_read_buf;
    if (static_cast<std::size_t>(active_size) > active_read_buf.size()) {
      active_read_buf.resize(static_cast<std::size_t>(active_size));
    }
    Real *temp = active_read_buf.data();

    if (ReadEverything == TRUE) {
      old_fields = H5Gopen(group_id, "OldFields");
      if (old_fields == h5_error)
        ENZO_FAIL("Error opening OldFields group");
      FLOAT dtFixedCopy;
      readAttribute(old_fields, enzo::hdf5_mem_type<Coord>(), "Time", &this->Time, TRUE);
      readAttribute(old_fields, enzo::hdf5_mem_type<Coord>(), "OldTime", &this->OldTime, TRUE);
      readAttribute(old_fields, enzo::hdf5_mem_type<Coord>(), "dtFixed", &dtFixedCopy, TRUE);
      this->dtFixed = dtFixedCopy;
    }

    /* Read observed cost */

    H5E_BEGIN_TRY {
      attr_id = H5Aopen_name(group_id, "ObservedCost");
    }
    H5E_END_TRY
    if (attr_id != h5_error) {
      H5Aclose(attr_id);
      readAttribute(group_id, enzo::hdf5_mem_type<Real>(), "ObservedCost", this->ObservedCost,
                    TRUE);
    } else {
      for (i = 0; i < MAX_COMPUTE_TIMERS; i++)
        this->ObservedCost[i] = FLOAT_UNDEFINED;
    }

    /* loop over fields, reading each one; pre-reserve capacity for pending
       restart RT/feedback, MHD Phi, and GravPotential fields so AddFields and
       RadiativeTransferInitialize avoid reallocating and invalidating queued
       deferred baryon slab pointers. */
    const int extra_rt_fields =
        enzo::rt::ComputePendingRestartFields(FieldType, NumberOfBaryonFields);
    const int extra_mhd_fields =
        (HydroMethod == MHD_RK) ? (1 + (UsePoissonDivergenceCleaning ? 1 : 0)) : 0;
    const int extra_grav_fields = (WritePotential || ComputePotential) ? 1 : 0;
    int cap_fields = NumberOfBaryonFields + extra_rt_fields + extra_mhd_fields + extra_grav_fields;
    if (cap_fields > MAX_NUMBER_OF_BARYON_FIELDS) {
      cap_fields = MAX_NUMBER_OF_BARYON_FIELDS;
    }
    auto &def_batch = deferred_read_batch();
    const bool defer_zero_slab =
        (def_batch.active && ReadOnlyActive == TRUE && GridRank == 3 && active_size > 0);
    this->AllocateBaryonSlab(NumberOfBaryonFields, size, !defer_zero_slab, cap_fields);
    bool slab_zero_pending = false;
    std::size_t zero_slab_idx = 0;
    if (defer_zero_slab && BaryonSlab_ != NULL && BaryonSlabBytes_ > 0) {
      zero_slab_idx = def_batch.zero_slabs.size();
      def_batch.zero_slabs.emplace_back(static_cast<void *>(BaryonSlab_), BaryonSlabBytes_);
      slab_zero_pending = true;
    }
    if (ReadOnlyActive == FALSE) {
      this->AllocateOldBaryonSlab(NumberOfBaryonFields, size, true);
    }

    // Skip obsolete RT fields during active-only restarts when disabled, marking their
    // slab slots zero so downstream GPU syncs skip host-to-device uploads.
    const bool check_obsolete_rt =
        (ReadOnlyActive == TRUE) &&
        (RadiativeTransfer || RadiativeTransferFLD || StarParticleFeedback);
    auto is_obsolete_rt_field = [&]([[maybe_unused]] int ft) noexcept -> bool {
      if (!check_obsolete_rt) {
        return false;
      }
#ifdef TRANSFER
      if (ft == gammaHeI || ft == gammaHeII) {
        return true;
      }
      if (RadiativeTransferHydrogenOnly == TRUE && (ft == kphHeI || ft == kphHeII)) {
        return true;
      }
      if (RadiativeTransferOutputRaySegments == FALSE && ft == RaySegments) {
        return true;
      }
      if (!enzo::rt::NeedsHMRadiationField() && ft == kphHM) {
        return true;
      }
      if (!enzo::rt::NeedsH2IIRadiationField() && ft == kdissH2II) {
        return true;
      }
#endif
      return false;
    };

    // Precompute row width and 3D strides for scattering contiguous disk active zones
    // into ghost-padded BaryonField slabs.
    const int nx_act = GridEndIndex[0] - GridStartIndex[0] + 1;
    const std::size_t row_bytes = static_cast<std::size_t>(nx_act) * sizeof(Real);
    const std::size_t dst_stride_y = static_cast<std::size_t>(GridDimension[0]);
    const std::size_t dst_stride_z = dst_stride_y * static_cast<std::size_t>(GridDimension[1]);
    const std::size_t src_stride_y = static_cast<std::size_t>(ActiveDim[0]);
    const std::size_t src_stride_z = src_stride_y * static_cast<std::size_t>(ActiveDim[1]);
    const std::size_t active_bytes = static_cast<std::size_t>(active_size) * sizeof(Real);

    const bool use_deferred_bary =
        (def_batch.active && ReadOnlyActive == TRUE && GridRank == 3 && active_bytes > 0);
    const int def_fidx = use_deferred_bary ? def_batch.get_file_idx(procfilename) : -1;

    for (field = 0; field < NumberOfBaryonFields; field++) {
      if (ReadOnlyActive == TRUE) {
        if (is_obsolete_rt_field(FieldType[field])) {
          if (field < 64 && BaryonSlab_ != NULL && IsSlabOwnedBaryonPtr(BaryonField[field])) {
            ZeroBaryonFieldMask_ |= (std::uint64_t(1) << field);
          }
          continue;
        }
        // Enqueue contiguous HDF5 datasets for parallel pread scatter during flush.
        if (use_deferred_bary) {
          std::uint64_t dset_off = 0;
          if (enzo::h5::try_query_contiguous_dataset(group_id, DataLabel[field],
                                                     enzo::hdf5_mem_type<Real>(), active_bytes,
                                                     dset_off)) {
            DeferredBaryonRead dr{};
            dr.file_idx = def_fidx;
            dr.offset = dset_off;
            dr.active_bytes = active_bytes;
            dr.dst_base = BaryonField[field];
            dr.zero_mask_ptr =
                (field < 64 && BaryonSlab_ != NULL && IsSlabOwnedBaryonPtr(BaryonField[field]))
                    ? &ZeroBaryonFieldMask_
                    : nullptr;
            dr.field = field;
            dr.gs0 = GridStartIndex[0];
            dr.gs1 = GridStartIndex[1];
            dr.gs2 = GridStartIndex[2];
            dr.ge0 = GridEndIndex[0];
            dr.ge1 = GridEndIndex[1];
            dr.ge2 = GridEndIndex[2];
            dr.row_bytes = row_bytes;
            dr.dst_stride_y = dst_stride_y;
            dr.dst_stride_z = dst_stride_z;
            dr.src_stride_y = src_stride_y;
            dr.src_stride_z = src_stride_z;
            def_batch.baryons.push_back(dr);
            continue;
          }
        }
        // Synchronous HDF5 fallback must clear any pending deferred slab zero before write.
        if (slab_zero_pending) {
          std::memset(BaryonSlab_, 0, BaryonSlabBytes_);
          def_batch.zero_slabs[zero_slab_idx].first = nullptr;
          def_batch.zero_slabs[zero_slab_idx].second = 0;
          slab_zero_pending = false;
        }
        this->read_dataset(GridRank, OutDims, DataLabel[field], group_id,
                           enzo::hdf5_mem_type<Real>(), (void *)temp, FALSE, NULL, NULL);
        /* Fast bit-exact all-zero scan on L1-hot temp buffer: skips copying zeros into
           already-zeroed BaryonField[field] and records field in ZeroBaryonFieldMask_ so
           first GPU RequireOnDevice uses cuMemsetD8 instead of PCIe H2D. */
        if (buffer_all_zero_bytes(temp, active_bytes)) {
          if (field < 64 && BaryonSlab_ != NULL && IsSlabOwnedBaryonPtr(BaryonField[field])) {
            ZeroBaryonFieldMask_ |= (std::uint64_t(1) << field);
          }
          continue;
        }
        Real *dst_base = BaryonField[field];
        for (int kk = GridStartIndex[2]; kk <= GridEndIndex[2]; kk++) {
          const std::size_t dst_z = static_cast<std::size_t>(kk) * dst_stride_z +
                                    static_cast<std::size_t>(GridStartIndex[0]);
          const std::size_t src_z = static_cast<std::size_t>(kk - GridStartIndex[2]) * src_stride_z;
          for (int jj = GridStartIndex[1]; jj <= GridEndIndex[1]; jj++) {
            const std::size_t dst_off = dst_z + static_cast<std::size_t>(jj) * dst_stride_y;
            const std::size_t src_off =
                src_z + static_cast<std::size_t>(jj - GridStartIndex[1]) * src_stride_y;
            std::memcpy(dst_base + dst_off, temp + src_off, row_bytes);
          }
        }
      } else {
        this->read_dataset(GridRank, FullOutDims, DataLabel[field], group_id,
                           enzo::hdf5_mem_type<Real>(), BaryonField[field], FALSE, NULL, NULL);

        if (ReadEverything == TRUE)
          this->read_dataset(GridRank, FullOutDims, DataLabel[field], old_fields,
                             enzo::hdf5_mem_type<Real>(), OldBaryonField[field], FALSE, NULL, NULL);
      }

    }  // end: loop over fields

    if (enzo::hydro::is_mhd_ct(HydroMethod)) {
      //
      // Define some local variables for MHD.
      //
      if (MyProcessorNumber == ProcessorNumber) {
        int MHDActive[3];
        hsize_t MHDOutDims[3];
        int BiggieSize = (GridDimension[0] + 1) * (GridDimension[1] + 1) * (GridDimension[2] + 1);
        Real *MHDtmp = new Real[BiggieSize];

        this->AllocateMHDSlab(true);

        auto dataset_matches_dims = [](hid_t grp, const char *dname, int rank,
                                       const hsize_t *expected) -> bool {
          if (H5Lexists(grp, dname, H5P_DEFAULT) <= 0) {
            return false;
          }
          hid_t did = H5Dopen(grp, dname);
          if (did < 0) {
            return false;
          }
          hid_t sid = H5Dget_space(did);
          bool ok = false;
          if (sid >= 0) {
            const int nd = H5Sget_simple_extent_ndims(sid);
            if (nd == rank) {
              hsize_t actual[MAX_DIMENSION] = {0, 0, 0};
              if (H5Sget_simple_extent_dims(sid, actual, NULL) == rank) {
                ok = true;
                for (int d = 0; d < rank; ++d) {
                  if (actual[d] != expected[d]) {
                    ok = false;
                    break;
                  }
                }
              }
            }
            H5Sclose(sid);
          }
          H5Dclose(did);
          return ok;
        };

        //
        // Read Magnetic Field (full ghost-inclusive slab on checkpoints when present).
        //
        bool read_full_mhd = false;
        for (field = 0; field < 3; field++) {
          if (MagneticField[field] == NULL) {
            ENZO_FAIL("ReadGridHDF5: Not enough memory! Lost it on the MagneticField read.");
          }

          hsize_t FullMHDOutDims[3] = {0, 0, 0};
          for (int dim = 0; dim < GridRank; dim++) {
            FullMHDOutDims[GridRank - dim - 1] = MagneticDims[field][dim];
          }
          if (ReadEverything == TRUE &&
              dataset_matches_dims(group_id, MHDLabel[field], GridRank, FullMHDOutDims)) {
            this->read_dataset(GridRank, FullMHDOutDims, MHDLabel[field], group_id,
                               enzo::hdf5_mem_type<Real>(), (void *)MagneticField[field], FALSE,
                               NULL, NULL);
            read_full_mhd = true;
          } else {
            for (int dim = 0; dim < 3; dim++)
              MHDActive[dim] = MHDEndIndex[field][dim] - MHDStartIndex[field][dim] + 1;

            for (int dim = 0; dim < GridRank; dim++)
              MHDOutDims[GridRank - dim - 1] = MHDActive[dim];

            this->read_dataset(GridRank, MHDOutDims, MHDLabel[field], group_id,
                               enzo::hdf5_mem_type<Real>(), (void *)MHDtmp, TRUE,
                               MagneticField[field], MHDActive, MHDStartIndex[field],
                               MHDEndIndex[field], MagneticDims[field]);
          }
        }  // End Read Magnetic Field

        // Restore OldMagneticField, ElectricField, and AvgElectricField on full checkpoints.
        if (ReadEverything == TRUE) {
          if (H5Lexists(old_fields, MHDLabel[0], H5P_DEFAULT) > 0) {
            this->EnsureOldMHDSlab();
            for (field = 0; field < 3; field++) {
              hsize_t FullMHDOutDims[3] = {0, 0, 0};
              for (int dim = 0; dim < GridRank; dim++) {
                FullMHDOutDims[GridRank - dim - 1] = MagneticDims[field][dim];
              }
              if (OldMagneticField[field] != NULL &&
                  dataset_matches_dims(old_fields, MHDLabel[field], GridRank, FullMHDOutDims)) {
                this->read_dataset(GridRank, FullMHDOutDims, MHDLabel[field], old_fields,
                                   enzo::hdf5_mem_type<Real>(), (void *)OldMagneticField[field],
                                   FALSE, NULL, NULL);
              }
            }
          }
          for (field = 0; field < 3; field++) {
            hsize_t FullElecOutDims[3] = {0, 0, 0};
            for (int dim = 0; dim < GridRank; dim++) {
              FullElecOutDims[GridRank - dim - 1] = ElectricDims[field][dim];
            }
            if (ElectricField[field] != NULL &&
                dataset_matches_dims(group_id, MHDeLabel[field], GridRank, FullElecOutDims)) {
              this->read_dataset(GridRank, FullElecOutDims, MHDeLabel[field], group_id,
                                 enzo::hdf5_mem_type<Real>(), (void *)ElectricField[field], FALSE,
                                 NULL, NULL);
            }
            char avg_name[30];
            enzo::format_to_buf(avg_name, "AvgElec{}", field);
            if (AvgElectricField[field] != NULL &&
                dataset_matches_dims(group_id, avg_name, GridRank, FullElecOutDims)) {
              this->read_dataset(GridRank, FullElecOutDims, avg_name, group_id,
                                 enzo::hdf5_mem_type<Real>(), (void *)AvgElectricField[field],
                                 FALSE, NULL, NULL);
            }
          }
        }

        // Re-center BaryonField[B1..3] from active faces on standard restarts; preserve
        // exact checkpoint BaryonField (including ghost zones) when full MHD faces were read.
        if (!read_full_mhd) {
          if (this->CenterMagneticField() == FAIL)
            ENZO_FAIL("error with CenterMagneticField , second call.");
        }

        delete[] MHDtmp;

      }  // processor
    }

    if (ReadEverything == TRUE) {
      h5_status = H5Gclose(old_fields);
      if (h5_status == h5_error) {
        ENZO_FAIL("Error closing OldFields group");
      }
    }

  }  // end:   if (NumberOfBaryonFields > 0 && ReadData &&
  //      (MyProcessorNumber == ProcessorNumber)) {

  // Step 4: Add Dedner Phi/Phi_p or Grav_Potential fields missing from older restarts.
  auto flush_deferred_before_realloc = [&]() {
    auto &def_batch = deferred_read_batch();
    if (def_batch.active && BaryonSlab_ != NULL &&
        NumberOfBaryonFields >= BaryonSlabCapacityFields_) {
      FlushDeferredGroupReads();
      BeginDeferredGroupReads();
    }
  };
  if (HydroMethod ==
      MHD_RK) {  // This is the MHD with Dedner divergence cleaning that needs an extra field

    /* If restarting from another solver's output without PhiField, create and zero it here. */
    int PhiNum;
    if ((PhiNum = FindField(PhiField, FieldType, NumberOfBaryonFields)) < 0) {
      enzo::print(stderr, "Starting with Dedner MHD method with no Phi field. \n");
      enzo::print(stderr, "Adding it in Grid_Group_ReadGrid.C \n");
      const char *PhiName = "Phi";
      PhiNum = NumberOfBaryonFields;
      int PhiToAdd = PhiField;
      flush_deferred_before_realloc();
      this->AddFields(&PhiToAdd, 1);
      DataLabel[PhiNum] = PhiName;
    }

    /* If restarting without Phi_pField when Poisson divergence cleaning is enabled, create and
       zero it here. */
    if (UsePoissonDivergenceCleaning) {
      int Phi_pNum;
      if ((Phi_pNum = FindField(Phi_pField, FieldType, NumberOfBaryonFields)) < 0) {
        enzo::print(stderr, "Want to use divergence cleaning with no Phi_p field. \n");
        enzo::print(stderr, "Adding it in Grid_Group_ReadGrid.C \n");
        const char *Phi_pName = "Phi_p";
        Phi_pNum = NumberOfBaryonFields;
        int Phi_pToAdd = Phi_pField;
        flush_deferred_before_realloc();
        this->AddFields(&Phi_pToAdd, 1);
        DataLabel[Phi_pNum] = Phi_pName;
      }
    }
  } /* if HydroMethod == MHD */

  /* Check if potential field needs to be added because ComputePotential was
     turned on in after restart */

  if (WritePotential || ComputePotential) {
    int GravNum = FindField(GravPotential, FieldType, NumberOfBaryonFields);
    if (GravNum < 0) {
      const char *GPotName = "Grav_Potential";
      int GravToAdd = GravPotential;
      GravNum = NumberOfBaryonFields;
      flush_deferred_before_realloc();
      this->AddFields(&GravToAdd, 1);
      if (DataLabel[GravNum] == NULL) {
        if (debug)
          enzo::print(stdout, "Adding Grav_Potential field.\n");
        DataLabel[GravNum] = GPotName;
      }
    }
  }

  /* Compute Flux quantities */

  this->PrepareGridDerivedQuantities();

  // Step 5: Read standard particle datasets (or record /RankParticles deferred source).
  if (NumberOfParticles > 0 && ReadData && (MyProcessorNumber == ProcessorNumber)) {
    /* Open file if not already done (note: particle name must = grid name). */

    if (group_id < 0) {
#ifndef SINGLE_HDF5_OPEN_ON_INPUT
      file_id = enzo::io::read_h5_cache().open_or_get(procfilename);
      if (file_id == h5_error)
        ENZO_VFAIL("Error opening file {}", name)
#endif

      group_id = H5Gopen(file_id, name);
      if (group_id == h5_error)
        ENZO_VFAIL("Error opening group {}", name)

    }  // end: if (group_id < 0)

    hid_t pmass_probe = h5_error;
    H5E_BEGIN_TRY {
      pmass_probe = H5Dopen(group_id, "particle_mass");
    }
    H5E_END_TRY

    if (pmass_probe == h5_error) {
      // ParticleIOFormat == 1 dump: particle channels live in /RankParticles of procfilename.
      enzo::particles::RankParticleStore::instance().remember_grid_input_source(this, GridID,
                                                                                procfilename);
    } else {
      H5Dclose(pmass_probe);

      /* Allocate room for particles. */

      this->AllocateNewParticles(NumberOfParticles);

      TempIntArray[0] = NumberOfParticles;

      auto &def_pbatch = deferred_read_batch();
      const bool use_deferred_part = def_pbatch.active;
      const int def_pfidx = use_deferred_part ? def_pbatch.get_file_idx(procfilename) : -1;
      auto read_or_defer_part = [&](const char *dname, hid_t mtype, void *dst,
                                    std::size_t elem_sz) {
        const std::size_t nbytes = static_cast<std::size_t>(NumberOfParticles) * elem_sz;
        std::uint64_t off = 0;
        if (use_deferred_part &&
            enzo::h5::try_query_contiguous_dataset(group_id, dname, mtype, nbytes, off)) {
          def_pbatch.flats.push_back(DeferredFlatRead{def_pfidx, off, nbytes, dst, 0});
          return;
        }
        this->read_dataset(1, TempIntArray, dname, group_id, mtype, dst, FALSE);
      };

      /* Read ParticlePosition. */

      for (int dim = 0; dim < GridRank; dim++) {
        read_or_defer_part(ParticlePositionLabel[dim], enzo::hdf5_mem_type<Coord>(),
                           (void *)ParticlePosition[dim], sizeof(Coord));
      }

      /* Read ParticleVelocity. */

      for (int dim = 0; dim < GridRank; dim++) {
        read_or_defer_part(ParticleVelocityLabel[dim], enzo::hdf5_mem_type<Real>(),
                           (void *)ParticleVelocity[dim], sizeof(Real));
      }

      read_or_defer_part("particle_mass", enzo::hdf5_mem_type<Real>(), (void *)ParticleMass,
                         sizeof(Real));

      /* Read ParticleNumber into temporary buffer and Copy to ParticleNumber. */

      read_or_defer_part("particle_index", enzo::hdf5_mem_type<PINT>(), (void *)ParticleNumber,
                         sizeof(PINT));

      // Read ParticleType if present

      H5E_BEGIN_TRY {
        dset_id = H5Dopen(group_id, "particle_type");
      }
      H5E_END_TRY

      if (ParticleTypeInFile == TRUE && dset_id != h5_error) {
        bool deferred_pt = false;
        if (use_deferred_part) {
          const std::size_t pt_bytes = static_cast<std::size_t>(NumberOfParticles) * sizeof(int);
          const haddr_t off = H5Dget_offset(dset_id);
          if (off != HADDR_UNDEF &&
              H5Dget_storage_size(dset_id) == static_cast<hsize_t>(pt_bytes)) {
            const hid_t dt = H5Dget_type(dset_id);
            if (dt >= 0) {
              if (H5Tequal(dt, enzo::hdf5_mem_type<int>()) > 0) {
                def_pbatch.flats.push_back(
                    DeferredFlatRead{def_pfidx, static_cast<std::uint64_t>(off), pt_bytes,
                                     (void *)ParticleType, NumberOfParticles});
                deferred_pt = true;
              }
              H5Tclose(dt);
            }
          }
        }
        // Synchronous fallback when dataset is non-contiguous or batching is inactive;
        // validates signed particle_type magnitudes against known particle type range.
        if (!deferred_pt) {
          if (H5Dread(dset_id, enzo::hdf5_mem_type<int>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                      (void *)ParticleType) == h5_error) {
            ENZO_FAIL("Error reading particle_type");
          }
          int abs_type;
          for (i = 0; i < NumberOfParticles; i++) {
            abs_type = enzo::abs(ParticleType[i]);
            if (abs_type < PARTICLE_TYPE_GAS || abs_type > NUM_PARTICLE_TYPES - 1) {
              ENZO_VFAIL("file: {}: particle {} has unknown type {}\n", name, i, ParticleType[i])
            }
          }
        }
        H5Dclose(dset_id);

      } else {
        if (dset_id != h5_error) {
          H5Dclose(dset_id);
        }
        /* Otherwise create the type. */

        for (i = 0; i < NumberOfParticles; i++)
          ParticleType[i] = ReturnParticleType(i);
      }

      /* Read ParticleAttributes. */
      if (AddParticleAttributes) {
        for (j = 0; j < NumberOfParticleAttributes; j++) {
          if (ParticleAttribute[j] == NULL)
            ParticleAttribute[j] = new Real[NumberOfParticles];
          for (i = 0; i < NumberOfParticles; i++)
            ParticleAttribute[j][i] = 0;
        }
      } else {
        for (j = 0; j < NumberOfParticleAttributes; j++) {
          H5E_BEGIN_TRY {
            dset_id = H5Dopen(group_id, ParticleAttributeLabel[j]);
          }
          H5E_END_TRY;

          // Defer contiguous native-Real attributes into the batch; otherwise H5Dread.
          if (dset_id != h5_error) {
            bool deferred_attr = false;
            if (use_deferred_part) {
              const std::size_t abytes = static_cast<std::size_t>(NumberOfParticles) * sizeof(Real);
              const haddr_t off = H5Dget_offset(dset_id);
              if (off != HADDR_UNDEF &&
                  H5Dget_storage_size(dset_id) == static_cast<hsize_t>(abytes)) {
                const hid_t dt = H5Dget_type(dset_id);
                if (dt >= 0) {
                  if (H5Tequal(dt, enzo::hdf5_mem_type<Real>()) > 0) {
                    def_pbatch.flats.push_back(
                        DeferredFlatRead{def_pfidx, static_cast<std::uint64_t>(off), abytes,
                                         (void *)ParticleAttribute[j], 0});
                    deferred_attr = true;
                  }
                  H5Tclose(dt);
                }
              }
            }
            if (!deferred_attr) {
              if (H5Dread(dset_id, enzo::hdf5_mem_type<Real>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                          (void *)ParticleAttribute[j]) == h5_error) {
                ENZO_VFAIL("Error reading {}", ParticleAttributeLabel[j]);
              }
            }
            H5Dclose(dset_id);
          } else {
            if (ParticleAttribute[j] == NULL)
              ParticleAttribute[j] = new Real[NumberOfParticles];
            for (i = 0; i < NumberOfParticles; i++)
              ParticleAttribute[j][i] = 0;
          }
        }
      }  // ENDELSE add particle attributes
    }

  }  // end: if (NumberOfParticles > 0) && ReadData && (MyProcessorNumber == ProcessorNumber)

  // Step 6: Read enabled active particle types and assign grid pointer/level.
  if (NumberOfActiveParticles > 0 && ReadData && (MyProcessorNumber == ProcessorNumber)) {
    /* Open file if not already done (note: particle name must = grid name). */

    if (group_id < 0) {
#ifndef SINGLE_HDF5_OPEN_ON_INPUT
      file_id = enzo::io::read_h5_cache().open_or_get(procfilename);
      if (file_id == h5_error)
        ENZO_VFAIL("Error opening file {}", name)
#endif

      group_id = H5Gopen(file_id, name);
      if (group_id == h5_error)
        ENZO_VFAIL("Error opening group {}", name)
    }

    /* Open the active particles group */

    hid_t ActiveParticleGroupID = H5Gopen(group_id, "Active Particles");
    if (ActiveParticleGroupID == h5_error) {
      ENZO_FAIL("Error opening Active Particles group");
    }

    /* Loop over enabled active particle types */

    int offset = 0;

    for (i = 0; i < EnabledActiveParticlesCount; i++) {
      /* Instantiate an active particle helper of this type
         This class contains the function that allows us to read from disk */

      ActiveParticleType_info *ActiveParticleTypeToEvaluate = EnabledActiveParticles[i];

      ActiveParticleTypeToEvaluate->ReadParticles(this->ActiveParticles, offset,
                                                  ActiveParticleTypeToEvaluate->particle_name,
                                                  ActiveParticleGroupID);

    }  // end: for EnabledActiveParticlesCount

    h5_status = H5Gclose(ActiveParticleGroupID);
    if (h5_status == h5_error) {
      ENZO_FAIL("Error closing Active Particles group");
    }

    /* Assign the active particle buffer to this grid. */

    Real dx = (GridRightEdge[0] - GridLeftEdge[0]) / (GridEndIndex[0] - GridStartIndex[0] + 1);
    int level = enzo::nint(logf(TopGridDx[0] / dx) / logf(RefineBy));

    for (i = 0; i < NumberOfActiveParticles; i++) {
      this->ActiveParticles[i]->AssignCurrentGrid(this);  // this->ID not defined yet
      this->ActiveParticles[i]->SetLevel(level);
    }

  }  // end: if (NumberOfActiveParticles > 0) && ReadData && (MyProcessorNumber == ProcessorNumber)

  // Step 7: Read Monte Carlo tracer particles attached to this grid group.
  if (MCTracerParams.Enabled && ReadData && !ReadParticlesOnly &&
      (MyProcessorNumber == ProcessorNumber)) {
    if (enzo::mctp::RankMCTracerStore::instance().read_grid_hdf5(
            this, GridID, static_cast<std::int64_t>(group_id), procfilename, ReadData != FALSE) ==
        FAIL) {
      ENZO_FAIL("Error reading Monte Carlo tracer particles in grid::Group_ReadGrid.\n");
    }
  }

  /* Step 8: Read optional extra fields on full checkpoints, then close HDF5 handles. */

  if ((MyProcessorNumber == ProcessorNumber) && ReadData && (group_id >= 0)) {
    if (ReadEverything == TRUE)
      this->ReadExtraFields(group_id);
    h5_status = H5Gclose(group_id);
    if (h5_status == h5_error) {
      ENZO_FAIL("Error in IO");
    }

#ifndef SINGLE_HDF5_OPEN_ON_INPUT
    enzo::io::read_h5_cache().close_if_uncached(file_id);
#endif
  }

  return SUCCESS;
}

// Open, read, and close HDF5 dataset `name` inside `group` into host buffer `read_to`
// using native datatype `data_type`. When `copy_back_active == TRUE`, scatters the
// packed `active_dims` sub-volume row-by-row into `copy_to` across
// `[grid_start_index, grid_end_index]` using `data_dims` strides (defaulting to grid dims).
int grid::read_dataset([[maybe_unused]] int ndims, [[maybe_unused]] hsize_t *dims, const char *name,
                       hid_t group, hid_t data_type, void *read_to, int copy_back_active,
                       Real *copy_to, int *active_dims, int *grid_start_index, int *grid_end_index,
                       int *data_dims) {
  hid_t dset_id;
  herr_t h5_error = -1;
  int j, k;
  /* get data into temporary array */

  dset_id = H5Dopen(group, name);
  if (dset_id == h5_error)
    ENZO_VFAIL("Error opening {}", name)

  herr_t h5_status = H5Dread(dset_id, data_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)read_to);
  if (h5_status == h5_error)
    ENZO_VFAIL("Error reading {}", name)

  h5_status = H5Dclose(dset_id);
  if (h5_status == h5_error)
    ENZO_VFAIL("Error closing {}", name)

  if (copy_back_active == TRUE) {
    /* copy active region into whole grid row-by-row */

    if (grid_start_index == NULL) {
      grid_start_index = GridStartIndex;
    }
    if (grid_end_index == NULL) {
      grid_end_index = GridEndIndex;
    }
    if (data_dims == NULL) {
      data_dims = GridDimension;
    }

    const int nx_act = grid_end_index[0] - grid_start_index[0] + 1;
    const std::size_t row_bytes = static_cast<std::size_t>(nx_act) * sizeof(Real);
    const std::size_t dst_stride_y = static_cast<std::size_t>(data_dims[0]);
    const std::size_t dst_stride_z = dst_stride_y * static_cast<std::size_t>(data_dims[1]);
    const std::size_t src_stride_y = static_cast<std::size_t>(active_dims[0]);
    const std::size_t src_stride_z = src_stride_y * static_cast<std::size_t>(active_dims[1]);
    const Real *src_base = static_cast<const Real *>(read_to);
    for (k = grid_start_index[2]; k <= grid_end_index[2]; k++) {
      const std::size_t dst_z = static_cast<std::size_t>(k) * dst_stride_z +
                                static_cast<std::size_t>(grid_start_index[0]);
      const std::size_t src_z = static_cast<std::size_t>(k - grid_start_index[2]) * src_stride_z;
      for (j = grid_start_index[1]; j <= grid_end_index[1]; j++) {
        std::memcpy(
            copy_to + dst_z + static_cast<std::size_t>(j) * dst_stride_y,
            src_base + src_z + static_cast<std::size_t>(j - grid_start_index[1]) * src_stride_y,
            row_bytes);
      }
    }
  }
  return SUCCESS;
}

// Read NumberOfSubgrids, SubgridFluxStorage[], and optional BoundaryFluxes from the
// "Fluxes" subgroup under HDF5 group `grid_node` into newly allocated host flux structs.
// Precondition: caller holds host-side ownership of this grid and an open `grid_node`.
int grid::ReadAllFluxes(hid_t grid_node) {
  /* We get the attribute describing to us the number of subgrids. */

  int i;
  hid_t flux_group, subgrid_group;
  hid_t h5_error = -1;
  char name[255];

  readAttribute(grid_node, enzo::hdf5_mem_type<int>(), "NumberOfSubgrids",
                (void *)&this->NumberOfSubgrids, 1);

  /* Now for every subgrid, we read a flux group, and all of its associated
     baryon fields. */

  //fprintf(stderr, "Received NumberOfSubgrids = %" ISYM"\n", this->NumberOfSubgrids);

  this->SubgridFluxStorage = new fluxes *[this->NumberOfSubgrids];

  flux_group = H5Gopen(grid_node, "Fluxes");
  if (flux_group == h5_error)
    ENZO_FAIL("Can't open Fluxes group");

  for (i = 0; i < this->NumberOfSubgrids; i++) {
    enzo::format_to_buf(name, 254, "Subgrid{:08d}", i);
    subgrid_group = H5Gopen(flux_group, name);
    if (subgrid_group == h5_error)
      ENZO_VFAIL("IO Problem opening {}", name)

    this->SubgridFluxStorage[i] = new fluxes;
    this->ReadFluxGroup(subgrid_group, this->SubgridFluxStorage[i]);
    H5Gclose(subgrid_group);
  }
  H5E_BEGIN_TRY {
    subgrid_group = H5Gopen(flux_group, "BoundaryFluxes");
  }
  H5E_END_TRY
  if (subgrid_group != h5_error) {
    this->BoundaryFluxes = new fluxes;
    this->ReadFluxGroup(subgrid_group, this->BoundaryFluxes);
    H5Gclose(subgrid_group);
  }
  H5Gclose(flux_group);

  return SUCCESS;
}

// Populate `fluxgroup` from HDF5 group `flux_group` across all `GridRank` axes.
// Reads global int64 start/end index attributes and allocates/loads LeftFluxes and
// RightFluxes arrays for each baryon field in code units; fails hard if any dataset is
// missing and assumes `fluxgroup` has no pre-existing allocations (host-only).
int grid::ReadFluxGroup(hid_t flux_group, fluxes *fluxgroup) {
  hid_t h5_error = -1;
  hid_t axis_group = h5_error;
  hid_t left_group, right_group;
  int j, field, dim;
  hsize_t size;

  char name[255];

  for (dim = 0; dim < GridRank; dim++) {
    /* compute size (in floats) of flux storage */

    enzo::format_to_buf(name, 254, "Axis{}", dim);
    axis_group = H5Gopen(flux_group, name);
    if (axis_group == h5_error)
      ENZO_VFAIL("Can't open {}", name)

    size = 1;

    left_group = H5Gopen(axis_group, "Left");
    if (left_group == h5_error) {
      ENZO_FAIL("IO Problem with Left");
    }

    right_group = H5Gopen(axis_group, "Right");
    if (right_group == h5_error) {
      ENZO_FAIL("IO Problem with Right");
    }

    readAttribute(left_group, enzo::hdf5_mem_type<std::int64_t>(), "StartIndex",
                  fluxgroup->LeftFluxStartGlobalIndex[dim], TRUE);
    readAttribute(left_group, enzo::hdf5_mem_type<std::int64_t>(), "EndIndex",
                  fluxgroup->LeftFluxEndGlobalIndex[dim], TRUE);

    readAttribute(right_group, enzo::hdf5_mem_type<std::int64_t>(), "StartIndex",
                  fluxgroup->RightFluxStartGlobalIndex[dim], TRUE);
    readAttribute(right_group, enzo::hdf5_mem_type<std::int64_t>(), "EndIndex",
                  fluxgroup->RightFluxEndGlobalIndex[dim], TRUE);

    for (j = 0; j < GridRank; j++) {
      size *= fluxgroup->LeftFluxEndGlobalIndex[dim][j] -
              fluxgroup->LeftFluxStartGlobalIndex[dim][j] + 1;
    }

    for (field = 0; field < NumberOfBaryonFields; field++) {
      /* For now our use case ensures these will always exist forever
         and if they don't, we need a hard failure. */
      /* Note also that if you pass a pre-initialized fluxgroup, this will leak
         memory. */
      fluxgroup->LeftFluxes[field][dim] = new Real[size];
      fluxgroup->RightFluxes[field][dim] = new Real[size];

      this->read_dataset(1, &size, DataLabel[field], left_group, enzo::hdf5_mem_type<Real>(),
                         (void *)fluxgroup->LeftFluxes[field][dim], FALSE);

      this->read_dataset(1, &size, DataLabel[field], right_group, enzo::hdf5_mem_type<Real>(),
                         (void *)fluxgroup->RightFluxes[field][dim], FALSE);
    }
    for (field = NumberOfBaryonFields; field < MAX_NUMBER_OF_BARYON_FIELDS; field++) {
      fluxgroup->LeftFluxes[field][dim] = NULL;
      fluxgroup->RightFluxes[field][dim] = NULL;
    }

    H5Gclose(left_group);
    H5Gclose(right_group);
    H5Gclose(axis_group);
  }

  return SUCCESS;
}

// Restore optional full-checkpoint fields present under HDF5 group `group_id`:
// AccelerationField[0..GridRank-1], GravitatingMassField, PotentialField (using reversed
// HDF5 dimensions), and all subgrid/boundary fluxes via ReadAllFluxes().
// Precondition: called on the owning rank for host-resident slabs.
int grid::ReadExtraFields(hid_t group_id) {
  hid_t acc_node;
  hid_t h5_error = -1;
  int size, dim;
  hsize_t FullOutDims[MAX_DIMENSION];
  hsize_t GMFOutDims[MAX_DIMENSION];

  for (dim = 0; dim < GridRank; dim++) {
    FullOutDims[GridRank - dim - 1] = GridDimension[dim];
  }

  H5E_BEGIN_TRY {
    acc_node = H5Gopen(group_id, "Acceleration");
  }
  H5E_END_TRY
  /* We just check for existence, because for SOME REASON grids don't
     know their own level. */
  if (acc_node != h5_error) {
    char acc_name[255];
    size = 1;
    for (dim = 0; dim < GridRank; dim++)
      size *= GridDimension[dim];
    this->AllocateAccelSlab(size, true);
    for (dim = 0; dim < GridRank; dim++) {
      enzo::format_to_buf(acc_name, 254, "AccelerationField{}", dim);
      this->read_dataset(GridRank, FullOutDims, acc_name, acc_node, enzo::hdf5_mem_type<Real>(),
                         (void *)AccelerationField[dim], FALSE, NULL, NULL);
    }
    H5Gclose(acc_node);
  }
  // Restore GravitatingMassField if persisted, using reversed HDF5 GMF dimensions.
  H5E_BEGIN_TRY {
    acc_node = H5Dopen(group_id, "GravitatingMassField");
  }
  H5E_END_TRY
  if (acc_node != h5_error) {
    H5Dclose(acc_node);
    this->InitializeGravitatingMassField(RefineBy);
    size = 1;
    for (dim = 0; dim < GridRank; dim++) {
      size *= GravitatingMassFieldDimension[dim];
      GMFOutDims[GridRank - dim - 1] = GravitatingMassFieldDimension[dim];
    }
    this->AllocateGravMassSlab(size, false);
    this->read_dataset(GridRank, GMFOutDims, "GravitatingMassField", group_id,
                       enzo::hdf5_mem_type<Real>(), (void *)this->GravitatingMassField, FALSE);
  }

  // Restore PotentialField with GravitatingMassFieldDimension layout, then read fluxes.
  H5E_BEGIN_TRY {
    acc_node = H5Dopen(group_id, "PotentialField");
  }
  H5E_END_TRY
  if (acc_node != h5_error) {
    H5Dclose(acc_node);
    size = 1;
    for (dim = 0; dim < GridRank; dim++) {
      size *= GravitatingMassFieldDimension[dim];
      GMFOutDims[GridRank - dim - 1] = GravitatingMassFieldDimension[dim];
    }
    this->AllocatePotentialSlab(size, false);
    this->read_dataset(GridRank, GMFOutDims, "PotentialField", group_id,
                       enzo::hdf5_mem_type<Real>(), (void *)this->PotentialField, FALSE);
  }

  this->ReadAllFluxes(group_id);
  return SUCCESS;
}
