/***********************************************************************
/
/  GRID CLASS (COPY BARYON FIELD TO OLD BARYON FIELD)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Robert Harkness / Brian O'Shea
/  date:       4th June 2006
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

// Copy the current baryon fields to the old baryon fields
//   (allocate old baryon fields if they don't exist).

#include <stdio.h>
#include <string.h>
#include <cstdint>
#include <cstring>
#include <vector>
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "graph/PdfDeviceKernels.h"
#include "graph/PpmLevelGraphCache.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/SbcGraphRuntime.h"
#endif

int grid::CopyBaryonFieldToOldBaryonField() {
  return this->CopyBaryonFieldToOldBaryonField(GridLevel < MaximumRefinementLevel &&
                                               AccelerationField[0] != NULL);
}

void grid::MarkCopyOldTimeBatch(grid *const grids[], int num_grids) {
  if (grids == nullptr || num_grids <= 0) {
    return;
  }
  for (int gi = 0; gi < num_grids; ++gi) {
    if (grids[gi] != nullptr) {
      grids[gi]->OldTime = grids[gi]->Time;
    }
  }
}

bool grid::PrepareCopyOldDeviceDescs([[maybe_unused]] grid *const grids[],
                                     [[maybe_unused]] int num_grids,
                                     [[maybe_unused]] bool copy_old_accel,
                                     [[maybe_unused]] void *out_descs_vec) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (grids == nullptr || num_grids <= 0 || out_descs_vec == nullptr ||
      !enzo::target::gpu_active() || enzo::hydro::is_mhd_ct(HydroMethod)) {
    return false;
  }
  auto &out_descs = *static_cast<std::vector<enzo::graph::PpmCopyOldDesc> *>(out_descs_vec);
  out_descs.clear();
  out_descs.reserve(static_cast<std::size_t>(num_grids) * 2u);
  const bool copy_sab_global =
      copy_old_accel &&
      enzo::amr::any_gravity_source_active(SelfGravity, UniformGravity, PointSourceGravity,
                                           DiskGravity, ExternalGravity);

  for (int gi = 0; gi < num_grids; ++gi) {
    grid *g = grids[gi];
    if (g == nullptr || g->ProcessorNumber != MyProcessorNumber) {
      continue;
    }
    int size = 1;
    for (int dim = 0; dim < g->GridRank; ++dim) {
      size *= g->GridDimension[dim];
    }
    for (int field = 0; field < g->NumberOfBaryonFields; ++field) {
      if (g->BaryonField[field] == nullptr) {
        ENZO_FAIL("BaryonField missing.\n");
      }
    }
    g->EnsureOldBaryonSlab(g->NumberOfBaryonFields, size);
    const std::size_t expected_stride = g->ComputePaddedFieldStride(size);
    const bool d2d_baryons =
        g->DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons) &&
        g->BaryonSlab_ != nullptr && g->OldBaryonSlab_ != nullptr &&
        g->BaryonFieldStride_ == g->OldBaryonFieldStride_ &&
        static_cast<std::size_t>(g->BaryonFieldStride_) == expected_stride;
    if (!d2d_baryons) {
      out_descs.clear();
      return false;
    }

    const bool copy_sab = copy_sab_global && (g->NumberOfBaryonFields > 0);
    if (copy_sab) {
      for (int field = 0; field < g->GridRank; ++field) {
        if (g->AccelerationField[field] == nullptr) {
          ENZO_FAIL("Error-- in CopyBF to Old, no AccelerationField.\n");
        }
      }
      g->EnsureOldAccelSlab(size, false);
      const bool d2d_sab = g->DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kAccel) &&
                           g->AccelSlab_ != nullptr && g->OldAccelSlab_ != nullptr &&
                           g->AccelFieldStride_ == g->OldAccelFieldStride_ &&
                           static_cast<std::size_t>(g->AccelFieldStride_) == expected_stride;
      if (!d2d_sab) {
        out_descs.clear();
        return false;
      }
    }
  }

  for (int gi = 0; gi < num_grids; ++gi) {
    grid *g = grids[gi];
    if (g == nullptr || g->ProcessorNumber != MyProcessorNumber) {
      continue;
    }
    if (!g->DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kOldBaryons) ||
        g->DeviceState_.is_host_valid(enzo::target::FieldGroupIndex::kOldBaryons)) {
      g->RequireOnDevice(enzo::target::kOldBaryons, enzo::target::AccessMode::kWriteOverwrite);
    }
    const std::size_t n_b = static_cast<std::size_t>(g->NumberOfBaryonFields) *
                            static_cast<std::size_t>(g->BaryonFieldStride_);
    if (n_b > 0) {
      out_descs.push_back(
          enzo::graph::PpmCopyOldDesc{g->GetDeviceOldBaryonSlab(), g->GetDeviceBaryonSlab(), n_b});
    }
    if (copy_sab_global && g->NumberOfBaryonFields > 0) {
      if (!g->DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kOldAccel) ||
          g->DeviceState_.is_host_valid(enzo::target::FieldGroupIndex::kOldAccel)) {
        g->RequireOnDevice(enzo::target::kOldAccel, enzo::target::AccessMode::kWriteOverwrite);
      }
      const std::size_t n_a =
          static_cast<std::size_t>(g->GridRank) * static_cast<std::size_t>(g->OldAccelFieldStride_);
      if (n_a > 0) {
        out_descs.push_back(
            enzo::graph::PpmCopyOldDesc{g->GetDeviceOldAccelSlab(), g->GetDeviceAccelSlab(), n_a});
      }
    }
  }
  return true;
#else
  return false;
#endif
}

// Snapshot current baryon fields (and optionally gravity acceleration and MHD-CT magnetic
// fields) into the Old* backup arrays and record OldTime = Time (code time units).
//
// Preconditions: Only snapshots storage on the owning rank; prefers device-to-device slab
// copies when GPU slabs match ComputePaddedFieldStride(size) and are device-valid, otherwise
// stages host residency and runs an OpenMP-parallel host memcpy. MHD-CT fields copy on host.
int grid::CopyBaryonFieldToOldBaryonField(bool copy_old_accel) {
  int i, field;

  /* update the old baryon field time */

  OldTime = Time;
#ifdef TRANSFER
  OldRTFieldsDirty = (HasRadiation || RTFieldsDirty) ? TRUE : FALSE;
  OldKdissH2IDirty = (kdissH2IDirty || kdissH2IActiveNonZero) ? TRUE : FALSE;
#endif

  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  const bool do_lcaperf = !enzo_omp::in_parallel();
  if (do_lcaperf) {
    LCAPERF_START("grid_CopyBaryonFieldToOldBaryonField");
  }

  /* compute the field size */

  int size = 1;

  for (int dim = 0; dim < GridRank; dim++) {
    size *= GridDimension[dim];
  }

  /* Pre-check baryon fields and ensure contiguous OldBaryonSlab before copy. */

  for (field = 0; field < NumberOfBaryonFields; field++) {
    if (BaryonField[field] == NULL) {
      ENZO_FAIL("BaryonField missing.\n");
    }
  }
  this->EnsureOldBaryonSlab(NumberOfBaryonFields, size);

  /* Device-to-device fast path whenever BaryonSlab is valid on device. */
  const bool d2d_baryons = enzo::target::gpu_active() &&
                           DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons) &&
                           BaryonSlab_ != NULL && OldBaryonSlab_ != NULL &&
                           BaryonFieldStride_ == OldBaryonFieldStride_ &&
                           BaryonFieldStride_ == ComputePaddedFieldStride(size);

  if (d2d_baryons) {
    this->RequireOnDevice(enzo::target::kOldBaryons, enzo::target::AccessMode::kWriteOverwrite);
    const std::size_t copy_bytes = static_cast<std::size_t>(NumberOfBaryonFields) *
                                   static_cast<std::size_t>(BaryonFieldStride_) * sizeof(Real);
    enzo::device_pool::memcpy_d2d(this->GetDeviceOldBaryonSlab(), this->GetDeviceBaryonSlab(),
                                  copy_bytes);
  } else {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    this->RequireOnHost(enzo::target::kOldBaryons, enzo::target::AccessMode::kWriteOverwrite);
  }

  // Also snapshot AccelerationField into OldAccelerationField when gravity is active and
  // requested, using a D2D slab copy if device-valid or staging host residency otherwise.
  const bool copy_sab =
      copy_old_accel &&
      enzo::amr::any_gravity_source_active(SelfGravity, UniformGravity, PointSourceGravity,
                                           DiskGravity, ExternalGravity) &&
      (NumberOfBaryonFields > 0);
  bool d2d_sab = false;
  if (copy_sab) {
    for (field = 0; field < GridRank; field++) {
      if (AccelerationField[field] == NULL) {
        ENZO_FAIL("Error-- in CopyBF to Old, no AccelerationField.\n");
      }
    }
    this->EnsureOldAccelSlab(size, false);
    d2d_sab = enzo::target::gpu_active() &&
              DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kAccel) &&
              AccelSlab_ != NULL && OldAccelSlab_ != NULL &&
              AccelFieldStride_ == OldAccelFieldStride_ &&
              AccelFieldStride_ == ComputePaddedFieldStride(size);
    if (d2d_sab) {
      this->RequireOnDevice(enzo::target::kOldAccel, enzo::target::AccessMode::kWriteOverwrite);
      const std::size_t copy_bytes = static_cast<std::size_t>(GridRank) *
                                     static_cast<std::size_t>(OldAccelFieldStride_) * sizeof(Real);
      enzo::device_pool::memcpy_d2d(this->GetDeviceOldAccelSlab(), this->GetDeviceAccelSlab(),
                                    copy_bytes);
    } else {
      this->RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
      this->RequireOnHost(enzo::target::kOldAccel, enzo::target::AccessMode::kWriteOverwrite);
    }
  }

  // Copy any baryon and acceleration fields that did not use the D2D fast path on the host.
  const int host_baryon_fields = d2d_baryons ? 0 : NumberOfBaryonFields;
  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
  const int total_fields = host_baryon_fields + ((copy_sab && !d2d_sab) ? GridRank : 0);
  const bool contiguous_baryons =
      (host_baryon_fields > 0 && BaryonSlab_ != NULL && OldBaryonSlab_ != NULL &&
       BaryonFieldStride_ == OldBaryonFieldStride_ && BaryonFieldStride_ >= size);
  const bool contiguous_accel =
      (copy_sab && !d2d_sab && AccelSlab_ != NULL && OldAccelSlab_ != NULL &&
       AccelFieldStride_ == OldAccelFieldStride_ && AccelFieldStride_ >= size);
  if (inner_nt <= 1 && size < 16384 && contiguous_baryons &&
      (!(copy_sab && !d2d_sab) || contiguous_accel)) {
    memcpy(OldBaryonSlab_, BaryonSlab_,
           static_cast<std::size_t>(host_baryon_fields) *
               static_cast<std::size_t>(BaryonFieldStride_) * sizeof(Real));
    if (copy_sab && !d2d_sab) {
      memcpy(OldAccelSlab_, AccelSlab_,
             static_cast<std::size_t>(GridRank) * static_cast<std::size_t>(AccelFieldStride_) *
                 sizeof(Real));
    }
  } else {
#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && size >= 16384 && total_fields > 1) schedule(static)
#endif
    for (int f = 0; f < total_fields; f++) {
      if (f < host_baryon_fields) {
        memcpy(OldBaryonField[f], BaryonField[f], static_cast<std::size_t>(size) * sizeof(Real));
      } else {
        const int af = f - host_baryon_fields;
        memcpy(OldAccelerationField[af], AccelerationField[af],
               static_cast<std::size_t>(size) * sizeof(Real));
      }
    }
  }

  // Face-centered MHD-CT magnetic fields: use D2D slab copy for GPU-valid RK UCT/CT runs,
  // otherwise copy on host to keep legacy MHD_Li bit-exact.
  if (enzo::hydro::is_mhd_ct(HydroMethod)) {
    this->EnsureOldMHDSlab();
    const bool mhd_offsets_match = (MHDFieldOffsets_[0] == OldMHDFieldOffsets_[0]) &&
                                   (MHDFieldOffsets_[1] == OldMHDFieldOffsets_[1]) &&
                                   (MHDFieldOffsets_[2] == OldMHDFieldOffsets_[2]);
    const bool d2d_mhd =
        enzo::target::gpu_active() && enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method) &&
        DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kMhdCt) &&
        MHDFieldSlab_ != NULL && OldMHDFieldSlab_ != NULL && OldMHDFieldSlabBytes_ > 0 &&
        mhd_offsets_match && (MHDFieldSlabBytes_ >= OldMHDFieldSlabBytes_);
    if (d2d_mhd) {
      this->RequireOnDevice(enzo::target::kOldMhdCt, enzo::target::AccessMode::kWriteOverwrite);
      enzo::device_pool::memcpy_d2d(this->GetDeviceOldMHDSlab(), this->GetDeviceMHDSlab(),
                                    OldMHDFieldSlabBytes_);
    } else {
      this->RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
      this->RequireOnHost(enzo::target::kOldMhdCt, enzo::target::AccessMode::kWriteOverwrite);
      for (field = 0; field < 3; field++) {
        if (MagneticField[field] == NULL)
          ENZO_FAIL("MagneticField mising in CopyBaryonFieldToOldBaryonField");

        for (i = 0; i < MagneticSize[field]; i++) {
          OldMagneticField[field][i] = MagneticField[field][i];
        }

      }  //for(field < 3;)
    }
  }  //end if(UseMHDCT)

  if (do_lcaperf) {
    LCAPERF_STOP("grid_CopyBaryonFieldToOldBaryonField");
  }
  return SUCCESS;
}

// Snapshot current baryon and optional acceleration fields to Old* across a batch of grids,
// coalescing eligible GPU device-to-device slab copies into a single batched offload kernel.
//
// Steps:
//   1. Fall back to per-grid CopyBaryonFieldToOldBaryonField when GPU offload is off or MHD-CT
//      is active.
//   2. Collect D2DCopyDesc records and 4096-element tile offsets for device-valid grids, falling
//      back per-grid for host-only grids while updating OldTime on all ranks.
//   3. Upload descriptors via StagingPack and execute the tiled 256-thread batch copy kernel.
//
// Preconditions: Marks device OldBaryons/OldAccel slabs kWriteOverwrite before kernel launch.
int grid::CopyBaryonFieldToOldBaryonFieldBatch(grid *const grids[], int num_grids,
                                               bool copy_old_accel) {
  if (num_grids <= 0 || grids == nullptr) {
    return SUCCESS;
  }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  // Step 1: Dispatch sequentially per grid if GPU offload is inactive or legacy MHD-CT is enabled.
  const bool rk_uct_mhd = enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method);
  if (!enzo::target::gpu_active() || (enzo::hydro::is_mhd_ct(HydroMethod) && !rk_uct_mhd)) {
    // Step 2: Inspect each grid for D2D eligibility and queue descriptors and tile offsets.
    for (int gi = 0; gi < num_grids; ++gi) {
      if (grids[gi]->CopyBaryonFieldToOldBaryonField(copy_old_accel) == FAIL) {
        return FAIL;
      }
    }
    return SUCCESS;
  }

  using enzo::pdf::D2DCopyDesc;
  constexpr std::size_t kTileElems = 4096u; /* 16 KiB per 256-thread team */

  auto launch_d2d_copy_dev = [&](const D2DCopyDesc *d_descs, const std::int32_t *d_toffs,
                                 std::size_t n_descs, std::int32_t total_tiles) {
#if defined(ENZO_GPU_GRAPHS)
    if (enzo::sbc::runtime::try_launch_d2d_copy_batch_direct(d_descs, d_toffs, n_descs,
                                                             total_tiles)) {
      return;
    }
#endif
    enzo::batch::for_each_tile_offsets_batch<256, static_cast<std::int64_t>(kTileElems)>(
        d_toffs, n_descs, total_tiles, [d_descs](std::int32_t desc_idx, std::int32_t elem_idx) {
          const std::int32_t tile_base =
              static_cast<std::int32_t>(static_cast<std::size_t>(elem_idx) / kTileElems);
          const std::int32_t lid = elem_idx & 255;
          enzo::pdf::d2d_copy_batch_item(d_descs, desc_idx, tile_base, lid);
        });
  };

  struct OldCopyLevelCache {
    bool valid = false;
    bool in_use = false;
    int dev = -1;
    int level = -1;
    int num_grids = 0;
    bool copy_old_accel = false;
    std::uint64_t cache_gen = 0;
    const grid *first_grid = nullptr;
    std::uint64_t first_grid_id = 0;
    std::uint64_t last_use = 0;
    void *d_slab = nullptr;
    std::size_t slab_bytes = 0;
    const D2DCopyDesc *d_descs = nullptr;
    const std::int32_t *d_toffs = nullptr;
    std::size_t n_descs = 0;
    std::int32_t total_tiles = 0;
    std::vector<grid *> grids;
    std::vector<std::uint64_t> grid_ids;
    std::vector<D2DCopyDesc> host_descs;
  };
  constexpr int kOldCopyCacheSlots = 32;
  static OldCopyLevelCache s_old_copy_cache[kOldCopyCacheSlots];
  static std::uint64_t s_old_copy_lru = 0;
  static bool s_old_copy_evictor_registered = false;
  if (!s_old_copy_evictor_registered) {
    s_old_copy_evictor_registered = true;
    enzo::device_pool::register_vram_cache_evictor([]() noexcept {
      for (int si = 0; si < kOldCopyCacheSlots; ++si) {
        OldCopyLevelCache &c = s_old_copy_cache[si];
        if (c.in_use) {
          continue;
        }
        if (c.d_slab != nullptr) {
          enzo::device_pool::free_device_slab(c.d_slab, c.slab_bytes);
          c.d_slab = nullptr;
          c.slab_bytes = 0;
        }
        c.valid = false;
      }
    });
    enzo::device_pool::register_vram_cache_level_evictor([](int min_level) noexcept {
      for (int si = 0; si < kOldCopyCacheSlots; ++si) {
        OldCopyLevelCache &c = s_old_copy_cache[si];
        if (c.in_use) {
          continue;
        }
        if (c.level >= min_level || c.level < 0) {
          if (c.d_slab != nullptr) {
            enzo::device_pool::free_device_slab(c.d_slab, c.slab_bytes);
            c.d_slab = nullptr;
            c.slab_bytes = 0;
          }
          c.valid = false;
        }
      }
    });
  }

  const int dev = enzo::target::target_device();
  const int cur_level = (grids[0] != nullptr) ? grids[0]->GetLevel() : -1;
  const std::uint64_t cur_cache_gen = enzo::device_pool::level_epoch_cache_generation(cur_level);
  const int active_slots = enzo::device_pool::vram_cache_max_slots(kOldCopyCacheSlots);
  const bool copy_sab_global =
      copy_old_accel &&
      enzo::amr::any_gravity_source_active(SelfGravity, UniformGravity, PointSourceGravity,
                                           DiskGravity, ExternalGravity);
  int target_slot = -1;
  if (!rk_uct_mhd && grids[0] != nullptr) {
    const std::uint64_t fg_id = grids[0]->GetGridInstanceID();
    std::uint64_t oldest = ~std::uint64_t(0);
    int evict = 0;
    for (int si = 0; si < active_slots; ++si) {
      const OldCopyLevelCache &cand = s_old_copy_cache[si];
      if (!cand.valid ||
          cand.cache_gen != enzo::device_pool::level_epoch_cache_generation(cand.level)) {
        evict = si;
        oldest = 0;
      } else if (cand.last_use < oldest) {
        oldest = cand.last_use;
        evict = si;
      }
      if (cand.valid && cand.dev == dev && cand.cache_gen == cur_cache_gen &&
          cand.num_grids == num_grids && cand.copy_old_accel == copy_sab_global &&
          cand.first_grid == grids[0] && cand.first_grid_id == fg_id) {
        target_slot = si;
        break;
      }
    }
    if (target_slot < 0) {
      target_slot = evict;
    }

    OldCopyLevelCache &c = s_old_copy_cache[target_slot];
    if (c.valid && c.dev == dev && c.cache_gen == cur_cache_gen && c.num_grids == num_grids &&
        c.copy_old_accel == copy_sab_global && c.first_grid == grids[0] &&
        c.first_grid_id == fg_id) {
      bool hit = true;
      std::size_t di = 0;
      for (int gi = 0; gi < num_grids; ++gi) {
        grid *g = grids[gi];
        const std::size_t gu = static_cast<std::size_t>(gi);
        if (g != c.grids[gu] || (g != nullptr && g->GetGridInstanceID() != c.grid_ids[gu])) {
          hit = false;
          break;
        }
        if (g->ProcessorNumber != MyProcessorNumber) {
          continue;
        }
        if (!g->DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons) ||
            g->BaryonSlab_ == nullptr || g->OldBaryonSlab_ == nullptr ||
            g->BaryonFieldStride_ != g->OldBaryonFieldStride_ || di >= c.host_descs.size()) {
          hit = false;
          break;
        }
        const std::size_t n_b = static_cast<std::size_t>(g->NumberOfBaryonFields) *
                                static_cast<std::size_t>(g->BaryonFieldStride_);
        const D2DCopyDesc &bd = c.host_descs[di++];
        if (bd.src != g->GetDeviceBaryonSlab() || bd.dst != g->GetDeviceOldBaryonSlab() ||
            bd.count != n_b) {
          hit = false;
          break;
        }
        if (copy_sab_global && g->NumberOfBaryonFields > 0) {
          if (!g->DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kAccel) ||
              g->AccelSlab_ == nullptr || g->OldAccelSlab_ == nullptr ||
              g->AccelFieldStride_ != g->OldAccelFieldStride_ || di >= c.host_descs.size()) {
            hit = false;
            break;
          }
          const std::size_t n_a = static_cast<std::size_t>(g->GridRank) *
                                  static_cast<std::size_t>(g->OldAccelFieldStride_);
          const D2DCopyDesc &ad = c.host_descs[di++];
          if (ad.src != g->GetDeviceAccelSlab() || ad.dst != g->GetDeviceOldAccelSlab() ||
              ad.count != n_a) {
            hit = false;
            break;
          }
        }
      }
      if (hit && di == c.n_descs) {
        enzo::device_pool::ScopedCacheSlotPin old_copy_pin(c.in_use);
        c.last_use = ++s_old_copy_lru;
        for (int gi = 0; gi < num_grids; ++gi) {
          grid *g = grids[gi];
          g->OldTime = g->Time;
          if (g->ProcessorNumber == MyProcessorNumber) {
            g->RequireOnDevice(enzo::target::kOldBaryons,
                               enzo::target::AccessMode::kWriteOverwrite);
            if (copy_sab_global && g->NumberOfBaryonFields > 0) {
              g->RequireOnDevice(enzo::target::kOldAccel,
                                 enzo::target::AccessMode::kWriteOverwrite);
            }
          }
        }
        if (c.n_descs > 0 && c.total_tiles > 0) {
          launch_d2d_copy_dev(c.d_descs, c.d_toffs, c.n_descs, c.total_tiles);
        }
        return SUCCESS;
      }
    }
  }

  thread_local std::vector<D2DCopyDesc> h_descs;
  thread_local std::vector<std::int32_t> h_toffs;
  h_descs.clear();
  h_toffs.clear();
  h_toffs.push_back(0);
  bool all_batched = true;

  // Step 2: Inspect each grid for D2D eligibility and queue descriptors and tile offsets.
  for (int gi = 0; gi < num_grids; ++gi) {
    grid *g = grids[gi];
    if (g->ProcessorNumber != MyProcessorNumber) {
      // Record OldTime and append baryon/accel slab descriptors and 4096-element tile offsets.
      g->OldTime = g->Time;
      continue;
    }
    int size = 1;
    for (int dim = 0; dim < g->GridRank; ++dim) {
      size *= g->GridDimension[dim];
    }
    for (int field = 0; field < g->NumberOfBaryonFields; ++field) {
      if (g->BaryonField[field] == nullptr) {
        ENZO_FAIL("BaryonField missing.\n");
      }
    }
    g->EnsureOldBaryonSlab(g->NumberOfBaryonFields, size);
    const std::size_t expected_stride = g->ComputePaddedFieldStride(size);
    const bool d2d_baryons =
        g->DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons) &&
        g->BaryonSlab_ != nullptr && g->OldBaryonSlab_ != nullptr &&
        g->BaryonFieldStride_ == g->OldBaryonFieldStride_ &&
        static_cast<std::size_t>(g->BaryonFieldStride_) == expected_stride;

    // Check whether gravity acceleration slabs are also device-valid for batched D2D copy.
    const bool copy_sab =
        copy_old_accel &&
        enzo::amr::any_gravity_source_active(SelfGravity, UniformGravity, PointSourceGravity,
                                             DiskGravity, ExternalGravity) &&
        (g->NumberOfBaryonFields > 0);
    bool d2d_sab = false;
    if (copy_sab) {
      for (int field = 0; field < g->GridRank; ++field) {
        if (g->AccelerationField[field] == nullptr) {
          ENZO_FAIL("Error-- in CopyBF to Old, no AccelerationField.\n");
        }
      }
      g->EnsureOldAccelSlab(size, false);
      d2d_sab = g->DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kAccel) &&
                g->AccelSlab_ != nullptr && g->OldAccelSlab_ != nullptr &&
                g->AccelFieldStride_ == g->OldAccelFieldStride_ &&
                static_cast<std::size_t>(g->AccelFieldStride_) == expected_stride;
    }
    bool d2d_mhd = false;
    if (rk_uct_mhd) {
      g->EnsureOldMHDSlab();
      const bool mhd_offsets_match = (g->MHDFieldOffsets_[0] == g->OldMHDFieldOffsets_[0]) &&
                                     (g->MHDFieldOffsets_[1] == g->OldMHDFieldOffsets_[1]) &&
                                     (g->MHDFieldOffsets_[2] == g->OldMHDFieldOffsets_[2]);
      d2d_mhd = g->DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kMhdCt) &&
                g->MHDFieldSlab_ != nullptr && g->OldMHDFieldSlab_ != nullptr &&
                g->OldMHDFieldSlabBytes_ > 0 && mhd_offsets_match &&
                (g->MHDFieldSlabBytes_ >= g->OldMHDFieldSlabBytes_);
    }
    const bool can_batch = d2d_baryons && (!copy_sab || d2d_sab) && (!rk_uct_mhd || d2d_mhd);

    if (!can_batch) {
      all_batched = false;
      if (g->CopyBaryonFieldToOldBaryonField(copy_old_accel) == FAIL) {
        return FAIL;
      }
      continue;
    }

    // Record OldTime and append baryon/accel slab descriptors and 4096-element tile offsets.
    g->OldTime = g->Time;
    if (!g->DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kOldBaryons) ||
        g->DeviceState_.is_host_valid(enzo::target::FieldGroupIndex::kOldBaryons)) {
      g->RequireOnDevice(enzo::target::kOldBaryons, enzo::target::AccessMode::kWriteOverwrite);
    }
    {
      const std::size_t n_elems = static_cast<std::size_t>(g->NumberOfBaryonFields) *
                                  static_cast<std::size_t>(g->BaryonFieldStride_);
      h_descs.push_back({g->GetDeviceOldBaryonSlab(), g->GetDeviceBaryonSlab(), n_elems});
      enzo::batch::append_tile_offset(h_toffs, static_cast<std::int64_t>(n_elems),
                                      static_cast<std::int64_t>(kTileElems));
    }
    if (copy_sab) {
      g->RequireOnDevice(enzo::target::kOldAccel, enzo::target::AccessMode::kWriteOverwrite);
      const std::size_t n_elems =
          static_cast<std::size_t>(g->GridRank) * static_cast<std::size_t>(g->OldAccelFieldStride_);
      h_descs.push_back({g->GetDeviceOldAccelSlab(), g->GetDeviceAccelSlab(), n_elems});
      enzo::batch::append_tile_offset(h_toffs, static_cast<std::int64_t>(n_elems),
                                      static_cast<std::int64_t>(kTileElems));
    }
    if (d2d_mhd) {
      g->RequireOnDevice(enzo::target::kOldMhdCt, enzo::target::AccessMode::kWriteOverwrite);
      const std::size_t n_elems = g->OldMHDFieldSlabBytes_ / sizeof(Real);
      h_descs.push_back({g->GetDeviceOldMHDSlab(), g->GetDeviceMHDSlab(), n_elems});
      enzo::batch::append_tile_offset(h_toffs, static_cast<std::int64_t>(n_elems),
                                      static_cast<std::int64_t>(kTileElems));
    }
  }

  // Step 3: Upload copy descriptors (caching in VRAM when all grids batched) and launch kernel.
  if (h_descs.empty() || h_toffs.back() <= 0) {
    return SUCCESS;
  }

  enzo::staging::StagingPack pack;
  const auto s_descs = pack.reserve<D2DCopyDesc>(h_descs);
  const auto s_toffs = pack.reserve<std::int32_t>(h_toffs);
  pack.allocate();
  pack.copy_in(s_descs, h_descs);
  pack.copy_in(s_toffs, h_toffs);

  const std::size_t old_copy_budget =
      enzo::device_pool::vram_cache_budget_bytes(0.02, std::size_t(64) * 1024u * 1024u);
  if (!rk_uct_mhd && all_batched && target_slot >= 0 && old_copy_budget > 0u &&
      pack.total_bytes() <= old_copy_budget) {
    const std::size_t sbytes = pack.total_bytes();
    OldCopyLevelCache &c = s_old_copy_cache[target_slot];
    if (c.d_slab != nullptr) {
      enzo::device_pool::free_device_slab(c.d_slab, c.slab_bytes);
    }
    void *d_raw = enzo::device_pool::alloc_device_slab(sbytes);
    pack.upload_to(d_raw, 0, enzo::target::FieldGroupIndex::kCount);
    auto *db = static_cast<char *>(d_raw);
    c.valid = true;
    c.dev = dev;
    c.level = cur_level;
    c.num_grids = num_grids;
    c.copy_old_accel = copy_sab_global;
    c.cache_gen = cur_cache_gen;
    c.first_grid = grids[0];
    c.first_grid_id = grids[0]->GetGridInstanceID();
    c.last_use = ++s_old_copy_lru;
    c.d_slab = d_raw;
    c.slab_bytes = sbytes;
    c.d_descs = reinterpret_cast<const D2DCopyDesc *>(db + s_descs.offset);
    c.d_toffs = reinterpret_cast<const std::int32_t *>(db + s_toffs.offset);
    c.n_descs = h_descs.size();
    c.total_tiles = h_toffs.back();
    c.grids.assign(grids, grids + num_grids);
    c.grid_ids.resize(static_cast<std::size_t>(num_grids));
    for (int gi = 0; gi < num_grids; ++gi) {
      c.grid_ids[static_cast<std::size_t>(gi)] =
          (grids[gi] != nullptr) ? grids[gi]->GetGridInstanceID() : 0u;
    }
    c.host_descs = h_descs;
    launch_d2d_copy_dev(c.d_descs, c.d_toffs, c.n_descs, c.total_tiles);
    return SUCCESS;
  }

  pack.upload(0, enzo::target::FieldGroupIndex::kCount);
  launch_d2d_copy_dev(pack.device_ptr(s_descs), pack.device_ptr(s_toffs), h_descs.size(),
                      h_toffs.back());
  return SUCCESS;
#else
  // Step 2: On CPU with multiple grids, prepare Old* slabs serially on the host thread
  // (keeping host slab pool allocations strictly single-threaded), then stream all
  // contiguous/per-field memcpys in parallel across OpenMP threads.
  if (num_grids > 1 && !enzo_omp::in_parallel() && !enzo::hydro::is_mhd_ct(HydroMethod)) {
    const int nt = enzo::min(enzo_omp::max_threads(), num_grids);
    if (nt > 1) {
      struct HostCopySpan {
        Real *dst;
        const Real *src;
        std::size_t bytes;
      };
      thread_local std::vector<HostCopySpan> spans;
      spans.clear();
      spans.reserve(static_cast<std::size_t>(num_grids) * 2u);
      const bool any_grav = enzo::amr::any_gravity_source_active(
          SelfGravity, UniformGravity, PointSourceGravity, DiskGravity, ExternalGravity);

      for (int gi = 0; gi < num_grids; ++gi) {
        grid *g = grids[gi];
        g->OldTime = g->Time;
#ifdef TRANSFER
        g->OldRTFieldsDirty = (g->HasRadiation || g->RTFieldsDirty) ? TRUE : FALSE;
        g->OldKdissH2IDirty = (g->kdissH2IDirty || g->kdissH2IActiveNonZero) ? TRUE : FALSE;
#endif
        if (g->ProcessorNumber != MyProcessorNumber) {
          continue;
        }
        int size = 1;
        for (int dim = 0; dim < g->GridRank; ++dim) {
          size *= g->GridDimension[dim];
        }
        for (int f = 0; f < g->NumberOfBaryonFields; ++f) {
          if (g->BaryonField[f] == NULL) {
            ENZO_FAIL("BaryonField missing.\n");
          }
        }
        // Prepare OldBaryonSlab serially on host thread and queue contiguous or per-field spans.
        g->EnsureOldBaryonSlab(g->NumberOfBaryonFields, size);
        g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        g->RequireOnHost(enzo::target::kOldBaryons, enzo::target::AccessMode::kWriteOverwrite);
        if (g->NumberOfBaryonFields > 0) {
          if (g->BaryonSlab_ != NULL && g->OldBaryonSlab_ != NULL &&
              g->BaryonFieldStride_ == g->OldBaryonFieldStride_ && g->BaryonFieldStride_ >= size) {
            spans.push_back(HostCopySpan{g->OldBaryonSlab_, g->BaryonSlab_,
                                         static_cast<std::size_t>(g->NumberOfBaryonFields) *
                                             static_cast<std::size_t>(g->BaryonFieldStride_) *
                                             sizeof(Real)});
          } else {
            const std::size_t fbytes = static_cast<std::size_t>(size) * sizeof(Real);
            for (int f = 0; f < g->NumberOfBaryonFields; ++f) {
              spans.push_back(HostCopySpan{g->OldBaryonField[f], g->BaryonField[f], fbytes});
            }
          }
        }
        // Queue OldAccelerationField copy spans whenever gravity sources are active.
        if (copy_old_accel && any_grav && g->NumberOfBaryonFields > 0) {
          for (int f = 0; f < g->GridRank; ++f) {
            if (g->AccelerationField[f] == NULL) {
              ENZO_FAIL("Error-- in CopyBF to Old, no AccelerationField.\n");
            }
          }
          g->EnsureOldAccelSlab(size, false);
          g->RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
          g->RequireOnHost(enzo::target::kOldAccel, enzo::target::AccessMode::kWriteOverwrite);
          if (g->AccelSlab_ != NULL && g->OldAccelSlab_ != NULL &&
              g->AccelFieldStride_ == g->OldAccelFieldStride_ && g->AccelFieldStride_ >= size) {
            spans.push_back(HostCopySpan{g->OldAccelSlab_, g->AccelSlab_,
                                         static_cast<std::size_t>(g->GridRank) *
                                             static_cast<std::size_t>(g->AccelFieldStride_) *
                                             sizeof(Real)});
          } else {
            const std::size_t fbytes = static_cast<std::size_t>(size) * sizeof(Real);
            for (int f = 0; f < g->GridRank; ++f) {
              spans.push_back(
                  HostCopySpan{g->OldAccelerationField[f], g->AccelerationField[f], fbytes});
            }
          }
        }
      }

      // Stream all queued baryon and acceleration memcpy spans in parallel across threads.
      const std::size_t nspans = spans.size();
      const HostCopySpan *const spans_ptr = spans.data();
      const int copy_nt = enzo::min(nt, static_cast<int>(nspans));
      if (copy_nt > 1) {
#ifdef _OPENMP
#pragma omp parallel for num_threads(copy_nt) schedule(dynamic, 1)
#endif
        for (std::size_t si = 0; si < nspans; ++si) {
          std::memcpy(spans_ptr[si].dst, spans_ptr[si].src, spans_ptr[si].bytes);
        }
      } else {
        for (std::size_t si = 0; si < nspans; ++si) {
          std::memcpy(spans_ptr[si].dst, spans_ptr[si].src, spans_ptr[si].bytes);
        }
      }
      return SUCCESS;
    }
  }
  for (int gi = 0; gi < num_grids; ++gi) {
    if (grids[gi]->CopyBaryonFieldToOldBaryonField(copy_old_accel) == FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
#endif
}

// Restore BaryonField from OldBaryonField on the owning rank (e.g., on step rollback).
//
// Preconditions: Returns FAIL if any OldBaryonField slot is null. Uses device-to-device
// memcpy_d2d when kOldBaryons is valid on device and slab strides match; otherwise stages
// host residency and performs per-field memcpy.
int grid::CopyOldBaryonFieldToBaryonField() {
  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  int size = 1;
  for (int dim = 0; dim < GridRank; ++dim) {
    size *= GridDimension[dim];
  }

  for (int field = 0; field < NumberOfBaryonFields; ++field) {
    if (OldBaryonField[field] == NULL) {
      enzo::print(stderr, "OldBaryonField missing.\n");
      return FAIL;
    }
  }

  const bool d2d_baryons =
      enzo::target::gpu_active() &&
      DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kOldBaryons) &&
      BaryonSlab_ != NULL && OldBaryonSlab_ != NULL &&
      BaryonFieldStride_ == OldBaryonFieldStride_ &&
      BaryonFieldStride_ == ComputePaddedFieldStride(size);

  if (d2d_baryons) {
    this->RequireOnDevice(enzo::target::kOldBaryons, enzo::target::AccessMode::kReadOnly);
    this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kWriteOverwrite);
    const std::size_t copy_bytes = static_cast<std::size_t>(NumberOfBaryonFields) *
                                   static_cast<std::size_t>(BaryonFieldStride_) * sizeof(Real);
    enzo::device_pool::memcpy_d2d(this->GetDeviceBaryonSlab(), this->GetDeviceOldBaryonSlab(),
                                  copy_bytes);
    return SUCCESS;
  }

  this->RequireOnHost(enzo::target::kOldBaryons, enzo::target::AccessMode::kReadOnly);
  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kWriteOverwrite);
  for (int field = 0; field < NumberOfBaryonFields; ++field) {
    std::memcpy(BaryonField[field], OldBaryonField[field],
                static_cast<std::size_t>(size) * sizeof(Real));
  }
  return SUCCESS;
}
