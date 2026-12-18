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
#include "EnzoDevicePool.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

Eint grid::CopyBaryonFieldToOldBaryonField() {
  Eint i, field;

  /* update the old baryon field time */

  OldTime = Time;

  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  LCAPERF_START("grid_CopyBaryonFieldToOldBaryonField");

  /* compute the field size */

  Eint size = 1;

  for (Eint dim = 0; dim < GridRank; dim++) {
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

#ifdef SAB
  const bool copy_sab = (SelfGravity || UniformGravity || PointSourceGravity || DiskGravity) &&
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
#endif /* SAB */

  const Eint host_baryon_fields = d2d_baryons ? 0 : NumberOfBaryonFields;
  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
  const Eint total_fields = host_baryon_fields
#ifdef SAB
                            + ((copy_sab && !d2d_sab) ? GridRank : 0)
#endif
      ;
#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && size >= 16384 && total_fields > 1) schedule(static)
#endif
  for (Eint f = 0; f < total_fields; f++) {
    if (f < host_baryon_fields) {
      memcpy(OldBaryonField[f], BaryonField[f], static_cast<std::size_t>(size) * sizeof(Real));
    }
#ifdef SAB
    else {
      const Eint af = f - host_baryon_fields;
      memcpy(OldAccelerationField[af], AccelerationField[af],
             static_cast<std::size_t>(size) * sizeof(Real));
    }
#endif
  }

  if (UseMHDCT) {
    this->RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
    this->EnsureOldMHDSlab();
    this->RequireOnHost(enzo::target::kOldMhdCt, enzo::target::AccessMode::kWriteOverwrite);
    for (field = 0; field < 3; field++) {
      if (MagneticField[field] == NULL)
        ENZO_FAIL("MagneticField mising in CopyBaryonFieldToOldBaryonField");

      for (i = 0; i < MagneticSize[field]; i++) {
        OldMagneticField[field][i] = MagneticField[field][i];
      }

    }  //for(field < 3;)
  }  //end if(UseMHDCT)

  LCAPERF_STOP("grid_CopyBaryonFieldToOldBaryonField");
  return SUCCESS;
}

Eint grid::CopyBaryonFieldToOldBaryonFieldBatch(grid *const grids[], Eint num_grids) {
  if (num_grids <= 0 || grids == nullptr) {
    return SUCCESS;
  }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (!enzo::target::gpu_active() || UseMHDCT) {
    for (Eint gi = 0; gi < num_grids; ++gi) {
      if (grids[gi]->CopyBaryonFieldToOldBaryonField() == FAIL) {
        return FAIL;
      }
    }
    return SUCCESS;
  }

  struct D2DCopyDesc {
    Real *dst;
    const Real *src;
    std::size_t count;
  };
  struct D2DCopyTile {
    int desc_idx;
    int pad;
    std::size_t start;
  };
  constexpr std::size_t kTileElems = 4096u; /* 16 KiB per 256-thread team */

  thread_local std::vector<D2DCopyDesc> h_descs;
  thread_local std::vector<D2DCopyTile> h_tiles;
  h_descs.clear();
  h_tiles.clear();

  for (Eint gi = 0; gi < num_grids; ++gi) {
    grid *g = grids[gi];
    if (g->ProcessorNumber != MyProcessorNumber) {
      g->OldTime = g->Time;
      continue;
    }
    Eint size = 1;
    for (Eint dim = 0; dim < g->GridRank; ++dim) {
      size *= g->GridDimension[dim];
    }
    for (Eint field = 0; field < g->NumberOfBaryonFields; ++field) {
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

#ifdef SAB
    const bool copy_sab = (SelfGravity || UniformGravity || PointSourceGravity || DiskGravity) &&
                          (g->NumberOfBaryonFields > 0);
    bool d2d_sab = false;
    if (copy_sab) {
      for (Eint field = 0; field < g->GridRank; ++field) {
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
    const bool can_batch = d2d_baryons && (!copy_sab || d2d_sab);
#else
    const bool can_batch = d2d_baryons;
#endif

    if (!can_batch) {
      if (g->CopyBaryonFieldToOldBaryonField() == FAIL) {
        return FAIL;
      }
      continue;
    }

    g->OldTime = g->Time;
    g->RequireOnDevice(enzo::target::kOldBaryons, enzo::target::AccessMode::kWriteOverwrite);
    {
      const std::size_t n_elems = static_cast<std::size_t>(g->NumberOfBaryonFields) *
                                  static_cast<std::size_t>(g->BaryonFieldStride_);
      const int didx = static_cast<int>(h_descs.size());
      h_descs.push_back({g->GetDeviceOldBaryonSlab(), g->GetDeviceBaryonSlab(), n_elems});
      for (std::size_t s = 0; s < n_elems; s += kTileElems) {
        h_tiles.push_back({didx, 0, s});
      }
    }
#ifdef SAB
    if (copy_sab) {
      g->RequireOnDevice(enzo::target::kOldAccel, enzo::target::AccessMode::kWriteOverwrite);
      const std::size_t n_elems = static_cast<std::size_t>(g->GridRank) *
                                  static_cast<std::size_t>(g->OldAccelFieldStride_);
      const int didx = static_cast<int>(h_descs.size());
      h_descs.push_back({g->GetDeviceOldAccelSlab(), g->GetDeviceAccelSlab(), n_elems});
      for (std::size_t s = 0; s < n_elems; s += kTileElems) {
        h_tiles.push_back({didx, 0, s});
      }
    }
#endif
  }

  if (h_tiles.empty()) {
    return SUCCESS;
  }

  const std::size_t desc_bytes = enzo::target::align_up_bytes(h_descs.size() * sizeof(D2DCopyDesc));
  const std::size_t tile_bytes = enzo::target::align_up_bytes(h_tiles.size() * sizeof(D2DCopyTile));
  const std::size_t total_meta = desc_bytes + tile_bytes;

  enzo::device_pool::ScopedStagingBuffer stage(total_meta);
  std::memcpy(stage.host(), h_descs.data(), h_descs.size() * sizeof(D2DCopyDesc));
  std::memcpy(stage.host() + desc_bytes, h_tiles.data(), h_tiles.size() * sizeof(D2DCopyTile));
  stage.upload(total_meta, 0, enzo::target::FieldGroupIndex::kCount);

  auto *d_descs = reinterpret_cast<const D2DCopyDesc *>(stage.device());
  auto *d_tiles = reinterpret_cast<const D2DCopyTile *>(stage.device() + desc_bytes);
  const int dev = enzo::target::target_device();
  const int ntiles = static_cast<int>(h_tiles.size());
  const std::size_t total_threads = static_cast<std::size_t>(ntiles) * 256u;

#pragma omp target teams distribute parallel for num_teams(ntiles) thread_limit(256) \
    dist_schedule(static, 256) device(dev) is_device_ptr(d_descs, d_tiles)           \
    firstprivate(total_threads, ntiles)
  for (std::size_t w = 0; w < total_threads; ++w) {
    const int bid = static_cast<int>(w >> 8);
    const int tid = static_cast<int>(w & 255u);
    if (bid >= ntiles) {
      continue;
    }
    const D2DCopyTile tile = d_tiles[bid];
    const D2DCopyDesc desc = d_descs[tile.desc_idx];
    const std::size_t s0 = tile.start;
    const std::size_t rem = (desc.count > s0) ? (desc.count - s0) : 0u;
    const std::size_t cnt = (rem < kTileElems) ? rem : kTileElems;
    Real *__restrict__ dst = desc.dst + s0;
    const Real *__restrict__ src = desc.src + s0;
    for (std::size_t i = static_cast<std::size_t>(tid); i < cnt; i += 256u) {
      dst[i] = src[i];
    }
  }
  return SUCCESS;
#else
  for (Eint gi = 0; gi < num_grids; ++gi) {
    if (grids[gi]->CopyBaryonFieldToOldBaryonField() == FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
#endif
}
