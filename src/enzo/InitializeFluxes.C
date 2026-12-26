/***********************************************************************
/
/  INITIALIZE FLUXES FUNCTION
/
/  written by: Sam Skillman 
/  date:       October, 2013 
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

// Initialize all the data associated with the fluxes structure in the argument

#include <cstring>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoDevicePool.h"
#include "Fluxes.h"

namespace {

/* Return the number of cells on the face perpendicular to dim from Fluxes global bounds. */
inline int compute_face_size(const fluxes *F, int dim, int rank) noexcept {
  int size = 1;
  for (int j = 0; j < rank; ++j) {
    const int len = static_cast<int>(F->LeftFluxEndGlobalIndex[dim][j] -
                                     F->LeftFluxStartGlobalIndex[dim][j] + 1);
    size *= (len > 0) ? len : 0;
  }
  return size;
}

/* Materialize the contiguous host FluxHostSlab from enzo::device_pool and bind
   LeftFluxes/RightFluxes pointer views for each active dimension and baryon field. */
void ensure_flux_host_slab(fluxes *Fluxes) {
  if (Fluxes == nullptr || Fluxes->FluxSlabBytes == 0 || Fluxes->FluxHostSlab != nullptr) {
    return;
  }
  const int rank = Fluxes->FluxRank;
  const int nfields = Fluxes->FluxNumFields;
  Fluxes->FluxHostSlab =
      static_cast<Real *>(enzo::device_pool::alloc_host_slab(Fluxes->FluxSlabBytes));
  for (int dim = 0; dim < rank; ++dim) {
    const std::size_t fsz = static_cast<std::size_t>(Fluxes->FluxFaceSize[dim]);
    for (int field = 0; field < nfields; ++field) {
      Fluxes->LeftFluxes[field][dim] =
          Fluxes->FluxHostSlab + Fluxes->FluxDimOffset[dim] + static_cast<std::size_t>(field) * fsz;
      Fluxes->RightFluxes[field][dim] = Fluxes->FluxHostSlab + Fluxes->FluxDimOffset[dim] +
                                        static_cast<std::size_t>(nfields + field) * fsz;
    }
    for (int field = nfields; field < MAX_NUMBER_OF_BARYON_FIELDS; ++field) {
      Fluxes->LeftFluxes[field][dim] = NULL;
      Fluxes->RightFluxes[field][dim] = NULL;
    }
  }
  for (int dim = rank; dim < MAX_DIMENSION; ++dim) {
    for (int field = 0; field < MAX_NUMBER_OF_BARYON_FIELDS; ++field) {
      Fluxes->LeftFluxes[field][dim] = NULL;
      Fluxes->RightFluxes[field][dim] = NULL;
    }
  }
}

}  // namespace

/* Reset all index bounds, LeftFluxes/RightFluxes pointers, and host/device slab
   metadata on Fluxes to an empty unallocated state before slab allocation. */
void InitializeFluxes(fluxes *Fluxes) {
  for (int i = 0; i < MAX_DIMENSION; i++) {
    for (int j = 0; j < MAX_DIMENSION; j++) {
      Fluxes->LeftFluxStartGlobalIndex[i][j] = 0;
      Fluxes->LeftFluxEndGlobalIndex[i][j] = 0;
      Fluxes->RightFluxStartGlobalIndex[i][j] = 0;
      Fluxes->RightFluxEndGlobalIndex[i][j] = 0;
    }
    Fluxes->FluxDimOffset[i] = 0;
    Fluxes->FluxFaceSize[i] = 0;
  }

  for (int i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; i++) {
    for (int j = 0; j < MAX_DIMENSION; j++) {
      Fluxes->LeftFluxes[i][j] = NULL;
      Fluxes->RightFluxes[i][j] = NULL;
    }
  }

  Fluxes->FluxHostSlab = nullptr;
  Fluxes->FluxDeviceSlab = nullptr;
  Fluxes->FluxSlabBytes = 0;
  Fluxes->FluxTotalElems = 0;
  Fluxes->FluxNumFields = 0;
  Fluxes->FluxRank = 0;
  Fluxes->FluxHostValid = false;
  Fluxes->FluxDeviceValid = false;
}

/* Allocate or reuse a contiguous pooled flux slab for rank dimensions and nfields
   fields, zeroing and targeting host, device, or unified memory via prefer_device. */
void AllocateFluxesSlab(fluxes *Fluxes, int rank, int nfields, bool zero_init, bool prefer_device) {
  if (Fluxes == nullptr || rank <= 0 || nfields <= 0) {
    return;
  }

  // Compute per-dimension face sizes, slab offsets, and total element count (2 faces/field).
  int face_sizes[MAX_DIMENSION] = {0, 0, 0};
  std::size_t dim_offsets[MAX_DIMENSION] = {0, 0, 0};
  std::size_t total_elems = 0;
  for (int dim = 0; dim < rank; ++dim) {
    for (int j = rank; j < MAX_DIMENSION; ++j) {
      Fluxes->LeftFluxStartGlobalIndex[dim][j] = 0;
      Fluxes->LeftFluxEndGlobalIndex[dim][j] = 0;
      Fluxes->RightFluxStartGlobalIndex[dim][j] = 0;
      Fluxes->RightFluxEndGlobalIndex[dim][j] = 0;
    }
    face_sizes[dim] = compute_face_size(Fluxes, dim, rank);
    dim_offsets[dim] = total_elems;
    total_elems +=
        2u * static_cast<std::size_t>(nfields) * static_cast<std::size_t>(face_sizes[dim]);
  }
  const std::size_t bytes = total_elems * sizeof(Real);

  // Reuse existing slab when geometry matches; otherwise reallocate metadata and host slab.
  const bool same_shape =
      ((Fluxes->FluxHostSlab != nullptr || Fluxes->FluxDeviceSlab != nullptr) &&
       Fluxes->FluxRank == rank && Fluxes->FluxNumFields == nfields &&
       Fluxes->FluxTotalElems == total_elems && Fluxes->FluxFaceSize[0] == face_sizes[0] &&
       Fluxes->FluxFaceSize[1] == face_sizes[1] && Fluxes->FluxFaceSize[2] == face_sizes[2]);

  const bool device_only_init =
      (prefer_device && enzo::target::gpu_active() && !enzo::target::unified_memory_compiled());

  if (!same_shape) {
    DeleteFluxes(Fluxes);
    Fluxes->FluxRank = rank;
    Fluxes->FluxNumFields = nfields;
    Fluxes->FluxTotalElems = total_elems;
    Fluxes->FluxSlabBytes = bytes;
    for (int dim = 0; dim < MAX_DIMENSION; ++dim) {
      Fluxes->FluxFaceSize[dim] = face_sizes[dim];
      Fluxes->FluxDimOffset[dim] = dim_offsets[dim];
    }
    if (bytes > 0 && !device_only_init) {
      ensure_flux_host_slab(Fluxes);
    }
  } else if (bytes > 0 && !device_only_init && Fluxes->FluxHostSlab == nullptr) {
    ensure_flux_host_slab(Fluxes);
  }

  if (bytes == 0) {
    Fluxes->FluxHostValid = true;
    Fluxes->FluxDeviceValid = enzo::target::gpu_active();
    return;
  }

  // Initialize allocated bytes on device, unified memory, or host and update validity flags.
  if (prefer_device && enzo::target::gpu_active()) {
    if (enzo::target::unified_memory_compiled()) {
      Fluxes->FluxDeviceSlab = Fluxes->FluxHostSlab;
      if (zero_init) {
        enzo::device_pool::zero_device_slab(Fluxes->FluxDeviceSlab, bytes);
      }
      Fluxes->FluxHostValid = true;
      Fluxes->FluxDeviceValid = true;
    } else {
      if (Fluxes->FluxDeviceSlab == nullptr) {
        Fluxes->FluxDeviceSlab = static_cast<Real *>(enzo::device_pool::alloc_device_slab(bytes));
      }
      if (zero_init) {
        enzo::device_pool::zero_device_slab(Fluxes->FluxDeviceSlab, bytes);
      }
      Fluxes->FluxDeviceValid = true;
      Fluxes->FluxHostValid = false;
    }
  } else {
    if (zero_init) {
      std::memset(Fluxes->FluxHostSlab, 0, bytes);
    }
    Fluxes->FluxHostValid = true;
    Fluxes->FluxDeviceValid =
        (enzo::target::unified_memory_compiled() && enzo::target::gpu_active());
    if (Fluxes->FluxDeviceValid) {
      Fluxes->FluxDeviceSlab = Fluxes->FluxHostSlab;
    }
  }
}

/* Ensure Fluxes has valid device residency for the given AccessMode when GPU offload
   is active, adopting any legacy per-face arrays into a slab and syncing H2D as needed. */
void RequireFluxesOnDevice(fluxes *Fluxes, int rank, int nfields, enzo::target::AccessMode mode) {
  if (Fluxes == nullptr || !enzo::target::gpu_active()) {
    return;
  }

  /* Adopt legacy non-slab allocations into a contiguous pooled slab if present. */
  if (Fluxes->FluxHostSlab == nullptr && Fluxes->FluxDeviceSlab == nullptr && rank > 0 &&
      nfields > 0) {
    bool has_legacy = false;
    for (int dim = 0; dim < rank && !has_legacy; ++dim) {
      if (Fluxes->LeftFluxes[0][dim] != NULL) {
        has_legacy = true;
      }
    }
    if (has_legacy) {
      Real *saved_left[MAX_NUMBER_OF_BARYON_FIELDS][MAX_DIMENSION];
      Real *saved_right[MAX_NUMBER_OF_BARYON_FIELDS][MAX_DIMENSION];
      for (int f = 0; f < nfields; ++f) {
        for (int d = 0; d < rank; ++d) {
          saved_left[f][d] = Fluxes->LeftFluxes[f][d];
          saved_right[f][d] = Fluxes->RightFluxes[f][d];
          Fluxes->LeftFluxes[f][d] = NULL;
          Fluxes->RightFluxes[f][d] = NULL;
        }
      }
      AllocateFluxesSlab(Fluxes, rank, nfields, /*zero_init=*/false, /*prefer_device=*/false);
      for (int d = 0; d < rank; ++d) {
        const std::size_t fsz = static_cast<std::size_t>(Fluxes->FluxFaceSize[d]);
        for (int f = 0; f < nfields; ++f) {
          if (saved_left[f][d] != NULL) {
            if (fsz > 0) {
              std::memcpy(Fluxes->LeftFluxes[f][d], saved_left[f][d], fsz * sizeof(Real));
            }
            delete[] saved_left[f][d];
          }
          if (saved_right[f][d] != NULL) {
            if (fsz > 0) {
              std::memcpy(Fluxes->RightFluxes[f][d], saved_right[f][d], fsz * sizeof(Real));
            }
            delete[] saved_right[f][d];
          }
        }
      }
      Fluxes->FluxHostValid = true;
      Fluxes->FluxDeviceValid = false;
    } else {
      AllocateFluxesSlab(Fluxes, rank, nfields,
                         /*zero_init=*/(mode != enzo::target::AccessMode::kWriteOverwrite),
                         /*prefer_device=*/true);
      return;
    }
  }

  if (Fluxes->FluxSlabBytes == 0 ||
      (Fluxes->FluxHostSlab == nullptr && Fluxes->FluxDeviceSlab == nullptr)) {
    return;
  }

  if (enzo::target::unified_memory_compiled()) {
    Fluxes->FluxDeviceSlab = Fluxes->FluxHostSlab;
    Fluxes->FluxHostValid = true;
    Fluxes->FluxDeviceValid = true;
    return;
  }

  if (Fluxes->FluxDeviceSlab == nullptr) {
    Fluxes->FluxDeviceSlab =
        static_cast<Real *>(enzo::device_pool::alloc_device_slab(Fluxes->FluxSlabBytes));
  }

  if (mode == enzo::target::AccessMode::kWriteOverwrite) {
    Fluxes->FluxDeviceValid = true;
    Fluxes->FluxHostValid = false;
    return;
  }

  if (!Fluxes->FluxDeviceValid && Fluxes->FluxHostValid) {
    enzo::device_pool::memcpy_h2d(Fluxes->FluxDeviceSlab, Fluxes->FluxHostSlab,
                                  Fluxes->FluxSlabBytes, 0, enzo::target::FieldGroupIndex::kFluxes);
    Fluxes->FluxDeviceValid = true;
  } else if (!Fluxes->FluxDeviceValid) {
    enzo::device_pool::zero_device_slab(Fluxes->FluxDeviceSlab, Fluxes->FluxSlabBytes);
    Fluxes->FluxDeviceValid = true;
  }

  if (mode == enzo::target::AccessMode::kReadWrite) {
    Fluxes->FluxHostValid = false;
  }
}

/* Ensure Fluxes has valid host residency for the given AccessMode, materializing
   FluxHostSlab if absent and syncing D2H from FluxDeviceSlab on discrete-memory GPUs. */
void RequireFluxesOnHost(fluxes *Fluxes, enzo::target::AccessMode mode) {
  if (Fluxes == nullptr || Fluxes->FluxSlabBytes == 0) {
    return;
  }
  if (Fluxes->FluxHostSlab == nullptr) {
    ensure_flux_host_slab(Fluxes);
  }
  if (Fluxes->FluxHostSlab == nullptr) {
    return;
  }
  if (!enzo::target::gpu_active() || enzo::target::unified_memory_compiled()) {
    Fluxes->FluxHostValid = true;
    return;
  }

  if (mode == enzo::target::AccessMode::kWriteOverwrite) {
    Fluxes->FluxHostValid = true;
    Fluxes->FluxDeviceValid = false;
    return;
  }

  if (!Fluxes->FluxHostValid && Fluxes->FluxDeviceValid && Fluxes->FluxDeviceSlab != nullptr) {
    enzo::device_pool::memcpy_d2h(Fluxes->FluxHostSlab, Fluxes->FluxDeviceSlab,
                                  Fluxes->FluxSlabBytes, 0, enzo::target::FieldGroupIndex::kFluxes);
    Fluxes->FluxHostValid = true;
  }

  if (mode == enzo::target::AccessMode::kReadWrite) {
    Fluxes->FluxDeviceValid = false;
  }
}
