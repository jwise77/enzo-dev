/***********************************************************************
/
/  GRID CLASS (CONTIGUOUS 128B-PADDED SLABS & DEVICE RESIDENCY MANAGEMENT)
/
/  PURPOSE:
/    Allocates, grows, repacks, and safely frees contiguous 128-byte
/    padded field slabs for BaryonField, OldBaryonField, and MHDCT arrays,
/    and synchronizes host/device residency via GridDeviceState.
/
************************************************************************/

#include <cstddef>
#include <cstdint>
#include <cstring>

#include "ErrorExceptions.h"
#include "EnzoTarget.h"
#include "EnzoDevicePool.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

Eint grid::ComputePaddedFieldStride(Eint grid_size) noexcept {
  if (grid_size <= 0) {
    return 0;
  }
  return static_cast<Eint>(
      enzo::target::align_up_elements(static_cast<std::size_t>(grid_size), sizeof(Real)));
}

void grid::AllocateBaryonSlab(Eint num_fields, Eint grid_size, bool zero_init) {
  this->ReleaseBaryonSlab();
  if (num_fields <= 0 || grid_size <= 0) {
    return;
  }
  if (num_fields > MAX_NUMBER_OF_BARYON_FIELDS) {
    ENZO_VFAIL("grid::AllocateBaryonSlab: num_fields ({}) exceeds MAX_NUMBER_OF_BARYON_FIELDS ({}).\n",
               num_fields, MAX_NUMBER_OF_BARYON_FIELDS);
  }

  const Eint stride = ComputePaddedFieldStride(grid_size);
  const std::size_t total_elems =
      static_cast<std::size_t>(num_fields) * static_cast<std::size_t>(stride);
  const std::size_t bytes = total_elems * sizeof(Real);

  BaryonSlab_ = static_cast<Real *>(enzo::device_pool::alloc_host_slab(bytes));
  BaryonSlabEnd_ = BaryonSlab_ + total_elems;
  BaryonSlabBytes_ = bytes;
  BaryonFieldStride_ = stride;
  BaryonSlabCapacityFields_ = num_fields;

  if (zero_init) {
    enzo::device_pool::zero_host_slab_numa(BaryonSlab_, total_elems);
  }

  for (Eint f = 0; f < num_fields; ++f) {
    BaryonField[f] = BaryonSlab_ + static_cast<std::size_t>(f) * static_cast<std::size_t>(stride);
  }

  DeviceState_.mark_host_allocated(enzo::target::FieldGroupIndex::kBaryons, BaryonSlab_, bytes);
}

void grid::AllocateOldBaryonSlab(Eint num_fields, Eint grid_size, bool zero_init) {
  this->ReleaseOldBaryonSlab();
  if (num_fields <= 0 || grid_size <= 0) {
    return;
  }
  if (num_fields > MAX_NUMBER_OF_BARYON_FIELDS) {
    ENZO_VFAIL(
        "grid::AllocateOldBaryonSlab: num_fields ({}) exceeds MAX_NUMBER_OF_BARYON_FIELDS ({}).\n",
        num_fields, MAX_NUMBER_OF_BARYON_FIELDS);
  }

  const Eint stride = ComputePaddedFieldStride(grid_size);
  const std::size_t total_elems =
      static_cast<std::size_t>(num_fields) * static_cast<std::size_t>(stride);
  const std::size_t bytes = total_elems * sizeof(Real);

  OldBaryonSlab_ = static_cast<Real *>(enzo::device_pool::alloc_host_slab(bytes));
  OldBaryonSlabEnd_ = OldBaryonSlab_ + total_elems;
  OldBaryonSlabBytes_ = bytes;
  OldBaryonFieldStride_ = stride;
  OldBaryonSlabCapacityFields_ = num_fields;

  if (zero_init) {
    enzo::device_pool::zero_host_slab_numa(OldBaryonSlab_, total_elems);
  }

  for (Eint f = 0; f < num_fields; ++f) {
    OldBaryonField[f] =
        OldBaryonSlab_ + static_cast<std::size_t>(f) * static_cast<std::size_t>(stride);
  }

  DeviceState_.mark_host_allocated(enzo::target::FieldGroupIndex::kOldBaryons, OldBaryonSlab_,
                                   bytes);
}

void grid::EnsureOldBaryonSlab(Eint num_fields, Eint grid_size) {
  if (num_fields <= 0 || grid_size <= 0) {
    return;
  }
  const Eint stride = ComputePaddedFieldStride(grid_size);
  bool already_contiguous = (OldBaryonSlab_ != NULL && OldBaryonFieldStride_ == stride &&
                             OldBaryonSlabCapacityFields_ >= num_fields);
  if (already_contiguous) {
    for (Eint f = 0; f < num_fields; ++f) {
      Real *expected =
          OldBaryonSlab_ + static_cast<std::size_t>(f) * static_cast<std::size_t>(stride);
      if (OldBaryonField[f] == NULL) {
        OldBaryonField[f] = expected;
      } else if (OldBaryonField[f] != expected) {
        already_contiguous = false;
        break;
      }
    }
  }
  if (already_contiguous) {
    return;
  }
  this->AllocateOldBaryonSlab(num_fields, grid_size, false);
}

void grid::EnsureBaryonSlabCapacity(Eint required_fields, Eint grid_size,
                                    Eint active_fields_to_preserve) {
  if (required_fields <= 0 || grid_size <= 0) {
    return;
  }
  if (required_fields > MAX_NUMBER_OF_BARYON_FIELDS) {
    ENZO_VFAIL(
        "grid::EnsureBaryonSlabCapacity: required_fields ({}) exceeds "
        "MAX_NUMBER_OF_BARYON_FIELDS ({}).\n",
        required_fields, MAX_NUMBER_OF_BARYON_FIELDS);
  }

  const Eint preserve =
      (active_fields_to_preserve >= 0) ? active_fields_to_preserve : NumberOfBaryonFields;
  const Eint stride = ComputePaddedFieldStride(grid_size);

  if (BaryonSlab_ != NULL && BaryonFieldStride_ == stride &&
      BaryonSlabCapacityFields_ >= required_fields) {
    bool layout_matches = true;
    for (Eint f = 0; f < preserve; ++f) {
      Real *expected = BaryonSlab_ + static_cast<std::size_t>(f) * static_cast<std::size_t>(stride);
      if (BaryonField[f] != NULL && BaryonField[f] != expected) {
        layout_matches = false;
        break;
      }
    }
    if (layout_matches) {
      for (Eint f = 0; f < required_fields; ++f) {
        if (BaryonField[f] == NULL) {
          BaryonField[f] =
              BaryonSlab_ + static_cast<std::size_t>(f) * static_cast<std::size_t>(stride);
          std::memset(BaryonField[f], 0, static_cast<std::size_t>(grid_size) * sizeof(Real));
        }
      }
      DeviceState_.mark_host_dirty(enzo::target::FieldGroupIndex::kBaryons);
      return;
    }
  }

  // Bring device data back to host before repacking if active fields live on device.
  if (BaryonSlab_ != NULL) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }

  const std::size_t total_elems =
      static_cast<std::size_t>(required_fields) * static_cast<std::size_t>(stride);
  const std::size_t new_bytes = total_elems * sizeof(Real);
  Real *new_slab = static_cast<Real *>(enzo::device_pool::alloc_host_slab(new_bytes));
  enzo::device_pool::zero_host_slab_numa(new_slab, total_elems);

  const Eint copy_count = (preserve < required_fields) ? preserve : required_fields;
  const std::size_t copy_bytes = static_cast<std::size_t>(grid_size) * sizeof(Real);
  for (Eint f = 0; f < copy_count; ++f) {
    Real *dst = new_slab + static_cast<std::size_t>(f) * static_cast<std::size_t>(stride);
    if (BaryonField[f] != NULL) {
      std::memcpy(dst, BaryonField[f], copy_bytes);
      if (!IsSlabOwnedBaryonPtr(BaryonField[f]) && !IsRandomForcingAlias(BaryonField[f])) {
        delete[] BaryonField[f];
      }
    }
    BaryonField[f] = dst;
  }
  for (Eint f = copy_count; f < required_fields; ++f) {
    if (BaryonField[f] != NULL && !IsSlabOwnedBaryonPtr(BaryonField[f]) &&
        !IsRandomForcingAlias(BaryonField[f])) {
      delete[] BaryonField[f];
    }
    BaryonField[f] = new_slab + static_cast<std::size_t>(f) * static_cast<std::size_t>(stride);
  }

  if (BaryonSlab_ != NULL) {
    enzo::device_pool::free_host_slab(BaryonSlab_, BaryonSlabBytes_);
  }
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kBaryons);

  BaryonSlab_ = new_slab;
  BaryonSlabEnd_ = new_slab + total_elems;
  BaryonSlabBytes_ = new_bytes;
  BaryonFieldStride_ = stride;
  BaryonSlabCapacityFields_ = required_fields;
  DeviceState_.mark_host_allocated(enzo::target::FieldGroupIndex::kBaryons, BaryonSlab_, new_bytes);
}

void grid::RepackBaryonSlab(Eint active_fields, Eint grid_size) {
  if (active_fields <= 0 || grid_size <= 0) {
    this->ReleaseBaryonSlab();
    return;
  }
  this->EnsureBaryonSlabCapacity(active_fields, grid_size, active_fields);
}

void grid::AllocateMHDSlab(bool zero_init) {
  this->ReleaseMHDSlab();

  Eint total_elems = 0;
  for (Eint f = 0; f < 3; ++f) {
    MHDFieldOffsets_[f] = total_elems;
    if (MagneticSize[f] > 0) {
      total_elems += ComputePaddedFieldStride(MagneticSize[f]);
    }
  }
  for (Eint f = 0; f < 3; ++f) {
    MHDFieldOffsets_[3 + f] = total_elems;
    if (ElectricSize[f] > 0) {
      total_elems += ComputePaddedFieldStride(ElectricSize[f]);
    }
  }
  for (Eint f = 0; f < 3; ++f) {
    MHDFieldOffsets_[6 + f] = total_elems;
    if (ElectricSize[f] > 0) {
      total_elems += ComputePaddedFieldStride(ElectricSize[f]);
    }
  }

  if (total_elems <= 0) {
    return;
  }

  const std::size_t bytes = static_cast<std::size_t>(total_elems) * sizeof(Real);
  MHDFieldSlab_ = static_cast<Real *>(enzo::device_pool::alloc_host_slab(bytes));
  MHDFieldSlabEnd_ = MHDFieldSlab_ + total_elems;
  MHDFieldSlabBytes_ = bytes;

  if (zero_init) {
    enzo::device_pool::zero_host_slab_numa(MHDFieldSlab_, static_cast<std::size_t>(total_elems));
  }

  for (Eint f = 0; f < 3; ++f) {
    MagneticField[f] = (MagneticSize[f] > 0) ? (MHDFieldSlab_ + MHDFieldOffsets_[f]) : NULL;
    ElectricField[f] = (ElectricSize[f] > 0) ? (MHDFieldSlab_ + MHDFieldOffsets_[3 + f]) : NULL;
    AvgElectricField[f] = (ElectricSize[f] > 0) ? (MHDFieldSlab_ + MHDFieldOffsets_[6 + f]) : NULL;
  }

  DeviceState_.mark_host_allocated(enzo::target::FieldGroupIndex::kMhdCt, MHDFieldSlab_, bytes);
}

void grid::EnsureOldMHDSlab() {
  Eint total_elems = 0;
  Eint offsets[3] = {0, 0, 0};
  for (Eint f = 0; f < 3; ++f) {
    offsets[f] = total_elems;
    if (MagneticSize[f] > 0) {
      total_elems += ComputePaddedFieldStride(MagneticSize[f]);
    }
  }
  if (total_elems <= 0) {
    return;
  }

  const std::size_t bytes = static_cast<std::size_t>(total_elems) * sizeof(Real);
  if (OldMHDFieldSlab_ != NULL && OldMHDFieldSlabBytes_ == bytes) {
    bool matches = true;
    for (Eint f = 0; f < 3; ++f) {
      Real *expected = (MagneticSize[f] > 0) ? (OldMHDFieldSlab_ + offsets[f]) : NULL;
      if (OldMagneticField[f] == NULL) {
        OldMagneticField[f] = expected;
      } else if (OldMagneticField[f] != expected) {
        matches = false;
        break;
      }
    }
    if (matches) {
      return;
    }
  }

  this->ReleaseOldMHDSlab();
  OldMHDFieldSlab_ = static_cast<Real *>(enzo::device_pool::alloc_host_slab(bytes));
  OldMHDFieldSlabEnd_ = OldMHDFieldSlab_ + total_elems;
  OldMHDFieldSlabBytes_ = bytes;
  for (Eint f = 0; f < 3; ++f) {
    OldMHDFieldOffsets_[f] = offsets[f];
    OldMagneticField[f] = (MagneticSize[f] > 0) ? (OldMHDFieldSlab_ + offsets[f]) : NULL;
  }
  DeviceState_.mark_host_allocated(enzo::target::FieldGroupIndex::kOldMhdCt, OldMHDFieldSlab_,
                                   bytes);
}

void grid::FreeBaryonFieldSlot(Eint slot) noexcept {
  if (slot < 0 || slot >= MAX_NUMBER_OF_BARYON_FIELDS) {
    return;
  }
  Real *ptr = BaryonField[slot];
  if (ptr != NULL) {
    if (!IsSlabOwnedBaryonPtr(ptr) && !IsRandomForcingAlias(ptr)) {
      delete[] ptr;
    }
    BaryonField[slot] = NULL;
  }
}

void grid::FreeOldBaryonFieldSlot(Eint slot) noexcept {
  if (slot < 0 || slot >= MAX_NUMBER_OF_BARYON_FIELDS) {
    return;
  }
  Real *ptr = OldBaryonField[slot];
  if (ptr != NULL) {
    if (!IsSlabOwnedOldBaryonPtr(ptr)) {
      delete[] ptr;
    }
    OldBaryonField[slot] = NULL;
  }
}

void grid::FreeMagneticFieldSlot(Eint slot) noexcept {
  if (slot < 0 || slot >= 3) {
    return;
  }
  Real *ptr = MagneticField[slot];
  if (ptr != NULL) {
    if (!IsSlabOwnedMHDPtr(ptr)) {
      delete[] ptr;
    }
    MagneticField[slot] = NULL;
  }
}

void grid::FreeOldMagneticFieldSlot(Eint slot) noexcept {
  if (slot < 0 || slot >= 3) {
    return;
  }
  Real *ptr = OldMagneticField[slot];
  if (ptr != NULL) {
    if (!IsSlabOwnedOldMHDPtr(ptr)) {
      delete[] ptr;
    }
    OldMagneticField[slot] = NULL;
  }
}

void grid::FreeElectricFieldSlot(Eint slot) noexcept {
  if (slot < 0 || slot >= 3) {
    return;
  }
  Real *ptr = ElectricField[slot];
  if (ptr != NULL) {
    if (!IsSlabOwnedMHDPtr(ptr)) {
      delete[] ptr;
    }
    ElectricField[slot] = NULL;
  }
}

void grid::FreeAvgElectricFieldSlot(Eint slot) noexcept {
  if (slot < 0 || slot >= 3) {
    return;
  }
  Real *ptr = AvgElectricField[slot];
  if (ptr != NULL) {
    if (!IsSlabOwnedMHDPtr(ptr)) {
      delete[] ptr;
    }
    AvgElectricField[slot] = NULL;
  }
}

void grid::ReleaseBaryonSlab() noexcept {
  for (Eint i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; ++i) {
    if (BaryonField[i] != NULL) {
      if (!IsSlabOwnedBaryonPtr(BaryonField[i]) && !IsRandomForcingAlias(BaryonField[i])) {
        delete[] BaryonField[i];
      }
      BaryonField[i] = NULL;
    }
  }
  if (BaryonSlab_ != NULL) {
    enzo::device_pool::free_host_slab(BaryonSlab_, BaryonSlabBytes_);
    BaryonSlab_ = NULL;
    BaryonSlabEnd_ = NULL;
    BaryonSlabBytes_ = 0;
  }
  BaryonFieldStride_ = 0;
  BaryonSlabCapacityFields_ = 0;
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kBaryons);
}

void grid::ReleaseOldBaryonSlab() noexcept {
  for (Eint i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; ++i) {
    if (OldBaryonField[i] != NULL) {
      if (!IsSlabOwnedOldBaryonPtr(OldBaryonField[i])) {
        delete[] OldBaryonField[i];
      }
      OldBaryonField[i] = NULL;
    }
  }
  if (OldBaryonSlab_ != NULL) {
    enzo::device_pool::free_host_slab(OldBaryonSlab_, OldBaryonSlabBytes_);
    OldBaryonSlab_ = NULL;
    OldBaryonSlabEnd_ = NULL;
    OldBaryonSlabBytes_ = 0;
  }
  OldBaryonFieldStride_ = 0;
  OldBaryonSlabCapacityFields_ = 0;
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kOldBaryons);
}

void grid::ReleaseMHDSlab() noexcept {
  for (Eint i = 0; i < 3; ++i) {
    this->FreeMagneticFieldSlot(i);
    this->FreeElectricFieldSlot(i);
    this->FreeAvgElectricFieldSlot(i);
  }
  if (MHDFieldSlab_ != NULL) {
    enzo::device_pool::free_host_slab(MHDFieldSlab_, MHDFieldSlabBytes_);
    MHDFieldSlab_ = NULL;
    MHDFieldSlabEnd_ = NULL;
    MHDFieldSlabBytes_ = 0;
  }
  for (Eint i = 0; i < 9; ++i) {
    MHDFieldOffsets_[i] = 0;
  }
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kMhdCt);
}

void grid::ReleaseOldMHDSlab() noexcept {
  for (Eint i = 0; i < 3; ++i) {
    this->FreeOldMagneticFieldSlot(i);
    if (OldElectricField[i] != NULL) {
      delete[] OldElectricField[i];
      OldElectricField[i] = NULL;
    }
  }
  if (OldMHDFieldSlab_ != NULL) {
    enzo::device_pool::free_host_slab(OldMHDFieldSlab_, OldMHDFieldSlabBytes_);
    OldMHDFieldSlab_ = NULL;
    OldMHDFieldSlabEnd_ = NULL;
    OldMHDFieldSlabBytes_ = 0;
  }
  for (Eint i = 0; i < 3; ++i) {
    OldMHDFieldOffsets_[i] = 0;
  }
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kOldMhdCt);
}

void grid::RequireOnDevice(std::uint32_t group_mask, enzo::target::AccessMode mode) {
  if ((group_mask & enzo::target::kBaryons) != 0 && BaryonSlab_ != NULL &&
      NumberOfBaryonFields > 0 && BaryonFieldStride_ > 0) {
    const std::size_t active_bytes = static_cast<std::size_t>(NumberOfBaryonFields) *
                                     static_cast<std::size_t>(BaryonFieldStride_) * sizeof(Real);
    DeviceState_.require_on_device(enzo::target::FieldGroupIndex::kBaryons, mode, BaryonSlab_,
                                   active_bytes, GridLevel);
  }
  if ((group_mask & enzo::target::kOldBaryons) != 0 && OldBaryonSlab_ != NULL &&
      NumberOfBaryonFields > 0 && OldBaryonFieldStride_ > 0) {
    const std::size_t active_bytes = static_cast<std::size_t>(NumberOfBaryonFields) *
                                     static_cast<std::size_t>(OldBaryonFieldStride_) * sizeof(Real);
    DeviceState_.require_on_device(enzo::target::FieldGroupIndex::kOldBaryons, mode, OldBaryonSlab_,
                                   active_bytes, GridLevel);
  }
  if ((group_mask & enzo::target::kMhdCt) != 0 && MHDFieldSlab_ != NULL && MHDFieldSlabBytes_ > 0) {
    DeviceState_.require_on_device(enzo::target::FieldGroupIndex::kMhdCt, mode, MHDFieldSlab_,
                                   MHDFieldSlabBytes_, GridLevel);
  }
  if ((group_mask & enzo::target::kOldMhdCt) != 0 && OldMHDFieldSlab_ != NULL &&
      OldMHDFieldSlabBytes_ > 0) {
    DeviceState_.require_on_device(enzo::target::FieldGroupIndex::kOldMhdCt, mode, OldMHDFieldSlab_,
                                   OldMHDFieldSlabBytes_, GridLevel);
  }
}

void grid::RequireOnHost(std::uint32_t group_mask, enzo::target::AccessMode mode) {
  if ((group_mask & enzo::target::kBaryons) != 0 && BaryonSlab_ != NULL &&
      NumberOfBaryonFields > 0 && BaryonFieldStride_ > 0) {
    const std::size_t active_bytes = static_cast<std::size_t>(NumberOfBaryonFields) *
                                     static_cast<std::size_t>(BaryonFieldStride_) * sizeof(Real);
    DeviceState_.require_on_host(enzo::target::FieldGroupIndex::kBaryons, mode, BaryonSlab_,
                                 active_bytes, GridLevel);
  }
  if ((group_mask & enzo::target::kOldBaryons) != 0 && OldBaryonSlab_ != NULL &&
      NumberOfBaryonFields > 0 && OldBaryonFieldStride_ > 0) {
    const std::size_t active_bytes = static_cast<std::size_t>(NumberOfBaryonFields) *
                                     static_cast<std::size_t>(OldBaryonFieldStride_) * sizeof(Real);
    DeviceState_.require_on_host(enzo::target::FieldGroupIndex::kOldBaryons, mode, OldBaryonSlab_,
                                 active_bytes, GridLevel);
  }
  if ((group_mask & enzo::target::kMhdCt) != 0 && MHDFieldSlab_ != NULL && MHDFieldSlabBytes_ > 0) {
    DeviceState_.require_on_host(enzo::target::FieldGroupIndex::kMhdCt, mode, MHDFieldSlab_,
                                 MHDFieldSlabBytes_, GridLevel);
  }
  if ((group_mask & enzo::target::kOldMhdCt) != 0 && OldMHDFieldSlab_ != NULL &&
      OldMHDFieldSlabBytes_ > 0) {
    DeviceState_.require_on_host(enzo::target::FieldGroupIndex::kOldMhdCt, mode, OldMHDFieldSlab_,
                                 OldMHDFieldSlabBytes_, GridLevel);
  }
}
