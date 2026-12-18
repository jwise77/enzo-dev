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
#include "EnzoOpenMP.h"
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
    ENZO_VFAIL(
        "grid::AllocateBaryonSlab: num_fields ({}) exceeds MAX_NUMBER_OF_BARYON_FIELDS ({}).\n",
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
      bool any_new = false;
      for (Eint f = 0; f < required_fields; ++f) {
        if (BaryonField[f] == NULL) {
          any_new = true;
          break;
        }
      }
      if (any_new) {
        this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
        for (Eint f = 0; f < required_fields; ++f) {
          if (BaryonField[f] == NULL) {
            BaryonField[f] =
                BaryonSlab_ + static_cast<std::size_t>(f) * static_cast<std::size_t>(stride);
            std::memset(BaryonField[f], 0, static_cast<std::size_t>(grid_size) * sizeof(Real));
          }
        }
      }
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

void grid::AllocatePotentialSlab(Eint size, bool zero_init) {
  this->ReleasePotentialSlab();
  if (size <= 0) {
    return;
  }
  const Eint stride = ComputePaddedFieldStride(size);
  const std::size_t bytes = static_cast<std::size_t>(stride) * sizeof(Real);
  PotentialSlab_ = static_cast<Real *>(enzo::device_pool::alloc_host_slab(bytes));
  PotentialSlabEnd_ = PotentialSlab_ + stride;
  PotentialSlabBytes_ = bytes;
  PotentialSlabSize_ = size;
  if (zero_init) {
    enzo::device_pool::zero_host_slab_numa(PotentialSlab_, static_cast<std::size_t>(stride));
  }
  PotentialField = PotentialSlab_;
  DeviceState_.mark_host_allocated(enzo::target::FieldGroupIndex::kPotential, PotentialSlab_,
                                   bytes);
}

void grid::EnsurePotentialSlab(Eint size, bool zero_init) {
  if (size <= 0) {
    return;
  }
  if (PotentialSlab_ != NULL && PotentialField == PotentialSlab_ && PotentialSlabSize_ >= size) {
    if (zero_init) {
      enzo::device_pool::zero_host_slab_numa(PotentialSlab_, static_cast<std::size_t>(size));
      DeviceState_.mark_host_dirty(enzo::target::FieldGroupIndex::kPotential);
    }
    return;
  }
  this->AllocatePotentialSlab(size, zero_init);
}

void grid::ReleasePotentialSlab() noexcept {
  if (PotentialField != NULL && !IsSlabOwnedPotentialPtr(PotentialField)) {
    delete[] PotentialField;
  }
  PotentialField = NULL;
  if (PotentialSlab_ != NULL) {
    enzo::device_pool::free_host_slab(PotentialSlab_, PotentialSlabBytes_);
    PotentialSlab_ = NULL;
    PotentialSlabEnd_ = NULL;
    PotentialSlabBytes_ = 0;
  }
  PotentialSlabSize_ = 0;
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kPotential);
}

void grid::AllocateGravMassSlab(Eint size, bool zero_init) {
  this->ReleaseGravMassSlab();
  if (size <= 0) {
    return;
  }
  const Eint stride = ComputePaddedFieldStride(size);
  const std::size_t bytes = static_cast<std::size_t>(stride) * sizeof(Real);
  GravMassSlab_ = static_cast<Real *>(enzo::device_pool::alloc_host_slab(bytes));
  GravMassSlabEnd_ = GravMassSlab_ + stride;
  GravMassSlabBytes_ = bytes;
  GravMassSlabSize_ = size;
  if (zero_init) {
    enzo::device_pool::zero_host_slab_numa(GravMassSlab_, static_cast<std::size_t>(stride));
  }
  GravitatingMassField = GravMassSlab_;
  DeviceState_.mark_host_allocated(enzo::target::FieldGroupIndex::kGravMass, GravMassSlab_, bytes);
}

void grid::EnsureGravMassSlab(Eint size, bool zero_init) {
  if (size <= 0) {
    return;
  }
  if (GravMassSlab_ != NULL && GravitatingMassField == GravMassSlab_ && GravMassSlabSize_ >= size) {
    if (zero_init) {
      enzo::device_pool::zero_host_slab_numa(GravMassSlab_, static_cast<std::size_t>(size));
      DeviceState_.mark_host_dirty(enzo::target::FieldGroupIndex::kGravMass);
    }
    return;
  }
  this->AllocateGravMassSlab(size, zero_init);
}

void grid::ReleaseGravMassSlab() noexcept {
  if (GravitatingMassField != NULL && !IsSlabOwnedGravMassPtr(GravitatingMassField)) {
    delete[] GravitatingMassField;
  }
  GravitatingMassField = NULL;
  if (GravMassSlab_ != NULL) {
    enzo::device_pool::free_host_slab(GravMassSlab_, GravMassSlabBytes_);
    GravMassSlab_ = NULL;
    GravMassSlabEnd_ = NULL;
    GravMassSlabBytes_ = 0;
  }
  GravMassSlabSize_ = 0;
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kGravMass);
}

void grid::AllocateGravMassParticlesSlab(Eint size, bool zero_init) {
  this->ReleaseGravMassParticlesSlab();
  if (size <= 0) {
    return;
  }
  const Eint stride = ComputePaddedFieldStride(size);
  const std::size_t bytes = static_cast<std::size_t>(stride) * sizeof(Real);
  GravMassParticlesSlab_ = static_cast<Real *>(enzo::device_pool::alloc_host_slab(bytes));
  GravMassParticlesSlabEnd_ = GravMassParticlesSlab_ + stride;
  GravMassParticlesSlabBytes_ = bytes;
  GravMassParticlesSlabSize_ = size;
  if (zero_init) {
    enzo::device_pool::zero_host_slab_numa(GravMassParticlesSlab_,
                                           static_cast<std::size_t>(stride));
  }
  GravitatingMassFieldParticles = GravMassParticlesSlab_;
  DeviceState_.mark_host_allocated(enzo::target::FieldGroupIndex::kGravMassParticles,
                                   GravMassParticlesSlab_, bytes);
}

void grid::EnsureGravMassParticlesSlab(Eint size, bool zero_init) {
  if (size <= 0) {
    return;
  }
  if (GravMassParticlesSlab_ != NULL && GravitatingMassFieldParticles == GravMassParticlesSlab_ &&
      GravMassParticlesSlabSize_ >= size) {
    if (zero_init) {
      enzo::device_pool::zero_host_slab_numa(GravMassParticlesSlab_,
                                             static_cast<std::size_t>(size));
      DeviceState_.mark_host_dirty(enzo::target::FieldGroupIndex::kGravMassParticles);
    }
    return;
  }
  this->AllocateGravMassParticlesSlab(size, zero_init);
}

void grid::ReleaseGravMassParticlesSlab() noexcept {
  if (GravitatingMassFieldParticles != NULL &&
      !IsSlabOwnedGravMassParticlesPtr(GravitatingMassFieldParticles)) {
    delete[] GravitatingMassFieldParticles;
  }
  GravitatingMassFieldParticles = NULL;
  if (GravMassParticlesSlab_ != NULL) {
    enzo::device_pool::free_host_slab(GravMassParticlesSlab_, GravMassParticlesSlabBytes_);
    GravMassParticlesSlab_ = NULL;
    GravMassParticlesSlabEnd_ = NULL;
    GravMassParticlesSlabBytes_ = 0;
  }
  GravMassParticlesSlabSize_ = 0;
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kGravMassParticles);
}

void grid::AllocateAccelSlab(Eint grid_size, bool zero_init) {
  this->ReleaseAccelSlab();
  const Eint rank = (GridRank > 0) ? GridRank : MAX_DIMENSION;
  if (grid_size <= 0 || rank <= 0) {
    return;
  }
  const Eint stride = ComputePaddedFieldStride(grid_size);
  const std::size_t total_elems = static_cast<std::size_t>(rank) * static_cast<std::size_t>(stride);
  const std::size_t bytes = total_elems * sizeof(Real);
  AccelSlab_ = static_cast<Real *>(enzo::device_pool::alloc_host_slab(bytes));
  AccelSlabEnd_ = AccelSlab_ + total_elems;
  AccelSlabBytes_ = bytes;
  AccelFieldStride_ = stride;
  if (zero_init) {
    enzo::device_pool::zero_host_slab_numa(AccelSlab_, total_elems);
  }
  for (Eint d = 0; d < MAX_DIMENSION; ++d) {
    AccelerationField[d] =
        (d < rank) ? (AccelSlab_ + static_cast<std::size_t>(d) * static_cast<std::size_t>(stride))
                   : NULL;
  }
  DeviceState_.mark_host_allocated(enzo::target::FieldGroupIndex::kAccel, AccelSlab_, bytes);
}

void grid::EnsureAccelSlab(Eint grid_size, bool zero_init) {
  const Eint rank = (GridRank > 0) ? GridRank : MAX_DIMENSION;
  if (grid_size <= 0 || rank <= 0) {
    return;
  }
  const Eint stride = ComputePaddedFieldStride(grid_size);
  bool ok = (AccelSlab_ != NULL && AccelFieldStride_ == stride);
  if (ok) {
    for (Eint d = 0; d < rank; ++d) {
      Real *expected = AccelSlab_ + static_cast<std::size_t>(d) * static_cast<std::size_t>(stride);
      if (AccelerationField[d] != expected) {
        ok = false;
        break;
      }
    }
  }
  if (ok) {
    if (zero_init) {
      const std::size_t total_elems =
          static_cast<std::size_t>(rank) * static_cast<std::size_t>(stride);
      enzo::device_pool::zero_host_slab_numa(AccelSlab_, total_elems);
      DeviceState_.mark_host_dirty(enzo::target::FieldGroupIndex::kAccel);
    }
    return;
  }
  this->AllocateAccelSlab(grid_size, zero_init);
}

void grid::FreeAccelerationFieldSlot(Eint dim) noexcept {
  if (dim < 0 || dim >= MAX_DIMENSION) {
    return;
  }
  Real *ptr = AccelerationField[dim];
  if (ptr != NULL) {
    if (!IsSlabOwnedAccelPtr(ptr)) {
      delete[] ptr;
    }
    AccelerationField[dim] = NULL;
  }
}

void grid::ReleaseAccelSlab() noexcept {
  for (Eint d = 0; d < MAX_DIMENSION; ++d) {
    this->FreeAccelerationFieldSlot(d);
  }
  if (AccelSlab_ != NULL) {
    enzo::device_pool::free_host_slab(AccelSlab_, AccelSlabBytes_);
    AccelSlab_ = NULL;
    AccelSlabEnd_ = NULL;
    AccelSlabBytes_ = 0;
  }
  AccelFieldStride_ = 0;
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kAccel);
}

void grid::AllocateOldAccelSlab([[maybe_unused]] Eint grid_size, [[maybe_unused]] bool zero_init) {
  this->ReleaseOldAccelSlab();
#ifdef SAB
  const Eint rank = (GridRank > 0) ? GridRank : MAX_DIMENSION;
  if (grid_size <= 0 || rank <= 0) {
    return;
  }
  const Eint stride = ComputePaddedFieldStride(grid_size);
  const std::size_t total_elems = static_cast<std::size_t>(rank) * static_cast<std::size_t>(stride);
  const std::size_t bytes = total_elems * sizeof(Real);
  OldAccelSlab_ = static_cast<Real *>(enzo::device_pool::alloc_host_slab(bytes));
  OldAccelSlabEnd_ = OldAccelSlab_ + total_elems;
  OldAccelSlabBytes_ = bytes;
  OldAccelFieldStride_ = stride;
  if (zero_init) {
    enzo::device_pool::zero_host_slab_numa(OldAccelSlab_, total_elems);
  }
  for (Eint d = 0; d < MAX_DIMENSION; ++d) {
    OldAccelerationField[d] =
        (d < rank)
            ? (OldAccelSlab_ + static_cast<std::size_t>(d) * static_cast<std::size_t>(stride))
            : NULL;
  }
  DeviceState_.mark_host_allocated(enzo::target::FieldGroupIndex::kOldAccel, OldAccelSlab_, bytes);
#endif
}

void grid::EnsureOldAccelSlab([[maybe_unused]] Eint grid_size, [[maybe_unused]] bool zero_init) {
#ifdef SAB
  const Eint rank = (GridRank > 0) ? GridRank : MAX_DIMENSION;
  if (grid_size <= 0 || rank <= 0) {
    return;
  }
  const Eint stride = ComputePaddedFieldStride(grid_size);
  bool ok = (OldAccelSlab_ != NULL && OldAccelFieldStride_ == stride);
  if (ok) {
    for (Eint d = 0; d < rank; ++d) {
      Real *expected =
          OldAccelSlab_ + static_cast<std::size_t>(d) * static_cast<std::size_t>(stride);
      if (OldAccelerationField[d] != expected) {
        ok = false;
        break;
      }
    }
  }
  if (ok) {
    if (zero_init) {
      const std::size_t total_elems =
          static_cast<std::size_t>(rank) * static_cast<std::size_t>(stride);
      enzo::device_pool::zero_host_slab_numa(OldAccelSlab_, total_elems);
      DeviceState_.mark_host_dirty(enzo::target::FieldGroupIndex::kOldAccel);
    }
    return;
  }
  this->AllocateOldAccelSlab(grid_size, zero_init);
#endif
}

void grid::FreeOldAccelerationFieldSlot([[maybe_unused]] Eint dim) noexcept {
#ifdef SAB
  if (dim < 0 || dim >= MAX_DIMENSION) {
    return;
  }
  Real *ptr = OldAccelerationField[dim];
  if (ptr != NULL) {
    if (!IsSlabOwnedOldAccelPtr(ptr)) {
      delete[] ptr;
    }
    OldAccelerationField[dim] = NULL;
  }
#endif
}

void grid::ReleaseOldAccelSlab() noexcept {
#ifdef SAB
  for (Eint d = 0; d < MAX_DIMENSION; ++d) {
    this->FreeOldAccelerationFieldSlot(d);
  }
#endif
  if (OldAccelSlab_ != NULL) {
    enzo::device_pool::free_host_slab(OldAccelSlab_, OldAccelSlabBytes_);
    OldAccelSlab_ = NULL;
    OldAccelSlabEnd_ = NULL;
    OldAccelSlabBytes_ = 0;
  }
  OldAccelFieldStride_ = 0;
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kOldAccel);
}

namespace {

struct ParticleLayout {
  std::size_t pos_off[MAX_DIMENSION] = {0, 0, 0};
  std::size_t vel_off[MAX_DIMENSION] = {0, 0, 0};
  std::size_t mass_off = 0;
  std::size_t num_off = 0;
  std::size_t type_off = 0;
  std::size_t attr_off[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {0};
  std::size_t total_bytes = 0;
};

ParticleLayout compute_particle_layout(Eint capacity, Eint rank, Eint num_attrs) noexcept {
  ParticleLayout lay;
  if (capacity <= 0) {
    return lay;
  }
  const std::size_t cap = static_cast<std::size_t>(capacity);
  const std::size_t pos_bytes = enzo::target::align_up_bytes(cap * sizeof(FLOAT));
  const std::size_t real_bytes = enzo::target::align_up_bytes(cap * sizeof(Real));
  const std::size_t pint_bytes = enzo::target::align_up_bytes(cap * sizeof(PINT));
  const std::size_t eint_bytes = enzo::target::align_up_bytes(cap * sizeof(Eint));

  std::size_t off = 0;
  for (Eint d = 0; d < rank; ++d) {
    lay.pos_off[d] = off;
    off += pos_bytes;
  }
  for (Eint d = 0; d < rank; ++d) {
    lay.vel_off[d] = off;
    off += real_bytes;
  }
  lay.mass_off = off;
  off += real_bytes;
  lay.num_off = off;
  off += pint_bytes;
  lay.type_off = off;
  off += eint_bytes;
  for (Eint a = 0; a < num_attrs; ++a) {
    lay.attr_off[a] = off;
    off += real_bytes;
  }
  lay.total_bytes = off;
  return lay;
}

}  // namespace

void grid::AllocateParticleSlab(Eint capacity) {
  this->ReleaseParticleSlab();
  if (capacity <= 0) {
    return;
  }
  const Eint rank = (GridRank > 0) ? GridRank : MAX_DIMENSION;
  const Eint nattr = NumberOfParticleAttributes;
  const ParticleLayout lay = compute_particle_layout(capacity, rank, nattr);
  ParticleSlab_ = static_cast<std::uint8_t *>(enzo::device_pool::alloc_host_slab(lay.total_bytes));
  ParticleSlabEnd_ = ParticleSlab_ + lay.total_bytes;
  ParticleSlabBytes_ = lay.total_bytes;
  ParticleSlabCapacity_ = capacity;
  ParticleSlabNumAttributes_ = nattr;

  for (Eint d = 0; d < MAX_DIMENSION; ++d) {
    ParticlePosOffsetBytes_[d] = (d < rank) ? lay.pos_off[d] : 0;
    ParticleVelOffsetBytes_[d] = (d < rank) ? lay.vel_off[d] : 0;
    ParticlePosition[d] =
        (d < rank) ? reinterpret_cast<FLOAT *>(ParticleSlab_ + lay.pos_off[d]) : NULL;
    ParticleVelocity[d] =
        (d < rank) ? reinterpret_cast<Real *>(ParticleSlab_ + lay.vel_off[d]) : NULL;
  }
  ParticleMassOffsetBytes_ = lay.mass_off;
  ParticleNumberOffsetBytes_ = lay.num_off;
  ParticleTypeOffsetBytes_ = lay.type_off;
  ParticleMass = reinterpret_cast<Real *>(ParticleSlab_ + lay.mass_off);
  ParticleNumber = reinterpret_cast<PINT *>(ParticleSlab_ + lay.num_off);
  ParticleType = reinterpret_cast<Eint *>(ParticleSlab_ + lay.type_off);
  for (Eint a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    ParticleAttrOffsetBytes_[a] = (a < nattr) ? lay.attr_off[a] : 0;
    ParticleAttribute[a] =
        (a < nattr) ? reinterpret_cast<Real *>(ParticleSlab_ + lay.attr_off[a]) : NULL;
  }
  DeviceState_.mark_host_allocated(enzo::target::FieldGroupIndex::kParticles, ParticleSlab_,
                                   lay.total_bytes);
}

void grid::ComputeParticleSlabLayout(Eint capacity, Eint rank, Eint nattr,
                                     std::size_t pos_off[MAX_DIMENSION],
                                     std::size_t vel_off[MAX_DIMENSION], std::size_t &mass_off,
                                     std::size_t &num_off, std::size_t &type_off,
                                     std::size_t attr_off[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES],
                                     std::size_t &total_bytes) noexcept {
  const ParticleLayout lay = compute_particle_layout(capacity, rank, nattr);
  for (Eint d = 0; d < MAX_DIMENSION; ++d) {
    pos_off[d] = lay.pos_off[d];
    vel_off[d] = lay.vel_off[d];
  }
  mass_off = lay.mass_off;
  num_off = lay.num_off;
  type_off = lay.type_off;
  for (Eint a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    attr_off[a] = lay.attr_off[a];
  }
  total_bytes = lay.total_bytes;
}

void grid::AdoptNewDeviceParticleSlab(Eint count, void *d_slab, std::size_t bytes) {
  if (count <= 0) {
    this->ReleaseParticleSlab();
    NumberOfParticles = 0;
    return;
  }
  this->AllocateParticleSlab(count);
  if (enzo::target::unified_memory_compiled()) {
    std::memcpy(ParticleSlab_, d_slab, bytes);
    enzo::device_pool::free_device_slab(d_slab, bytes);
  } else {
    DeviceState_.adopt_device_slab(enzo::target::FieldGroupIndex::kParticles, d_slab, bytes,
                                   enzo::target::Residency::kDeviceValid);
  }
  NumberOfParticles = count;
}

void grid::EnsureParticleSlab() {
  if (NumberOfParticles <= 0) {
    return;
  }
  const Eint rank = (GridRank > 0) ? GridRank : MAX_DIMENSION;
  const Eint nattr = NumberOfParticleAttributes;
  bool already_slab =
      (ParticleSlab_ != NULL && ParticleSlabCapacity_ >= NumberOfParticles &&
       ParticleSlabNumAttributes_ == nattr && IsSlabOwnedParticlePtr(ParticleMass) &&
       IsSlabOwnedParticlePtr(ParticleNumber) && IsSlabOwnedParticlePtr(ParticleType));
  if (already_slab) {
    for (Eint d = 0; d < rank; ++d) {
      if (!IsSlabOwnedParticlePtr(ParticlePosition[d]) ||
          !IsSlabOwnedParticlePtr(ParticleVelocity[d])) {
        already_slab = false;
        break;
      }
    }
  }
  if (already_slab) {
    for (Eint a = 0; a < nattr; ++a) {
      if (!IsSlabOwnedParticlePtr(ParticleAttribute[a])) {
        already_slab = false;
        break;
      }
    }
  }
  if (already_slab) {
    return;
  }

  // Repack out-of-slab particle arrays into one 128B-padded contiguous ParticleSlab_.
  FLOAT *old_pos[MAX_DIMENSION] = {NULL, NULL, NULL};
  Real *old_vel[MAX_DIMENSION] = {NULL, NULL, NULL};
  Real *old_mass = ParticleMass;
  PINT *old_num = ParticleNumber;
  Eint *old_type = ParticleType;
  Real *old_attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {NULL};
  for (Eint d = 0; d < MAX_DIMENSION; ++d) {
    old_pos[d] = ParticlePosition[d];
    old_vel[d] = ParticleVelocity[d];
  }
  for (Eint a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    old_attr[a] = ParticleAttribute[a];
  }
  std::uint8_t *old_slab = ParticleSlab_;
  std::uint8_t *old_slab_end = ParticleSlabEnd_;
  const std::size_t old_slab_bytes = ParticleSlabBytes_;

  auto is_old_slab = [&](const void *p) noexcept -> bool {
    if (p == NULL || old_slab == NULL) {
      return false;
    }
    const auto *bp = static_cast<const std::uint8_t *>(p);
    return bp >= old_slab && bp < old_slab_end;
  };

  // Detach old pointers before allocating new slab.
  ParticleSlab_ = NULL;
  ParticleSlabEnd_ = NULL;
  ParticleSlabBytes_ = 0;
  ParticleSlabCapacity_ = 0;
  ParticleMass = NULL;
  ParticleNumber = NULL;
  ParticleType = NULL;
  for (Eint d = 0; d < MAX_DIMENSION; ++d) {
    ParticlePosition[d] = NULL;
    ParticleVelocity[d] = NULL;
  }
  for (Eint a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    ParticleAttribute[a] = NULL;
  }
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kParticles);

  this->AllocateParticleSlab(NumberOfParticles);

  const std::size_t np = static_cast<std::size_t>(NumberOfParticles);
  if (old_mass != NULL)
    std::memcpy(ParticleMass, old_mass, np * sizeof(Real));
  if (old_num != NULL)
    std::memcpy(ParticleNumber, old_num, np * sizeof(PINT));
  if (old_type != NULL)
    std::memcpy(ParticleType, old_type, np * sizeof(Eint));
  for (Eint d = 0; d < rank; ++d) {
    if (old_pos[d] != NULL)
      std::memcpy(ParticlePosition[d], old_pos[d], np * sizeof(FLOAT));
    if (old_vel[d] != NULL)
      std::memcpy(ParticleVelocity[d], old_vel[d], np * sizeof(Real));
  }
  for (Eint a = 0; a < nattr; ++a) {
    if (old_attr[a] != NULL)
      std::memcpy(ParticleAttribute[a], old_attr[a], np * sizeof(Real));
  }

  if (old_mass != NULL && !is_old_slab(old_mass))
    delete[] old_mass;
  if (old_num != NULL && !is_old_slab(old_num))
    delete[] old_num;
  if (old_type != NULL && !is_old_slab(old_type))
    delete[] old_type;
  for (Eint d = 0; d < MAX_DIMENSION; ++d) {
    if (old_pos[d] != NULL && !is_old_slab(old_pos[d]))
      delete[] old_pos[d];
    if (old_vel[d] != NULL && !is_old_slab(old_vel[d]))
      delete[] old_vel[d];
  }
  for (Eint a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    if (old_attr[a] != NULL && !is_old_slab(old_attr[a]))
      delete[] old_attr[a];
  }
  if (old_slab != NULL) {
    enzo::device_pool::free_host_slab(old_slab, old_slab_bytes);
  }
}

void grid::EnsureParticleSlabCapacity(Eint min_capacity, bool keep_on_device) {
  if (min_capacity <= 0) {
    return;
  }
  const Eint rank = (GridRank > 0) ? GridRank : MAX_DIMENSION;
  const Eint nattr = NumberOfParticleAttributes;
  if (ParticleSlab_ != NULL && ParticleSlabCapacity_ >= min_capacity &&
      ParticleSlabNumAttributes_ == nattr && IsSlabOwnedParticlePtr(ParticleMass)) {
    return;
  }

  Eint new_cap = (ParticleSlabCapacity_ > 0) ? (ParticleSlabCapacity_ * 2) : 256;
  if (new_cap < min_capacity) {
    new_cap = min_capacity;
  }

  if (keep_on_device && enzo::target::gpu_active() && !enzo::target::unified_memory_compiled() &&
      DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kParticles) &&
      ParticleSlab_ != NULL && ParticleSlabNumAttributes_ == nattr) {
    const ParticleLayout new_lay = compute_particle_layout(new_cap, rank, nattr);
    auto *new_h =
        static_cast<std::uint8_t *>(enzo::device_pool::alloc_host_slab(new_lay.total_bytes));
    auto *new_d =
        static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(new_lay.total_bytes));
    const auto *old_d = GetDeviceParticleSlab();
    const std::size_t np = static_cast<std::size_t>(NumberOfParticles);
    if (np > 0 && old_d != NULL) {
      for (Eint d = 0; d < rank; ++d) {
        enzo::device_pool::memcpy_d2d(new_d + new_lay.pos_off[d],
                                      old_d + ParticlePosOffsetBytes_[d], np * sizeof(FLOAT));
        enzo::device_pool::memcpy_d2d(new_d + new_lay.vel_off[d],
                                      old_d + ParticleVelOffsetBytes_[d], np * sizeof(Real));
      }
      enzo::device_pool::memcpy_d2d(new_d + new_lay.mass_off, old_d + ParticleMassOffsetBytes_,
                                    np * sizeof(Real));
      enzo::device_pool::memcpy_d2d(new_d + new_lay.num_off, old_d + ParticleNumberOffsetBytes_,
                                    np * sizeof(PINT));
      enzo::device_pool::memcpy_d2d(new_d + new_lay.type_off, old_d + ParticleTypeOffsetBytes_,
                                    np * sizeof(Eint));
      for (Eint a = 0; a < nattr; ++a) {
        enzo::device_pool::memcpy_d2d(new_d + new_lay.attr_off[a],
                                      old_d + ParticleAttrOffsetBytes_[a], np * sizeof(Real));
      }
    }

    enzo::device_pool::free_host_slab(ParticleSlab_, ParticleSlabBytes_);
    ParticleSlab_ = new_h;
    ParticleSlabEnd_ = new_h + new_lay.total_bytes;
    ParticleSlabBytes_ = new_lay.total_bytes;
    ParticleSlabCapacity_ = new_cap;
    ParticleSlabNumAttributes_ = nattr;
    for (Eint d = 0; d < MAX_DIMENSION; ++d) {
      ParticlePosOffsetBytes_[d] = (d < rank) ? new_lay.pos_off[d] : 0;
      ParticleVelOffsetBytes_[d] = (d < rank) ? new_lay.vel_off[d] : 0;
      ParticlePosition[d] =
          (d < rank) ? reinterpret_cast<FLOAT *>(ParticleSlab_ + new_lay.pos_off[d]) : NULL;
      ParticleVelocity[d] =
          (d < rank) ? reinterpret_cast<Real *>(ParticleSlab_ + new_lay.vel_off[d]) : NULL;
    }
    ParticleMassOffsetBytes_ = new_lay.mass_off;
    ParticleNumberOffsetBytes_ = new_lay.num_off;
    ParticleTypeOffsetBytes_ = new_lay.type_off;
    ParticleMass = reinterpret_cast<Real *>(ParticleSlab_ + new_lay.mass_off);
    ParticleNumber = reinterpret_cast<PINT *>(ParticleSlab_ + new_lay.num_off);
    ParticleType = reinterpret_cast<Eint *>(ParticleSlab_ + new_lay.type_off);
    for (Eint a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
      ParticleAttrOffsetBytes_[a] = (a < nattr) ? new_lay.attr_off[a] : 0;
      ParticleAttribute[a] =
          (a < nattr) ? reinterpret_cast<Real *>(ParticleSlab_ + new_lay.attr_off[a]) : NULL;
    }
    DeviceState_.adopt_device_slab(enzo::target::FieldGroupIndex::kParticles, new_d,
                                   new_lay.total_bytes, enzo::target::Residency::kDeviceValid);
    return;
  }

  // Host growth path.
  if (NumberOfParticles > 0 && ParticleSlab_ != NULL) {
    this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
  }
  const Eint saved_np = NumberOfParticles;
  this->EnsureParticleSlab();
  if (ParticleSlabCapacity_ >= new_cap) {
    return;
  }
  std::uint8_t *old_slab = ParticleSlab_;
  const std::size_t old_bytes = ParticleSlabBytes_;
  std::size_t old_pos_off[MAX_DIMENSION], old_vel_off[MAX_DIMENSION];
  std::size_t old_mass_off = ParticleMassOffsetBytes_;
  std::size_t old_num_off = ParticleNumberOffsetBytes_;
  std::size_t old_type_off = ParticleTypeOffsetBytes_;
  std::size_t old_attr_off[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
  for (Eint d = 0; d < MAX_DIMENSION; ++d) {
    old_pos_off[d] = ParticlePosOffsetBytes_[d];
    old_vel_off[d] = ParticleVelOffsetBytes_[d];
  }
  for (Eint a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    old_attr_off[a] = ParticleAttrOffsetBytes_[a];
  }

  ParticleSlab_ = NULL;
  ParticleSlabEnd_ = NULL;
  ParticleSlabBytes_ = 0;
  ParticleSlabCapacity_ = 0;
  ParticleMass = NULL;
  ParticleNumber = NULL;
  ParticleType = NULL;
  for (Eint d = 0; d < MAX_DIMENSION; ++d) {
    ParticlePosition[d] = NULL;
    ParticleVelocity[d] = NULL;
  }
  for (Eint a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    ParticleAttribute[a] = NULL;
  }
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kParticles);

  this->AllocateParticleSlab(new_cap);
  if (old_slab != NULL && saved_np > 0) {
    const std::size_t np = static_cast<std::size_t>(saved_np);
    for (Eint d = 0; d < rank; ++d) {
      std::memcpy(ParticlePosition[d], old_slab + old_pos_off[d], np * sizeof(FLOAT));
      std::memcpy(ParticleVelocity[d], old_slab + old_vel_off[d], np * sizeof(Real));
    }
    std::memcpy(ParticleMass, old_slab + old_mass_off, np * sizeof(Real));
    std::memcpy(ParticleNumber, old_slab + old_num_off, np * sizeof(PINT));
    std::memcpy(ParticleType, old_slab + old_type_off, np * sizeof(Eint));
    for (Eint a = 0; a < nattr; ++a) {
      std::memcpy(ParticleAttribute[a], old_slab + old_attr_off[a], np * sizeof(Real));
    }
  }
  if (old_slab != NULL) {
    enzo::device_pool::free_host_slab(old_slab, old_bytes);
  }
}

void grid::ReleaseParticleSlab() noexcept {
  if (ParticleMass != NULL && !IsSlabOwnedParticlePtr(ParticleMass)) {
    delete[] ParticleMass;
  }
  if (ParticleNumber != NULL && !IsSlabOwnedParticlePtr(ParticleNumber)) {
    delete[] ParticleNumber;
  }
  if (ParticleType != NULL && !IsSlabOwnedParticlePtr(ParticleType)) {
    delete[] ParticleType;
  }
  ParticleMass = NULL;
  ParticleNumber = NULL;
  ParticleType = NULL;
  for (Eint d = 0; d < MAX_DIMENSION; ++d) {
    if (ParticlePosition[d] != NULL && !IsSlabOwnedParticlePtr(ParticlePosition[d])) {
      delete[] ParticlePosition[d];
    }
    if (ParticleVelocity[d] != NULL && !IsSlabOwnedParticlePtr(ParticleVelocity[d])) {
      delete[] ParticleVelocity[d];
    }
    ParticlePosition[d] = NULL;
    ParticleVelocity[d] = NULL;
    ParticlePosOffsetBytes_[d] = 0;
    ParticleVelOffsetBytes_[d] = 0;
  }
  for (Eint a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    if (ParticleAttribute[a] != NULL && !IsSlabOwnedParticlePtr(ParticleAttribute[a])) {
      delete[] ParticleAttribute[a];
    }
    ParticleAttribute[a] = NULL;
    ParticleAttrOffsetBytes_[a] = 0;
  }
  if (ParticleSlab_ != NULL) {
    enzo::device_pool::free_host_slab(ParticleSlab_, ParticleSlabBytes_);
    ParticleSlab_ = NULL;
    ParticleSlabEnd_ = NULL;
    ParticleSlabBytes_ = 0;
  }
  ParticleSlabCapacity_ = 0;
  ParticleSlabNumAttributes_ = 0;
  ParticleMassOffsetBytes_ = 0;
  ParticleNumberOffsetBytes_ = 0;
  ParticleTypeOffsetBytes_ = 0;
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kParticles);
}

void grid::AllocateParticleAccelSlab(Eint count, bool include_pot, bool zero_init) {
  this->ReleaseParticleAccelSlab();
  const Eint ncomp = ((GridRank > 0) ? GridRank : MAX_DIMENSION) + (include_pot ? 1 : 0);
  if (count <= 0 || ncomp <= 0) {
    return;
  }
  const Eint stride = ComputePaddedFieldStride(count);
  const std::size_t total_elems =
      static_cast<std::size_t>(ncomp) * static_cast<std::size_t>(stride);
  const std::size_t bytes = total_elems * sizeof(Real);
  ParticleAccelSlab_ = static_cast<Real *>(enzo::device_pool::alloc_host_slab(bytes));
  ParticleAccelSlabEnd_ = ParticleAccelSlab_ + total_elems;
  ParticleAccelSlabBytes_ = bytes;
  ParticleAccelStride_ = stride;
  ParticleAccelNumComponents_ = ncomp;
  if (zero_init) {
    enzo::device_pool::zero_host_slab_numa(ParticleAccelSlab_, total_elems);
  }
  for (Eint d = 0; d <= MAX_DIMENSION; ++d) {
    ParticleAcceleration[d] =
        (d < ncomp)
            ? (ParticleAccelSlab_ + static_cast<std::size_t>(d) * static_cast<std::size_t>(stride))
            : NULL;
  }
  DeviceState_.mark_host_allocated(enzo::target::FieldGroupIndex::kParticleAccel,
                                   ParticleAccelSlab_, bytes);
}

void grid::ReleaseParticleAccelSlab() noexcept {
  for (Eint d = 0; d <= MAX_DIMENSION; ++d) {
    if (ParticleAcceleration[d] != NULL && !IsSlabOwnedParticleAccelPtr(ParticleAcceleration[d])) {
      delete[] ParticleAcceleration[d];
    }
    ParticleAcceleration[d] = NULL;
  }
  if (ParticleAccelSlab_ != NULL) {
    enzo::device_pool::free_host_slab(ParticleAccelSlab_, ParticleAccelSlabBytes_);
    ParticleAccelSlab_ = NULL;
    ParticleAccelSlabEnd_ = NULL;
    ParticleAccelSlabBytes_ = 0;
  }
  ParticleAccelStride_ = 0;
  ParticleAccelNumComponents_ = 0;
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kParticleAccel);
}

void grid::AllocateFlaggingSlab(Eint size, bool zero_init) {
  this->ReleaseFlaggingSlab();
  if (size <= 0) {
    return;
  }
  const std::size_t stride =
      enzo::target::align_up_elements(static_cast<std::size_t>(size), sizeof(Eint));
  const std::size_t bytes = stride * sizeof(Eint);
  FlaggingSlab_ = static_cast<Eint *>(enzo::device_pool::alloc_host_slab(bytes));
  FlaggingSlabEnd_ = FlaggingSlab_ + stride;
  FlaggingSlabBytes_ = bytes;
  FlaggingSlabSize_ = size;
  if (zero_init) {
    enzo::device_pool::zero_host_slab_numa(FlaggingSlab_, stride);
  }
  FlaggingField = FlaggingSlab_;
  DeviceState_.mark_host_allocated(enzo::target::FieldGroupIndex::kFlagging, FlaggingSlab_, bytes);
}

void grid::ReleaseFlaggingSlab() noexcept {
  if (FlaggingField != NULL && !IsSlabOwnedFlaggingPtr(FlaggingField)) {
    delete[] FlaggingField;
  }
  FlaggingField = NULL;
  if (FlaggingSlab_ != NULL) {
    enzo::device_pool::free_host_slab(FlaggingSlab_, FlaggingSlabBytes_);
    FlaggingSlab_ = NULL;
    FlaggingSlabEnd_ = NULL;
    FlaggingSlabBytes_ = 0;
  }
  FlaggingSlabSize_ = 0;
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kFlagging);
}

namespace {

void adopt_legacy_baryon_slab(grid *self, Real *&slab, Real *&slab_end, std::size_t &slab_bytes,
                              Eint &cap_fields, Eint &stride, Real *fields[], Eint nfields,
                              enzo::GridDeviceState &dev_state, Eint grid_level) {
  if (nfields <= 0) {
    return;
  }
  bool needs_adopt = (slab == NULL || stride <= 0);
  bool any_nonnull = false;
  for (Eint f = 0; f < nfields; ++f) {
    if (fields[f] != NULL) {
      any_nonnull = true;
      if (!self->IsSlabOwnedBaryonPtr(fields[f])) {
        needs_adopt = true;
      }
    }
  }
  if (!any_nonnull || !needs_adopt) {
    return;
  }
  const Eint gsize = self->GetGridSize();
  if (gsize <= 0) {
    return;
  }
  if (slab != NULL && slab_bytes > 0) {
    dev_state.require_on_host(enzo::target::FieldGroupIndex::kBaryons,
                              enzo::target::AccessMode::kReadWrite, slab, slab_bytes, grid_level);
  }
  Real *saved_ptrs[MAX_NUMBER_OF_BARYON_FIELDS] = {NULL};
  bool saved_legacy[MAX_NUMBER_OF_BARYON_FIELDS] = {false};
  Real *old_slab = slab;
  const std::size_t old_bytes = slab_bytes;
  for (Eint f = 0; f < nfields; ++f) {
    saved_ptrs[f] = fields[f];
    saved_legacy[f] = (fields[f] != NULL && !self->IsSlabOwnedBaryonPtr(fields[f]));
    fields[f] = NULL;
  }
  slab = NULL;
  slab_end = NULL;
  slab_bytes = 0;
  cap_fields = 0;
  stride = 0;
  dev_state.release_group(enzo::target::FieldGroupIndex::kBaryons);

  self->AllocateBaryonSlab(nfields, gsize, true);
  for (Eint f = 0; f < nfields; ++f) {
    if (saved_ptrs[f] != NULL) {
      std::memcpy(fields[f], saved_ptrs[f], static_cast<std::size_t>(gsize) * sizeof(Real));
      if (saved_legacy[f]) {
        delete[] saved_ptrs[f];
      }
    }
  }
  if (old_slab != NULL) {
    enzo::device_pool::free_host_slab(old_slab, old_bytes);
  }
}

void adopt_legacy_accel_slab(grid *self, Real *&slab, Real *&slab_end, std::size_t &slab_bytes,
                             Eint &stride, Real *accel_fields[], Eint rank,
                             enzo::GridDeviceState &dev_state, Eint grid_level,
                             bool is_old = false) {
  if (rank <= 0) {
    return;
  }
  const auto grp =
      is_old ? enzo::target::FieldGroupIndex::kOldAccel : enzo::target::FieldGroupIndex::kAccel;
  bool needs_adopt = (slab == NULL || stride <= 0);
  bool any_nonnull = false;
  for (Eint d = 0; d < rank; ++d) {
    if (accel_fields[d] != NULL) {
      any_nonnull = true;
      const bool owned = is_old ? self->IsSlabOwnedOldAccelPtr(accel_fields[d])
                                : self->IsSlabOwnedAccelPtr(accel_fields[d]);
      if (!owned) {
        needs_adopt = true;
      }
    }
  }
  if (!any_nonnull || !needs_adopt) {
    return;
  }
  const Eint gsize = self->GetGridSize();
  if (gsize <= 0) {
    return;
  }
  if (slab != NULL && slab_bytes > 0) {
    dev_state.require_on_host(grp, enzo::target::AccessMode::kReadWrite, slab, slab_bytes,
                              grid_level);
  }
  Real *saved_ptrs[MAX_DIMENSION] = {NULL};
  bool saved_legacy[MAX_DIMENSION] = {false};
  Real *old_slab = slab;
  const std::size_t old_bytes = slab_bytes;
  for (Eint d = 0; d < rank; ++d) {
    saved_ptrs[d] = accel_fields[d];
    const bool owned = is_old ? self->IsSlabOwnedOldAccelPtr(accel_fields[d])
                              : self->IsSlabOwnedAccelPtr(accel_fields[d]);
    saved_legacy[d] = (accel_fields[d] != NULL && !owned);
    accel_fields[d] = NULL;
  }
  slab = NULL;
  slab_end = NULL;
  slab_bytes = 0;
  stride = 0;
  dev_state.release_group(grp);

  if (is_old) {
    self->AllocateOldAccelSlab(gsize, true);
  } else {
    self->AllocateAccelSlab(gsize, true);
  }
  for (Eint d = 0; d < rank; ++d) {
    if (saved_ptrs[d] != NULL) {
      std::memcpy(accel_fields[d], saved_ptrs[d], static_cast<std::size_t>(gsize) * sizeof(Real));
      if (saved_legacy[d]) {
        delete[] saved_ptrs[d];
      }
    }
  }
  if (old_slab != NULL) {
    enzo::device_pool::free_host_slab(old_slab, old_bytes);
  }
}

}  // namespace

void grid::RequireOnDevice(std::uint32_t group_mask, enzo::target::AccessMode mode) {
  if (ProcessorNumber != MyProcessorNumber) {
    return;
  }
  if ((group_mask & enzo::target::kBaryons) != 0 && NumberOfBaryonFields > 0 &&
      AccelerationHack == FALSE) {
    adopt_legacy_baryon_slab(this, BaryonSlab_, BaryonSlabEnd_, BaryonSlabBytes_,
                             BaryonSlabCapacityFields_, BaryonFieldStride_, BaryonField,
                             NumberOfBaryonFields, DeviceState_, GridLevel);
    if (BaryonSlab_ != NULL && BaryonFieldStride_ > 0) {
      const std::size_t active_bytes = static_cast<std::size_t>(NumberOfBaryonFields) *
                                       static_cast<std::size_t>(BaryonFieldStride_) * sizeof(Real);
      DeviceState_.require_on_device(enzo::target::FieldGroupIndex::kBaryons, mode, BaryonSlab_,
                                     active_bytes, GridLevel);
    }
  }
  if ((group_mask & enzo::target::kOldBaryons) != 0 && NumberOfBaryonFields > 0 &&
      AccelerationHack == FALSE) {
    bool needs_adopt = (OldBaryonSlab_ == NULL || OldBaryonFieldStride_ <= 0);
    bool any_nonnull = false;
    for (Eint f = 0; f < NumberOfBaryonFields; ++f) {
      if (OldBaryonField[f] != NULL) {
        any_nonnull = true;
        if (!IsSlabOwnedOldBaryonPtr(OldBaryonField[f])) {
          needs_adopt = true;
        }
      }
    }
    if (any_nonnull && needs_adopt) {
      const Eint gsize = this->GetGridSize();
      if (gsize > 0) {
        Real *saved_ptrs[MAX_NUMBER_OF_BARYON_FIELDS] = {NULL};
        bool saved_legacy[MAX_NUMBER_OF_BARYON_FIELDS] = {false};
        Real *old_slab = OldBaryonSlab_;
        const std::size_t old_bytes = OldBaryonSlabBytes_;
        for (Eint f = 0; f < NumberOfBaryonFields; ++f) {
          saved_ptrs[f] = OldBaryonField[f];
          saved_legacy[f] =
              (OldBaryonField[f] != NULL && !IsSlabOwnedOldBaryonPtr(OldBaryonField[f]));
          OldBaryonField[f] = NULL;
        }
        OldBaryonSlab_ = NULL;
        OldBaryonSlabEnd_ = NULL;
        OldBaryonSlabBytes_ = 0;
        OldBaryonSlabCapacityFields_ = 0;
        OldBaryonFieldStride_ = 0;
        DeviceState_.release_group(enzo::target::FieldGroupIndex::kOldBaryons);

        this->AllocateOldBaryonSlab(NumberOfBaryonFields, gsize, true);
        for (Eint f = 0; f < NumberOfBaryonFields; ++f) {
          if (saved_ptrs[f] != NULL) {
            std::memcpy(OldBaryonField[f], saved_ptrs[f],
                        static_cast<std::size_t>(gsize) * sizeof(Real));
            if (saved_legacy[f]) {
              delete[] saved_ptrs[f];
            }
          }
        }
        if (old_slab != NULL) {
          enzo::device_pool::free_host_slab(old_slab, old_bytes);
        }
      }
    }
    if (OldBaryonSlab_ != NULL && OldBaryonFieldStride_ > 0) {
      const std::size_t active_bytes = static_cast<std::size_t>(NumberOfBaryonFields) *
                                       static_cast<std::size_t>(OldBaryonFieldStride_) *
                                       sizeof(Real);
      DeviceState_.require_on_device(enzo::target::FieldGroupIndex::kOldBaryons, mode,
                                     OldBaryonSlab_, active_bytes, GridLevel);
    }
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
  if ((group_mask & enzo::target::kPotential) != 0 && PotentialField != NULL) {
    if (!IsSlabOwnedPotentialPtr(PotentialField)) {
      Eint sz = 1;
      for (Eint d = 0; d < GridRank; ++d)
        sz *= GravitatingMassFieldDimension[d];
      if (sz > 0) {
        Real *old_ptr = PotentialField;
        PotentialField = NULL;
        this->AllocatePotentialSlab(sz, false);
        std::memcpy(PotentialSlab_, old_ptr, static_cast<std::size_t>(sz) * sizeof(Real));
        delete[] old_ptr;
      }
    }
    if (PotentialSlab_ != NULL && PotentialSlabBytes_ > 0) {
      DeviceState_.require_on_device(enzo::target::FieldGroupIndex::kPotential, mode,
                                     PotentialSlab_, PotentialSlabBytes_, GridLevel);
    }
  }
  if ((group_mask & enzo::target::kAccel) != 0) {
    adopt_legacy_accel_slab(this, AccelSlab_, AccelSlabEnd_, AccelSlabBytes_, AccelFieldStride_,
                            AccelerationField, GridRank, DeviceState_, GridLevel, false);
    if (AccelSlab_ != NULL && AccelSlabBytes_ > 0) {
      DeviceState_.require_on_device(enzo::target::FieldGroupIndex::kAccel, mode, AccelSlab_,
                                     AccelSlabBytes_, GridLevel);
    }
  }
#ifdef SAB
  if ((group_mask & enzo::target::kOldAccel) != 0) {
    adopt_legacy_accel_slab(this, OldAccelSlab_, OldAccelSlabEnd_, OldAccelSlabBytes_,
                            OldAccelFieldStride_, OldAccelerationField, GridRank, DeviceState_,
                            GridLevel, true);
    if (OldAccelSlab_ != NULL && OldAccelSlabBytes_ > 0) {
      DeviceState_.require_on_device(enzo::target::FieldGroupIndex::kOldAccel, mode, OldAccelSlab_,
                                     OldAccelSlabBytes_, GridLevel);
    }
  }
#endif
  if ((group_mask & enzo::target::kGravMass) != 0 && GravitatingMassField != NULL) {
    if (!IsSlabOwnedGravMassPtr(GravitatingMassField)) {
      Eint sz = 1;
      for (Eint d = 0; d < GridRank; ++d)
        sz *= GravitatingMassFieldDimension[d];
      if (sz > 0) {
        Real *old_ptr = GravitatingMassField;
        GravitatingMassField = NULL;
        this->AllocateGravMassSlab(sz, false);
        std::memcpy(GravMassSlab_, old_ptr, static_cast<std::size_t>(sz) * sizeof(Real));
        delete[] old_ptr;
      }
    }
    if (GravMassSlab_ != NULL && GravMassSlabBytes_ > 0) {
      DeviceState_.require_on_device(enzo::target::FieldGroupIndex::kGravMass, mode, GravMassSlab_,
                                     GravMassSlabBytes_, GridLevel);
    }
  }
  if ((group_mask & enzo::target::kGravMassParticles) != 0 &&
      GravitatingMassFieldParticles != NULL) {
    if (!IsSlabOwnedGravMassParticlesPtr(GravitatingMassFieldParticles)) {
      Eint sz = 1;
      for (Eint d = 0; d < GridRank; ++d)
        sz *= GravitatingMassFieldParticlesDimension[d];
      if (sz > 0) {
        Real *old_ptr = GravitatingMassFieldParticles;
        GravitatingMassFieldParticles = NULL;
        this->AllocateGravMassParticlesSlab(sz, false);
        std::memcpy(GravMassParticlesSlab_, old_ptr, static_cast<std::size_t>(sz) * sizeof(Real));
        delete[] old_ptr;
      }
    }
    if (GravMassParticlesSlab_ != NULL && GravMassParticlesSlabBytes_ > 0) {
      DeviceState_.require_on_device(enzo::target::FieldGroupIndex::kGravMassParticles, mode,
                                     GravMassParticlesSlab_, GravMassParticlesSlabBytes_,
                                     GridLevel);
    }
  }
  if ((group_mask & enzo::target::kParticles) != 0 && NumberOfParticles > 0) {
    if (mode != enzo::target::AccessMode::kWriteOverwrite || ParticleSlab_ == NULL ||
        ParticleSlabCapacity_ < NumberOfParticles) {
      this->EnsureParticleSlab();
    }
    if (ParticleSlab_ != NULL && ParticleSlabBytes_ > 0) {
      DeviceState_.require_on_device(enzo::target::FieldGroupIndex::kParticles, mode, ParticleSlab_,
                                     ParticleSlabBytes_, GridLevel);
    }
  }
  if ((group_mask & enzo::target::kParticleAccel) != 0 && ParticleAccelSlab_ != NULL &&
      ParticleAccelSlabBytes_ > 0) {
    DeviceState_.require_on_device(enzo::target::FieldGroupIndex::kParticleAccel, mode,
                                   ParticleAccelSlab_, ParticleAccelSlabBytes_, GridLevel);
  }
  if ((group_mask & enzo::target::kFlagging) != 0 && FlaggingSlab_ != NULL &&
      FlaggingSlabBytes_ > 0) {
    DeviceState_.require_on_device(enzo::target::FieldGroupIndex::kFlagging, mode, FlaggingSlab_,
                                   FlaggingSlabBytes_, GridLevel);
  }
}

void grid::RequireOnHost(std::uint32_t group_mask, enzo::target::AccessMode mode) {
  if (ProcessorNumber != MyProcessorNumber) {
    return;
  }
  const bool allow_adopt =
      !(mode == enzo::target::AccessMode::kReadOnly && enzo_omp::in_parallel());
  if ((group_mask & enzo::target::kBaryons) != 0 && NumberOfBaryonFields > 0 &&
      AccelerationHack == FALSE) {
    if (allow_adopt) {
      adopt_legacy_baryon_slab(this, BaryonSlab_, BaryonSlabEnd_, BaryonSlabBytes_,
                               BaryonSlabCapacityFields_, BaryonFieldStride_, BaryonField,
                               NumberOfBaryonFields, DeviceState_, GridLevel);
    }
    if (BaryonSlab_ != NULL && BaryonFieldStride_ > 0) {
      const std::size_t active_bytes = static_cast<std::size_t>(NumberOfBaryonFields) *
                                       static_cast<std::size_t>(BaryonFieldStride_) * sizeof(Real);
      DeviceState_.require_on_host(enzo::target::FieldGroupIndex::kBaryons, mode, BaryonSlab_,
                                   active_bytes, GridLevel);
    }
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
  if ((group_mask & enzo::target::kPotential) != 0 && PotentialSlab_ != NULL &&
      PotentialSlabBytes_ > 0) {
    DeviceState_.require_on_host(enzo::target::FieldGroupIndex::kPotential, mode, PotentialSlab_,
                                 PotentialSlabBytes_, GridLevel);
  }
  if ((group_mask & enzo::target::kAccel) != 0) {
    if (allow_adopt) {
      adopt_legacy_accel_slab(this, AccelSlab_, AccelSlabEnd_, AccelSlabBytes_, AccelFieldStride_,
                              AccelerationField, GridRank, DeviceState_, GridLevel, false);
    }
    if (AccelSlab_ != NULL && AccelSlabBytes_ > 0) {
      DeviceState_.require_on_host(enzo::target::FieldGroupIndex::kAccel, mode, AccelSlab_,
                                   AccelSlabBytes_, GridLevel);
    }
  }
#ifdef SAB
  if ((group_mask & enzo::target::kOldAccel) != 0) {
    if (allow_adopt) {
      adopt_legacy_accel_slab(this, OldAccelSlab_, OldAccelSlabEnd_, OldAccelSlabBytes_,
                              OldAccelFieldStride_, OldAccelerationField, GridRank, DeviceState_,
                              GridLevel, true);
    }
    if (OldAccelSlab_ != NULL && OldAccelSlabBytes_ > 0) {
      DeviceState_.require_on_host(enzo::target::FieldGroupIndex::kOldAccel, mode, OldAccelSlab_,
                                   OldAccelSlabBytes_, GridLevel);
    }
  }
#endif
  if ((group_mask & enzo::target::kGravMass) != 0 && GravMassSlab_ != NULL &&
      GravMassSlabBytes_ > 0) {
    DeviceState_.require_on_host(enzo::target::FieldGroupIndex::kGravMass, mode, GravMassSlab_,
                                 GravMassSlabBytes_, GridLevel);
  }
  if ((group_mask & enzo::target::kGravMassParticles) != 0 && GravMassParticlesSlab_ != NULL &&
      GravMassParticlesSlabBytes_ > 0) {
    DeviceState_.require_on_host(enzo::target::FieldGroupIndex::kGravMassParticles, mode,
                                 GravMassParticlesSlab_, GravMassParticlesSlabBytes_, GridLevel);
  }
  if ((group_mask & enzo::target::kParticles) != 0 && ParticleSlab_ != NULL &&
      ParticleSlabBytes_ > 0) {
    DeviceState_.require_on_host(enzo::target::FieldGroupIndex::kParticles, mode, ParticleSlab_,
                                 ParticleSlabBytes_, GridLevel);
  }
  if ((group_mask & enzo::target::kParticleAccel) != 0 && ParticleAccelSlab_ != NULL &&
      ParticleAccelSlabBytes_ > 0) {
    DeviceState_.require_on_host(enzo::target::FieldGroupIndex::kParticleAccel, mode,
                                 ParticleAccelSlab_, ParticleAccelSlabBytes_, GridLevel);
  }
  if ((group_mask & enzo::target::kFlagging) != 0 && FlaggingSlab_ != NULL &&
      FlaggingSlabBytes_ > 0) {
    DeviceState_.require_on_host(enzo::target::FieldGroupIndex::kFlagging, mode, FlaggingSlab_,
                                 FlaggingSlabBytes_, GridLevel);
  }
}

void grid::StageBaryonSubsetToHost(const Eint *field_indices, Eint count) {
  if (!enzo::target::gpu_active() || field_indices == NULL || count <= 0 || BaryonSlab_ == NULL ||
      BaryonFieldStride_ <= 0 || NumberOfBaryonFields <= 0) {
    return;
  }
  const auto grp = enzo::target::FieldGroupIndex::kBaryons;
  if (!DeviceState_.is_device_valid(grp) || DeviceState_.is_host_valid(grp)) {
    return;
  }
  Real *d_slab = this->GetDeviceBaryonSlab();
  if (d_slab == NULL) {
    return;
  }
  bool seen[MAX_NUMBER_OF_BARYON_FIELDS] = {false};
  const std::size_t stride = static_cast<std::size_t>(BaryonFieldStride_);
  const std::size_t field_bytes = stride * sizeof(Real);
  for (Eint i = 0; i < count; ++i) {
    const Eint f = field_indices[i];
    if (f < 0 || f >= NumberOfBaryonFields || seen[f] || BaryonField[f] == NULL) {
      continue;
    }
    seen[f] = true;
    enzo::device_pool::memcpy_d2h(BaryonField[f], d_slab + static_cast<std::size_t>(f) * stride,
                                  field_bytes, GridLevel, grp);
  }
}

void grid::CommitBaryonSubsetFromHost(const Eint *field_indices, Eint count) {
  if (!enzo::target::gpu_active() || field_indices == NULL || count <= 0 || BaryonSlab_ == NULL ||
      BaryonFieldStride_ <= 0 || NumberOfBaryonFields <= 0) {
    return;
  }
  const auto grp = enzo::target::FieldGroupIndex::kBaryons;
  if (DeviceState_.is_device_valid(grp) && !DeviceState_.is_host_valid(grp)) {
    Real *d_slab = this->GetDeviceBaryonSlab();
    if (d_slab == NULL) {
      return;
    }
    bool seen[MAX_NUMBER_OF_BARYON_FIELDS] = {false};
    const std::size_t stride = static_cast<std::size_t>(BaryonFieldStride_);
    const std::size_t field_bytes = stride * sizeof(Real);
    for (Eint i = 0; i < count; ++i) {
      const Eint f = field_indices[i];
      if (f < 0 || f >= NumberOfBaryonFields || seen[f] || BaryonField[f] == NULL) {
        continue;
      }
      seen[f] = true;
      enzo::device_pool::memcpy_h2d(d_slab + static_cast<std::size_t>(f) * stride, BaryonField[f],
                                    field_bytes, GridLevel, grp);
    }
  } else if (DeviceState_.is_host_valid(grp)) {
    DeviceState_.mark_host_dirty(grp);
  }
}
