/***********************************************************************
/
/  GRID CLASS (CONTIGUOUS 128B-PADDED SLABS & DEVICE RESIDENCY MANAGEMENT)
/
/  PURPOSE:
/    Allocates, grows, repacks, and safely frees contiguous 128-byte
/    padded field slabs for BaryonField, OldBaryonField, MHDCT, gravity,
/    particle, and flagging arrays, and synchronizes host/device residency
/    via GridDeviceState.
/
************************************************************************/

#include <cstddef>
#include <cstdint>
#include <cstring>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "EnzoDevicePool.h"
#include "EnzoParticleSlabLayout.h"
#include "EnzoScratchPool.h"
#include "particles/RankParticleStore.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

namespace {

template <typename T>
struct SingleArraySlabRef {
  T *&field;
  T *&slab;
  T *&slab_end;
  std::size_t &slab_bytes;
  int &slab_size;
  enzo::target::FieldGroupIndex group;
};

template <typename T>
inline bool is_in_range(const T *ptr, const T *begin, const T *end) noexcept {
  return ptr != NULL && begin != NULL && ptr >= begin && ptr < end;
}

// Frees a single-field slab: deletes field only if it is a legacy non-slab allocation,
// returns the pooled host slab, clears metadata, and releases the device residency group.
template <typename T>
void release_single_slab(SingleArraySlabRef<T> ref, enzo::GridDeviceState &dev_state) noexcept {
  if (ref.field != NULL && !is_in_range(ref.field, ref.slab, ref.slab_end)) {
    delete[] ref.field;
  }
  ref.field = NULL;
  if (ref.slab != NULL) {
    enzo::device_pool::free_host_slab(ref.slab, ref.slab_bytes);
    ref.slab = NULL;
    ref.slab_end = NULL;
    ref.slab_bytes = 0;
  }
  ref.slab_size = 0;
  dev_state.release_group(ref.group);
}

// Allocates a 128B-padded single-field host slab and binds ref.field to its base pointer.
// Inputs: ref (slab descriptor), size (active element count; <= 0 leaves empty), zero_init
// (NUMA-first-touch zero active padded elements). Updates dev_state to host-allocated;
// caller must invoke on the owning MPI rank outside concurrent readers.
template <typename T>
void allocate_single_slab(SingleArraySlabRef<T> ref, int size, bool zero_init,
                          enzo::GridDeviceState &dev_state) {
  release_single_slab(ref, dev_state);
  if (size <= 0) {
    return;
  }
  const std::size_t stride =
      enzo::target::align_up_elements(static_cast<std::size_t>(size), sizeof(T));
  const std::size_t bytes = stride * sizeof(T);
  ref.slab = static_cast<T *>(enzo::device_pool::alloc_host_slab(bytes));
  ref.slab_end = ref.slab + stride;
  ref.slab_bytes = bytes;
  ref.slab_size = size;
  if (zero_init) {
    enzo::device_pool::zero_host_slab_numa(ref.slab, stride);
  }
  ref.field = ref.slab;
  dev_state.mark_host_allocated(ref.group, ref.slab, bytes);
}

// Reuses an existing single-field slab when field aliases slab and capacity >= size;
// optionally zeroes active elements and marks host-dirty. Reallocates otherwise.
template <typename T>
void ensure_single_slab(SingleArraySlabRef<T> ref, int size, bool zero_init,
                        enzo::GridDeviceState &dev_state) {
  if (size <= 0) {
    return;
  }
  if (ref.slab != NULL && ref.field == ref.slab && ref.slab_size >= size) {
    if (zero_init) {
      enzo::device_pool::zero_host_slab_numa(ref.slab, static_cast<std::size_t>(size));
      dev_state.mark_host_dirty(ref.group);
    }
    return;
  }
  allocate_single_slab(ref, size, zero_init, dev_state);
}

// Migrates a legacy new[] single-field array into a 128B-padded pooled host slab by copying
// prod(dims[0..rank-1]) elements and deleting the old heap array. No-op if already owned.
template <typename T>
void adopt_legacy_single_slab(SingleArraySlabRef<T> ref, const int dims[], int rank,
                              enzo::GridDeviceState &dev_state) {
  if (ref.field == NULL || is_in_range(ref.field, ref.slab, ref.slab_end)) {
    return;
  }
  int sz = 1;
  for (int d = 0; d < rank; ++d) {
    sz *= dims[d];
  }
  if (sz <= 0) {
    return;
  }
  T *old_ptr = ref.field;
  ref.field = NULL;
  allocate_single_slab(ref, sz, false, dev_state);
  std::memcpy(ref.slab, old_ptr, static_cast<std::size_t>(sz) * sizeof(T));
  delete[] old_ptr;
}

// Deletes fields[slot] unless skip_delete(ptr) marks it slab-owned or externally aliased,
// then nulls the slot pointer. Out-of-range slot indices are ignored.
template <typename PredFn>
inline void free_slot_ptr(Real *fields[], int slot, int max_slots, PredFn skip_delete) noexcept {
  if (slot < 0 || slot >= max_slots) {
    return;
  }
  Real *ptr = fields[slot];
  if (ptr != NULL) {
    if (!skip_delete(ptr)) {
      delete[] ptr;
    }
    fields[slot] = NULL;
  }
}

struct MultiFieldSlabRef {
  Real **fields;
  int max_slots;
  Real *&slab;
  Real *&slab_end;
  std::size_t &slab_bytes;
  int &stride;
  int *cap_fields;  // nullptr for fixed-rank slabs (Accel / OldAccel)
  enzo::target::FieldGroupIndex group;
};

// Releases all slots of a multi-field slab (deleting only entries rejected by skip_delete),
// frees the pooled host slab, clears stride/capacity metadata, and drops the device group.
template <typename SkipDeleteFn>
void release_multi_slab(MultiFieldSlabRef ref, enzo::GridDeviceState &dev_state,
                        SkipDeleteFn skip_delete) noexcept {
  for (int i = 0; i < ref.max_slots; ++i) {
    free_slot_ptr(ref.fields, i, ref.max_slots, skip_delete);
  }
  if (ref.slab != NULL) {
    enzo::device_pool::free_host_slab(ref.slab, ref.slab_bytes);
    ref.slab = NULL;
    ref.slab_end = NULL;
    ref.slab_bytes = 0;
  }
  ref.stride = 0;
  if (ref.cap_fields != nullptr) {
    *ref.cap_fields = 0;
  }
  dev_state.release_group(ref.group);
}

// Allocates a contiguous multi-field host slab with 128B-padded per-field stride.
// Inputs: num_fields (active slots to bind), grid_size (active cells per field), zero_init
// (NUMA-zero active fields only), clear_tail_slots (null [num_fields, max_slots)), and
// optional capacity_fields >= num_fields. Marks dev_state host-allocated for ref.group.
void allocate_uniform_multi_slab(MultiFieldSlabRef ref, int num_fields, int grid_size,
                                 bool zero_init, bool clear_tail_slots,
                                 enzo::GridDeviceState &dev_state, int capacity_fields = 0) {
  if (num_fields <= 0 || grid_size <= 0) {
    return;
  }
  const int cap_fields = (capacity_fields > num_fields) ? capacity_fields : num_fields;
  const int stride = grid::ComputePaddedFieldStride(grid_size);
  const std::size_t active_elems =
      static_cast<std::size_t>(num_fields) * static_cast<std::size_t>(stride);
  const std::size_t total_elems =
      static_cast<std::size_t>(cap_fields) * static_cast<std::size_t>(stride);
  const std::size_t bytes = total_elems * sizeof(Real);

  ref.slab = static_cast<Real *>(enzo::device_pool::alloc_host_slab(bytes));
  ref.slab_end = ref.slab + total_elems;
  ref.slab_bytes = bytes;
  ref.stride = stride;
  if (ref.cap_fields != nullptr) {
    *ref.cap_fields = cap_fields;
  }

  if (zero_init) {
    enzo::device_pool::zero_host_slab_numa(ref.slab, active_elems);
  }

  const int bind_limit = clear_tail_slots ? ref.max_slots : num_fields;
  for (int f = 0; f < bind_limit; ++f) {
    ref.fields[f] =
        (f < num_fields)
            ? (ref.slab + static_cast<std::size_t>(f) * static_cast<std::size_t>(stride))
            : NULL;
  }

  dev_state.mark_host_allocated(ref.group, ref.slab, bytes);
}

// Ensures a fixed-rank acceleration slab matches the 128B-padded stride for grid_size
// with contiguous per-dimension pointers in ref.fields[0..rank-1].
// On reuse with zero_init, NUMA-zeroes rank*stride elements and marks the group host-dirty;
// otherwise delegates reallocation to alloc_fn. No-op when grid_size or rank <= 0.
template <typename AllocateFn>
void ensure_accel_slab_impl(MultiFieldSlabRef ref, int rank, int grid_size, bool zero_init,
                            enzo::GridDeviceState &dev_state, AllocateFn alloc_fn) {
  if (grid_size <= 0 || rank <= 0) {
    return;
  }
  const int stride = grid::ComputePaddedFieldStride(grid_size);
  bool ok = (ref.slab != NULL && ref.stride == stride);
  if (ok) {
    for (int d = 0; d < rank; ++d) {
      Real *expected = ref.slab + static_cast<std::size_t>(d) * static_cast<std::size_t>(stride);
      if (ref.fields[d] != expected) {
        ok = false;
        break;
      }
    }
  }
  if (ok) {
    if (zero_init) {
      const std::size_t total_elems =
          static_cast<std::size_t>(rank) * static_cast<std::size_t>(stride);
      enzo::device_pool::zero_host_slab_numa(ref.slab, total_elems);
      dev_state.mark_host_dirty(ref.group);
    }
    return;
  }
  alloc_fn();
}

// Returns true if any slot in [0, num_active) is non-null and either the backing slab is
// absent/invalid or at least one active pointer fails the is_owned slab-range check.
template <typename IsOwnedFn>
bool needs_legacy_multi_slab_adopt(const MultiFieldSlabRef &ref, int num_active, int gsize,
                                   IsOwnedFn is_owned) noexcept {
  if (num_active <= 0 || gsize <= 0) {
    return false;
  }
  bool needs_adopt = (ref.slab == NULL || ref.stride <= 0);
  bool any_nonnull = false;
  for (int f = 0; f < num_active; ++f) {
    if (ref.fields[f] != NULL) {
      any_nonnull = true;
      if (!is_owned(ref.fields[f])) {
        needs_adopt = true;
      }
    }
  }
  return any_nonnull && needs_adopt;
}

// Adopts legacy non-slab pointers in ref.fields[0..num_active) into a 128B-padded slab.
// When sync_existing_to_host is true, pulls valid device data D2H before detaching the old
// slab. Preserves non-owned auxiliary slots >= num_active (such as ZeroSolutionUnderSubgrid
// covering masks) across alloc_fn(gsize), copies gsize Reals per active slot, deletes
// replaced legacy active arrays, and frees the previous pooled host slab.
template <typename IsOwnedFn, typename AllocateFn>
void adopt_legacy_multi_slab(MultiFieldSlabRef ref, int num_active, int gsize,
                             bool sync_existing_to_host, enzo::GridDeviceState &dev_state,
                             int grid_level, IsOwnedFn is_owned, AllocateFn alloc_fn) {
  if (!needs_legacy_multi_slab_adopt(ref, num_active, gsize, is_owned)) {
    return;
  }
  if (sync_existing_to_host && ref.slab != NULL && ref.slab_bytes > 0) {
    dev_state.require_on_host(ref.group, enzo::target::AccessMode::kReadWrite, ref.slab,
                              ref.slab_bytes, grid_level);
  }
  Real *saved_ptrs[MAX_NUMBER_OF_BARYON_FIELDS] = {NULL};
  bool saved_legacy[MAX_NUMBER_OF_BARYON_FIELDS] = {false};
  Real *saved_extra[MAX_NUMBER_OF_BARYON_FIELDS] = {NULL};
  Real *old_slab = ref.slab;
  const std::size_t old_bytes = ref.slab_bytes;
  for (int f = 0; f < num_active; ++f) {
    saved_ptrs[f] = ref.fields[f];
    saved_legacy[f] = (ref.fields[f] != NULL && !is_owned(ref.fields[f]));
    ref.fields[f] = NULL;
  }
  /* Preserve auxiliary slots >= num_active (e.g., BaryonField[NumberOfBaryonFields]
     under-subgrid covering mask allocated by ZeroSolutionUnderSubgrid) across
     AllocateBaryonSlab -> ReleaseBaryonSlab. */
  const int extra_limit =
      (ref.max_slots < MAX_NUMBER_OF_BARYON_FIELDS) ? ref.max_slots : MAX_NUMBER_OF_BARYON_FIELDS;
  for (int f = num_active; f < extra_limit; ++f) {
    if (ref.fields[f] != NULL && !is_owned(ref.fields[f])) {
      saved_extra[f] = ref.fields[f];
    }
    ref.fields[f] = NULL;
  }
  ref.slab = NULL;
  ref.slab_end = NULL;
  ref.slab_bytes = 0;
  ref.stride = 0;
  if (ref.cap_fields != nullptr) {
    *ref.cap_fields = 0;
  }
  dev_state.release_group(ref.group);

  alloc_fn(gsize);
  const std::size_t copy_bytes = static_cast<std::size_t>(gsize) * sizeof(Real);
  for (int f = 0; f < num_active; ++f) {
    if (saved_ptrs[f] != NULL) {
      std::memcpy(ref.fields[f], saved_ptrs[f], copy_bytes);
      if (saved_legacy[f]) {
        delete[] saved_ptrs[f];
      }
    }
  }
  for (int f = num_active; f < extra_limit; ++f) {
    if (saved_extra[f] != NULL) {
      ref.fields[f] = saved_extra[f];
    }
  }
  if (old_slab != NULL) {
    enzo::device_pool::free_host_slab(old_slab, old_bytes);
  }
}

// Populates typed SoA host particle pointers and byte-offset arrays from a precomputed
// ParticleSlabLayout over slab. Unused dimensions [rank, MAX_DIMENSION) and attributes
// [nattr, MAX_NUMBER_OF_PARTICLE_ATTRIBUTES) are nulled with zero byte offsets.
void bind_particle_pointers_from_layout(
    std::uint8_t *slab, const enzo::slab::ParticleSlabLayout &lay, int rank, int nattr,
    FLOAT *pos[MAX_DIMENSION], Real *vel[MAX_DIMENSION], Real *&mass, PINT *&number, int *&type,
    Real *attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES], std::size_t pos_off[MAX_DIMENSION],
    std::size_t vel_off[MAX_DIMENSION], std::size_t &mass_off, std::size_t &num_off,
    std::size_t &type_off, std::size_t attr_off[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES]) noexcept {
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    pos_off[d] = (d < rank) ? lay.pos_off[d] : 0;
    vel_off[d] = (d < rank) ? lay.vel_off[d] : 0;
    pos[d] = (d < rank) ? reinterpret_cast<FLOAT *>(slab + lay.pos_off[d]) : NULL;
    vel[d] = (d < rank) ? reinterpret_cast<Real *>(slab + lay.vel_off[d]) : NULL;
  }
  mass_off = lay.mass_off;
  num_off = lay.num_off;
  type_off = lay.type_off;
  mass = reinterpret_cast<Real *>(slab + lay.mass_off);
  number = reinterpret_cast<PINT *>(slab + lay.num_off);
  type = reinterpret_cast<int *>(slab + lay.type_off);
  for (int a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    attr_off[a] = (a < nattr) ? lay.attr_off[a] : 0;
    attr[a] = (a < nattr) ? reinterpret_cast<Real *>(slab + lay.attr_off[a]) : NULL;
  }
}

// Clears particle slab metadata and nulls all typed SoA pointers without freeing memory.
// Callers must free or transfer ownership of the underlying slab or legacy arrays first.
void detach_particle_pointers(std::uint8_t *&slab, std::uint8_t *&slab_end, std::size_t &slab_bytes,
                              int &slab_cap, FLOAT *pos[MAX_DIMENSION], Real *vel[MAX_DIMENSION],
                              Real *&mass, PINT *&number, int *&type,
                              Real *attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES]) noexcept {
  slab = NULL;
  slab_end = NULL;
  slab_bytes = 0;
  slab_cap = 0;
  mass = NULL;
  number = NULL;
  type = NULL;
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    pos[d] = NULL;
    vel[d] = NULL;
  }
  for (int a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    attr[a] = NULL;
  }
}

// Dispatches a non-empty host slab residency transition to require_on_device or
// require_on_host for grp using the supplied access mode and grid_level cache hint.
inline void sync_group_residency(enzo::GridDeviceState &dev_state, bool to_device,
                                 enzo::target::FieldGroupIndex grp, enzo::target::AccessMode mode,
                                 void *host_slab, std::size_t bytes, int grid_level) {
  if (host_slab == NULL || bytes == 0) {
    return;
  }
  if (to_device) {
    dev_state.require_on_device(grp, mode, host_slab, bytes, grid_level);
  } else {
    dev_state.require_on_host(grp, mode, host_slab, bytes, grid_level);
  }
}

}  // namespace

int grid::ComputePaddedFieldStride(int grid_size) noexcept {
  if (grid_size <= 0) {
    return 0;
  }
  return static_cast<int>(
      enzo::target::align_up_elements(static_cast<std::size_t>(grid_size), sizeof(Real)));
}

// Releases any existing baryon slab and allocates a contiguous 128B-padded slab sized for
// max(capacity_fields, num_fields) fields of grid_size cells, binding [0, num_fields).
// Throws via ENZO_VFAIL if capacity exceeds MAX_NUMBER_OF_BARYON_FIELDS; optional zero_init
// NUMA-zeroes active fields only. Host allocation only; call on the owning MPI rank.
void grid::AllocateBaryonSlab(int num_fields, int grid_size, bool zero_init, int capacity_fields) {
  this->ReleaseBaryonSlab();
  if (num_fields <= 0 || grid_size <= 0) {
    return;
  }
  const int cap_fields = (capacity_fields > num_fields) ? capacity_fields : num_fields;
  if (cap_fields > MAX_NUMBER_OF_BARYON_FIELDS) {
    ENZO_VFAIL(
        "grid::AllocateBaryonSlab: cap_fields ({}) exceeds MAX_NUMBER_OF_BARYON_FIELDS ({}).\n",
        cap_fields, MAX_NUMBER_OF_BARYON_FIELDS);
  }
  MultiFieldSlabRef ref{BaryonField,
                        MAX_NUMBER_OF_BARYON_FIELDS,
                        BaryonSlab_,
                        BaryonSlabEnd_,
                        BaryonSlabBytes_,
                        BaryonFieldStride_,
                        &BaryonSlabCapacityFields_,
                        enzo::target::FieldGroupIndex::kBaryons};
  allocate_uniform_multi_slab(ref, num_fields, grid_size, zero_init, false, DeviceState_,
                              cap_fields);
}

// Releases any prior OldBaryonField slab and allocates a fresh 128B-padded slab for
// num_fields of grid_size cells. Fails via ENZO_VFAIL if num_fields exceeds
// MAX_NUMBER_OF_BARYON_FIELDS; zero_init controls NUMA-first-touch zeroing on host.
void grid::AllocateOldBaryonSlab(int num_fields, int grid_size, bool zero_init) {
  this->ReleaseOldBaryonSlab();
  if (num_fields <= 0 || grid_size <= 0) {
    return;
  }
  if (num_fields > MAX_NUMBER_OF_BARYON_FIELDS) {
    ENZO_VFAIL(
        "grid::AllocateOldBaryonSlab: num_fields ({}) exceeds MAX_NUMBER_OF_BARYON_FIELDS ({}).\n",
        num_fields, MAX_NUMBER_OF_BARYON_FIELDS);
  }
  MultiFieldSlabRef ref{OldBaryonField,
                        MAX_NUMBER_OF_BARYON_FIELDS,
                        OldBaryonSlab_,
                        OldBaryonSlabEnd_,
                        OldBaryonSlabBytes_,
                        OldBaryonFieldStride_,
                        &OldBaryonSlabCapacityFields_,
                        enzo::target::FieldGroupIndex::kOldBaryons};
  allocate_uniform_multi_slab(ref, num_fields, grid_size, zero_init, false, DeviceState_);
}

// Ensures OldBaryonField[0..num_fields) point contiguously into a 128B-padded slab for
// grid_size cells. Binds any null slots inside a matching slab without reallocating;
// otherwise calls AllocateOldBaryonSlab(num_fields, grid_size, false) (uninitialized).
void grid::EnsureOldBaryonSlab(int num_fields, int grid_size) {
  if (num_fields <= 0 || grid_size <= 0) {
    return;
  }
  const int stride = ComputePaddedFieldStride(grid_size);
  bool already_contiguous = (OldBaryonSlab_ != NULL && OldBaryonFieldStride_ == stride &&
                             OldBaryonSlabCapacityFields_ >= num_fields);
  if (already_contiguous) {
    for (int f = 0; f < num_fields; ++f) {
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

// =========================================================================
// EnsureBaryonSlabCapacity
//
// Purpose:
//   Guarantees BaryonField[0..required_fields) occupy a contiguous
//   128B-padded slab sized for grid_size cells while preserving the first
//   active_fields_to_preserve fields (or NumberOfBaryonFields when < 0).
//
// Invariants & Memory Layout:
//   All field slots are spaced by ComputePaddedFieldStride(grid_size).
//   Random-forcing alias pointers are never deleted on replacement. Lazy
//   host zeroes tracked by ZeroBaryonFieldHostPendingMask_ (64-bit mask)
//   are flushed before repacking or exposing newly preserved host slots.
//
// Algorithm Steps:
//   Step 1: Validate bounds and compute preserve/copy counts and stride.
//   Step 2: Reuse the existing slab if stride, capacity, and active slot
//           alignment already match; materialize pending zeroes and
//           allocate/zero newly opened slots on device or host.
//   Step 3: If growing a contiguous device-valid slab on a discrete GPU,
//           grow directly via D2D copy to avoid a D2H/H2D round trip.
//   Step 4: Otherwise sync D2H if needed, allocate and NUMA-zero a new
//           host slab, copy preserved fields, free old storage, and bind
//           the new host slab in DeviceState_.
//
// Residency & Concurrency:
//   Call on the owning MPI rank outside OpenMP parallel regions mutating
//   BaryonField pointers. Non-unified GPU growth preserves kDeviceValid.
// =========================================================================
void grid::EnsureBaryonSlabCapacity(int required_fields, int grid_size,
                                    int active_fields_to_preserve, bool zero_new_fields) {
  // Step 1: Validate capacity bound and resolve preserved count and padded stride.
  if (required_fields <= 0 || grid_size <= 0) {
    return;
  }
  if (required_fields > MAX_NUMBER_OF_BARYON_FIELDS) {
    ENZO_VFAIL(
        "grid::EnsureBaryonSlabCapacity: required_fields ({}) exceeds "
        "MAX_NUMBER_OF_BARYON_FIELDS ({}).\n",
        required_fields, MAX_NUMBER_OF_BARYON_FIELDS);
  }

  const int preserve =
      (active_fields_to_preserve >= 0) ? active_fields_to_preserve : NumberOfBaryonFields;
  const int copy_count = (preserve < required_fields) ? preserve : required_fields;
  const int stride = ComputePaddedFieldStride(grid_size);
  const std::size_t copy_bytes = static_cast<std::size_t>(grid_size) * sizeof(Real);

  // Step 2: Reuse current slab if stride, capacity, and active slot offsets match.
  if (BaryonSlab_ != NULL && BaryonFieldStride_ == stride &&
      BaryonSlabCapacityFields_ >= required_fields) {
    bool layout_matches = true;
    for (int f = 0; f < preserve; ++f) {
      Real *expected = BaryonSlab_ + static_cast<std::size_t>(f) * static_cast<std::size_t>(stride);
      if (BaryonField[f] != NULL && BaryonField[f] != expected) {
        layout_matches = false;
        break;
      }
    }
    if (layout_matches) {
      // Flush deferred host zeroes before exposing preserved fields on a host-only slab.
      if (ZeroBaryonFieldHostPendingMask_ != 0 &&
          !DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
        const int pend_lim = (copy_count < 64) ? copy_count : 64;
        for (int f = 0; f < pend_lim; ++f) {
          const std::uint64_t bit = std::uint64_t(1) << f;
          if ((ZeroBaryonFieldHostPendingMask_ & bit) != 0) {
            if (BaryonField[f] != NULL) {
              std::memset(BaryonField[f], 0, copy_bytes);
            }
            ZeroBaryonFieldHostPendingMask_ &= ~bit;
          }
        }
      }
      // Check whether any requested slot still needs binding into the reused slab.
      bool any_new = false;
      for (int f = 0; f < required_fields; ++f) {
        if (BaryonField[f] == NULL) {
          any_new = true;
          break;
        }
      }
      if (any_new) {
        const auto kBaryons = enzo::target::FieldGroupIndex::kBaryons;
        const bool on_gpu = enzo::target::gpu_active() &&
                            !enzo::target::unified_memory_compiled() &&
                            DeviceState_.is_device_valid(kBaryons);
        const std::size_t req_bytes = static_cast<std::size_t>(required_fields) *
                                      static_cast<std::size_t>(stride) * sizeof(Real);
        void *d_slab = on_gpu ? DeviceState_.device_ptr(kBaryons) : nullptr;
        const bool d_fits =
            on_gpu && d_slab != nullptr && DeviceState_.device_bytes(kBaryons) >= req_bytes;
        // Zero new slots directly on device when device capacity already fits req_bytes.
        if (d_fits) {
          const bool h_valid = DeviceState_.is_host_valid(kBaryons);
          Real *d_base = static_cast<Real *>(d_slab);
          for (int f = 0; f < required_fields; ++f) {
            if (BaryonField[f] == NULL) {
              const std::size_t off_elems =
                  static_cast<std::size_t>(f) * static_cast<std::size_t>(stride);
              BaryonField[f] = BaryonSlab_ + off_elems;
              enzo::device_pool::zero_device_slab(
                  d_base + off_elems, static_cast<std::size_t>(grid_size) * sizeof(Real));
              if (h_valid) {
                std::memset(BaryonField[f], 0, static_cast<std::size_t>(grid_size) * sizeof(Real));
              }
            }
          }
          if (!h_valid) {
            DeviceState_.mark_device_dirty(kBaryons);
          }
        } else {
          // Device capacity is insufficient or inactive; pull D2H and bind slots on host.
          if (DeviceState_.is_device_valid(kBaryons)) {
            this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
          }
          for (int f = 0; f < required_fields; ++f) {
            if (BaryonField[f] == NULL) {
              BaryonField[f] =
                  BaryonSlab_ + static_cast<std::size_t>(f) * static_cast<std::size_t>(stride);
              if (zero_new_fields) {
                std::memset(BaryonField[f], 0, static_cast<std::size_t>(grid_size) * sizeof(Real));
              }
            }
          }
        }
      }
      return;
    }
  }

  const auto kBaryons = enzo::target::FieldGroupIndex::kBaryons;
  const std::size_t total_elems =
      static_cast<std::size_t>(required_fields) * static_cast<std::size_t>(stride);
  const std::size_t new_bytes = total_elems * sizeof(Real);

  // Step 3: Discrete-GPU D2D growth fast path: if the old slab is contiguous and valid on
  // device, grow directly on GPU via D2D copy instead of pulling D2H and re-uploading H2D.
  bool old_contiguous_on_slab =
      (BaryonSlab_ != NULL && BaryonFieldStride_ == stride && ZeroBaryonFieldHostPendingMask_ == 0);
  if (old_contiguous_on_slab) {
    for (int f = 0; f < copy_count; ++f) {
      Real *expected = BaryonSlab_ + static_cast<std::size_t>(f) * static_cast<std::size_t>(stride);
      if (BaryonField[f] != expected) {
        old_contiguous_on_slab = false;
        break;
      }
    }
  }
  const bool d_grow_ok = old_contiguous_on_slab && enzo::target::gpu_active() &&
                         !enzo::target::unified_memory_compiled() &&
                         DeviceState_.is_device_valid(kBaryons) &&
                         DeviceState_.device_ptr(kBaryons) != nullptr;
  if (d_grow_ok) {
    void *old_d_ptr = DeviceState_.device_ptr(kBaryons);
    const std::size_t old_d_bytes = DeviceState_.device_bytes(kBaryons);
    const std::size_t copy_slab_bytes =
        static_cast<std::size_t>(copy_count) * static_cast<std::size_t>(stride) * sizeof(Real);
    if (old_d_bytes >= copy_slab_bytes) {
      void *new_d_slab = enzo::device_pool::alloc_device_slab(new_bytes);
      if (copy_slab_bytes > 0) {
        enzo::device_pool::memcpy_d2d(new_d_slab, old_d_ptr, copy_slab_bytes);
      }
      if (new_bytes > copy_slab_bytes) {
        enzo::device_pool::zero_device_slab(static_cast<char *>(new_d_slab) + copy_slab_bytes,
                                            new_bytes - copy_slab_bytes);
      }
      // Rebind host slot pointers to the new slab and retire non-slab legacy tail arrays.
      Real *new_slab = static_cast<Real *>(enzo::device_pool::alloc_host_slab(new_bytes));
      for (int f = 0; f < required_fields; ++f) {
        if (f >= copy_count && BaryonField[f] != NULL && !IsSlabOwnedBaryonPtr(BaryonField[f]) &&
            !IsRandomForcingAlias(BaryonField[f])) {
          delete[] BaryonField[f];
        }
        BaryonField[f] = new_slab + static_cast<std::size_t>(f) * static_cast<std::size_t>(stride);
      }
      for (int f = required_fields; f < MAX_NUMBER_OF_BARYON_FIELDS; ++f) {
        if (BaryonField[f] != NULL && IsSlabOwnedBaryonPtr(BaryonField[f])) {
          BaryonField[f] = NULL;
        }
      }
      enzo::device_pool::free_host_slab(BaryonSlab_, BaryonSlabBytes_);
      BaryonSlab_ = new_slab;
      BaryonSlabEnd_ = new_slab + total_elems;
      BaryonSlabBytes_ = new_bytes;
      BaryonFieldStride_ = stride;
      BaryonSlabCapacityFields_ = required_fields;
      DeviceState_.adopt_device_slab(kBaryons, new_d_slab, new_bytes,
                                     enzo::target::Residency::kDeviceValid);
      return;
    }
  }

  // Step 4: Host repack/growth fallback; sync device-valid data D2H before copying.
  if (BaryonSlab_ != NULL && DeviceState_.is_device_valid(kBaryons)) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }

  Real *new_slab = static_cast<Real *>(enzo::device_pool::alloc_host_slab(new_bytes));
  enzo::device_pool::zero_host_slab_numa(new_slab, total_elems);

  for (int f = 0; f < copy_count; ++f) {
    Real *dst = new_slab + static_cast<std::size_t>(f) * static_cast<std::size_t>(stride);
    const std::uint64_t bit = (f < 64) ? (std::uint64_t(1) << f) : std::uint64_t(0);
    const bool is_pending = (bit != 0) && ((ZeroBaryonFieldHostPendingMask_ & bit) != 0);
    if (is_pending) {
      std::memset(dst, 0, copy_bytes);
      ZeroBaryonFieldHostPendingMask_ &= ~bit;
      if (BaryonField[f] != NULL && !IsSlabOwnedBaryonPtr(BaryonField[f]) &&
          !IsRandomForcingAlias(BaryonField[f])) {
        delete[] BaryonField[f];
      }
    } else if (BaryonField[f] != NULL) {
      std::memcpy(dst, BaryonField[f], copy_bytes);
      if (!IsSlabOwnedBaryonPtr(BaryonField[f]) && !IsRandomForcingAlias(BaryonField[f])) {
        delete[] BaryonField[f];
      }
    }
    BaryonField[f] = dst;
  }
  // Clear pending-zero bits for replaced slots and unlink orphaned slab-owned tail slots.
  for (int f = copy_count; f < required_fields; ++f) {
    if (f < 64) {
      ZeroBaryonFieldHostPendingMask_ &= ~(std::uint64_t(1) << f);
    }
    if (BaryonField[f] != NULL && !IsSlabOwnedBaryonPtr(BaryonField[f]) &&
        !IsRandomForcingAlias(BaryonField[f])) {
      delete[] BaryonField[f];
    }
    BaryonField[f] = new_slab + static_cast<std::size_t>(f) * static_cast<std::size_t>(stride);
  }
  if (required_fields < 64) {
    ZeroBaryonFieldHostPendingMask_ &= ((std::uint64_t(1) << required_fields) - std::uint64_t(1));
  }
  for (int f = required_fields; f < MAX_NUMBER_OF_BARYON_FIELDS; ++f) {
    if (BaryonField[f] != NULL && IsSlabOwnedBaryonPtr(BaryonField[f])) {
      BaryonField[f] = NULL;
    }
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

// Compacts BaryonField to active_fields slots of grid_size cells, or releases the slab if
// either argument is <= 0. Flushes deferred host zeroes when data is not device-valid
// before delegating to EnsureBaryonSlabCapacity.
void grid::RepackBaryonSlab(int active_fields, int grid_size) {
  this->InvalidateDenseOutputSlopes();
  if (active_fields <= 0 || grid_size <= 0) {
    this->ReleaseBaryonSlab();
    return;
  }
  if (ZeroBaryonFieldHostPendingMask_ != 0 &&
      !DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
    const std::size_t copy_bytes = static_cast<std::size_t>(grid_size) * sizeof(Real);
    const int lim = (active_fields < 64) ? active_fields : 64;
    for (int f = 0; f < lim; ++f) {
      const std::uint64_t bit = std::uint64_t(1) << f;
      if ((ZeroBaryonFieldHostPendingMask_ & bit) != 0) {
        if (BaryonField[f] != NULL) {
          std::memset(BaryonField[f], 0, copy_bytes);
        }
        ZeroBaryonFieldHostPendingMask_ &= ~bit;
      }
    }
  }
  this->EnsureBaryonSlabCapacity(active_fields, grid_size, active_fields);
}

// Allocates a single contiguous 128B-padded slab covering MagneticField[0..2],
// ElectricField[0..2], and AvgElectricField[0..2] sized from MagneticSize/ElectricSize.
// Releases any prior MHDCT slab first; optional zero_init NUMA-zeroes the entire slab.
void grid::AllocateMHDSlab(bool zero_init) {
  this->ReleaseMHDSlab();

  std::size_t total_elems = 0;
  for (int f = 0; f < 3; ++f) {
    MHDFieldOffsets_[f] = total_elems;
    if (MagneticSize[f] > 0) {
      total_elems += static_cast<std::size_t>(ComputePaddedFieldStride(MagneticSize[f]));
    }
  }
  for (int f = 0; f < 3; ++f) {
    MHDFieldOffsets_[3 + f] = total_elems;
    if (ElectricSize[f] > 0) {
      total_elems += static_cast<std::size_t>(ComputePaddedFieldStride(ElectricSize[f]));
    }
  }
  for (int f = 0; f < 3; ++f) {
    MHDFieldOffsets_[6 + f] = total_elems;
    if (ElectricSize[f] > 0) {
      total_elems += static_cast<std::size_t>(ComputePaddedFieldStride(ElectricSize[f]));
    }
  }

  if (total_elems == 0) {
    return;
  }

  const std::size_t bytes = total_elems * sizeof(Real);
  MHDFieldSlab_ = static_cast<Real *>(enzo::device_pool::alloc_host_slab(bytes));
  MHDFieldSlabEnd_ = MHDFieldSlab_ + total_elems;
  MHDFieldSlabBytes_ = bytes;

  if (zero_init) {
    enzo::device_pool::zero_host_slab_numa(MHDFieldSlab_, total_elems);
  }

  for (int f = 0; f < 3; ++f) {
    MagneticField[f] = (MagneticSize[f] > 0) ? (MHDFieldSlab_ + MHDFieldOffsets_[f]) : NULL;
    ElectricField[f] = (ElectricSize[f] > 0) ? (MHDFieldSlab_ + MHDFieldOffsets_[3 + f]) : NULL;
    AvgElectricField[f] = (ElectricSize[f] > 0) ? (MHDFieldSlab_ + MHDFieldOffsets_[6 + f]) : NULL;
  }

  DeviceState_.mark_host_allocated(enzo::target::FieldGroupIndex::kMhdCt, MHDFieldSlab_, bytes);
}

// Migrates any non-slab-owned MagneticField, ElectricField, or AvgElectricField arrays
// into a single contiguous 128B-padded MHDCT slab. Infers missing MagneticSize/ElectricSize
// from face/edge dimensions, syncs existing device data D2H before detaching, copies active
// arrays into the reallocated slab, and deletes replaced legacy heap pointers.
void grid::EnsureMHDSlabAdopted() {
  // Check whether any MHDCT slot holds a pointer outside MHDFieldSlab_.
  bool any_nonnull = false;
  bool needs_adopt = (MHDFieldSlab_ == NULL);
  auto check_slot = [&](const Real *p) noexcept {
    if (p != NULL) {
      any_nonnull = true;
      if (!IsSlabOwnedMHDPtr(p)) {
        needs_adopt = true;
      }
    }
  };
  for (int f = 0; f < 3; ++f) {
    check_slot(MagneticField[f]);
    check_slot(ElectricField[f]);
    check_slot(AvgElectricField[f]);
  }
  if (!any_nonnull || !needs_adopt) {
    return;
  }

  // Backfill missing face/edge element counts from dims before slab layout computation.
  for (int f = 0; f < 3; ++f) {
    if (MagneticField[f] != NULL && MagneticSize[f] <= 0) {
      int sz = 1;
      for (int d = 0; d < 3; ++d) {
        sz *= MagneticDims[f][d];
      }
      MagneticSize[f] = sz;
    }
    if ((ElectricField[f] != NULL || AvgElectricField[f] != NULL) && ElectricSize[f] <= 0) {
      int sz = 1;
      for (int d = 0; d < 3; ++d) {
        sz *= ElectricDims[f][d];
      }
      ElectricSize[f] = sz;
    }
  }

  // Pull valid device MHDCT data to host before replacing pointers and releasing group.
  if (MHDFieldSlab_ != NULL && MHDFieldSlabBytes_ > 0) {
    DeviceState_.require_on_host(enzo::target::FieldGroupIndex::kMhdCt,
                                 enzo::target::AccessMode::kReadWrite, MHDFieldSlab_,
                                 MHDFieldSlabBytes_, GridLevel);
  }

  Real *saved_b[3] = {NULL, NULL, NULL};
  Real *saved_e[3] = {NULL, NULL, NULL};
  Real *saved_ae[3] = {NULL, NULL, NULL};
  bool leg_b[3] = {false, false, false};
  bool leg_e[3] = {false, false, false};
  bool leg_ae[3] = {false, false, false};
  for (int f = 0; f < 3; ++f) {
    saved_b[f] = MagneticField[f];
    saved_e[f] = ElectricField[f];
    saved_ae[f] = AvgElectricField[f];
    leg_b[f] = (saved_b[f] != NULL && !IsSlabOwnedMHDPtr(saved_b[f]));
    leg_e[f] = (saved_e[f] != NULL && !IsSlabOwnedMHDPtr(saved_e[f]));
    leg_ae[f] = (saved_ae[f] != NULL && !IsSlabOwnedMHDPtr(saved_ae[f]));
    MagneticField[f] = NULL;
    ElectricField[f] = NULL;
    AvgElectricField[f] = NULL;
  }
  Real *old_slab = MHDFieldSlab_;
  const std::size_t old_bytes = MHDFieldSlabBytes_;
  MHDFieldSlab_ = NULL;
  MHDFieldSlabEnd_ = NULL;
  MHDFieldSlabBytes_ = 0;
  for (int i = 0; i < 9; ++i) {
    MHDFieldOffsets_[i] = 0;
  }
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kMhdCt);

  // Allocate the unified slab, copy preserved fields, and free legacy and old buffers.
  this->AllocateMHDSlab(true);
  for (int f = 0; f < 3; ++f) {
    if (saved_b[f] != NULL && MagneticField[f] != NULL && MagneticSize[f] > 0) {
      std::memcpy(MagneticField[f], saved_b[f],
                  static_cast<std::size_t>(MagneticSize[f]) * sizeof(Real));
    }
    if (saved_e[f] != NULL && ElectricField[f] != NULL && ElectricSize[f] > 0) {
      std::memcpy(ElectricField[f], saved_e[f],
                  static_cast<std::size_t>(ElectricSize[f]) * sizeof(Real));
    }
    if (saved_ae[f] != NULL && AvgElectricField[f] != NULL && ElectricSize[f] > 0) {
      std::memcpy(AvgElectricField[f], saved_ae[f],
                  static_cast<std::size_t>(ElectricSize[f]) * sizeof(Real));
    }
    if (leg_b[f]) {
      delete[] saved_b[f];
    }
    if (leg_e[f]) {
      delete[] saved_e[f];
    }
    if (leg_ae[f]) {
      delete[] saved_ae[f];
    }
  }
  if (old_slab != NULL) {
    enzo::device_pool::free_host_slab(old_slab, old_bytes);
  }
}

// Ensures OldMagneticField[0..2] reside contiguously inside a 128B-padded slab sized from
// MagneticSize[0..2]. Reuses and repairs null slots when total bytes match; otherwise
// releases the old slab and allocates a fresh uninitialized host slab.
void grid::EnsureOldMHDSlab() {
  // Compute 128B-padded cumulative offsets for the three staggered face-centered B fields.
  std::size_t total_elems = 0;
  std::size_t offsets[3] = {0, 0, 0};
  for (int f = 0; f < 3; ++f) {
    offsets[f] = total_elems;
    if (MagneticSize[f] > 0) {
      total_elems += static_cast<std::size_t>(ComputePaddedFieldStride(MagneticSize[f]));
    }
  }
  if (total_elems == 0) {
    return;
  }

  const std::size_t bytes = total_elems * sizeof(Real);
  if (OldMHDFieldSlab_ != NULL && OldMHDFieldSlabBytes_ == bytes) {
    bool matches = true;
    for (int f = 0; f < 3; ++f) {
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

  // Reallocate on size/pointer mismatch and register the new host slab in DeviceState_.
  this->ReleaseOldMHDSlab();
  OldMHDFieldSlab_ = static_cast<Real *>(enzo::device_pool::alloc_host_slab(bytes));
  OldMHDFieldSlabEnd_ = OldMHDFieldSlab_ + total_elems;
  OldMHDFieldSlabBytes_ = bytes;
  for (int f = 0; f < 3; ++f) {
    OldMHDFieldOffsets_[f] = offsets[f];
    OldMagneticField[f] = (MagneticSize[f] > 0) ? (OldMHDFieldSlab_ + offsets[f]) : NULL;
  }
  DeviceState_.mark_host_allocated(enzo::target::FieldGroupIndex::kOldMhdCt, OldMHDFieldSlab_,
                                   bytes);
}

// Migrates any non-slab-owned OldMagneticField[0..2] arrays into a contiguous 128B-padded
// slab. Backfills missing MagneticSize entries from MagneticDims, pulls valid device data
// D2H before detaching, allocates and NUMA-zeroes the new slab, copies field contents, and
// frees replaced legacy heap allocations and the previous pooled slab.
void grid::EnsureOldMHDSlabAdopted() {
  // Detect whether any active OldMagneticField slot points outside OldMHDFieldSlab_.
  bool any_nonnull = false;
  bool needs_adopt = (OldMHDFieldSlab_ == NULL);
  for (int f = 0; f < 3; ++f) {
    if (OldMagneticField[f] != NULL) {
      any_nonnull = true;
      if (!IsSlabOwnedOldMHDPtr(OldMagneticField[f])) {
        needs_adopt = true;
      }
    }
  }
  if (!any_nonnull || !needs_adopt) {
    return;
  }

  // Backfill missing face/edge element counts from dims before slab layout computation.
  for (int f = 0; f < 3; ++f) {
    if (OldMagneticField[f] != NULL && MagneticSize[f] <= 0) {
      int sz = 1;
      for (int d = 0; d < 3; ++d) {
        sz *= MagneticDims[f][d];
      }
      MagneticSize[f] = sz;
    }
  }

  // Sync valid device data to host, snapshot pointers, and release old slab metadata.
  if (OldMHDFieldSlab_ != NULL && OldMHDFieldSlabBytes_ > 0) {
    DeviceState_.require_on_host(enzo::target::FieldGroupIndex::kOldMhdCt,
                                 enzo::target::AccessMode::kReadWrite, OldMHDFieldSlab_,
                                 OldMHDFieldSlabBytes_, GridLevel);
  }

  Real *saved_ob[3] = {NULL, NULL, NULL};
  bool leg_ob[3] = {false, false, false};
  for (int f = 0; f < 3; ++f) {
    saved_ob[f] = OldMagneticField[f];
    leg_ob[f] = (saved_ob[f] != NULL && !IsSlabOwnedOldMHDPtr(saved_ob[f]));
    OldMagneticField[f] = NULL;
  }
  Real *old_slab = OldMHDFieldSlab_;
  const std::size_t old_bytes = OldMHDFieldSlabBytes_;
  OldMHDFieldSlab_ = NULL;
  OldMHDFieldSlabEnd_ = NULL;
  OldMHDFieldSlabBytes_ = 0;
  for (int f = 0; f < 3; ++f) {
    OldMHDFieldOffsets_[f] = 0;
  }
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kOldMhdCt);

  // Allocate, NUMA-zero, copy saved face-centered fields, and release old buffers.
  this->EnsureOldMHDSlab();
  if (OldMHDFieldSlab_ != NULL) {
    enzo::device_pool::zero_host_slab_numa(OldMHDFieldSlab_, OldMHDFieldSlabBytes_ / sizeof(Real));
  }
  for (int f = 0; f < 3; ++f) {
    if (saved_ob[f] != NULL && OldMagneticField[f] != NULL && MagneticSize[f] > 0) {
      std::memcpy(OldMagneticField[f], saved_ob[f],
                  static_cast<std::size_t>(MagneticSize[f]) * sizeof(Real));
    }
    if (leg_ob[f]) {
      delete[] saved_ob[f];
    }
  }
  if (old_slab != NULL) {
    enzo::device_pool::free_host_slab(old_slab, old_bytes);
  }
}

void grid::FreeBaryonFieldSlot(int slot) noexcept {
  free_slot_ptr(BaryonField, slot, MAX_NUMBER_OF_BARYON_FIELDS, [this](const Real *p) noexcept {
    return IsSlabOwnedBaryonPtr(p) || IsRandomForcingAlias(p);
  });
}

void grid::FreeOldBaryonFieldSlot(int slot) noexcept {
  free_slot_ptr(OldBaryonField, slot, MAX_NUMBER_OF_BARYON_FIELDS,
                [this](const Real *p) noexcept { return IsSlabOwnedOldBaryonPtr(p); });
}

void grid::FreeMagneticFieldSlot(int slot) noexcept {
  free_slot_ptr(MagneticField, slot, 3,
                [this](const Real *p) noexcept { return IsSlabOwnedMHDPtr(p); });
}

void grid::FreeOldMagneticFieldSlot(int slot) noexcept {
  free_slot_ptr(OldMagneticField, slot, 3,
                [this](const Real *p) noexcept { return IsSlabOwnedOldMHDPtr(p); });
}

void grid::FreeElectricFieldSlot(int slot) noexcept {
  free_slot_ptr(ElectricField, slot, 3,
                [this](const Real *p) noexcept { return IsSlabOwnedMHDPtr(p); });
}

void grid::FreeAvgElectricFieldSlot(int slot) noexcept {
  free_slot_ptr(AvgElectricField, slot, 3,
                [this](const Real *p) noexcept { return IsSlabOwnedMHDPtr(p); });
}

// Flushes deferred host-side zeroing for slab-owned BaryonField slots matching both
// ZeroBaryonFieldHostPendingMask_ and field_mask (zeroing full BaryonFieldStride_ bytes),
// then clears those bits from ZeroBaryonFieldHostPendingMask_.
void grid::MaterializePendingZeroBaryonFields(std::uint64_t field_mask) noexcept {
  const std::uint64_t pending = ZeroBaryonFieldHostPendingMask_ & field_mask;
  if (pending == 0 || BaryonSlab_ == NULL || BaryonFieldStride_ <= 0) {
    ZeroBaryonFieldHostPendingMask_ &= ~field_mask;
    return;
  }
  const std::size_t fbytes = static_cast<std::size_t>(BaryonFieldStride_) * sizeof(Real);
  const int nf = (MAX_NUMBER_OF_BARYON_FIELDS < 64) ? MAX_NUMBER_OF_BARYON_FIELDS : 64;
  for (int f = 0; f < nf; ++f) {
    const std::uint64_t bit = std::uint64_t(1) << f;
    if ((pending & bit) != 0 && BaryonField[f] != NULL && IsSlabOwnedBaryonPtr(BaryonField[f])) {
      std::memset(BaryonField[f], 0, fbytes);
    }
  }
  ZeroBaryonFieldHostPendingMask_ &= ~field_mask;
}

// Prepares a baryon field for host mutation on the owning rank: pulls kBaryons D2H if
// device-valid, otherwise flushes deferred host zeroing and clears ZeroBaryonFieldMask_
// for field_index (or all 64 mask bits if field_index is outside [0, 63]).
void grid::PrepareHostBaryonFieldWrite(int field_index) {
  if (ProcessorNumber != MyProcessorNumber) {
    return;
  }
  if (DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    return;
  }
  if (field_index >= 0 && field_index < 64) {
    const std::uint64_t bit = std::uint64_t(1) << field_index;
    this->MaterializePendingZeroBaryonFields(bit);
    ZeroBaryonFieldMask_ &= ~bit;
  } else {
    this->MaterializePendingZeroBaryonFields(~std::uint64_t(0));
    ZeroBaryonFieldMask_ = 0;
  }
}

// Clears lazy-zero masks, deletes non-slab/non-alias BaryonField slots, frees
// BaryonSlab_ to the host pool, and releases the kBaryons residency group.
void grid::ReleaseBaryonSlab() noexcept {
  ZeroBaryonFieldMask_ = 0;
  ZeroBaryonFieldHostPendingMask_ = 0;
  MultiFieldSlabRef ref{BaryonField,
                        MAX_NUMBER_OF_BARYON_FIELDS,
                        BaryonSlab_,
                        BaryonSlabEnd_,
                        BaryonSlabBytes_,
                        BaryonFieldStride_,
                        &BaryonSlabCapacityFields_,
                        enzo::target::FieldGroupIndex::kBaryons};
  release_multi_slab(ref, DeviceState_, [this](const Real *p) noexcept {
    return IsSlabOwnedBaryonPtr(p) || IsRandomForcingAlias(p);
  });
}

// Deletes non-slab-owned OldBaryonField slots, returns OldBaryonSlab_ to the host pool,
// and releases the kOldBaryons residency group.
void grid::ReleaseOldBaryonSlab() noexcept {
  MultiFieldSlabRef ref{OldBaryonField,
                        MAX_NUMBER_OF_BARYON_FIELDS,
                        OldBaryonSlab_,
                        OldBaryonSlabEnd_,
                        OldBaryonSlabBytes_,
                        OldBaryonFieldStride_,
                        &OldBaryonSlabCapacityFields_,
                        enzo::target::FieldGroupIndex::kOldBaryons};
  release_multi_slab(ref, DeviceState_,
                     [this](const Real *p) noexcept { return IsSlabOwnedOldBaryonPtr(p); });
  this->ReleaseDenseOutputSlopes();
}

// Allocates or migrates transient SSP-RK(5,4) conserved accumulator slabs (`Rk4UAccSlab_` and
// optional staggered `Rk4BAccSlab_[0..2]`) from EnzoDevicePool. Reuses existing matching slabs
// across stages 2..4 and copies across host/device if execution space switches mid-step.
void grid::AllocateRk4Accumulator(std::size_t u_elems, const int b_elems[3], bool on_device) {
  // Allocate baryon dense-output slope slabs in unified, discrete GPU, or host memory.
  const bool unified = enzo::target::unified_memory_compiled();
  const bool eff_dev = on_device && enzo::target::gpu_active() && !unified;
  const std::size_t u_bytes = u_elems * sizeof(Real);
  std::size_t b_bytes[3] = {0, 0, 0};
  if (b_elems != nullptr) {
    for (int f = 0; f < 3; ++f) {
      b_bytes[f] = (b_elems[f] > 0) ? (static_cast<std::size_t>(b_elems[f]) * sizeof(Real)) : 0u;
    }
  }
  const bool same_sizes =
      (Rk4UAccSlab_ != NULL && Rk4UAccBytes_ == u_bytes && Rk4BAccBytes_[0] == b_bytes[0] &&
       Rk4BAccBytes_[1] == b_bytes[1] && Rk4BAccBytes_[2] == b_bytes[2]);
  if (same_sizes && Rk4AccOnDevice_ == eff_dev) {
    return;
  }
  // Migrate existing stage-2/3 accumulator across host<->device if execution space changed.
  if (same_sizes && Rk4AccOnDevice_ != eff_dev) {
    Real *new_u = static_cast<Real *>(eff_dev ? enzo::device_pool::alloc_device_slab(u_bytes)
                                              : enzo::device_pool::alloc_host_slab(u_bytes));
    if (eff_dev) {
      enzo::device_pool::memcpy_h2d(new_u, Rk4UAccSlab_, u_bytes, GridLevel,
                                    enzo::target::FieldGroupIndex::kCount);
      enzo::device_pool::free_host_slab(Rk4UAccSlab_, Rk4UAccBytes_);
    } else {
      enzo::device_pool::memcpy_d2h(new_u, Rk4UAccSlab_, u_bytes, GridLevel,
                                    enzo::target::FieldGroupIndex::kCount);
      enzo::device_pool::free_device_slab(Rk4UAccSlab_, Rk4UAccBytes_);
    }
    Rk4UAccSlab_ = new_u;
    // Migrate staggered CT magnetic accumulator faces when present.
    for (int f = 0; f < 3; ++f) {
      if (b_bytes[f] > 0 && Rk4BAccSlab_[f] != NULL) {
        Real *new_b = static_cast<Real *>(eff_dev ? enzo::device_pool::alloc_device_slab(b_bytes[f])
                                                  : enzo::device_pool::alloc_host_slab(b_bytes[f]));
        if (eff_dev) {
          enzo::device_pool::memcpy_h2d(new_b, Rk4BAccSlab_[f], b_bytes[f], GridLevel,
                                        enzo::target::FieldGroupIndex::kCount);
          enzo::device_pool::free_host_slab(Rk4BAccSlab_[f], Rk4BAccBytes_[f]);
        } else {
          enzo::device_pool::memcpy_d2h(new_b, Rk4BAccSlab_[f], b_bytes[f], GridLevel,
                                        enzo::target::FieldGroupIndex::kCount);
          enzo::device_pool::free_device_slab(Rk4BAccSlab_[f], Rk4BAccBytes_[f]);
        }
        Rk4BAccSlab_[f] = new_b;
      }
    }
    Rk4AccOnDevice_ = eff_dev;
    return;
  }

  this->ReleaseRk4Accumulator();
  if (u_bytes > 0) {
    Rk4UAccSlab_ = static_cast<Real *>(eff_dev ? enzo::device_pool::alloc_device_slab(u_bytes)
                                               : enzo::device_pool::alloc_host_slab(u_bytes));
    Rk4UAccBytes_ = u_bytes;
  }
  for (int f = 0; f < 3; ++f) {
    if (b_bytes[f] > 0) {
      Rk4BAccSlab_[f] =
          static_cast<Real *>(eff_dev ? enzo::device_pool::alloc_device_slab(b_bytes[f])
                                      : enzo::device_pool::alloc_host_slab(b_bytes[f]));
      Rk4BAccBytes_[f] = b_bytes[f];
    }
  }
  Rk4AccOnDevice_ = eff_dev;
}

// Releases transient SSP-RK(5,4) accumulator slabs back to EnzoDevicePool (0 B idle retention).
void grid::ReleaseRk4Accumulator() noexcept {
  if (Rk4UAccSlab_ != NULL) {
    if (Rk4AccOnDevice_) {
      enzo::device_pool::free_device_slab(Rk4UAccSlab_, Rk4UAccBytes_);
    } else {
      enzo::device_pool::free_host_slab(Rk4UAccSlab_, Rk4UAccBytes_);
    }
    Rk4UAccSlab_ = NULL;
    Rk4UAccBytes_ = 0;
  }
  for (int f = 0; f < 3; ++f) {
    if (Rk4BAccSlab_[f] != NULL) {
      if (Rk4AccOnDevice_) {
        enzo::device_pool::free_device_slab(Rk4BAccSlab_[f], Rk4BAccBytes_[f]);
      } else {
        enzo::device_pool::free_host_slab(Rk4BAccSlab_[f], Rk4BAccBytes_[f]);
      }
      Rk4BAccSlab_[f] = NULL;
      Rk4BAccBytes_[f] = 0;
    }
  }
  Rk4AccOnDevice_ = false;
}

// Allocates or migrates transient frozen per-cell adaptive Boris inertia slab (`BorisRhoASlab_`)
// from EnzoDevicePool (He 2026). Reuses existing matching slab across RK stages of a step.
void grid::AllocateBorisRhoA(std::size_t elems, bool on_device) {
  const bool unified = enzo::target::unified_memory_compiled();
  const bool eff_dev = on_device && enzo::target::gpu_active() && !unified;
  const std::size_t bytes = elems * sizeof(Real);
  if (BorisRhoASlab_ != NULL && BorisRhoABytes_ == bytes && BorisRhoAOnDevice_ == eff_dev) {
    return;
  }
  if (BorisRhoASlab_ != NULL && BorisRhoABytes_ == bytes && BorisRhoAOnDevice_ != eff_dev) {
    Real *new_buf = static_cast<Real *>(eff_dev ? enzo::device_pool::alloc_device_slab(bytes)
                                                : enzo::device_pool::alloc_host_slab(bytes));
    if (eff_dev) {
      enzo::device_pool::memcpy_h2d(new_buf, BorisRhoASlab_, bytes, GridLevel,
                                    enzo::target::FieldGroupIndex::kCount);
      enzo::device_pool::free_host_slab(BorisRhoASlab_, BorisRhoABytes_);
    } else {
      enzo::device_pool::memcpy_d2h(new_buf, BorisRhoASlab_, bytes, GridLevel,
                                    enzo::target::FieldGroupIndex::kCount);
      enzo::device_pool::free_device_slab(BorisRhoASlab_, BorisRhoABytes_);
    }
    BorisRhoASlab_ = new_buf;
    BorisRhoAOnDevice_ = eff_dev;
    return;
  }
  this->ReleaseBorisRhoA();
  if (bytes > 0) {
    BorisRhoASlab_ = static_cast<Real *>(eff_dev ? enzo::device_pool::alloc_device_slab(bytes)
                                                 : enzo::device_pool::alloc_host_slab(bytes));
    BorisRhoABytes_ = bytes;
    BorisRhoAOnDevice_ = eff_dev;
  }
}

// Releases transient adaptive Boris inertia slab back to EnzoDevicePool (0 B idle retention).
void grid::ReleaseBorisRhoA() noexcept {
  if (BorisRhoASlab_ != NULL) {
    if (BorisRhoAOnDevice_) {
      enzo::device_pool::free_device_slab(BorisRhoASlab_, BorisRhoABytes_);
    } else {
      enzo::device_pool::free_host_slab(BorisRhoASlab_, BorisRhoABytes_);
    }
    BorisRhoASlab_ = NULL;
    BorisRhoABytes_ = 0;
  }
  BorisRhoAOnDevice_ = false;
}

// Allocates transient dense-output endpoint-slope slabs S0 and S1 matching BaryonField stride
// (plus staggered face-centered magnetic slopes S0_B/S1_B for RK-UCT MHD_Li) on non-leaf parents.
void grid::AllocateDenseOutputSlopes(bool on_device, bool zero_init) {
  const int nbf = NumberOfBaryonFields;
  const int stride = (BaryonFieldStride_ > 0) ? BaryonFieldStride_ : this->GetGridSize();
  if (nbf <= 0 || stride <= 0) {
    this->ReleaseDenseOutputSlopes();
    return;
  }
  const std::size_t bytes =
      static_cast<std::size_t>(nbf) * static_cast<std::size_t>(stride) * sizeof(Real);
  bool mag_changed = false;
  const bool want_mag = enzo::hydro::is_mhd_ct(HydroMethod) &&
                        (MagneticSize[0] > 0 || MagneticSize[1] > 0 || MagneticSize[2] > 0);
  if (want_mag) {
    for (int f = 0; f < 3; ++f) {
      const std::size_t mb =
          (MagneticSize[f] > 0) ? (static_cast<std::size_t>(MagneticSize[f]) * sizeof(Real)) : 0u;
      if (mb != DenseMagSlopeBytes_[f] || DenseMagSlopeSize_[f] != MagneticSize[f]) {
        mag_changed = true;
      }
    }
  } else if (DenseMagSlopeBytes_[0] > 0 || DenseMagSlopeBytes_[1] > 0 ||
             DenseMagSlopeBytes_[2] > 0) {
    mag_changed = true;
  }
  if (bytes != DenseSlopeBytes_ || DenseSlopeStride_ != stride || DenseSlopeNumFields_ != nbf ||
      mag_changed) {
    this->ReleaseDenseOutputSlopes();
  }
  DenseSlopeBytes_ = bytes;
  DenseSlopeStride_ = stride;
  DenseSlopeNumFields_ = nbf;

  // Allocate baryon dense-output slope slabs in unified, discrete GPU, or host memory.
  const bool unified = enzo::target::unified_memory_compiled();
  const bool use_dev = (!unified) && on_device && enzo::target::gpu_active();
  if (unified) {
    if (DenseSlope0Host_ == NULL) {
      DenseSlope0Host_ = static_cast<Real *>(enzo::device_pool::alloc_host_slab(bytes));
    }
    if (DenseSlope1Host_ == NULL) {
      DenseSlope1Host_ = static_cast<Real *>(enzo::device_pool::alloc_host_slab(bytes));
    }
    DenseSlope0Dev_ = DenseSlope0Host_;
    DenseSlope1Dev_ = DenseSlope1Host_;
    if (zero_init) {
      std::memset(DenseSlope0Host_, 0, bytes);
      std::memset(DenseSlope1Host_, 0, bytes);
    }
    DenseSlopeHostValid_ = true;
    DenseSlopeDevValid_ = true;
    DenseSlopeValid_ = true;
  } else if (use_dev) {
    // Discrete GPU allocation path for baryon dense-output slopes.
    if (DenseSlope0Dev_ == NULL) {
      DenseSlope0Dev_ = static_cast<Real *>(enzo::device_pool::alloc_device_slab(bytes));
    }
    if (DenseSlope1Dev_ == NULL) {
      DenseSlope1Dev_ = static_cast<Real *>(enzo::device_pool::alloc_device_slab(bytes));
    }
    if (zero_init) {
      enzo::device_pool::zero_device_slab(DenseSlope0Dev_, bytes);
      enzo::device_pool::zero_device_slab(DenseSlope1Dev_, bytes);
    }
    DenseSlopeDevValid_ = true;
    DenseSlopeHostValid_ = false;
    DenseSlopeValid_ = true;
  } else {
    if (DenseSlope0Host_ == NULL) {
      DenseSlope0Host_ = static_cast<Real *>(enzo::device_pool::alloc_host_slab(bytes));
    }
    if (DenseSlope1Host_ == NULL) {
      DenseSlope1Host_ = static_cast<Real *>(enzo::device_pool::alloc_host_slab(bytes));
    }
    if (zero_init) {
      std::memset(DenseSlope0Host_, 0, bytes);
      std::memset(DenseSlope1Host_, 0, bytes);
    }
    DenseSlopeHostValid_ = true;
    DenseSlopeDevValid_ = false;
    DenseSlopeValid_ = true;
  }

  // Allocate staggered face-centered magnetic dense-output slopes when MHD-CT is active.
  if (want_mag) {
    for (int f = 0; f < 3; ++f) {
      if (MagneticSize[f] <= 0) {
        continue;
      }
      const std::size_t mb = static_cast<std::size_t>(MagneticSize[f]) * sizeof(Real);
      DenseMagSlopeBytes_[f] = mb;
      DenseMagSlopeSize_[f] = MagneticSize[f];
      if (unified) {
        if (DenseMagSlope0Host_[f] == NULL) {
          DenseMagSlope0Host_[f] = static_cast<Real *>(enzo::device_pool::alloc_host_slab(mb));
        }
        if (DenseMagSlope1Host_[f] == NULL) {
          DenseMagSlope1Host_[f] = static_cast<Real *>(enzo::device_pool::alloc_host_slab(mb));
        }
        DenseMagSlope0Dev_[f] = DenseMagSlope0Host_[f];
        DenseMagSlope1Dev_[f] = DenseMagSlope1Host_[f];
        if (zero_init) {
          std::memset(DenseMagSlope0Host_[f], 0, mb);
          std::memset(DenseMagSlope1Host_[f], 0, mb);
        }
      } else if (use_dev) {
        if (DenseMagSlope0Dev_[f] == NULL) {
          DenseMagSlope0Dev_[f] = static_cast<Real *>(enzo::device_pool::alloc_device_slab(mb));
        }
        if (DenseMagSlope1Dev_[f] == NULL) {
          DenseMagSlope1Dev_[f] = static_cast<Real *>(enzo::device_pool::alloc_device_slab(mb));
        }
        if (zero_init) {
          enzo::device_pool::zero_device_slab(DenseMagSlope0Dev_[f], mb);
          enzo::device_pool::zero_device_slab(DenseMagSlope1Dev_[f], mb);
        }
      } else {
        // Host-only allocation for staggered CT magnetic dense-output slopes.
        if (DenseMagSlope0Host_[f] == NULL) {
          DenseMagSlope0Host_[f] = static_cast<Real *>(enzo::device_pool::alloc_host_slab(mb));
        }
        if (DenseMagSlope1Host_[f] == NULL) {
          DenseMagSlope1Host_[f] = static_cast<Real *>(enzo::device_pool::alloc_host_slab(mb));
        }
        if (zero_init) {
          std::memset(DenseMagSlope0Host_[f], 0, mb);
          std::memset(DenseMagSlope1Host_[f], 0, mb);
        }
      }
    }
    DenseMagSlopeHostValid_ = unified || !use_dev;
    DenseMagSlopeDevValid_ = unified || use_dev;
    DenseMagSlopeValid_ = true;
  }
}

// Ensures dense-output slopes S0, S1 (and staggered CT S0_B, S1_B) are coherent on the host.
void grid::EnsureDenseOutputSlopesOnHost() noexcept {
  // Allocate baryon dense-output slope slabs in unified, discrete GPU, or host memory.
  const bool unified = enzo::target::unified_memory_compiled();
  if (DenseSlopeValid_ && DenseSlopeBytes_ > 0 && !DenseSlopeHostValid_ && DenseSlopeDevValid_ &&
      DenseSlope0Dev_ != NULL && DenseSlope1Dev_ != NULL) {
    if (unified) {
      DenseSlope0Host_ = DenseSlope0Dev_;
      DenseSlope1Host_ = DenseSlope1Dev_;
      DenseSlopeHostValid_ = true;
    } else {
      if (DenseSlope0Host_ == NULL) {
        DenseSlope0Host_ =
            static_cast<Real *>(enzo::device_pool::alloc_host_slab(DenseSlopeBytes_));
      }
      if (DenseSlope1Host_ == NULL) {
        DenseSlope1Host_ =
            static_cast<Real *>(enzo::device_pool::alloc_host_slab(DenseSlopeBytes_));
      }
      enzo::device_pool::memcpy_d2h(DenseSlope0Host_, DenseSlope0Dev_, DenseSlopeBytes_, GridLevel,
                                    enzo::target::FieldGroupIndex::kOldBaryons);
      enzo::device_pool::memcpy_d2h(DenseSlope1Host_, DenseSlope1Dev_, DenseSlopeBytes_, GridLevel,
                                    enzo::target::FieldGroupIndex::kOldBaryons);
      DenseSlopeHostValid_ = true;
    }
  }
  // Sync staggered CT magnetic dense-output slopes D2H when device-dirty.
  if (DenseMagSlopeValid_ && !DenseMagSlopeHostValid_ && DenseMagSlopeDevValid_) {
    for (int f = 0; f < 3; ++f) {
      const std::size_t mb = DenseMagSlopeBytes_[f];
      if (mb == 0 || DenseMagSlope0Dev_[f] == NULL || DenseMagSlope1Dev_[f] == NULL) {
        continue;
      }
      if (unified) {
        DenseMagSlope0Host_[f] = DenseMagSlope0Dev_[f];
        DenseMagSlope1Host_[f] = DenseMagSlope1Dev_[f];
      } else {
        // Host-only allocation for staggered CT magnetic dense-output slopes.
        if (DenseMagSlope0Host_[f] == NULL) {
          DenseMagSlope0Host_[f] = static_cast<Real *>(enzo::device_pool::alloc_host_slab(mb));
        }
        if (DenseMagSlope1Host_[f] == NULL) {
          DenseMagSlope1Host_[f] = static_cast<Real *>(enzo::device_pool::alloc_host_slab(mb));
        }
        enzo::device_pool::memcpy_d2h(DenseMagSlope0Host_[f], DenseMagSlope0Dev_[f], mb, GridLevel,
                                      enzo::target::FieldGroupIndex::kOldMhdCt);
        enzo::device_pool::memcpy_d2h(DenseMagSlope1Host_[f], DenseMagSlope1Dev_[f], mb, GridLevel,
                                      enzo::target::FieldGroupIndex::kOldMhdCt);
      }
    }
    DenseMagSlopeHostValid_ = true;
  }
}

// Ensures dense-output slopes S0, S1 (and staggered CT S0_B, S1_B) are coherent on the GPU device.
void grid::EnsureDenseOutputSlopesOnDevice() noexcept {
  if (!enzo::target::gpu_active()) {
    return;
  }
  // Allocate baryon dense-output slope slabs in unified, discrete GPU, or host memory.
  const bool unified = enzo::target::unified_memory_compiled();
  if (DenseSlopeValid_ && DenseSlopeBytes_ > 0 && !DenseSlopeDevValid_ && DenseSlopeHostValid_ &&
      DenseSlope0Host_ != NULL && DenseSlope1Host_ != NULL) {
    if (unified) {
      DenseSlope0Dev_ = DenseSlope0Host_;
      DenseSlope1Dev_ = DenseSlope1Host_;
      DenseSlopeDevValid_ = true;
    } else {
      if (DenseSlope0Dev_ == NULL) {
        DenseSlope0Dev_ =
            static_cast<Real *>(enzo::device_pool::alloc_device_slab(DenseSlopeBytes_));
      }
      if (DenseSlope1Dev_ == NULL) {
        DenseSlope1Dev_ =
            static_cast<Real *>(enzo::device_pool::alloc_device_slab(DenseSlopeBytes_));
      }
      enzo::device_pool::memcpy_h2d(DenseSlope0Dev_, DenseSlope0Host_, DenseSlopeBytes_, GridLevel,
                                    enzo::target::FieldGroupIndex::kOldBaryons);
      enzo::device_pool::memcpy_h2d(DenseSlope1Dev_, DenseSlope1Host_, DenseSlopeBytes_, GridLevel,
                                    enzo::target::FieldGroupIndex::kOldBaryons);
      DenseSlopeDevValid_ = true;
    }
  }
  // Sync staggered CT magnetic dense-output slopes H2D when host-dirty.
  if (DenseMagSlopeValid_ && !DenseMagSlopeDevValid_ && DenseMagSlopeHostValid_) {
    for (int f = 0; f < 3; ++f) {
      const std::size_t mb = DenseMagSlopeBytes_[f];
      if (mb == 0 || DenseMagSlope0Host_[f] == NULL || DenseMagSlope1Host_[f] == NULL) {
        continue;
      }
      if (unified) {
        DenseMagSlope0Dev_[f] = DenseMagSlope0Host_[f];
        DenseMagSlope1Dev_[f] = DenseMagSlope1Host_[f];
      } else {
        if (DenseMagSlope0Dev_[f] == NULL) {
          DenseMagSlope0Dev_[f] = static_cast<Real *>(enzo::device_pool::alloc_device_slab(mb));
        }
        if (DenseMagSlope1Dev_[f] == NULL) {
          DenseMagSlope1Dev_[f] = static_cast<Real *>(enzo::device_pool::alloc_device_slab(mb));
        }
        enzo::device_pool::memcpy_h2d(DenseMagSlope0Dev_[f], DenseMagSlope0Host_[f], mb, GridLevel,
                                      enzo::target::FieldGroupIndex::kOldMhdCt);
        enzo::device_pool::memcpy_h2d(DenseMagSlope1Dev_[f], DenseMagSlope1Host_[f], mb, GridLevel,
                                      enzo::target::FieldGroupIndex::kOldMhdCt);
      }
    }
    DenseMagSlopeDevValid_ = true;
  }
}

// Evicts device copies of S0/S1 (and S0_B/S1_B) under VRAM pressure (discard_device == false)
// or releases both host and device slabs when the parent level finishes subcycling.
std::size_t grid::EvictDenseOutputSlopes(bool discard_device) noexcept {
  // Allocate baryon dense-output slope slabs in unified, discrete GPU, or host memory.
  const bool unified = enzo::target::unified_memory_compiled();
  if (discard_device) {
    const std::size_t freed = this->GetDeviceDenseOutputSlopeBytes();
    this->ReleaseDenseOutputSlopes();
    return freed;
  }
  if (unified) {
    return 0u;
  }
  if (DenseSlopeValid_ || DenseMagSlopeValid_) {
    this->EnsureDenseOutputSlopesOnHost();
  }
  std::size_t freed = 0u;
  if (DenseSlope0Dev_ != NULL) {
    enzo::device_pool::free_device_slab(DenseSlope0Dev_, DenseSlopeBytes_);
    freed += DenseSlopeBytes_;
    DenseSlope0Dev_ = NULL;
  }
  if (DenseSlope1Dev_ != NULL) {
    enzo::device_pool::free_device_slab(DenseSlope1Dev_, DenseSlopeBytes_);
    freed += DenseSlopeBytes_;
    DenseSlope1Dev_ = NULL;
  }
  DenseSlopeDevValid_ = false;
  for (int f = 0; f < 3; ++f) {
    const std::size_t mb = DenseMagSlopeBytes_[f];
    if (DenseMagSlope0Dev_[f] != NULL) {
      enzo::device_pool::free_device_slab(DenseMagSlope0Dev_[f], mb);
      freed += mb;
      DenseMagSlope0Dev_[f] = NULL;
    }
    if (DenseMagSlope1Dev_[f] != NULL) {
      enzo::device_pool::free_device_slab(DenseMagSlope1Dev_[f], mb);
      freed += mb;
      DenseMagSlope1Dev_[f] = NULL;
    }
  }
  DenseMagSlopeDevValid_ = false;
  return freed;
}

// Releases all host and device storage for staggered magnetic dense-output slopes S0_B, S1_B.
void grid::ReleaseDenseMagSlopes() noexcept {
  // Allocate baryon dense-output slope slabs in unified, discrete GPU, or host memory.
  const bool unified = enzo::target::unified_memory_compiled();
  for (int f = 0; f < 3; ++f) {
    const std::size_t mb = DenseMagSlopeBytes_[f];
    if (!unified) {
      if (DenseMagSlope0Dev_[f] != NULL) {
        enzo::device_pool::free_device_slab(DenseMagSlope0Dev_[f], mb);
      }
      if (DenseMagSlope1Dev_[f] != NULL) {
        enzo::device_pool::free_device_slab(DenseMagSlope1Dev_[f], mb);
      }
    }
    if (DenseMagSlope0Host_[f] != NULL) {
      enzo::device_pool::free_host_slab(DenseMagSlope0Host_[f], mb);
    }
    if (DenseMagSlope1Host_[f] != NULL) {
      enzo::device_pool::free_host_slab(DenseMagSlope1Host_[f], mb);
    }
    DenseMagSlope0Host_[f] = NULL;
    DenseMagSlope1Host_[f] = NULL;
    DenseMagSlope0Dev_[f] = NULL;
    DenseMagSlope1Dev_[f] = NULL;
    DenseMagSlopeBytes_[f] = 0;
    DenseMagSlopeSize_[f] = 0;
  }
  DenseMagSlopeHostValid_ = false;
  DenseMagSlopeDevValid_ = false;
  DenseMagSlopeValid_ = false;
}

// Releases all host and device storage for dense-output slopes S0, S1, and S0_B, S1_B.
void grid::ReleaseDenseOutputSlopes() noexcept {
  // Allocate baryon dense-output slope slabs in unified, discrete GPU, or host memory.
  const bool unified = enzo::target::unified_memory_compiled();
  if (!unified) {
    if (DenseSlope0Dev_ != NULL) {
      enzo::device_pool::free_device_slab(DenseSlope0Dev_, DenseSlopeBytes_);
    }
    if (DenseSlope1Dev_ != NULL) {
      enzo::device_pool::free_device_slab(DenseSlope1Dev_, DenseSlopeBytes_);
    }
  }
  if (DenseSlope0Host_ != NULL) {
    enzo::device_pool::free_host_slab(DenseSlope0Host_, DenseSlopeBytes_);
  }
  if (DenseSlope1Host_ != NULL) {
    enzo::device_pool::free_host_slab(DenseSlope1Host_, DenseSlopeBytes_);
  }
  DenseSlope0Host_ = NULL;
  DenseSlope1Host_ = NULL;
  DenseSlope0Dev_ = NULL;
  DenseSlope1Dev_ = NULL;
  DenseSlopeBytes_ = 0;
  DenseSlopeStride_ = 0;
  DenseSlopeNumFields_ = 0;
  DenseSlopeHostValid_ = false;
  DenseSlopeDevValid_ = false;
  DenseSlopeValid_ = false;
  this->ReleaseDenseMagSlopes();
}

// Frees MagneticField, ElectricField, and AvgElectricField slots (skipping slab-owned
// pointers), returns MHDFieldSlab_ to the host pool, zeroes offsets, and drops kMhdCt.
void grid::ReleaseMHDSlab() noexcept {
  for (int i = 0; i < 3; ++i) {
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
  for (int i = 0; i < 9; ++i) {
    MHDFieldOffsets_[i] = 0;
  }
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kMhdCt);
}

// Frees non-slab OldMagneticField and heap OldElectricField slots, returns OldMHDFieldSlab_
// to the host pool, zeroes offsets, and releases the kOldMhdCt residency group.
void grid::ReleaseOldMHDSlab() noexcept {
  for (int i = 0; i < 3; ++i) {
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
  for (int i = 0; i < 3; ++i) {
    OldMHDFieldOffsets_[i] = 0;
  }
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kOldMhdCt);
  this->ReleaseDenseMagSlopes();
}

void grid::AllocatePotentialSlab(int size, bool zero_init) {
  allocate_single_slab(SingleArraySlabRef<Real>{PotentialField, PotentialSlab_, PotentialSlabEnd_,
                                                PotentialSlabBytes_, PotentialSlabSize_,
                                                enzo::target::FieldGroupIndex::kPotential},
                       size, zero_init, DeviceState_);
}

void grid::EnsurePotentialSlab(int size, bool zero_init) {
  ensure_single_slab(SingleArraySlabRef<Real>{PotentialField, PotentialSlab_, PotentialSlabEnd_,
                                              PotentialSlabBytes_, PotentialSlabSize_,
                                              enzo::target::FieldGroupIndex::kPotential},
                     size, zero_init, DeviceState_);
}

void grid::ReleasePotentialSlab() noexcept {
  release_single_slab(SingleArraySlabRef<Real>{PotentialField, PotentialSlab_, PotentialSlabEnd_,
                                               PotentialSlabBytes_, PotentialSlabSize_,
                                               enzo::target::FieldGroupIndex::kPotential},
                      DeviceState_);
}

void grid::AllocateGravMassSlab(int size, bool zero_init) {
  allocate_single_slab(
      SingleArraySlabRef<Real>{GravitatingMassField, GravMassSlab_, GravMassSlabEnd_,
                               GravMassSlabBytes_, GravMassSlabSize_,
                               enzo::target::FieldGroupIndex::kGravMass},
      size, zero_init, DeviceState_);
}

void grid::EnsureGravMassSlab(int size, bool zero_init) {
  ensure_single_slab(SingleArraySlabRef<Real>{GravitatingMassField, GravMassSlab_, GravMassSlabEnd_,
                                              GravMassSlabBytes_, GravMassSlabSize_,
                                              enzo::target::FieldGroupIndex::kGravMass},
                     size, zero_init, DeviceState_);
}

void grid::ReleaseGravMassSlab() noexcept {
  release_single_slab(
      SingleArraySlabRef<Real>{GravitatingMassField, GravMassSlab_, GravMassSlabEnd_,
                               GravMassSlabBytes_, GravMassSlabSize_,
                               enzo::target::FieldGroupIndex::kGravMass},
      DeviceState_);
}

// Allocates a 128B-padded host slab for GravitatingMassFieldParticles (size elements).
void grid::AllocateGravMassParticlesSlab(int size, bool zero_init) {
  allocate_single_slab(
      SingleArraySlabRef<Real>{GravitatingMassFieldParticles, GravMassParticlesSlab_,
                               GravMassParticlesSlabEnd_, GravMassParticlesSlabBytes_,
                               GravMassParticlesSlabSize_,
                               enzo::target::FieldGroupIndex::kGravMassParticles},
      size, zero_init, DeviceState_);
}

// Reuses GravitatingMassFieldParticles slab if it fits size, reallocating otherwise.
void grid::EnsureGravMassParticlesSlab(int size, bool zero_init) {
  ensure_single_slab(
      SingleArraySlabRef<Real>{GravitatingMassFieldParticles, GravMassParticlesSlab_,
                               GravMassParticlesSlabEnd_, GravMassParticlesSlabBytes_,
                               GravMassParticlesSlabSize_,
                               enzo::target::FieldGroupIndex::kGravMassParticles},
      size, zero_init, DeviceState_);
}

// Releases GravitatingMassFieldParticles slab and its kGravMassParticles device state.
void grid::ReleaseGravMassParticlesSlab() noexcept {
  release_single_slab(
      SingleArraySlabRef<Real>{GravitatingMassFieldParticles, GravMassParticlesSlab_,
                               GravMassParticlesSlabEnd_, GravMassParticlesSlabBytes_,
                               GravMassParticlesSlabSize_,
                               enzo::target::FieldGroupIndex::kGravMassParticles},
      DeviceState_);
}

// Allocates a contiguous 128B-padded slab for AccelerationField[0..rank-1] and nulls tail.
void grid::AllocateAccelSlab(int grid_size, bool zero_init) {
  this->ReleaseAccelSlab();
  const int rank = (GridRank > 0) ? GridRank : MAX_DIMENSION;
  MultiFieldSlabRef ref{
      AccelerationField, MAX_DIMENSION,     AccelSlab_, AccelSlabEnd_,
      AccelSlabBytes_,   AccelFieldStride_, nullptr,    enzo::target::FieldGroupIndex::kAccel};
  allocate_uniform_multi_slab(ref, rank, grid_size, zero_init, true, DeviceState_);
}

// Reuses AccelerationField slab when stride and dimension offsets match grid_size.
void grid::EnsureAccelSlab(int grid_size, bool zero_init) {
  const int rank = (GridRank > 0) ? GridRank : MAX_DIMENSION;
  MultiFieldSlabRef ref{
      AccelerationField, MAX_DIMENSION,     AccelSlab_, AccelSlabEnd_,
      AccelSlabBytes_,   AccelFieldStride_, nullptr,    enzo::target::FieldGroupIndex::kAccel};
  ensure_accel_slab_impl(
      ref, rank, grid_size, zero_init, DeviceState_,
      [this, grid_size, zero_init]() { this->AllocateAccelSlab(grid_size, zero_init); });
}

void grid::FreeAccelerationFieldSlot(int dim) noexcept {
  free_slot_ptr(AccelerationField, dim, MAX_DIMENSION,
                [this](const Real *p) noexcept { return IsSlabOwnedAccelPtr(p); });
}

void grid::ReleaseAccelSlab() noexcept {
  MultiFieldSlabRef ref{
      AccelerationField, MAX_DIMENSION,     AccelSlab_, AccelSlabEnd_,
      AccelSlabBytes_,   AccelFieldStride_, nullptr,    enzo::target::FieldGroupIndex::kAccel};
  release_multi_slab(ref, DeviceState_,
                     [this](const Real *p) noexcept { return IsSlabOwnedAccelPtr(p); });
}

// Allocates a contiguous 128B-padded slab for OldAccelerationField[0..rank-1].
void grid::AllocateOldAccelSlab(int grid_size, bool zero_init) {
  this->ReleaseOldAccelSlab();
  const int rank = (GridRank > 0) ? GridRank : MAX_DIMENSION;
  MultiFieldSlabRef ref{OldAccelerationField,
                        MAX_DIMENSION,
                        OldAccelSlab_,
                        OldAccelSlabEnd_,
                        OldAccelSlabBytes_,
                        OldAccelFieldStride_,
                        nullptr,
                        enzo::target::FieldGroupIndex::kOldAccel};
  allocate_uniform_multi_slab(ref, rank, grid_size, zero_init, true, DeviceState_);
}

// Reuses OldAccelerationField slab when stride and dimension offsets match grid_size.
void grid::EnsureOldAccelSlab(int grid_size, bool zero_init) {
  const int rank = (GridRank > 0) ? GridRank : MAX_DIMENSION;
  MultiFieldSlabRef ref{OldAccelerationField,
                        MAX_DIMENSION,
                        OldAccelSlab_,
                        OldAccelSlabEnd_,
                        OldAccelSlabBytes_,
                        OldAccelFieldStride_,
                        nullptr,
                        enzo::target::FieldGroupIndex::kOldAccel};
  ensure_accel_slab_impl(
      ref, rank, grid_size, zero_init, DeviceState_,
      [this, grid_size, zero_init]() { this->AllocateOldAccelSlab(grid_size, zero_init); });
}

void grid::FreeOldAccelerationFieldSlot(int dim) noexcept {
  free_slot_ptr(OldAccelerationField, dim, MAX_DIMENSION,
                [this](const Real *p) noexcept { return IsSlabOwnedOldAccelPtr(p); });
}

// Releases OldAccelerationField slots, pooled host slab, and kOldAccel residency state.
void grid::ReleaseOldAccelSlab() noexcept {
  MultiFieldSlabRef ref{OldAccelerationField,
                        MAX_DIMENSION,
                        OldAccelSlab_,
                        OldAccelSlabEnd_,
                        OldAccelSlabBytes_,
                        OldAccelFieldStride_,
                        nullptr,
                        enzo::target::FieldGroupIndex::kOldAccel};
  release_multi_slab(ref, DeviceState_,
                     [this](const Real *p) noexcept { return IsSlabOwnedOldAccelPtr(p); });
}

// Binds this grid to a non-owning contiguous slice inside RankParticleStore.
// Inputs: local_grid_idx, slice_begin/slice_count, rank, nattr, and host SoA pointers.
// Clears standalone slab pointers/byte offsets because RankParticleStore owns residency;
// releases any prior store-backed particle acceleration view.
void grid::BindParticleStoreSlice(int local_grid_idx, int slice_begin, int slice_count, int rank,
                                  int nattr, FLOAT *pos[], Real *vel[], Real *mass, PINT *number,
                                  int *type, Real *attr[]) noexcept {
  ParticleStoreLocalGridIdx_ = local_grid_idx;
  ParticleSliceBegin_ = slice_begin;
  ParticleSliceCount_ = slice_count;
  NumberOfParticles = slice_count;
  ParticleSlab_ = NULL;
  ParticleSlabEnd_ = NULL;
  ParticleSlabBytes_ = 0;
  ParticleSlabCapacity_ = slice_count;
  ParticleSlabNumAttributes_ = nattr;
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    ParticlePosition[d] = (d < rank && pos != NULL) ? pos[d] : NULL;
    ParticleVelocity[d] = (d < rank && vel != NULL) ? vel[d] : NULL;
    ParticlePosOffsetBytes_[d] = 0;
    ParticleVelOffsetBytes_[d] = 0;
  }
  ParticleMass = mass;
  ParticleNumber = number;
  ParticleType = type;
  ParticleMassOffsetBytes_ = 0;
  ParticleNumberOffsetBytes_ = 0;
  ParticleTypeOffsetBytes_ = 0;
  for (int a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    ParticleAttribute[a] = (a < nattr && attr != NULL) ? attr[a] : NULL;
    ParticleAttrOffsetBytes_[a] = 0;
  }
  if (ParticleAccelIsStoreSlice_) {
    this->ReleaseParticleAccelSlab();
  }
}

// Detaches non-owning RankParticleStore particle and acceleration slice pointers without
// freeing store-owned memory, resetting slice index/count metadata to detached state.
void grid::UnbindParticleStoreSlice() noexcept {
  if (ParticleAccelIsStoreSlice_) {
    this->ReleaseParticleAccelSlab();
  }
  ParticleStoreLocalGridIdx_ = -1;
  ParticleSliceBegin_ = 0;
  ParticleSliceCount_ = 0;
  ParticleSlabNumAttributes_ = 0;
  detach_particle_pointers(ParticleSlab_, ParticleSlabEnd_, ParticleSlabBytes_,
                           ParticleSlabCapacity_, ParticlePosition, ParticleVelocity, ParticleMass,
                           ParticleNumber, ParticleType, ParticleAttribute);
}

void grid::DetachFromParticleStoreForStandaloneRebind() noexcept {
  if (!IsStoreBackedParticleSlice()) {
    return;
  }
  enzo::particles::RankParticleStore::instance().detach_destroyed_grid(this);
  this->UnbindParticleStoreSlice();
}

void grid::MarkStoreParticlesHostDirty() noexcept {
  if (IsStoreBackedParticleSlice()) {
    enzo::particles::RankParticleStore::instance().mark_level_host_dirty(ParticleStoreLevel_);
  }
}

void grid::MarkStoreParticlesDeviceDirty() noexcept {
  if (IsStoreBackedParticleSlice()) {
    enzo::particles::RankParticleStore::instance().mark_level_device_dirty(ParticleStoreLevel_);
  }
}

void grid::MarkStoreParticleAccelHostDirty() noexcept {
  if (ParticleAccelIsStoreSlice_ && IsStoreBackedParticleSlice()) {
    enzo::particles::RankParticleStore::instance().mark_accel_level_host_dirty(ParticleStoreLevel_);
  }
}

void grid::MarkStoreParticleAccelDeviceDirty() noexcept {
  if (ParticleAccelIsStoreSlice_ && IsStoreBackedParticleSlice()) {
    enzo::particles::RankParticleStore::instance().mark_accel_level_device_dirty(
        ParticleStoreLevel_);
  }
}

FLOAT *grid::GetStoreDeviceParticlePosition(int dim) const noexcept {
  if (!IsStoreBackedParticleSlice() || ParticleSliceCount_ <= 0 || dim < 0 || dim >= GridRank) {
    return NULL;
  }
  FLOAT *base = enzo::particles::RankParticleStore::instance().device_view().pos[dim];
  return (base != NULL) ? (base + ParticleSliceBegin_) : NULL;
}

Real *grid::GetStoreDeviceParticleVelocity(int dim) const noexcept {
  if (!IsStoreBackedParticleSlice() || ParticleSliceCount_ <= 0 || dim < 0 || dim >= GridRank) {
    return NULL;
  }
  Real *base = enzo::particles::RankParticleStore::instance().device_view().vel[dim];
  return (base != NULL) ? (base + ParticleSliceBegin_) : NULL;
}

Real *grid::GetStoreDeviceParticleMass() const noexcept {
  if (!IsStoreBackedParticleSlice() || ParticleSliceCount_ <= 0) {
    return NULL;
  }
  Real *base = enzo::particles::RankParticleStore::instance().device_view().mass;
  return (base != NULL) ? (base + ParticleSliceBegin_) : NULL;
}

PINT *grid::GetStoreDeviceParticleNumber() const noexcept {
  if (!IsStoreBackedParticleSlice() || ParticleSliceCount_ <= 0) {
    return NULL;
  }
  PINT *base = enzo::particles::RankParticleStore::instance().device_view().id;
  return (base != NULL) ? (base + ParticleSliceBegin_) : NULL;
}

int *grid::GetStoreDeviceParticleType() const noexcept {
  if (!IsStoreBackedParticleSlice() || ParticleSliceCount_ <= 0) {
    return NULL;
  }
  int *base = enzo::particles::RankParticleStore::instance().device_view().type;
  return (base != NULL) ? (base + ParticleSliceBegin_) : NULL;
}

// Returns the device pointer for particle attribute attr offset to this grid's store slice,
// or NULL when detached, empty, or out of [0, ParticleSlabNumAttributes_).
Real *grid::GetStoreDeviceParticleAttribute(int attr) const noexcept {
  if (!IsStoreBackedParticleSlice() || ParticleSliceCount_ <= 0 || attr < 0 ||
      attr >= ParticleSlabNumAttributes_) {
    return NULL;
  }
  Real *base = enzo::particles::RankParticleStore::instance().device_view().attr[attr];
  return (base != NULL) ? (base + ParticleSliceBegin_) : NULL;
}

// Returns the device pointer for particle acceleration component dim offset to this grid's
// store slice, or NULL if unbound or dim is outside [0, ParticleAccelNumComponents_).
Real *grid::GetStoreDeviceParticleAcceleration(int dim) const noexcept {
  if (!ParticleAccelIsStoreSlice_ || !IsStoreBackedParticleSlice() || ParticleSliceCount_ <= 0 ||
      dim < 0 || dim >= ParticleAccelNumComponents_) {
    return NULL;
  }
  Real *base = enzo::particles::RankParticleStore::instance().device_view().acc[dim];
  return (base != NULL) ? (base + ParticleSliceBegin_) : NULL;
}

// Binds non-owning ParticleAcceleration[0..ncomp-1] views into RankParticleStore's
// acceleration buffer, clearing standalone slab pointers and marking store-backed mode.
void grid::BindStoreParticleAccelSlice(int ncomp, Real *acc_ptrs[]) noexcept {
  ParticleAccelIsStoreSlice_ = true;
  ParticleAccelSlab_ = NULL;
  ParticleAccelSlabEnd_ = NULL;
  ParticleAccelSlabBytes_ = 0;
  ParticleAccelStride_ = ParticleSliceCount_;
  ParticleAccelNumComponents_ = ncomp;
  for (int c = 0; c < MAX_DIMENSION + 1; ++c) {
    ParticleAcceleration[c] = (c < ncomp && acc_ptrs != NULL) ? acc_ptrs[c] : NULL;
  }
}

// Detaches any RankParticleStore slice, frees any prior standalone slab, and allocates a
// fresh 128B-padded SoA host particle slab sized for capacity particles using
// ParticleSlabLayout. Marks kParticles host-allocated and flags star-scan caches dirty.
void grid::AllocateParticleSlab(int capacity) {
  if (IsStoreBackedParticleSlice()) {
    this->DetachFromParticleStoreForStandaloneRebind();
  }
  this->ReleaseParticleSlab();
  if (capacity <= 0) {
    return;
  }
  const int rank = (GridRank > 0) ? GridRank : MAX_DIMENSION;
  const int nattr = NumberOfParticleAttributes;
  const enzo::slab::ParticleSlabLayout lay =
      enzo::slab::ParticleSlabLayout::compute(capacity, rank, nattr);
  ParticleSlab_ = static_cast<std::uint8_t *>(enzo::device_pool::alloc_host_slab(lay.total_bytes));
  ParticleSlabEnd_ = ParticleSlab_ + lay.total_bytes;
  ParticleSlabBytes_ = lay.total_bytes;
  ParticleSlabCapacity_ = capacity;
  ParticleSlabNumAttributes_ = nattr;

  bind_particle_pointers_from_layout(
      ParticleSlab_, lay, rank, nattr, ParticlePosition, ParticleVelocity, ParticleMass,
      ParticleNumber, ParticleType, ParticleAttribute, ParticlePosOffsetBytes_,
      ParticleVelOffsetBytes_, ParticleMassOffsetBytes_, ParticleNumberOffsetBytes_,
      ParticleTypeOffsetBytes_, ParticleAttrOffsetBytes_);
  DeviceState_.mark_host_allocated(enzo::target::FieldGroupIndex::kParticles, ParticleSlab_,
                                   lay.total_bytes);
  MarkNewStarScanDirty();
  MarkStarParticlesDirty();
}

// Computes byte offsets and total_bytes for a 128B-padded SoA particle slab of capacity
// particles, rank dimensions, and nattr attributes via ParticleSlabLayout::compute.
// Outputs populate pos_off, vel_off, mass_off, num_off, type_off, attr_off, and total_bytes.
void grid::ComputeParticleSlabLayout(int capacity, int rank, int nattr,
                                     std::size_t pos_off[MAX_DIMENSION],
                                     std::size_t vel_off[MAX_DIMENSION], std::size_t &mass_off,
                                     std::size_t &num_off, std::size_t &type_off,
                                     std::size_t attr_off[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES],
                                     std::size_t &total_bytes) noexcept {
  const enzo::slab::ParticleSlabLayout lay =
      enzo::slab::ParticleSlabLayout::compute(capacity, rank, nattr);
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    pos_off[d] = lay.pos_off[d];
    vel_off[d] = lay.vel_off[d];
  }
  mass_off = lay.mass_off;
  num_off = lay.num_off;
  type_off = lay.type_off;
  for (int a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    attr_off[a] = lay.attr_off[a];
  }
  total_bytes = lay.total_bytes;
}

// Allocates a host slab for count particles and adopts d_slab (bytes) as kParticles
// device storage (copying immediately under unified memory and freeing d_slab).
void grid::AdoptNewDeviceParticleSlab(int count, void *d_slab, std::size_t bytes) {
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

// Allocates a standalone host slab for count particles, copies d_slab (bytes) into host
// memory (memcpy under unified memory, D2H otherwise), frees d_slab, marks kParticles
// host-allocated, and sets NumberOfParticles = count (releasing all if count <= 0).
void grid::AdoptNewHostParticleSlabFromDevice(int count, void *d_slab, std::size_t bytes) {
  if (count <= 0) {
    this->ReleaseParticleSlab();
    NumberOfParticles = 0;
    if (d_slab != nullptr) {
      enzo::device_pool::free_device_slab(d_slab, bytes);
    }
    return;
  }
  this->AllocateParticleSlab(count);
  if (enzo::target::unified_memory_compiled()) {
    std::memcpy(ParticleSlab_, d_slab, bytes);
  } else {
    enzo::device_pool::memcpy_d2h(ParticleSlab_, d_slab, bytes, 0,
                                  enzo::target::FieldGroupIndex::kParticles);
  }
  enzo::device_pool::free_device_slab(d_slab, bytes);
  DeviceState_.mark_host_allocated(enzo::target::FieldGroupIndex::kParticles, ParticleSlab_, bytes);
  NumberOfParticles = count;
}

// Consolidates standalone particle arrays into a single 128B-padded SoA host slab when
// NumberOfParticles > 0 and any active array is non-slab-owned, undersized, or mismatched
// in attribute count. No-op for RankParticleStore-backed slices. Preserves particle data,
// deletes replaced legacy new[] arrays, and frees any prior standalone slab.
void grid::EnsureParticleSlab() {
  // Store-backed slices are already contiguous in RankParticleStore.
  if (IsStoreBackedParticleSlice()) {
    return;
  }
  if (NumberOfParticles <= 0) {
    return;
  }
  const int rank = (GridRank > 0) ? GridRank : MAX_DIMENSION;
  const int nattr = NumberOfParticleAttributes;
  bool already_slab =
      (ParticleSlab_ != NULL && ParticleSlabCapacity_ >= NumberOfParticles &&
       ParticleSlabNumAttributes_ == nattr && IsSlabOwnedParticlePtr(ParticleMass) &&
       IsSlabOwnedParticlePtr(ParticleNumber) && IsSlabOwnedParticlePtr(ParticleType));
  if (already_slab) {
    for (int d = 0; d < rank; ++d) {
      if (!IsSlabOwnedParticlePtr(ParticlePosition[d]) ||
          !IsSlabOwnedParticlePtr(ParticleVelocity[d])) {
        already_slab = false;
        break;
      }
    }
  }
  if (already_slab) {
    for (int a = 0; a < nattr; ++a) {
      if (!IsSlabOwnedParticlePtr(ParticleAttribute[a])) {
        already_slab = false;
        break;
      }
    }
  }
  if (already_slab) {
    return;
  }

  // Snapshot existing pointers and detach metadata before allocating the replacement slab.
  FLOAT *old_pos[MAX_DIMENSION] = {NULL, NULL, NULL};
  Real *old_vel[MAX_DIMENSION] = {NULL, NULL, NULL};
  Real *old_mass = ParticleMass;
  PINT *old_num = ParticleNumber;
  int *old_type = ParticleType;
  Real *old_attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {NULL};
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    old_pos[d] = ParticlePosition[d];
    old_vel[d] = ParticleVelocity[d];
  }
  for (int a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    old_attr[a] = ParticleAttribute[a];
  }
  std::uint8_t *old_slab = ParticleSlab_;
  std::uint8_t *old_slab_end = ParticleSlabEnd_;
  const std::size_t old_slab_bytes = ParticleSlabBytes_;

  auto is_old_slab = [&](const void *p) noexcept -> bool {
    return is_in_range(static_cast<const std::uint8_t *>(p), old_slab, old_slab_end);
  };

  detach_particle_pointers(ParticleSlab_, ParticleSlabEnd_, ParticleSlabBytes_,
                           ParticleSlabCapacity_, ParticlePosition, ParticleVelocity, ParticleMass,
                           ParticleNumber, ParticleType, ParticleAttribute);
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kParticles);

  // Allocate the consolidated SoA slab and copy every active particle array into it.
  this->AllocateParticleSlab(NumberOfParticles);

  const std::size_t np = static_cast<std::size_t>(NumberOfParticles);
  if (old_mass != NULL)
    std::memcpy(ParticleMass, old_mass, np * sizeof(Real));
  if (old_num != NULL)
    std::memcpy(ParticleNumber, old_num, np * sizeof(PINT));
  if (old_type != NULL)
    std::memcpy(ParticleType, old_type, np * sizeof(int));
  for (int d = 0; d < rank; ++d) {
    if (old_pos[d] != NULL)
      std::memcpy(ParticlePosition[d], old_pos[d], np * sizeof(FLOAT));
    if (old_vel[d] != NULL)
      std::memcpy(ParticleVelocity[d], old_vel[d], np * sizeof(Real));
  }
  for (int a = 0; a < nattr; ++a) {
    if (old_attr[a] != NULL)
      std::memcpy(ParticleAttribute[a], old_attr[a], np * sizeof(Real));
  }

  // Delete non-slab legacy heap arrays and return any previous pooled slab.
  if (old_mass != NULL && !is_old_slab(old_mass))
    delete[] old_mass;
  if (old_num != NULL && !is_old_slab(old_num))
    delete[] old_num;
  if (old_type != NULL && !is_old_slab(old_type))
    delete[] old_type;
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    if (old_pos[d] != NULL && !is_old_slab(old_pos[d]))
      delete[] old_pos[d];
    if (old_vel[d] != NULL && !is_old_slab(old_vel[d]))
      delete[] old_vel[d];
  }
  for (int a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    if (old_attr[a] != NULL && !is_old_slab(old_attr[a]))
      delete[] old_attr[a];
  }
  if (old_slab != NULL) {
    enzo::device_pool::free_host_slab(old_slab, old_slab_bytes);
  }
}

// =========================================================================
// EnsureParticleSlabCapacity
//
// Purpose:
//   Ensures this grid can hold at least min_capacity particles in a single
//   128B-padded SoA slab, growing geometrically (2x, minimum 256) when
//   reallocation is required.
//
// Algorithm Steps:
//   Step 1: For RankParticleStore-backed slices smaller than min_capacity,
//           stage data through ScratchScope, detach, and materialize a
//           standalone host slab (legacy direct-growth fallback).
//   Step 2: Reuse a matching standalone slab or compute new_cap.
//   Step 3: If keep_on_device on a discrete GPU with a valid matching
//           device slab, allocate new host/device slabs and grow via
//           per-column D2D copies to preserve kDeviceValid residency.
//   Step 4: Otherwise sync D2H if resident, consolidate legacy arrays via
//           EnsureParticleSlab(), allocate new_cap, copy SoA columns by
//           saved byte offsets, and free the old host slab.
//
// Residency & Concurrency:
//   Do not invoke inside OpenMP parallel regions mutating particle slabs.
//   ScratchScope holds temporary staging buffers during store detachment.
// =========================================================================
void grid::EnsureParticleSlabCapacity(int min_capacity, bool keep_on_device) {
  if (min_capacity <= 0) {
    return;
  }
  // Step 1: Legacy growth fallback for undersized RankParticleStore-backed slices.
  if (IsStoreBackedParticleSlice()) {
    if (ParticleSliceCount_ >= min_capacity) {
      return;
    }
    // Materialize a standalone slab if a legacy caller grows capacity directly outside
    // append_host_particle + flush_mutations.
    const int saved_np = NumberOfParticles;
    const int rank = (GridRank > 0) ? GridRank : MAX_DIMENSION;
    const int nattr = NumberOfParticleAttributes;
    enzo::particles::RankParticleStore::instance().require_level_on_host(
        ParticleStoreLevel_, enzo::target::AccessMode::kReadOnly);
    enzo::ScratchScope scratch;
    const std::size_t nsz = static_cast<std::size_t>(std::max(saved_np, 1));
    FLOAT *sp[MAX_DIMENSION] = {NULL, NULL, NULL};
    Real *sv[MAX_DIMENSION] = {NULL, NULL, NULL};
    Real *sm = scratch.alloc<Real>(nsz);
    PINT *sn = scratch.alloc<PINT>(nsz);
    int *st = scratch.alloc<int>(nsz);
    Real *sa[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {NULL};
    if (saved_np > 0) {
      for (int d = 0; d < rank; ++d) {
        sp[d] = scratch.alloc<FLOAT>(nsz);
        sv[d] = scratch.alloc<Real>(nsz);
        std::memcpy(sp[d], ParticlePosition[d], nsz * sizeof(FLOAT));
        std::memcpy(sv[d], ParticleVelocity[d], nsz * sizeof(Real));
      }
      std::memcpy(sm, ParticleMass, nsz * sizeof(Real));
      std::memcpy(sn, ParticleNumber, nsz * sizeof(PINT));
      std::memcpy(st, ParticleType, nsz * sizeof(int));
      // Copy optional attributes, zeroing any unbound attribute columns.
      for (int a = 0; a < nattr; ++a) {
        sa[a] = scratch.alloc<Real>(nsz);
        if (ParticleAttribute[a] != NULL) {
          std::memcpy(sa[a], ParticleAttribute[a], nsz * sizeof(Real));
        } else {
          std::memset(sa[a], 0, nsz * sizeof(Real));
        }
      }
    }
    // Detach from RankParticleStore, allocate standalone capacity, and restore particles.
    this->DetachFromParticleStoreForStandaloneRebind();
    this->AllocateParticleSlab(min_capacity);
    NumberOfParticles = saved_np;
    if (saved_np > 0) {
      for (int d = 0; d < rank; ++d) {
        std::memcpy(ParticlePosition[d], sp[d], nsz * sizeof(FLOAT));
        std::memcpy(ParticleVelocity[d], sv[d], nsz * sizeof(Real));
      }
      std::memcpy(ParticleMass, sm, nsz * sizeof(Real));
      std::memcpy(ParticleNumber, sn, nsz * sizeof(PINT));
      std::memcpy(ParticleType, st, nsz * sizeof(int));
      for (int a = 0; a < nattr; ++a) {
        std::memcpy(ParticleAttribute[a], sa[a], nsz * sizeof(Real));
      }
    }
    return;
  }
  // Step 2: Reuse matching standalone slab or pick 2x geometric growth (min 256).
  const int rank = (GridRank > 0) ? GridRank : MAX_DIMENSION;
  const int nattr = NumberOfParticleAttributes;
  if (ParticleSlab_ != NULL && ParticleSlabCapacity_ >= min_capacity &&
      ParticleSlabNumAttributes_ == nattr && IsSlabOwnedParticlePtr(ParticleMass)) {
    return;
  }

  int new_cap = (ParticleSlabCapacity_ > 0) ? (ParticleSlabCapacity_ * 2) : 256;
  if (new_cap < min_capacity) {
    new_cap = min_capacity;
  }

  // Step 3: Discrete-GPU D2D column-wise growth preserving kDeviceValid residency.
  if (keep_on_device && enzo::target::gpu_active() && !enzo::target::unified_memory_compiled() &&
      DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kParticles) &&
      ParticleSlab_ != NULL && ParticleSlabNumAttributes_ == nattr) {
    const enzo::slab::ParticleSlabLayout new_lay =
        enzo::slab::ParticleSlabLayout::compute(new_cap, rank, nattr);
    auto *new_h =
        static_cast<std::uint8_t *>(enzo::device_pool::alloc_host_slab(new_lay.total_bytes));
    auto *new_d =
        static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(new_lay.total_bytes));
    const auto *old_d = GetDeviceParticleSlab();
    const std::size_t np = static_cast<std::size_t>(NumberOfParticles);
    if (np > 0 && old_d != NULL) {
      for (int d = 0; d < rank; ++d) {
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
                                    np * sizeof(int));
      for (int a = 0; a < nattr; ++a) {
        enzo::device_pool::memcpy_d2d(new_d + new_lay.attr_off[a],
                                      old_d + ParticleAttrOffsetBytes_[a], np * sizeof(Real));
      }
    }

    // Swap host slab pointers/offsets and adopt the newly populated device slab.
    enzo::device_pool::free_host_slab(ParticleSlab_, ParticleSlabBytes_);
    ParticleSlab_ = new_h;
    ParticleSlabEnd_ = new_h + new_lay.total_bytes;
    ParticleSlabBytes_ = new_lay.total_bytes;
    ParticleSlabCapacity_ = new_cap;
    ParticleSlabNumAttributes_ = nattr;
    bind_particle_pointers_from_layout(
        ParticleSlab_, new_lay, rank, nattr, ParticlePosition, ParticleVelocity, ParticleMass,
        ParticleNumber, ParticleType, ParticleAttribute, ParticlePosOffsetBytes_,
        ParticleVelOffsetBytes_, ParticleMassOffsetBytes_, ParticleNumberOffsetBytes_,
        ParticleTypeOffsetBytes_, ParticleAttrOffsetBytes_);
    DeviceState_.adopt_device_slab(enzo::target::FieldGroupIndex::kParticles, new_d,
                                   new_lay.total_bytes, enzo::target::Residency::kDeviceValid);
    return;
  }

  // Step 4: Host growth fallback; sync D2H and consolidate legacy arrays first.
  if (NumberOfParticles > 0 && ParticleSlab_ != NULL) {
    this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
  }
  const int saved_np = NumberOfParticles;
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
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    old_pos_off[d] = ParticlePosOffsetBytes_[d];
    old_vel_off[d] = ParticleVelOffsetBytes_[d];
  }
  for (int a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    old_attr_off[a] = ParticleAttrOffsetBytes_[a];
  }

  detach_particle_pointers(ParticleSlab_, ParticleSlabEnd_, ParticleSlabBytes_,
                           ParticleSlabCapacity_, ParticlePosition, ParticleVelocity, ParticleMass,
                           ParticleNumber, ParticleType, ParticleAttribute);
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kParticles);

  // Allocate new_cap slab, copy active SoA columns by saved byte offsets, and free old.
  this->AllocateParticleSlab(new_cap);
  if (old_slab != NULL && saved_np > 0) {
    const std::size_t np = static_cast<std::size_t>(saved_np);
    for (int d = 0; d < rank; ++d) {
      std::memcpy(ParticlePosition[d], old_slab + old_pos_off[d], np * sizeof(FLOAT));
      std::memcpy(ParticleVelocity[d], old_slab + old_vel_off[d], np * sizeof(Real));
    }
    std::memcpy(ParticleMass, old_slab + old_mass_off, np * sizeof(Real));
    std::memcpy(ParticleNumber, old_slab + old_num_off, np * sizeof(PINT));
    std::memcpy(ParticleType, old_slab + old_type_off, np * sizeof(int));
    for (int a = 0; a < nattr; ++a) {
      std::memcpy(ParticleAttribute[a], old_slab + old_attr_off[a], np * sizeof(Real));
    }
  }
  if (old_slab != NULL) {
    enzo::device_pool::free_host_slab(old_slab, old_bytes);
  }
}

// Releases particle storage: detaches from RankParticleStore if store-backed, or deletes
// non-slab legacy arrays, frees ParticleSlab_ to the host pool, clears byte offsets and
// metadata, and releases the kParticles device residency group.
void grid::ReleaseParticleSlab() noexcept {
  // Store-backed grids release by detaching rather than freeing shared store buffers.
  if (IsStoreBackedParticleSlice()) {
    this->DetachFromParticleStoreForStandaloneRebind();
    return;
  }
  if (ParticleMass != NULL && !IsSlabOwnedParticlePtr(ParticleMass)) {
    delete[] ParticleMass;
  }
  if (ParticleNumber != NULL && !IsSlabOwnedParticlePtr(ParticleNumber)) {
    delete[] ParticleNumber;
  }
  if (ParticleType != NULL && !IsSlabOwnedParticlePtr(ParticleType)) {
    delete[] ParticleType;
  }
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    if (ParticlePosition[d] != NULL && !IsSlabOwnedParticlePtr(ParticlePosition[d])) {
      delete[] ParticlePosition[d];
    }
    if (ParticleVelocity[d] != NULL && !IsSlabOwnedParticlePtr(ParticleVelocity[d])) {
      delete[] ParticleVelocity[d];
    }
    ParticlePosOffsetBytes_[d] = 0;
    ParticleVelOffsetBytes_[d] = 0;
  }
  // Free any legacy heap attribute arrays and return the pooled standalone SoA slab.
  for (int a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    if (ParticleAttribute[a] != NULL && !IsSlabOwnedParticlePtr(ParticleAttribute[a])) {
      delete[] ParticleAttribute[a];
    }
    ParticleAttrOffsetBytes_[a] = 0;
  }
  if (ParticleSlab_ != NULL) {
    enzo::device_pool::free_host_slab(ParticleSlab_, ParticleSlabBytes_);
  }
  detach_particle_pointers(ParticleSlab_, ParticleSlabEnd_, ParticleSlabBytes_,
                           ParticleSlabCapacity_, ParticlePosition, ParticleVelocity, ParticleMass,
                           ParticleNumber, ParticleType, ParticleAttribute);
  ParticleSlabNumAttributes_ = 0;
  ParticleMassOffsetBytes_ = 0;
  ParticleNumberOffsetBytes_ = 0;
  ParticleTypeOffsetBytes_ = 0;
  DeviceState_.release_group(enzo::target::FieldGroupIndex::kParticles);
}

// Allocates ParticleAcceleration for count particles with GridRank (+1 if include_pot)
// components. Delegates to RankParticleStore when store-backed with matching count;
// otherwise allocates a standalone 128B-padded multi-field host slab.
void grid::AllocateParticleAccelSlab(int count, bool include_pot, bool zero_init) {
  this->ReleaseParticleAccelSlab();
  const int ncomp = ((GridRank > 0) ? GridRank : MAX_DIMENSION) + (include_pot ? 1 : 0);
  if (count <= 0 || ncomp <= 0) {
    return;
  }
  if (IsStoreBackedParticleSlice() && count == ParticleSliceCount_) {
    enzo::particles::RankParticleStore::instance().bind_grid_accel_slice(this, count, include_pot,
                                                                         zero_init);
    return;
  }
  MultiFieldSlabRef ref{
      ParticleAcceleration,         MAX_DIMENSION + 1,
      ParticleAccelSlab_,           ParticleAccelSlabEnd_,
      ParticleAccelSlabBytes_,      ParticleAccelStride_,
      &ParticleAccelNumComponents_, enzo::target::FieldGroupIndex::kParticleAccel};
  allocate_uniform_multi_slab(ref, ncomp, count, zero_init, true, DeviceState_);
}

// Releases ParticleAcceleration: detaches non-owning store slice views cleanly, or frees
// standalone non-slab slots, pooled host slab, and the kParticleAccel residency group.
void grid::ReleaseParticleAccelSlab() noexcept {
  if (ParticleAccelIsStoreSlice_) {
    ParticleAccelIsStoreSlice_ = false;
    ParticleAccelStride_ = 0;
    ParticleAccelNumComponents_ = 0;
    for (int c = 0; c < MAX_DIMENSION + 1; ++c) {
      ParticleAcceleration[c] = NULL;
    }
    return;
  }
  MultiFieldSlabRef ref{
      ParticleAcceleration,         MAX_DIMENSION + 1,
      ParticleAccelSlab_,           ParticleAccelSlabEnd_,
      ParticleAccelSlabBytes_,      ParticleAccelStride_,
      &ParticleAccelNumComponents_, enzo::target::FieldGroupIndex::kParticleAccel};
  release_multi_slab(ref, DeviceState_,
                     [this](const Real *p) noexcept { return IsSlabOwnedParticleAccelPtr(p); });
}

void grid::AllocateFlaggingSlab(int size, bool zero_init) {
  allocate_single_slab(
      SingleArraySlabRef<int>{FlaggingField, FlaggingSlab_, FlaggingSlabEnd_, FlaggingSlabBytes_,
                              FlaggingSlabSize_, enzo::target::FieldGroupIndex::kFlagging},
      size, zero_init, DeviceState_);
}

void grid::ReleaseFlaggingSlab() noexcept {
  release_single_slab(
      SingleArraySlabRef<int>{FlaggingField, FlaggingSlab_, FlaggingSlabEnd_, FlaggingSlabBytes_,
                              FlaggingSlabSize_, enzo::target::FieldGroupIndex::kFlagging},
      DeviceState_);
}

// =========================================================================
// RequireOnDevice
//
// Purpose:
//   Ensures every field group selected by group_mask is resident and valid
//   on the device under the requested AccessMode (kReadOnly, kReadWrite, or
//   kWriteOverwrite), adopting any legacy non-slab host arrays first.
//
// Algorithm Steps:
//   Step 1: On remote ranks, forward only store-backed particle levels;
//           exit for grid-owned slabs.
//   Step 2: Adopt and upload kBaryons (preserving lazy-zero masks to skip
//           zero-field H2D copies) and kOldBaryons active byte ranges.
//   Step 3: Adopt and upload kMhdCt, kOldMhdCt, kPotential, kAccel,
//           kOldAccel, kGravMass, and kGravMassParticles.
//   Step 4: Sync kParticles and kParticleAccel (via RankParticleStore or
//           standalone slab) and kFlagging.
//
// Residency & Concurrency:
//   For RankParticleStore-backed levels, kWriteOverwrite is downgraded to
//   kReadWrite because one grid covers only a slice of the level store.
//   Call outside OpenMP parallel regions that read adopted host pointers.
// =========================================================================
void grid::RequireOnDevice(std::uint32_t group_mask, enzo::target::AccessMode mode) {
  // Step 1: Remote rank shortcut; only shared store-backed particle levels need sync.
  if (ProcessorNumber != MyProcessorNumber) {
    if ((group_mask & enzo::target::kParticles) != 0 && IsStoreBackedParticleSlice()) {
      const auto eff_mode = (mode == enzo::target::AccessMode::kWriteOverwrite)
                                ? enzo::target::AccessMode::kReadWrite
                                : mode;
      enzo::particles::RankParticleStore::instance().require_level_on_device(ParticleStoreLevel_,
                                                                             eff_mode);
    }
    return;
  }
  const int gsize = this->GetGridSize();

  // Step 2: Adopt/upload kBaryons, honoring lazy-zero field masks to avoid H2D traffic.
  if ((group_mask & enzo::target::kBaryons) != 0 && NumberOfBaryonFields > 0) {
    MultiFieldSlabRef ref{BaryonField,
                          MAX_NUMBER_OF_BARYON_FIELDS,
                          BaryonSlab_,
                          BaryonSlabEnd_,
                          BaryonSlabBytes_,
                          BaryonFieldStride_,
                          &BaryonSlabCapacityFields_,
                          enzo::target::FieldGroupIndex::kBaryons};
    auto is_baryon_owned = [this](const Real *p) noexcept { return IsSlabOwnedBaryonPtr(p); };
    if (needs_legacy_multi_slab_adopt(ref, NumberOfBaryonFields, gsize, is_baryon_owned)) {
      std::uint64_t preserved_zero_mask = 0;
      const int nf = (NumberOfBaryonFields < 64) ? NumberOfBaryonFields : 64;
      for (int f = 0; f < nf; ++f) {
        const std::uint64_t bit = std::uint64_t(1) << f;
        if ((ZeroBaryonFieldMask_ & bit) != 0 && IsSlabOwnedBaryonPtr(BaryonField[f])) {
          preserved_zero_mask |= bit;
        }
      }
      if (ZeroBaryonFieldHostPendingMask_ != 0 &&
          !DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
        this->MaterializePendingZeroBaryonFields(preserved_zero_mask);
        ZeroBaryonFieldHostPendingMask_ = 0;
      }
      adopt_legacy_multi_slab(
          ref, NumberOfBaryonFields, gsize, true, DeviceState_, GridLevel, is_baryon_owned,
          [this](int sz) { this->AllocateBaryonSlab(NumberOfBaryonFields, sz, true); });
      ZeroBaryonFieldMask_ = preserved_zero_mask;
    }
    // Upload active baryon fields using masked zero-fill when ZeroBaryonFieldMask_ is set.
    if (BaryonSlab_ != NULL && BaryonFieldStride_ > 0) {
      const std::size_t field_bytes = static_cast<std::size_t>(BaryonFieldStride_) * sizeof(Real);
      const std::size_t active_bytes = static_cast<std::size_t>(NumberOfBaryonFields) * field_bytes;
      if (ZeroBaryonFieldHostPendingMask_ != 0 &&
          (!enzo::target::gpu_active() || enzo::target::unified_memory_compiled()) &&
          mode != enzo::target::AccessMode::kWriteOverwrite &&
          !DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
        this->MaterializePendingZeroBaryonFields(~std::uint64_t(0));
      }
      if (ZeroBaryonFieldMask_ != 0 && mode != enzo::target::AccessMode::kWriteOverwrite &&
          !DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
        DeviceState_.require_on_device_masked(
            enzo::target::FieldGroupIndex::kBaryons, mode, BaryonSlab_, NumberOfBaryonFields,
            field_bytes, ZeroBaryonFieldMask_, ZeroBaryonFieldHostPendingMask_ != 0, GridLevel);
      } else {
        sync_group_residency(DeviceState_, true, enzo::target::FieldGroupIndex::kBaryons, mode,
                             BaryonSlab_, active_bytes, GridLevel);
      }
      ZeroBaryonFieldMask_ = 0;
      ZeroBaryonFieldHostPendingMask_ = 0;
    }
  }
  // Adopt and upload kOldBaryons covering only active NumberOfBaryonFields slots.
  if ((group_mask & enzo::target::kOldBaryons) != 0 && NumberOfBaryonFields > 0) {
    MultiFieldSlabRef ref{OldBaryonField,
                          MAX_NUMBER_OF_BARYON_FIELDS,
                          OldBaryonSlab_,
                          OldBaryonSlabEnd_,
                          OldBaryonSlabBytes_,
                          OldBaryonFieldStride_,
                          &OldBaryonSlabCapacityFields_,
                          enzo::target::FieldGroupIndex::kOldBaryons};
    adopt_legacy_multi_slab(
        ref, NumberOfBaryonFields, gsize, false, DeviceState_, GridLevel,
        [this](const Real *p) noexcept { return IsSlabOwnedOldBaryonPtr(p); },
        [this](int sz) { this->AllocateOldBaryonSlab(NumberOfBaryonFields, sz, true); });
    if (OldBaryonSlab_ != NULL && OldBaryonFieldStride_ > 0) {
      const std::size_t active_bytes = static_cast<std::size_t>(NumberOfBaryonFields) *
                                       static_cast<std::size_t>(OldBaryonFieldStride_) *
                                       sizeof(Real);
      sync_group_residency(DeviceState_, true, enzo::target::FieldGroupIndex::kOldBaryons, mode,
                           OldBaryonSlab_, active_bytes, GridLevel);
    }
  }
  // Step 3: Adopt and upload MHDCT face/edge slabs and potential field.
  if ((group_mask & enzo::target::kMhdCt) != 0) {
    this->EnsureMHDSlabAdopted();
    sync_group_residency(DeviceState_, true, enzo::target::FieldGroupIndex::kMhdCt, mode,
                         MHDFieldSlab_, MHDFieldSlabBytes_, GridLevel);
  }
  if ((group_mask & enzo::target::kOldMhdCt) != 0) {
    this->EnsureOldMHDSlabAdopted();
    sync_group_residency(DeviceState_, true, enzo::target::FieldGroupIndex::kOldMhdCt, mode,
                         OldMHDFieldSlab_, OldMHDFieldSlabBytes_, GridLevel);
  }
  if ((group_mask & enzo::target::kPotential) != 0 && PotentialField != NULL) {
    adopt_legacy_single_slab(
        SingleArraySlabRef<Real>{PotentialField, PotentialSlab_, PotentialSlabEnd_,
                                 PotentialSlabBytes_, PotentialSlabSize_,
                                 enzo::target::FieldGroupIndex::kPotential},
        GravitatingMassFieldDimension, GridRank, DeviceState_);
    sync_group_residency(DeviceState_, true, enzo::target::FieldGroupIndex::kPotential, mode,
                         PotentialSlab_, PotentialSlabBytes_, GridLevel);
  }
  // Adopt and upload current and old acceleration slabs.
  if ((group_mask & enzo::target::kAccel) != 0) {
    MultiFieldSlabRef ref{
        AccelerationField, MAX_DIMENSION,     AccelSlab_, AccelSlabEnd_,
        AccelSlabBytes_,   AccelFieldStride_, nullptr,    enzo::target::FieldGroupIndex::kAccel};
    adopt_legacy_multi_slab(
        ref, GridRank, gsize, true, DeviceState_, GridLevel,
        [this](const Real *p) noexcept { return IsSlabOwnedAccelPtr(p); },
        [this](int sz) { this->AllocateAccelSlab(sz, true); });
    sync_group_residency(DeviceState_, true, enzo::target::FieldGroupIndex::kAccel, mode,
                         AccelSlab_, AccelSlabBytes_, GridLevel);
  }
  if ((group_mask & enzo::target::kOldAccel) != 0) {
    MultiFieldSlabRef ref{OldAccelerationField,
                          MAX_DIMENSION,
                          OldAccelSlab_,
                          OldAccelSlabEnd_,
                          OldAccelSlabBytes_,
                          OldAccelFieldStride_,
                          nullptr,
                          enzo::target::FieldGroupIndex::kOldAccel};
    adopt_legacy_multi_slab(
        ref, GridRank, gsize, true, DeviceState_, GridLevel,
        [this](const Real *p) noexcept { return IsSlabOwnedOldAccelPtr(p); },
        [this](int sz) { this->AllocateOldAccelSlab(sz, true); });
    sync_group_residency(DeviceState_, true, enzo::target::FieldGroupIndex::kOldAccel, mode,
                         OldAccelSlab_, OldAccelSlabBytes_, GridLevel);
  }
  // Adopt and upload gravitating mass fields (gas+total and particle-only).
  if ((group_mask & enzo::target::kGravMass) != 0 && GravitatingMassField != NULL) {
    adopt_legacy_single_slab(
        SingleArraySlabRef<Real>{GravitatingMassField, GravMassSlab_, GravMassSlabEnd_,
                                 GravMassSlabBytes_, GravMassSlabSize_,
                                 enzo::target::FieldGroupIndex::kGravMass},
        GravitatingMassFieldDimension, GridRank, DeviceState_);
    sync_group_residency(DeviceState_, true, enzo::target::FieldGroupIndex::kGravMass, mode,
                         GravMassSlab_, GravMassSlabBytes_, GridLevel);
  }
  if ((group_mask & enzo::target::kGravMassParticles) != 0 &&
      GravitatingMassFieldParticles != NULL) {
    adopt_legacy_single_slab(
        SingleArraySlabRef<Real>{GravitatingMassFieldParticles, GravMassParticlesSlab_,
                                 GravMassParticlesSlabEnd_, GravMassParticlesSlabBytes_,
                                 GravMassParticlesSlabSize_,
                                 enzo::target::FieldGroupIndex::kGravMassParticles},
        GravitatingMassFieldParticlesDimension, GridRank, DeviceState_);
    sync_group_residency(DeviceState_, true, enzo::target::FieldGroupIndex::kGravMassParticles,
                         mode, GravMassParticlesSlab_, GravMassParticlesSlabBytes_, GridLevel);
  }
  // Step 4: Sync particle positions/attrs, particle accelerations, and flagging slab.
  // Downgrade kWriteOverwrite to kReadWrite on shared level stores so sibling
  // slices remain valid.
  if ((group_mask & enzo::target::kParticles) != 0 && NumberOfParticles > 0) {
    if (IsStoreBackedParticleSlice()) {
      const auto eff_mode = (mode == enzo::target::AccessMode::kWriteOverwrite)
                                ? enzo::target::AccessMode::kReadWrite
                                : mode;
      enzo::particles::RankParticleStore::instance().require_level_on_device(ParticleStoreLevel_,
                                                                             eff_mode);
    } else {
      if (mode != enzo::target::AccessMode::kWriteOverwrite || ParticleSlab_ == NULL ||
          ParticleSlabCapacity_ < NumberOfParticles) {
        this->EnsureParticleSlab();
      }
      sync_group_residency(DeviceState_, true, enzo::target::FieldGroupIndex::kParticles, mode,
                           ParticleSlab_, ParticleSlabBytes_, GridLevel);
    }
  }
  // Sync particle acceleration view (level store or standalone slab) and flagging array.
  if ((group_mask & enzo::target::kParticleAccel) != 0) {
    if (ParticleAccelIsStoreSlice_ && IsStoreBackedParticleSlice()) {
      const auto eff_mode = (mode == enzo::target::AccessMode::kWriteOverwrite)
                                ? enzo::target::AccessMode::kReadWrite
                                : mode;
      enzo::particles::RankParticleStore::instance().require_accel_level_on_device(
          ParticleStoreLevel_, eff_mode);
    } else {
      sync_group_residency(DeviceState_, true, enzo::target::FieldGroupIndex::kParticleAccel, mode,
                           ParticleAccelSlab_, ParticleAccelSlabBytes_, GridLevel);
    }
  }
  if ((group_mask & enzo::target::kFlagging) != 0) {
    sync_group_residency(DeviceState_, true, enzo::target::FieldGroupIndex::kFlagging, mode,
                         FlaggingSlab_, FlaggingSlabBytes_, GridLevel);
  }
}

// =========================================================================
// RequireOnHost
//
// Purpose:
//   Ensures every field group selected by group_mask is valid on the host
//   under the requested AccessMode, synchronizing D2H when device-valid
//   and adopting legacy non-slab arrays when safe.
//
// Algorithm Steps:
//   Step 1: On remote ranks, sync only store-backed particle levels; gate
//           legacy adoption off for read-only calls inside OpenMP regions.
//   Step 2: Adopt/sync kBaryons and update or flush lazy-zero masks.
//   Step 3: Sync kOldBaryons, kAccel, and kOldAccel (adopting if allowed).
//   Step 4: Sync store-backed particle/accel levels (downgrading
//           kWriteOverwrite to kReadWrite) and remaining plain slab groups.
//
// Residency & Concurrency:
//   Disabling legacy adoption during parallel kReadOnly access prevents
//   concurrent pointer reallocation across OpenMP worker threads.
// =========================================================================
void grid::RequireOnHost(std::uint32_t group_mask, enzo::target::AccessMode mode) {
  enzo::device_pool::sync_async_stream_if_dirty();
  // Step 1: Remote rank shortcut and parallel-safe adoption gate.
  if (ProcessorNumber != MyProcessorNumber) {
    if ((group_mask & enzo::target::kParticles) != 0 && IsStoreBackedParticleSlice()) {
      const auto eff_mode = (mode == enzo::target::AccessMode::kWriteOverwrite)
                                ? enzo::target::AccessMode::kReadWrite
                                : mode;
      enzo::particles::RankParticleStore::instance().require_level_on_host(ParticleStoreLevel_,
                                                                           eff_mode);
    }
    return;
  }
  const bool allow_adopt =
      !(mode == enzo::target::AccessMode::kReadOnly && enzo_omp::in_parallel());
  const int gsize = allow_adopt ? this->GetGridSize() : 0;

  // Step 2: Adopt legacy baryon arrays when allowed and synchronize lazy-zero masks.
  if ((group_mask & enzo::target::kBaryons) != 0 && NumberOfBaryonFields > 0) {
    if (allow_adopt) {
      MultiFieldSlabRef ref{BaryonField,
                            MAX_NUMBER_OF_BARYON_FIELDS,
                            BaryonSlab_,
                            BaryonSlabEnd_,
                            BaryonSlabBytes_,
                            BaryonFieldStride_,
                            &BaryonSlabCapacityFields_,
                            enzo::target::FieldGroupIndex::kBaryons};
      auto is_baryon_owned = [this](const Real *p) noexcept { return IsSlabOwnedBaryonPtr(p); };
      if (needs_legacy_multi_slab_adopt(ref, NumberOfBaryonFields, gsize, is_baryon_owned)) {
        std::uint64_t preserved_zero_mask = 0;
        const int nf = (NumberOfBaryonFields < 64) ? NumberOfBaryonFields : 64;
        for (int f = 0; f < nf; ++f) {
          const std::uint64_t bit = std::uint64_t(1) << f;
          if ((ZeroBaryonFieldMask_ & bit) != 0 && IsSlabOwnedBaryonPtr(BaryonField[f])) {
            preserved_zero_mask |= bit;
          }
        }
        if (ZeroBaryonFieldHostPendingMask_ != 0 &&
            !DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
          this->MaterializePendingZeroBaryonFields(preserved_zero_mask);
          ZeroBaryonFieldHostPendingMask_ = 0;
        }
        adopt_legacy_multi_slab(
            ref, NumberOfBaryonFields, gsize, true, DeviceState_, GridLevel, is_baryon_owned,
            [this](int sz) { this->AllocateBaryonSlab(NumberOfBaryonFields, sz, true); });
        ZeroBaryonFieldMask_ = preserved_zero_mask;
      }
    }
    // Clear or materialize lazy-zero masks according to device validity and access mode.
    if (BaryonSlab_ != NULL && BaryonFieldStride_ > 0) {
      const bool dev_valid = DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons);
      if (!dev_valid) {
        if (mode == enzo::target::AccessMode::kWriteOverwrite) {
          ZeroBaryonFieldMask_ = 0;
          ZeroBaryonFieldHostPendingMask_ = 0;
        } else {
          this->MaterializePendingZeroBaryonFields(~std::uint64_t(0));
          if (mode == enzo::target::AccessMode::kReadWrite) {
            ZeroBaryonFieldMask_ = 0;
          }
        }
      } else if (mode != enzo::target::AccessMode::kReadOnly) {
        ZeroBaryonFieldMask_ = 0;
        ZeroBaryonFieldHostPendingMask_ = 0;
      }
      const std::size_t active_bytes = static_cast<std::size_t>(NumberOfBaryonFields) *
                                       static_cast<std::size_t>(BaryonFieldStride_) * sizeof(Real);
      sync_group_residency(DeviceState_, false, enzo::target::FieldGroupIndex::kBaryons, mode,
                           BaryonSlab_, active_bytes, GridLevel);
    }
  }
  // Step 3: Sync kOldBaryons and adopt/sync kAccel and kOldAccel slabs.
  if ((group_mask & enzo::target::kOldBaryons) != 0 && OldBaryonSlab_ != NULL &&
      NumberOfBaryonFields > 0 && OldBaryonFieldStride_ > 0) {
    const std::size_t active_bytes = static_cast<std::size_t>(NumberOfBaryonFields) *
                                     static_cast<std::size_t>(OldBaryonFieldStride_) * sizeof(Real);
    sync_group_residency(DeviceState_, false, enzo::target::FieldGroupIndex::kOldBaryons, mode,
                         OldBaryonSlab_, active_bytes, GridLevel);
  }
  if ((group_mask & enzo::target::kAccel) != 0) {
    if (allow_adopt) {
      MultiFieldSlabRef ref{
          AccelerationField, MAX_DIMENSION,     AccelSlab_, AccelSlabEnd_,
          AccelSlabBytes_,   AccelFieldStride_, nullptr,    enzo::target::FieldGroupIndex::kAccel};
      adopt_legacy_multi_slab(
          ref, GridRank, gsize, true, DeviceState_, GridLevel,
          [this](const Real *p) noexcept { return IsSlabOwnedAccelPtr(p); },
          [this](int sz) { this->AllocateAccelSlab(sz, true); });
    }
    sync_group_residency(DeviceState_, false, enzo::target::FieldGroupIndex::kAccel, mode,
                         AccelSlab_, AccelSlabBytes_, GridLevel);
  }
  if ((group_mask & enzo::target::kOldAccel) != 0) {
    if (allow_adopt) {
      MultiFieldSlabRef ref{OldAccelerationField,
                            MAX_DIMENSION,
                            OldAccelSlab_,
                            OldAccelSlabEnd_,
                            OldAccelSlabBytes_,
                            OldAccelFieldStride_,
                            nullptr,
                            enzo::target::FieldGroupIndex::kOldAccel};
      adopt_legacy_multi_slab(
          ref, GridRank, gsize, true, DeviceState_, GridLevel,
          [this](const Real *p) noexcept { return IsSlabOwnedOldAccelPtr(p); },
          [this](int sz) { this->AllocateOldAccelSlab(sz, true); });
    }
    sync_group_residency(DeviceState_, false, enzo::target::FieldGroupIndex::kOldAccel, mode,
                         OldAccelSlab_, OldAccelSlabBytes_, GridLevel);
  }

  // Step 4: Sync store-backed particle/accel level stores (no whole-level overwrite).
  if ((group_mask & enzo::target::kParticles) != 0 && IsStoreBackedParticleSlice()) {
    const auto eff_mode = (mode == enzo::target::AccessMode::kWriteOverwrite)
                              ? enzo::target::AccessMode::kReadWrite
                              : mode;
    enzo::particles::RankParticleStore::instance().require_level_on_host(ParticleStoreLevel_,
                                                                         eff_mode);
  }
  if ((group_mask & enzo::target::kParticleAccel) != 0 && ParticleAccelIsStoreSlice_ &&
      IsStoreBackedParticleSlice()) {
    const auto eff_mode = (mode == enzo::target::AccessMode::kWriteOverwrite)
                              ? enzo::target::AccessMode::kReadWrite
                              : mode;
    enzo::particles::RankParticleStore::instance().require_accel_level_on_host(ParticleStoreLevel_,
                                                                               eff_mode);
  }

  // Dispatch remaining grid-owned slabs (skipping store-backed particle/accel entries).
  struct PlainHostGroup {
    std::uint32_t bit;
    enzo::target::FieldGroupIndex idx;
    void *slab;
    std::size_t bytes;
  };
  const PlainHostGroup plain_groups[] = {
      {enzo::target::kMhdCt, enzo::target::FieldGroupIndex::kMhdCt, MHDFieldSlab_,
       MHDFieldSlabBytes_},
      {enzo::target::kOldMhdCt, enzo::target::FieldGroupIndex::kOldMhdCt, OldMHDFieldSlab_,
       OldMHDFieldSlabBytes_},
      {enzo::target::kPotential, enzo::target::FieldGroupIndex::kPotential, PotentialSlab_,
       PotentialSlabBytes_},
      {enzo::target::kGravMass, enzo::target::FieldGroupIndex::kGravMass, GravMassSlab_,
       GravMassSlabBytes_},
      {enzo::target::kGravMassParticles, enzo::target::FieldGroupIndex::kGravMassParticles,
       GravMassParticlesSlab_, GravMassParticlesSlabBytes_},
      {IsStoreBackedParticleSlice() ? 0u : enzo::target::kParticles,
       enzo::target::FieldGroupIndex::kParticles, ParticleSlab_, ParticleSlabBytes_},
      {ParticleAccelIsStoreSlice_ ? 0u : enzo::target::kParticleAccel,
       enzo::target::FieldGroupIndex::kParticleAccel, ParticleAccelSlab_, ParticleAccelSlabBytes_},
      {enzo::target::kFlagging, enzo::target::FieldGroupIndex::kFlagging, FlaggingSlab_,
       FlaggingSlabBytes_},
  };
  for (const PlainHostGroup &g : plain_groups) {
    if ((group_mask & g.bit) != 0) {
      sync_group_residency(DeviceState_, false, g.idx, mode, g.slab, g.bytes, GridLevel);
    }
  }
}

// Evicts device copies of selected groups (kOldBaryons, kOldAccel, kBaryons, kPotential,
// kGravMass) back to host, or discards them when discard_device is true, returning freed
// device bytes. No-op (returns 0) on remote ranks, inactive GPU, or unified memory.
std::size_t grid::EvictFromDevice(std::uint32_t group_mask, bool discard_device) {
  // Skip eviction on remote ranks or builds without discrete device allocations.
  if (ProcessorNumber != MyProcessorNumber || !enzo::target::gpu_active() ||
      enzo::target::unified_memory_compiled()) {
    return 0;
  }
  std::size_t freed = 0;
  if ((group_mask & enzo::target::kOldBaryons) != 0) {
    const std::size_t active_bytes =
        (OldBaryonSlab_ != NULL && NumberOfBaryonFields > 0 && OldBaryonFieldStride_ > 0)
            ? (static_cast<std::size_t>(NumberOfBaryonFields) *
               static_cast<std::size_t>(OldBaryonFieldStride_) * sizeof(Real))
            : 0u;
    freed += DeviceState_.evict_to_host(enzo::target::FieldGroupIndex::kOldBaryons, OldBaryonSlab_,
                                        active_bytes, GridLevel, discard_device);
  }
  if ((group_mask & enzo::target::kOldAccel) != 0) {
    const std::size_t active_bytes =
        (OldAccelSlab_ != NULL && GridRank > 0 && OldAccelFieldStride_ > 0)
            ? (static_cast<std::size_t>(GridRank) * static_cast<std::size_t>(OldAccelFieldStride_) *
               sizeof(Real))
            : 0u;
    freed += DeviceState_.evict_to_host(enzo::target::FieldGroupIndex::kOldAccel, OldAccelSlab_,
                                        active_bytes, GridLevel, discard_device);
  }
  // Evict active baryon bytes and single-field gravity slabs from device memory.
  if ((group_mask & enzo::target::kBaryons) != 0) {
    const std::size_t active_bytes =
        (BaryonSlab_ != NULL && NumberOfBaryonFields > 0 && BaryonFieldStride_ > 0)
            ? (static_cast<std::size_t>(NumberOfBaryonFields) *
               static_cast<std::size_t>(BaryonFieldStride_) * sizeof(Real))
            : 0u;
    freed += DeviceState_.evict_to_host(enzo::target::FieldGroupIndex::kBaryons, BaryonSlab_,
                                        active_bytes, GridLevel, discard_device);
  }
  if ((group_mask & enzo::target::kPotential) != 0) {
    freed += DeviceState_.evict_to_host(enzo::target::FieldGroupIndex::kPotential, PotentialSlab_,
                                        PotentialSlabBytes_, GridLevel, discard_device);
  }
  if ((group_mask & enzo::target::kGravMass) != 0) {
    freed += DeviceState_.evict_to_host(enzo::target::FieldGroupIndex::kGravMass, GravMassSlab_,
                                        GravMassSlabBytes_, GridLevel, discard_device);
  }
  return freed;
}

namespace {

// Copies a deduplicated subset of active BaryonField slots between host and device
// (to_host selects D2H vs H2D) when kBaryons is device-valid and host-invalid, avoiding
// full-slab transfers. On host-valid commits (!to_host), marks kBaryons host-dirty.
void sync_baryon_subset_impl(bool to_host, Real *const baryon_fields[], int num_baryon_fields,
                             Real *baryon_slab, Real *d_slab, int stride_in,
                             const int *field_indices, int count, int grid_level,
                             enzo::GridDeviceState &dev_state) {
  if (!enzo::target::gpu_active() || field_indices == NULL || count <= 0 || baryon_slab == NULL ||
      stride_in <= 0 || num_baryon_fields <= 0) {
    return;
  }
  const auto grp = enzo::target::FieldGroupIndex::kBaryons;
  if (dev_state.is_device_valid(grp) && !dev_state.is_host_valid(grp)) {
    if (d_slab == NULL) {
      return;
    }
    bool seen[MAX_NUMBER_OF_BARYON_FIELDS] = {false};
    const std::size_t stride = static_cast<std::size_t>(stride_in);
    const std::size_t field_bytes = stride * sizeof(Real);
    for (int i = 0; i < count; ++i) {
      const int f = field_indices[i];
      if (f < 0 || f >= num_baryon_fields || seen[f] || baryon_fields[f] == NULL) {
        continue;
      }
      seen[f] = true;
      Real *dev_ptr = d_slab + static_cast<std::size_t>(f) * stride;
      if (to_host) {
        enzo::device_pool::memcpy_d2h(baryon_fields[f], dev_ptr, field_bytes, grid_level, grp);
      } else {
        enzo::device_pool::memcpy_h2d(dev_ptr, baryon_fields[f], field_bytes, grid_level, grp);
      }
    }
  } else if (!to_host && dev_state.is_host_valid(grp)) {
    dev_state.mark_host_dirty(grp);
  }
}

}  // namespace

// Stages the listed BaryonField slots D2H (flushing pending lazy zeroes if device is not
// valid) so host-only code can read/update a sparse field subset without full-slab D2H.
void grid::StageBaryonSubsetToHost(const int *field_indices, int count) {
  if (!DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
    this->MaterializePendingZeroBaryonFields(~std::uint64_t(0));
  }
  sync_baryon_subset_impl(true, BaryonField, NumberOfBaryonFields, BaryonSlab_,
                          this->GetDeviceBaryonSlab(), BaryonFieldStride_, field_indices, count,
                          GridLevel, DeviceState_);
}

// Commits host modifications for the listed BaryonField slots back to device (or marks
// kBaryons host-dirty if host-valid) after clearing pending lazy-zero masks on host-only slabs.
void grid::CommitBaryonSubsetFromHost(const int *field_indices, int count) {
  if (!DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
    this->MaterializePendingZeroBaryonFields(~std::uint64_t(0));
    ZeroBaryonFieldMask_ = 0;
  }
  sync_baryon_subset_impl(false, BaryonField, NumberOfBaryonFields, BaryonSlab_,
                          this->GetDeviceBaryonSlab(), BaryonFieldStride_, field_indices, count,
                          GridLevel, DeviceState_);
}
