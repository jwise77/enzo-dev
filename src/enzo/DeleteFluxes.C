/***********************************************************************
/
/  DELETE FLUXES FUNCTION
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoDevicePool.h"
#include "Fluxes.h"

bool IsLevelFluxArenaDevicePtr(const void *ptr) noexcept;

// Releases all face-flux storage on Fluxes. Individually allocated LeftFluxes /
// RightFluxes arrays outside FluxHostSlab are deleted, pooled device/host slabs
// are returned to enzo::device_pool (unless sub-allocated from LevelFluxArena),
// and all slab metadata and flags are reset.
void DeleteFluxes(fluxes *Fluxes) {
  if (Fluxes == NULL) {
    return;
  }
  // Fast path: device-only pooled slab guarantees LeftFluxes/RightFluxes are all NULL.
  if (Fluxes->FluxDeviceSlab != nullptr && Fluxes->FluxHostSlab == nullptr) {
    if (!enzo::target::unified_memory_compiled() &&
        !IsLevelFluxArenaDevicePtr(Fluxes->FluxDeviceSlab)) {
      enzo::device_pool::free_device_slab(Fluxes->FluxDeviceSlab, Fluxes->FluxSlabBytes);
    }
    Fluxes->FluxDeviceSlab = nullptr;
    Fluxes->FluxSlabBytes = 0;
    Fluxes->FluxTotalElems = 0;
    Fluxes->FluxNumFields = 0;
    Fluxes->FluxRank = 0;
    Fluxes->FluxFaceSize[0] = Fluxes->FluxFaceSize[1] = Fluxes->FluxFaceSize[2] = 0;
    Fluxes->FluxDimOffset[0] = Fluxes->FluxDimOffset[1] = Fluxes->FluxDimOffset[2] = 0;
    Fluxes->FluxHostValid = false;
    Fluxes->FluxDeviceValid = false;
    return;
  }
  const Real *slab_begin = Fluxes->FluxHostSlab;
  const Real *slab_end = (slab_begin != nullptr) ? (slab_begin + Fluxes->FluxTotalElems) : nullptr;
  auto in_slab = [&](const Real *p) -> bool {
    return slab_begin != nullptr && p >= slab_begin && p < slab_end;
  };
  // Free individually heap-allocated face buffers, skipping pointers into FluxHostSlab.
  for (int field = 0; field < MAX_NUMBER_OF_BARYON_FIELDS; field++) {
    for (int dim = 0; dim < MAX_DIMENSION; dim++) {
      if (Fluxes->LeftFluxes[field][dim] != NULL && !in_slab(Fluxes->LeftFluxes[field][dim])) {
        delete[] Fluxes->LeftFluxes[field][dim];
      }
      if (Fluxes->RightFluxes[field][dim] != NULL && !in_slab(Fluxes->RightFluxes[field][dim])) {
        delete[] Fluxes->RightFluxes[field][dim];
      }
      Fluxes->LeftFluxes[field][dim] = NULL;
      Fluxes->RightFluxes[field][dim] = NULL;
    }
  }
  // Release pooled device/host slabs (unified memory aliases one allocation) and reset.
  if (Fluxes->FluxDeviceSlab != nullptr) {
    if (!enzo::target::unified_memory_compiled() &&
        Fluxes->FluxDeviceSlab != Fluxes->FluxHostSlab &&
        !IsLevelFluxArenaDevicePtr(Fluxes->FluxDeviceSlab)) {
      enzo::device_pool::free_device_slab(Fluxes->FluxDeviceSlab, Fluxes->FluxSlabBytes);
    }
    Fluxes->FluxDeviceSlab = nullptr;
  }
  if (Fluxes->FluxHostSlab != nullptr) {
    enzo::device_pool::free_host_slab(Fluxes->FluxHostSlab, Fluxes->FluxSlabBytes);
    Fluxes->FluxHostSlab = nullptr;
  }
  Fluxes->FluxSlabBytes = 0;
  Fluxes->FluxTotalElems = 0;
  Fluxes->FluxNumFields = 0;
  Fluxes->FluxRank = 0;
  Fluxes->FluxFaceSize[0] = Fluxes->FluxFaceSize[1] = Fluxes->FluxFaceSize[2] = 0;
  Fluxes->FluxDimOffset[0] = Fluxes->FluxDimOffset[1] = Fluxes->FluxDimOffset[2] = 0;
  Fluxes->FluxHostValid = false;
  Fluxes->FluxDeviceValid = false;
}
