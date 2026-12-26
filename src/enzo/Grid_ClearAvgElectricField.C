/***********************************************************************
/
/  GRID CLASS (ZERO AND ALLOCATE AvgElectricField)
/
/  written by: David Collins
/  date:       2005
/  modified1:
/
/  PURPOSE:  This is an analogous routine to the grid::ClearBoundaryFluxes 
/            routine, but acts on the AvgElectricField.  AvgElectricField
/            acts similarly to the BoundaryFluxes, but in order to more 
/            robustly preserve Div(B) this quantity is used for the projection
/            of the electric field.  See Collins et al 2010 for a description.
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include "preincludes.h"
#include "EnzoDevicePool.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

// Allocate (if NULL) and zero the face-edge AvgElectricField[0..2] arrays (code units)
// used by CT MHD to store time-averaged electric fields for Div(B)-preserving coarse-fine
// projection (Collins et al. 2010), spanning full grid edge sizes unlike BoundaryFluxes.
// No-op unless MyProcessorNumber == ProcessorNumber and CT MHD is active; zeroes the device
// tail slab directly when kMhdCt is device-valid, otherwise updates host arrays.
int grid::ClearAvgElectricField() {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;
  if (enzo::hydro::is_mhd_ct(HydroMethod) != TRUE)
    return SUCCESS;

  if (MHDFieldSlab_ != NULL && DeviceState_.residency(enzo::target::FieldGroupIndex::kMhdCt) ==
                                   enzo::target::Residency::kDeviceValid) {
    Real *d_mhd =
        static_cast<Real *>(DeviceState_.device_ptr(enzo::target::FieldGroupIndex::kMhdCt));
    if (d_mhd != nullptr) {
      const std::size_t avg_offset_bytes =
          static_cast<std::size_t>(MHDFieldOffsets_[6]) * sizeof(Real);
      if (MHDFieldSlabBytes_ > avg_offset_bytes) {
        enzo::device_pool::zero_device_slab(
            static_cast<unsigned char *>(static_cast<void *>(d_mhd)) + avg_offset_bytes,
            MHDFieldSlabBytes_ - avg_offset_bytes);
        DeviceState_.mark_device_dirty(enzo::target::FieldGroupIndex::kMhdCt);
        return SUCCESS;
      }
    }
  }
  if (MHDFieldSlab_ != NULL) {
    this->RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
  }

  for (int field = 0; field < 3; field++) {
    if (AvgElectricField[field] == NULL) {
      AvgElectricField[field] = new Real[ElectricSize[field]];
    }

    for (int i = 0; i < ElectricSize[field]; i++)
      AvgElectricField[field][i] = 0.0;
  }

  return SUCCESS;
}
