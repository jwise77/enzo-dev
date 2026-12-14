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
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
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
