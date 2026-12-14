/***********************************************************************
/
/  GRID CLASS (ADD ACCELERATION FROM RADIATION PRESSURE)
/
/  written by: John H. Wise
/  date:       December, 2005
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <cstdint>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

/* function prototypes */

Eint grid::AddRadiationPressureAcceleration() {
  /* Return if this does not concern us */
  if (!(RadiativeTransfer && RadiationPressure))
    return SUCCESS;

  /* Return if this grid is not on this processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  Eint dim, i, j, k, index, size = 1;

  /* Compute field size (in floats). */

  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* Get acceleration fields from radiation pressure */

  Eint RPresNum1, RPresNum2, RPresNum3;
  if (IdentifyRadiationPressureFields(RPresNum1, RPresNum2, RPresNum3) == FAIL) {
    ENZO_FAIL("Error in IdentifyRadiationPressureFields.\n");
  }

  /* Device-resident GPU path: 0 B PCIe transfer when kAccel & kBaryons are on GPU */
  if (enzo::target::gpu_active() && GridRank == 3) {
    if (AccelerationField[0] == NULL) {
      this->AllocateAccelSlab(size, true);
    }
    this->RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kReadWrite);
    this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    Real *const d_accel = this->GetDeviceAccelSlab();
    const Real *const d_baryon = this->GetDeviceBaryonSlab();
    const std::int64_t astride = static_cast<std::int64_t>(this->GetAccelFieldStride());
    const std::int64_t bstride = static_cast<std::int64_t>(this->GetBaryonFieldStride());
    const std::int32_t dim0 = static_cast<std::int32_t>(GridDimension[0]);
    const std::int32_t dim1 = static_cast<std::int32_t>(GridDimension[1]);
    const std::int32_t gs0 = static_cast<std::int32_t>(GridStartIndex[0]);
    const std::int32_t gs1 = static_cast<std::int32_t>(GridStartIndex[1]);
    const std::int32_t gs2 = static_cast<std::int32_t>(GridStartIndex[2]);
    const std::int32_t nx = static_cast<std::int32_t>(GridEndIndex[0] - gs0 + 1);
    const std::int32_t ny = static_cast<std::int32_t>(GridEndIndex[1] - gs1 + 1);
    const std::int32_t nz = static_cast<std::int32_t>(GridEndIndex[2] - gs2 + 1);
    const std::int64_t nact = static_cast<std::int64_t>(nx) * ny * nz;
    const std::int32_t rp0 = static_cast<std::int32_t>(RPresNum1);
    const std::int32_t rp1 = static_cast<std::int32_t>(RPresNum2);
    const std::int32_t rp2 = static_cast<std::int32_t>(RPresNum3);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_accel, d_baryon)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
    for (std::int64_t c = 0; c < nact; c++) {
      const std::int32_t nxy = nx * ny;
      const std::int32_t kk = static_cast<std::int32_t>(c / nxy);
      const std::int32_t r2 = static_cast<std::int32_t>(c - static_cast<std::int64_t>(kk) * nxy);
      const std::int32_t jj = r2 / nx;
      const std::int32_t ii = r2 - jj * nx;
      const std::int32_t idx = ((kk + gs2) * dim1 + (jj + gs1)) * dim0 + (ii + gs0);
      d_accel[idx] += d_baryon[static_cast<std::int64_t>(rp0) * bstride + idx];
      d_accel[astride + idx] += d_baryon[static_cast<std::int64_t>(rp1) * bstride + idx];
      d_accel[2 * astride + idx] += d_baryon[static_cast<std::int64_t>(rp2) * bstride + idx];
    }
    return SUCCESS;
  }

  /* Check if acceleration field exists.  If not create it and zero it. */

  if (AccelerationField[0] == NULL) {
    this->AllocateAccelSlab(size, true);
  } else {
    this->RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadWrite);
  }
  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);

  /* Add acceleration fields from radiation pressure */
  index = 0;
  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      index = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++)
        for (dim = 0; dim < GridRank; dim++) {
          AccelerationField[dim][index] += BaryonField[RPresNum1 + dim][index];
          /*
	  if (fabs(BaryonField[RPresNum1+dim][index]) > 

	      fabs(0.05*AccelerationField[dim][index]))  
	    fprintf(stdout, "AddRPAccel[dim %" ISYM" :: %" ISYM" %" ISYM" %" ISYM"]: "
		    "Accel = %" GSYM", RPAccel = %" GSYM"\n", 
		    dim, i, j, k, AccelerationField[dim][index],
		    BaryonField[RPresNum1+dim][index]);  
	  */
        }
    }  // ENDFOR j

  return SUCCESS;
}
