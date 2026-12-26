/***********************************************************************
/
/  GRID CLASS (COPY GRAVITATIONAL POTENTIAL FIELD TO BARYON FIELD)
/
/  written by: Alexei Kritsuk
/  date:       Aug 2001
/  modified1:  Robert Harkness
/  date:       June 2004
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

// Copy the potential field to baryon field

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

// Copies PotentialField (defined on the larger GravitatingMassField, code specific energy units)
// into the GravPotential BaryonField slot when CopyGravPotential is enabled, shifting indices by
// half the dimension difference along each active axis. Runs on GPU via parallel_for_1d when
// gpu_active() (requiring kPotential read-only and kBaryons read-write on device) or on host.
int grid::CopyPotentialToBaryonField() {
  if (CopyGravPotential == FALSE)
    return SUCCESS;

  // Return if this doesn't concern us

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  // Find the field

  int field = FindField(GravPotential, FieldType, NumberOfBaryonFields);

  // Check to make sure BaryonField "GravPotential" exists

  if (field < 0 || BaryonField[field] == NULL) {
    ENZO_FAIL("GravPotential field missing.\n");
  }

  // Check to make sure PotentialField exists

  if (PotentialField == NULL) {
    ENZO_FAIL("PotentialField missing.\n");
  }

  /* Well, it appears that currently GravitatingMassField is larger
     than active BaryonField by 2*max(BufferSize, NumberOfGhostZones) = 12
     zones. BufferSize = GRAVITY_BUFFER_SIZE*RefinementFactor = 6.
     In other words, GravitatingMassField has 6 ghost zones, compared to 3
     for a BaryonField. That is why we use shift 6.
     See Grid_InitializeGravitatingMassField.C for details.
  */

  int dim;
  int Off[3] = {0, 0, 0};

  for (dim = 0; dim < GridRank; dim++) {
    Off[dim] = (GravitatingMassFieldDimension[dim] - GridDimension[dim]) / 2;
  }

  // Dispatch centered PotentialField -> GravPotential slab copy on GPU when active.
  if (enzo::target::gpu_active()) {
    this->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
    this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    const Real *d_pot = this->GetDevicePotentialField();
    Real *d_dst =
        this->GetDeviceBaryonSlab() +
        static_cast<std::size_t>(field) * static_cast<std::size_t>(this->GetBaryonFieldStride());
    const int gd0 = GridDimension[0], gd1 = GridDimension[1], gd2 = GridDimension[2];
    const int pd0 = GravitatingMassFieldDimension[0], pd1 = GravitatingMassFieldDimension[1];
    const int off0 = Off[0], off1 = Off[1], off2 = Off[2];
    const int plane = gd0 * gd1;
    const int total = plane * gd2;
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;
    enzo::exec::parallel_for_1d(total, pol, [=](int idx) {
      const int k = idx / plane;
      const int rem = idx - k * plane;
      const int j = rem / gd0;
      const int i = rem - j * gd0;
      const std::size_t pidx =
          (static_cast<std::size_t>(k + off2) * pd1 + static_cast<std::size_t>(j + off1)) * pd0 +
          static_cast<std::size_t>(i + off0);
      d_dst[idx] = d_pot[pidx];
    });
    return SUCCESS;
  }

  // Host fallback copies centered PotentialField values into BaryonField[field].
  int i, j, k;
  int index;
  int jj = 0;

  Real maxPot = -1e30, minPot = 1e30;
  for (k = 0; k < GridDimension[2]; k++) {
    for (j = 0; j < GridDimension[1]; j++) {
      index = (((k + Off[2]) * GravitatingMassFieldDimension[1]) + (j + Off[1])) *
                  GravitatingMassFieldDimension[0] +
              Off[0];

      for (i = 0; i < GridDimension[0]; i++, index++) {
        //	BaryonField[field][jj++] = GravitatingMassField[index] + 1; // use this for debugging
        BaryonField[field][jj++] = PotentialField[index];
        // debuggin:
        maxPot = enzo::max(maxPot, PotentialField[index]);
        minPot = enzo::min(minPot, PotentialField[index]);
      }
    }
  }

  //  fprintf(stderr, "STUFF field %" ISYM"  elements %" ISYM"  %16.8e  %16.8e\n", field, crap, big, low);
  //  if (debug1) printf("Potential minimum: %g \t maximum: %g\n", minPot, maxPot);

  return SUCCESS;
}
