/***********************************************************************
/
/  GRID CLASS (ADJUST THE GRAVITY SOURCE TERM FOR COMOVING COORDINATES)
/
/  written by: Greg Bryan
/  date:       April, 1995
/  modified1:
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#include <stdio.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

/*
 * Subtract the comoving background mean density from `GravitatingMassField` so the
 * periodic Poisson solver operates on overdensity perturbations (`delta_rho / rho_bar`).
 * Requires `GravitationalConstant == 1` (`CosmologyUnits`, mean density `1.0`, or `0.0`
 * for `ProblemType` 50/60/61). Runs on owning MPI rank via GPU `parallel_for_1d` (`kGravMass`
 * `kReadWrite`) or host OpenMP (`gsize >= 32768`).
 */
int grid::ComovingGravitySourceTerm() {
  /* Return is this is not the right processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  /* This assumes that all the equations have units as defined by
     CosmologyUnits.  This means that GravitationalConstant must be 1. */

  if (GravitationalConstant != 1) {
    ENZO_FAIL("GravitationalConstant must be 1!.\n");
  }

  /* Set AverageDensity (held in global_data.h). */

  Real AverageDensity = 1.;

  if (ProblemType == 50 || ProblemType == 60 || ProblemType == 61)  //AK
    AverageDensity = 0.0;

  /* Loop over the field, subtracting off the mean field. */

  const int gsize = GravitatingMassFieldDimension[0] * GravitatingMassFieldDimension[1] *
                    GravitatingMassFieldDimension[2];
  if (enzo::target::gpu_active()) {
    this->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadWrite);
    Real *d_gmf = this->GetDeviceGravitatingMassField();
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;
    enzo::exec::parallel_for_1d(gsize, pol, [=](int idx) { d_gmf[idx] -= AverageDensity; });
    return SUCCESS;
  }
  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && gsize >= 32768) schedule(static)
#endif
  for (int idx = 0; idx < gsize; idx++) {
    GravitatingMassField[idx] -= AverageDensity;
  }

  return SUCCESS;
}
