/***********************************************************************
/
/  GRID CLASS (SEARCH FOR ALL STAR PARTICLES AND RETURN HOW MANY)
/
/  written by: Greg Bryan
/  date:       September, 2000
/  modified1:  JHK & JHW (2009)
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

Eint grid::ReturnNumberOfStarParticles(void) {
  Eint np = 0;
  if (MyProcessorNumber == ProcessorNumber) {
    if (NumberOfParticles <= 0)
      return 0;
    this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
    [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
    [[maybe_unused]] const bool use_omp =
        (inner_nt >= enzo_omp::max_threads() && inner_nt > 1 && NumberOfParticles >= 4096);
#ifdef _OPENMP
#pragma omp parallel for if (use_omp) reduction(+ : np) schedule(static)
#endif
    for (Eint n = 0; n < NumberOfParticles; n++) {
      const Eint abstype = enzo::abs(ParticleType[n]);
      if (abstype == PARTICLE_TYPE_STAR ||
          (abstype >= PARTICLE_TYPE_MUST_REFINE && abstype != PARTICLE_TYPE_MBH))
        np++;
    }
  }
  return np;
}
