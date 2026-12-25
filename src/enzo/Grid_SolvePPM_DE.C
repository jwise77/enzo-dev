/***********************************************************************
/
/  GRID CLASS (WRAPPER FOR EULER SOLVER)
/
/  written by: John Wise
/  date:       May, 2007
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

// Solve the hydro equations with the solver, saving the subgrid fluxes
//

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "mctp/RankMCTracerStore.h"
#include "ppm/PpmTypes.h"
#include "EnzoScratchPool.h"

int grid::SolvePPM_DE(int CycleNumber, int NumberOfSubgrids, fluxes *SubgridFluxes[],
                      Real *CellWidthTemp[], std::int64_t GridGlobalStart[], int GravityOn,
                      int NumberOfColours, int colnum[], Real MinimumSupportEnergyCoefficient) {
  if (ReconstructionMethod == PPM && !enzo::ppm::ForceLegacyFortranPPM()) {
    return this->SolvePPM_DE_SingleSource(CycleNumber, NumberOfSubgrids, SubgridFluxes,
                                          CellWidthTemp, GridGlobalStart, GravityOn,
                                          NumberOfColours, colnum, MinimumSupportEnergyCoefficient);
  }
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    this->RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
    if (MCTracerParams.Enabled) {
      for (int d = 0; d < GridRank; ++d) {
        if (GridEndIndex[d] > GridStartIndex[d]) {
          enzo::mctp::RankMCTracerStore::instance().prepare_grid_mass_flux_host(
              this, d, /*zero_init=*/false);
        }
      }
    }
  }
  int nxz, nyz, nzz, ixyz;
  nxz = GridEndIndex[0] - GridStartIndex[0] + 1;
  nyz = GridEndIndex[1] - GridStartIndex[1] + 1;
  nzz = GridEndIndex[2] - GridStartIndex[2] + 1;

  ixyz = CycleNumber % GridRank;

  // compute pressure
  int size = 1;
  for (int dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  enzo::ScratchScope scratch;
  Real *Pressure = scratch.alloc_zeroed<Real>(static_cast<std::size_t>(size));
  if (this->ComputePressure(Time, Pressure, MinimumSupportEnergyCoefficient) == FAIL) {
    return FAIL;
  }

  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
  [[maybe_unused]] const int max_sweep_dim =
      enzo::max(GridDimension[0], enzo::max(GridDimension[1], GridDimension[2]));
  int failed_dir = -1;
  int failed_slice = -1;
  enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel if (inner_nt > 1 && max_sweep_dim >= 4) num_threads(inner_nt)               \
    shared(ixyz, nxz, nyz, nzz, NumberOfSubgrids, SubgridFluxes, GridGlobalStart, CellWidthTemp, \
               GravityOn, NumberOfColours, colnum, Pressure, failed_dir, failed_slice,           \
               exc_guard) default(none)
#endif
  {
    for (int n = ixyz; n < ixyz + GridRank; n++) {
      // Update in x-direction
      if ((n % GridRank == 0) && nxz > 1) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int k = 0; k < GridDimension[2]; k++) {
          const int rc = exc_guard.run([&]() -> int {
            if (this->xEulerSweep(k, NumberOfSubgrids, SubgridFluxes, GridGlobalStart,
                                  CellWidthTemp, GravityOn, NumberOfColours, colnum,
                                  Pressure) == FAIL) {
#ifdef _OPENMP
#pragma omp critical
#endif
              {
                if (failed_dir < 0 || (failed_dir == 0 && k < failed_slice)) {
                  failed_dir = 0;
                  failed_slice = k;
                }
              }
            }
            return SUCCESS;
          });
          (void)rc;
        }  // ENDFOR k
        if (failed_dir >= 0 || exc_guard.failed())
          break;
      }  // ENDIF x-direction

      // Update in y-direction
      if ((n % GridRank == 1) && nyz > 1) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int i = 0; i < GridDimension[0]; i++) {
          const int rc = exc_guard.run([&]() -> int {
            if (this->yEulerSweep(i, NumberOfSubgrids, SubgridFluxes, GridGlobalStart,
                                  CellWidthTemp, GravityOn, NumberOfColours, colnum,
                                  Pressure) == FAIL) {
#ifdef _OPENMP
#pragma omp critical
#endif
              {
                if (failed_dir < 0 || (failed_dir == 1 && i < failed_slice)) {
                  failed_dir = 1;
                  failed_slice = i;
                }
              }
            }
            return SUCCESS;
          });
          (void)rc;
        }  // ENDFOR i
        if (failed_dir >= 0 || exc_guard.failed())
          break;
      }  // ENDIF y-direction

      // Update in z-direction
      if ((n % GridRank == 2) && nzz > 1) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int j = 0; j < GridDimension[1]; j++) {
          const int rc = exc_guard.run([&]() -> int {
            if (this->zEulerSweep(j, NumberOfSubgrids, SubgridFluxes, GridGlobalStart,
                                  CellWidthTemp, GravityOn, NumberOfColours, colnum,
                                  Pressure) == FAIL) {
#ifdef _OPENMP
#pragma omp critical
#endif
              {
                if (failed_dir < 0 || (failed_dir == 2 && j < failed_slice)) {
                  failed_dir = 2;
                  failed_slice = j;
                }
              }
            }
            return SUCCESS;
          });
          (void)rc;
        }  // ENDFOR j
        if (failed_dir >= 0 || exc_guard.failed())
          break;
      }  // ENDIF z-direction
    }  // ENDFOR n
  }
  if (exc_guard.check_or_rethrow() == FAIL) {
    return FAIL;
  }
  if (failed_dir == 0) {
    ENZO_VFAIL("Error in xEulerSweep.  k = {}\n", failed_slice)
  } else if (failed_dir == 1) {
    ENZO_VFAIL("Error in yEulerSweep.  i = {}\n", failed_slice)
  } else if (failed_dir == 2) {
    ENZO_VFAIL("Error in zEulerSweep.  j = {}\n", failed_slice)
  }

  // make energies consistent for polytropic equations of state
  if (EOSType > 0 && this->ComputePressure(Time, Pressure) == FAIL)
    return FAIL;

  return SUCCESS;
}
