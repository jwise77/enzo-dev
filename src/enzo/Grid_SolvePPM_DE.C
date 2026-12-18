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
#include "ppm/PpmKernels.h"
#include "EnzoScratchPool.h"
#ifdef ECUDA
#include "cuPPM.h"
#endif

Eint grid::SolvePPM_DE(Eint CycleNumber, Eint NumberOfSubgrids, fluxes *SubgridFluxes[],
                       Real *CellWidthTemp[], std::int64_t GridGlobalStart[], Eint GravityOn,
                       Eint NumberOfColours, Eint colnum[], Real MinimumSupportEnergyCoefficient) {
  if (UseCUDA == 0 && ReconstructionMethod == PPM && !enzo::ppm::ForceLegacyFortranPPM()) {
    return this->SolvePPM_DE_SingleSource(CycleNumber, NumberOfSubgrids, SubgridFluxes,
                                          CellWidthTemp, GridGlobalStart, GravityOn,
                                          NumberOfColours, colnum, MinimumSupportEnergyCoefficient);
  }
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    this->RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
  }
  Eint nxz, nyz, nzz, ixyz;
  nxz = GridEndIndex[0] - GridStartIndex[0] + 1;
  nyz = GridEndIndex[1] - GridStartIndex[1] + 1;
  nzz = GridEndIndex[2] - GridStartIndex[2] + 1;

  ixyz = CycleNumber % GridRank;

  // compute pressure
  Eint size = 1;
  for (Eint dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  enzo::ScratchScope scratch;
  Real *Pressure = scratch.alloc_zeroed<Real>(static_cast<std::size_t>(size));
  this->ComputePressure(Time, Pressure, MinimumSupportEnergyCoefficient);

#ifdef ECUDA
  cuPPMParameter PPMPara;
  cuPPMData PPMData;
  this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum);
  if (UseCUDA) {
    cuPPMInitParameter(&PPMPara, DensNum, TENum, Vel1Num, Vel2Num, Vel3Num, GENum,
                       MAX_NUMBER_OF_BARYON_FIELDS, GridGlobalStart, GridStartIndex, GridEndIndex,
                       GridDimension, CellWidthTemp[0][0], CellWidthTemp[1][0], CellWidthTemp[2][0],
                       Gamma, PPMDiffusionParameter, PPMFlatteningParameter, PPMSteepeningParameter,
                       ConservativeReconstruction, PositiveReconstruction, GravityOn,
                       DualEnergyFormalism, DualEnergyFormalismEta1, DualEnergyFormalismEta2,
                       PressureFree, tiny_number, RiemannSolver, RiemannSolverFallback,
                       NumberOfColours, colnum);
    cuPPMInitData(&PPMData, PPMPara);
    cuPPMSetBaryon(PPMData, PPMPara, BaryonField, Pressure, AccelerationField);
  }
#endif

  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
  [[maybe_unused]] const Eint max_sweep_dim =
      enzo::max(GridDimension[0], enzo::max(GridDimension[1], GridDimension[2]));
  if (UseCUDA == 0) {
    Eint failed_dir = -1;
    Eint failed_slice = -1;
#ifdef _OPENMP
#pragma omp parallel if (inner_nt > 1 && max_sweep_dim >= 4) num_threads(inner_nt) shared(    \
        ixyz, nxz, nyz, nzz, NumberOfSubgrids, SubgridFluxes, GridGlobalStart, CellWidthTemp, \
            GravityOn, NumberOfColours, colnum, Pressure, failed_dir, failed_slice) default(none)
#endif
    {
      for (Eint n = ixyz; n < ixyz + GridRank; n++) {
        // Update in x-direction
        if ((n % GridRank == 0) && nxz > 1) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
          for (Eint k = 0; k < GridDimension[2]; k++) {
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
          }  // ENDFOR k
          if (failed_dir >= 0)
            break;
        }  // ENDIF x-direction

        // Update in y-direction
        if ((n % GridRank == 1) && nyz > 1) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
          for (Eint i = 0; i < GridDimension[0]; i++) {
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
          }  // ENDFOR i
          if (failed_dir >= 0)
            break;
        }  // ENDIF y-direction

        // Update in z-direction
        if ((n % GridRank == 2) && nzz > 1) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
          for (Eint j = 0; j < GridDimension[1]; j++) {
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
          }  // ENDFOR j
          if (failed_dir >= 0)
            break;
        }  // ENDIF z-direction
      }  // ENDFOR n
    }
    if (failed_dir == 0) {
      ENZO_VFAIL("Error in xEulerSweep.  k = {}\n", failed_slice)
    } else if (failed_dir == 1) {
      ENZO_VFAIL("Error in yEulerSweep.  i = {}\n", failed_slice)
    } else if (failed_dir == 2) {
      ENZO_VFAIL("Error in zEulerSweep.  j = {}\n", failed_slice)
    }
  } else {
#ifdef ECUDA
    for (Eint n = ixyz; n < ixyz + GridRank; n++) {
      if ((n % GridRank == 0) && nxz > 1) {
        cuPPMSweep(PPMData, PPMPara, dtFixed, 0);
        cuPPMSaveSubgridFluxes(SubgridFluxes, NumberOfSubgrids, GridGlobalStart, PPMData, PPMPara,
                               0);
      }
      if ((n % GridRank == 1) && nyz > 1) {
        cuPPMSweep(PPMData, PPMPara, dtFixed, 1);
        cuPPMSaveSubgridFluxes(SubgridFluxes, NumberOfSubgrids, GridGlobalStart, PPMData, PPMPara,
                               1);
      }
      if ((n % GridRank == 2) && nzz > 1) {
        cuPPMSweep(PPMData, PPMPara, dtFixed, 2);
        cuPPMSaveSubgridFluxes(SubgridFluxes, NumberOfSubgrids, GridGlobalStart, PPMData, PPMPara,
                               2);
      }
    }
#endif
  }

#ifdef ECUDA
  if (UseCUDA != 0) {
    cuPPMGetBaryon(PPMData, PPMPara, BaryonField);
    cuPPMDestroy(PPMData, PPMPara);
  }
#endif

  // make energies consistent for polytropic equations of state
  if (EOSType > 0)
    this->ComputePressure(Time, Pressure);

  return SUCCESS;
}
