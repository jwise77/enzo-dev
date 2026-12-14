/***********************************************************************
/
/  GRID CLASS (COMPUTE PARTICLE AND GRID ACCELERATIONS)
/
/  written by: Greg Bryan
/  date:       January, 1998
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoCICPrimitives.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"

/* function prototypes */

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);

/* EvolveHierarchy function */

Eint grid::ComputeAccelerations(Eint level) {
  /* Return if this grid is not on this processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  Eint DiffType;
  bool accel_reusable = false;

  if (NumberOfParticles > 0 || NumberOfActiveParticles > 0) {
    /* Set differencing type to be used (normal, face-centered) or
       staggered (cell-centered).  Staggered will generate a self-force. */

    DiffType = DIFFERENCE_TYPE_NORMAL;
    //    DiffType = DIFFERENCE_TYPE_STAGGERED;

    /* Compute the acceleration field for particles from potential. */

    if (this->ComputeAccelerationField(DiffType, level) == FAIL) {
      ENZO_FAIL("Error in grid->ComputeAccelerationField.\n");
    }

    /* Clear particle accelerations. */

    this->DeleteParticleAcceleration();

    const bool use_fused_cic =
        (NumberOfParticles > 0 && NumberOfActiveParticles == 0 && GridRank == 3 &&
         !ComputePotential && ProblemType != 29 && DiffType == DIFFERENCE_TYPE_NORMAL &&
         AccelerationField[0] != NULL && AccelerationField[1] != NULL &&
         AccelerationField[2] != NULL && GravitatingMassFieldCellSize > 0 &&
         ParticleVelocity[0] != NULL && ParticleVelocity[1] != NULL && ParticleVelocity[2] != NULL);

    if (use_fused_cic) {
      FLOAT a_exp = 1.0, dadt_exp;
      if (ComovingCoordinates) {
        if (CosmologyComputeExpansionFactor(Time + 0.5 * fabs(0.5 * dtFixed), &a_exp, &dadt_exp) ==
            FAIL) {
          ENZO_FAIL("Error in CosmologyComputeExpansionFactors.");
        }
      }
      const Real half_coef = (Real(0.5) * dtFixed) / a_exp;
      this->AllocateParticleAccelSlab(NumberOfParticles, 3, false);

      const FLOAT le0 = CellLeftEdge[0][0];
      const FLOAT le1 = CellLeftEdge[1][0];
      const FLOAT le2 = CellLeftEdge[2][0];
      const FLOAT fact = FLOAT(1.0) / GravitatingMassFieldCellSize;
      const Eint dim0 = GridDimension[0];
      const Eint dim1 = GridDimension[1];
      const Eint dim2 = GridDimension[2];

      if (enzo::target::gpu_active()) {
        this->RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
        this->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
        this->RequireOnDevice(enzo::target::kParticleAccel,
                              enzo::target::AccessMode::kWriteOverwrite);
        const FLOAT *px = this->GetDeviceParticlePosition(0);
        const FLOAT *py = this->GetDeviceParticlePosition(1);
        const FLOAT *pz = this->GetDeviceParticlePosition(2);
        const Real *vx = this->GetDeviceParticleVelocity(0);
        const Real *vy = this->GetDeviceParticleVelocity(1);
        const Real *vz = this->GetDeviceParticleVelocity(2);
        const Real *ax_f = this->GetDeviceAccelerationField(0);
        const Real *ay_f = this->GetDeviceAccelerationField(1);
        const Real *az_f = this->GetDeviceAccelerationField(2);
        Real *pax = this->GetDeviceParticleAcceleration(0);
        Real *pay = this->GetDeviceParticleAcceleration(1);
        Real *paz = this->GetDeviceParticleAcceleration(2);
        enzo::exec::ExecPolicy pol;
        pol.allow_gpu = true;
        enzo::exec::parallel_for_1d(NumberOfParticles, pol, [=](Eint p) {
          enzo::cic::gather_cic_3d_vec3(px[p], py[p], pz[p], vx[p], vy[p], vz[p], half_coef, le0,
                                        le1, le2, fact, dim0, dim1, dim2, ax_f, ay_f, az_f, pax[p],
                                        pay[p], paz[p]);
        });
      } else {
        const FLOAT *px = ParticlePosition[0];
        const FLOAT *py = ParticlePosition[1];
        const FLOAT *pz = ParticlePosition[2];
        const Real *vx = ParticleVelocity[0];
        const Real *vy = ParticleVelocity[1];
        const Real *vz = ParticleVelocity[2];
        const Real *ax_f = AccelerationField[0];
        const Real *ay_f = AccelerationField[1];
        const Real *az_f = AccelerationField[2];
        Real *pax = ParticleAcceleration[0];
        Real *pay = ParticleAcceleration[1];
        Real *paz = ParticleAcceleration[2];

        [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && NumberOfParticles >= 2048) schedule(static)
#endif
        for (Eint p = 0; p < NumberOfParticles; p++) {
          enzo::cic::gather_cic_3d_vec3(px[p], py[p], pz[p], vx[p], vy[p], vz[p], half_coef, le0,
                                        le1, le2, fact, dim0, dim1, dim2, ax_f, ay_f, az_f, pax[p],
                                        pay[p], paz[p]);
        }
      }
    } else {
      if (enzo::target::gpu_active()) {
        this->RequireOnHost(enzo::target::kAccel | enzo::target::kParticles,
                            enzo::target::AccessMode::kReadWrite);
      }
      this->ClearParticleAccelerations();

      /* Move particles 1/2 step forward in preparation for interpolation. */

      this->UpdateParticlePosition(0.5 * dtFixed);

      /* Interpolate the accelerations back to the grid and particles. */

      this->InterpolateParticlePositions(this, DiffType);

      /* Move particles 1/2 step backwards to return to original positions. */

      this->UpdateParticlePosition(-0.5 * dtFixed);
    }

    /* Reuse AccelerationField for baryon cells when DiffType matches (non-Zeus). */

    if (NumberOfBaryonFields > 0 && HydroMethod != Zeus_Hydro) {
      accel_reusable = true;
    } else {
      this->DeleteAccelerationField();
    }

  }  // end: if (NumberOfParticles > 0)

  /* Compute acceleration field for cells. */

  if (NumberOfBaryonFields > 0 && !accel_reusable) {
    /* Zeus hydro requires the acceleration field to be face-centered,
       while ppm assumed it is cell-centered. */

    DiffType = (HydroMethod == Zeus_Hydro) ? DIFFERENCE_TYPE_STAGGERED : DIFFERENCE_TYPE_NORMAL;

    if (this->ComputeAccelerationField(DiffType, level) == FAIL) {
      ENZO_FAIL("Error in grid->ComputeAccelerationField.\n");
    }

  }  // end: if (NumberOfBaryonFields > 0)

  return SUCCESS;
}
