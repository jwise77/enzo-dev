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
#include "EnzoOpenMP.h"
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
         ParticleVelocity[0] != NULL && ParticleVelocity[1] != NULL &&
         ParticleVelocity[2] != NULL);

    if (use_fused_cic) {
      FLOAT a_exp = 1.0, dadt_exp;
      if (ComovingCoordinates) {
        if (CosmologyComputeExpansionFactor(Time + 0.5 * fabs(0.5 * dtFixed), &a_exp, &dadt_exp) ==
            FAIL) {
          ENZO_FAIL("Error in CosmologyComputeExpansionFactors.");
        }
      }
      const Real half_coef = (Real(0.5) * dtFixed) / a_exp;
      for (Eint d = 0; d < 3; d++) {
        ParticleAcceleration[d] = new Real[NumberOfParticles];
      }

      const FLOAT le0 = CellLeftEdge[0][0];
      const FLOAT le1 = CellLeftEdge[1][0];
      const FLOAT le2 = CellLeftEdge[2][0];
      const FLOAT fact = FLOAT(1.0) / GravitatingMassFieldCellSize;
      const FLOAT half = FLOAT(0.5001);
      const Eint dim0 = GridDimension[0];
      const Eint dim1 = GridDimension[1];
      const Eint dim2 = GridDimension[2];
      const Eint plane = dim0 * dim1;
      const FLOAT edge0 = FLOAT(dim0) - half;
      const FLOAT edge1 = FLOAT(dim1) - half;
      const FLOAT edge2 = FLOAT(dim2) - half;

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
        FLOAT xp = (px[p] + half_coef * vx[p] - le0) * fact;
        FLOAT yp = (py[p] + half_coef * vy[p] - le1) * fact;
        FLOAT zp = (pz[p] + half_coef * vz[p] - le2) * fact;
        if (xp < half) xp = half;
        if (xp > edge0) xp = edge0;
        if (yp < half) yp = half;
        if (yp > edge1) yp = edge1;
        if (zp < half) zp = half;
        if (zp > edge2) zp = edge2;

        const Eint i1 = static_cast<Eint>(xp + FLOAT(0.5)) - 1;
        const Eint j1 = static_cast<Eint>(yp + FLOAT(0.5)) - 1;
        const Eint k1 = static_cast<Eint>(zp + FLOAT(0.5)) - 1;
        const Real dx = static_cast<Real>(FLOAT(i1 + 1) + FLOAT(0.5) - xp);
        const Real dy = static_cast<Real>(FLOAT(j1 + 1) + FLOAT(0.5) - yp);
        const Real dz = static_cast<Real>(FLOAT(k1 + 1) + FLOAT(0.5) - zp);
        const Real om_dx = Real(1.0) - dx;
        const Real om_dy = Real(1.0) - dy;
        const Real om_dz = Real(1.0) - dz;

        const Real w00 = dy * dz;
        const Real w01 = om_dy * dz;
        const Real w10 = dy * om_dz;
        const Real w11 = om_dy * om_dz;

        const Eint c00 = k1 * plane + j1 * dim0 + i1;
        const Eint c01 = c00 + dim0;
        const Eint c10 = c00 + plane;
        const Eint c11 = c10 + dim0;

        pax[p] = (ax_f[c00] * dx + ax_f[c00 + 1] * om_dx) * w00 +
                 (ax_f[c01] * dx + ax_f[c01 + 1] * om_dx) * w01 +
                 (ax_f[c10] * dx + ax_f[c10 + 1] * om_dx) * w10 +
                 (ax_f[c11] * dx + ax_f[c11 + 1] * om_dx) * w11;
        pay[p] = (ay_f[c00] * dx + ay_f[c00 + 1] * om_dx) * w00 +
                 (ay_f[c01] * dx + ay_f[c01 + 1] * om_dx) * w01 +
                 (ay_f[c10] * dx + ay_f[c10 + 1] * om_dx) * w10 +
                 (ay_f[c11] * dx + ay_f[c11 + 1] * om_dx) * w11;
        paz[p] = (az_f[c00] * dx + az_f[c00 + 1] * om_dx) * w00 +
                 (az_f[c01] * dx + az_f[c01 + 1] * om_dx) * w01 +
                 (az_f[c10] * dx + az_f[c10 + 1] * om_dx) * w10 +
                 (az_f[c11] * dx + az_f[c11 + 1] * om_dx) * w11;
      }
    } else {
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
