/***********************************************************************
/
/  GRID CLASS (DIFFERENCES THE POTENTIAL TO GET THE ACCELERATION FIELD)
/
/  written by: Greg Bryan
/  date:       January, 1998
/  modified1:
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#include <stdio.h>
#include <math.h>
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

/* function prototypes */

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
extern "C" void FORTRAN_NAME(comp_accel)(Real *source, Real *dest1, Real *dest2, Real *dest3,
                                         Eint *ndim, Eint *iflag, Eint *sdim1, Eint *sdim2,
                                         Eint *sdim3, Eint *ddim1, Eint *ddim2, Eint *ddim3,
                                         Eint *start1, Eint *start2, Eint *start3, Real *delx,
                                         Real *dely, Real *delz);
extern "C" void FORTRAN_NAME(smooth)(Real *source1, Real *source2, Real *source3, Eint *ndim,
                                     Eint *sdim1, Eint *sdim2, Eint *sdim3, Eint *nsmooth);

Eint grid::ComputeAccelerationField(Eint DifferenceType, Eint level) {
  /* Return if this grid is not on this processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (SelfGravity == 0)
    return SUCCESS;

  /* declarations */

  Eint dim, size = 1, Offset[MAX_DIMENSION] = {0, 0, 0};
  Real CellSize[MAX_DIMENSION] = {1, 1, 1};

  /* Compute adot/a at time = t+1/2dt (time-centered). */

  FLOAT a = 1, dadt;
  if (ComovingCoordinates)
    if (CosmologyComputeExpansionFactor(Time + 0.5 * dtFixed, &a, &dadt) == FAIL) {
      ENZO_FAIL("Error in CosmologyComputeExpansionFactor.\n");
    }

  /* Set cell size. */

  for (dim = 0; dim < GridRank; dim++) {
    size *= GridDimension[dim];
    CellSize[dim] = a * GravitatingMassFieldCellSize;
    Offset[dim] =
        enzo::nint((CellLeftEdge[dim][0] - GravitatingMassFieldLeftEdge[dim]) / CellWidth[dim][0]);
  }

  /* Allocate 128B-padded acceleration slab (replacing raw per-dim new[]). */

  this->AllocateAccelSlab(size, false);

  /* Difference potential (single-source C++ on GPU; fast Fortran or C++ on CPU). */

  const bool use_gpu = enzo::target::gpu_active();
  if (use_gpu) {
    this->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
    this->RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kWriteOverwrite);
    const Real *d_pot = this->GetDevicePotentialField();
    Real *d_acc = this->GetDeviceAccelSlab();
    const Eint astride = this->GetAccelFieldStride();
    const Eint ddim0 = GridDimension[0];
    const Eint ddim1 = GridDimension[1];
    const Eint sdim0 = GravitatingMassFieldDimension[0];
    const Eint sdim1 = GravitatingMassFieldDimension[1];
    const Eint st0 = Offset[0];
    const Eint st1 = Offset[1];
    const Eint st2 = Offset[2];
    const Eint rank = GridRank;
    const Eint iflag = DifferenceType;
    const Real dx = CellSize[0];
    const Real dy = CellSize[1];
    const Real dz = CellSize[2];
    const Eint dplane = ddim0 * ddim1;
    const std::size_t splane = static_cast<std::size_t>(sdim0) * static_cast<std::size_t>(sdim1);
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;

    enzo::exec::parallel_for_1d(size, pol, [=](Eint idx) {
      const Eint k = idx / dplane;
      const Eint rem = idx - k * dplane;
      const Eint j = rem / ddim0;
      const Eint i = rem - j * ddim0;
      const std::size_t sidx = static_cast<std::size_t>(k + st2) * splane +
                               static_cast<std::size_t>(j + st1) * static_cast<std::size_t>(sdim0) +
                               static_cast<std::size_t>(i + st0);
      const std::size_t sy = static_cast<std::size_t>(sdim0);
      const std::size_t sz = splane;
#if defined(GRAVITY_4S) && !defined(GRAVITY_6S)
      const Real f1 = Real(-1.0) / (dx * Real(12.0));
      const Real f2 = Real(-1.0) / (dy * Real(12.0));
      const Real f3 = Real(-1.0) / (dz * Real(12.0));
      d_acc[idx] = f1 * (-d_pot[sidx + 2] + Real(8.0) * d_pot[sidx + 1] -
                         Real(8.0) * d_pot[sidx - 1] + d_pot[sidx - 2]);
      if (rank > 1) {
        d_acc[static_cast<std::size_t>(astride) + idx] =
            f2 * (-d_pot[sidx + 2 * sy] + Real(8.0) * d_pot[sidx + sy] -
                  Real(8.0) * d_pot[sidx - sy] + d_pot[sidx - 2 * sy]);
      }
      if (rank > 2) {
        d_acc[static_cast<std::size_t>(2) * astride + idx] =
            f3 * (-d_pot[sidx + 2 * sz] + Real(8.0) * d_pot[sidx + sz] -
                  Real(8.0) * d_pot[sidx - sz] + d_pot[sidx - 2 * sz]);
      }
#elif defined(GRAVITY_6S)
      const Real f1 = Real(-1.0) / (dx * Real(60.0));
      const Real f2 = Real(-1.0) / (dy * Real(60.0));
      const Real f3 = Real(-1.0) / (dz * Real(60.0));
      d_acc[idx] = f1 * (d_pot[sidx + 3] - Real(9.0) * d_pot[sidx + 2] +
                         Real(45.0) * d_pot[sidx + 1] - Real(45.0) * d_pot[sidx - 1] +
                         Real(9.0) * d_pot[sidx - 2] - d_pot[sidx - 3]);
      if (rank > 1) {
        d_acc[static_cast<std::size_t>(astride) + idx] =
            f2 * (d_pot[sidx + 3 * sy] - Real(9.0) * d_pot[sidx + 2 * sy] +
                  Real(45.0) * d_pot[sidx + sy] - Real(45.0) * d_pot[sidx - sy] +
                  Real(9.0) * d_pot[sidx - 2 * sy] - d_pot[sidx - 3 * sy]);
      }
      if (rank > 2) {
        d_acc[static_cast<std::size_t>(2) * astride + idx] =
            f3 * (d_pot[sidx + 3 * sz] - Real(9.0) * d_pot[sidx + 2 * sz] +
                  Real(45.0) * d_pot[sidx + sz] - Real(45.0) * d_pot[sidx - sz] +
                  Real(9.0) * d_pot[sidx - 2 * sz] - d_pot[sidx - 3 * sz]);
      }
#else
      const Real denom_scale = static_cast<Real>(iflag + 1);
      const Real f1 = Real(-1.0) / (denom_scale * dx);
      const Real f2 = Real(-1.0) / (denom_scale * dy);
      const Real f3 = Real(-1.0) / (denom_scale * dz);
      d_acc[idx] = f1 * (d_pot[sidx + static_cast<std::size_t>(iflag)] - d_pot[sidx - 1]);
      if (rank > 1) {
        d_acc[static_cast<std::size_t>(astride) + idx] =
            f2 * (d_pot[sidx + static_cast<std::size_t>(iflag) * sy] - d_pot[sidx - sy]);
      }
      if (rank > 2) {
        d_acc[static_cast<std::size_t>(2) * astride + idx] =
            f3 * (d_pot[sidx + static_cast<std::size_t>(iflag) * sz] - d_pot[sidx - sz]);
      }
#endif
    });
  } else {
    FORTRAN_NAME(comp_accel)(
        PotentialField, AccelerationField[0], AccelerationField[1], AccelerationField[2], &GridRank,
        &DifferenceType, GravitatingMassFieldDimension, GravitatingMassFieldDimension + 1,
        GravitatingMassFieldDimension + 2, GridDimension, GridDimension + 1, GridDimension + 2,
        Offset, Offset + 1, Offset + 2, CellSize, CellSize + 1, CellSize + 2);
  }

  /* Smooth if necessary. */

#define NO_SMOOTH_ACCEL
#ifdef SMOOTH_ACCEL
  Eint nsmooth = enzo::max(level - MaximumGravityRefinementLevel, 0);
  if (nsmooth > 0) {
    nsmooth = enzo::nint(0.5 * enzo::pow(RefineBy, nsmooth - 1));
    FORTRAN_NAME(smooth)(AccelerationField[0], AccelerationField[1], AccelerationField[2],
                         &GridRank, GridDimension, GridDimension + 1, GridDimension + 2, &nsmooth);
  }
#endif /* SMOOTH_ACCEL */

  return SUCCESS;
}
