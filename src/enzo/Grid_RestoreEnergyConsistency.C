/***********************************************************************
/
/  GRID CLASS (RESTORE CONSISTENCY BETWEEN TOTAL AND INTERNAL ENERGY)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1: Tom Abel 2010 Added MHD
/
/  PURPOSE:
/    If using the dual energy formalism, this routine will restore
/     consistency between the total and internal (gas) energy fields.
/     This is done to either the entire field or just the boundary zones.
/     This can result in the supression of small shocks, so the routine
/     should be used with caution (i.e. just after interpolation which
/     generates errors of order a few percent anyway).
/
/
/  RETURNS: FAIL or SUCCESS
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
#include "EnzoEOS.h"

Eint grid::RestoreEnergyConsistency(Eint Region) {
  if (Region != ENTIRE_REGION && Region != ONLY_BOUNDARY) {
    ENZO_VFAIL("Region type {} unknown.\n", Region)
  }

  /* If there is no work, we're done. */

  if (NumberOfBaryonFields <= 0 || DualEnergyFormalism == 0 || enzo::eos::is_zeus_hydro())
    return SUCCESS;

  /* Find fields: density, total energy, velocity1-3, magnetic fields. */
  Eint DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
  Eint B1Num = 0, B2Num = 0, B3Num = 0;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    enzo::print(stderr, "\n");
    ENZO_FAIL("Error in grid->IdentifyPhysicalQuantities.");
  }

  const bool use_gpu = enzo::target::gpu_active();
  Real *slab = nullptr;
  Eint field_stride = 0;
  if (use_gpu) {
    this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    slab = this->GetDeviceBaryonSlab();
    field_stride = this->GetBaryonFieldStride();
  } else {
    slab = this->GetBaryonSlabHost();
    field_stride = this->GetBaryonFieldStride();
  }

  const Eint d0 = GridDimension[0];
  const Eint d1 = GridDimension[1];
  const Eint d2 = GridDimension[2];
  const Eint s0 = GridStartIndex[0];
  const Eint s1 = GridStartIndex[1];
  const Eint s2 = GridStartIndex[2];
  const Eint e0 = GridEndIndex[0];
  const Eint e1 = GridEndIndex[1];
  const Eint e2 = GridEndIndex[2];
  const Eint rank = GridRank;
  const bool is_mhd = enzo::eos::is_mhd_active();
  const Eint total = d0 * d1 * d2;

  if (slab != nullptr && field_stride > 0) {
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = use_gpu;
    const Real *rho_p = slab + static_cast<std::size_t>(DensNum) * field_stride;
    const Real *ge_p = slab + static_cast<std::size_t>(GENum) * field_stride;
    const Real *v1_p = slab + static_cast<std::size_t>(Vel1Num) * field_stride;
    const Real *v2_p =
        (rank > 1) ? (slab + static_cast<std::size_t>(Vel2Num) * field_stride) : v1_p;
    const Real *v3_p =
        (rank > 2) ? (slab + static_cast<std::size_t>(Vel3Num) * field_stride) : v1_p;
    const Real *b1_p = is_mhd ? (slab + static_cast<std::size_t>(B1Num) * field_stride) : v1_p;
    const Real *b2_p = is_mhd ? (slab + static_cast<std::size_t>(B2Num) * field_stride) : v1_p;
    const Real *b3_p = is_mhd ? (slab + static_cast<std::size_t>(B3Num) * field_stride) : v1_p;
    Real *te_p = slab + static_cast<std::size_t>(TENum) * field_stride;

    const bool boundary_only = (Region == ONLY_BOUNDARY);
    const Eint plane = d0 * d1;
    enzo::exec::parallel_for_1d(total, pol, [=](Eint n) {
      if (boundary_only) {
        const Eint k = n / plane;
        const Eint rem = n - k * plane;
        const Eint j = rem / d0;
        const Eint i = rem - j * d0;
        if (i >= s0 && i <= e0 && j >= s1 && j <= e1 && k >= s2 && k <= e2)
          return;
      }
      const Real vx = v1_p[n];
      const Real vy = (rank > 1) ? v2_p[n] : Real(0.0);
      const Real vz = (rank > 2) ? v3_p[n] : Real(0.0);
      const Real bx = is_mhd ? b1_p[n] : Real(0.0);
      const Real by = is_mhd ? b2_p[n] : Real(0.0);
      const Real bz = is_mhd ? b3_p[n] : Real(0.0);
      te_p[n] = enzo::eos::compose_total_energy(ge_p[n], rho_p[n], vx, vy, vz, bx, by, bz, is_mhd);
    });
    return SUCCESS;
  }

  /* Fallback for non-slab legacy host grids */
  auto restore_cell = [&](Eint idx) {
    const Real vx = BaryonField[Vel1Num][idx];
    const Real vy = (MaxVelocityIndex > 1) ? BaryonField[Vel2Num][idx] : Real(0);
    const Real vz = (MaxVelocityIndex > 2) ? BaryonField[Vel3Num][idx] : Real(0);
    const Real bx = is_mhd ? BaryonField[B1Num][idx] : Real(0);
    const Real by = is_mhd ? BaryonField[B2Num][idx] : Real(0);
    const Real bz = is_mhd ? BaryonField[B3Num][idx] : Real(0);
    BaryonField[TENum][idx] = enzo::eos::compose_total_energy(
        BaryonField[GENum][idx], BaryonField[DensNum][idx], vx, vy, vz, bx, by, bz, is_mhd);
  };

  if (Region == ENTIRE_REGION) {
    for (Eint idx = 0; idx < total; idx++) {
      restore_cell(idx);
    }
  } else if (Region == ONLY_BOUNDARY) {
    for (Eint kk = 0; kk < d2; kk++)
      for (Eint jj = 0; jj < d1; jj++)
        for (Eint ii = 0; ii < d0; ii++)
          if (ii < s0 || ii > e0 || jj < s1 || jj > e1 || kk < s2 || kk > e2) {
            restore_cell(kk * d0 * d1 + jj * d0 + ii);
          }
  }

  return SUCCESS;
}
