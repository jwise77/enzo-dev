/***********************************************************************
/
/  GRID CLASS (Compute and apply cosmic ray streaming)
/
/  written by:  Iryna Butsky 
/  date:        August 2017
/
/  PURPOSE:  Calculates and explicit cosmic ray streaming
/  
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <math.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "fortran.def"
#include "phys_constants.h"
#include "CosmologyParameters.h"
#include "EnzoScratchPool.h"

// Evolves the cosmic-ray energy density field (CR) over dtFixed via explicit cosmic-ray
// streaming along magnetic field lines at the Alfven speed v_A = B / sqrt(rho) using
// tanh-regularized face fluxes F_c = CRgamma * E_CR * |v_A| * tanh(stab * grad E_CR / E_CR)
// scaled by CRStreamVelocityFactor, flooring negative/NaN cells to CRdensFloor. Requires
// host kBaryons RW residency, MHD fields B1..B3, and one ghost layer via ScratchScope.
int grid::ComputeCRStreaming() {
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  // Some locals
  int idx, i, j, k;
  Real *cr, *Bx, *By, *Bz, rho, inv_sqrt_rho;
  Real dCRdt, dCRdx, dCRdy, dCRdz, va_x, va_y, va_z, ecr;

  Real dx[MAX_DIMENSION] = {Real(CellWidth[0][0]),
                            (GridRank > 1) ? Real(CellWidth[1][0]) : Real(1.0),
                            (GridRank > 2) ? Real(CellWidth[2][0]) : Real(1.0)};

  enzo::ctx::PhysicsContextOptions opts;
  opts.include_hydro = true;
  opts.include_mhd = true;
  opts.require_phi_for_mhd_rk = true;
  opts.include_cr = true;
  opts.include_units = true;
  const auto ctx = this->BuildPhysicsContext(opts);
  const int size = ctx.size;
  const int DensNum = ctx.hydro.Dens;
  const int CRNum = ctx.hydro.CR;
  if (ctx.mhd.B1 < 0 || ctx.mhd.B2 < 0 || ctx.mhd.B3 < 0) {
    ENZO_FAIL("ComputeCRStreaming requires MHD magnetic fields.");
  }

  enzo::ScratchScope scratch;
  const std::size_t n_cells = static_cast<std::size_t>(size);
  Real *Fcx = scratch.alloc<Real>(n_cells);
  Real *Fcy = scratch.alloc<Real>(n_cells);
  Real *Fcz = scratch.alloc<Real>(n_cells);

  cr = BaryonField[CRNum];
  Bx = BaryonField[ctx.mhd.B1];
  By = BaryonField[ctx.mhd.B2];
  Bz = BaryonField[ctx.mhd.B3];
  const Real stab_x = CRStreamStabilityFactor * dx[0];
  const Real stab_y = CRStreamStabilityFactor * dx[1];
  const Real stab_z = CRStreamStabilityFactor * dx[2];

  int GridStart[] = {0, 0, 0}, GridEnd[] = {0, 0, 0};
  /* Set up start and end indexes to cover all of grid except outermost cells. */
  for (int dim = 0; dim < GridRank; dim++) {
    GridStart[dim] = GridStartIndex[dim] - 1;
    GridEnd[dim] = GridEndIndex[dim] + 1;
  }

  /* Compute CR fluxes at each cell face. */
  for (k = GridStart[2]; k <= GridEnd[2]; k++)
    for (j = GridStart[1]; j <= GridEnd[1]; j++)
      for (i = GridStart[0]; i <= GridEnd[0]; i++) {
        idx = ELT(i, j, k);

        rho = BaryonField[DensNum][idx];
        dCRdx = (cr[idx] - cr[ELT(i - 1, j, k)]) / dx[0];
        dCRdy = (GridRank > 1) ? ((cr[idx] - cr[ELT(i, j - 1, k)]) / dx[1]) : Real(0.0);
        dCRdz = (GridRank > 2) ? ((cr[idx] - cr[ELT(i, j, k - 1)]) / dx[2]) : Real(0.0);

        // CRs stream with a velocity proportional to the Alfven velocity
        inv_sqrt_rho = (rho > tiny_number) ? (Real(1.0) / sqrt(rho)) : Real(0.0);
        va_x = Bx[idx] * inv_sqrt_rho;
        va_y = By[idx] * inv_sqrt_rho;
        va_z = Bz[idx] * inv_sqrt_rho;

        ecr = (cr[idx] == 0) ? 1.0 : cr[idx];
        // Calculate CR flux
        Fcx[idx] = CRgamma * cr[idx] * fabs(va_x) * tanh(stab_x * dCRdx / ecr);
        if (GridRank > 1)
          Fcy[idx] = CRgamma * cr[idx] * fabs(va_y) * tanh(stab_y * dCRdy / ecr);
        if (GridRank > 2)
          Fcz[idx] = CRgamma * cr[idx] * fabs(va_z) * tanh(stab_z * dCRdz / ecr);
      }  // end triple for

  /* Trim GridStart and GridEnd so that central differences only read
     faces computed on both sides and only update active cells. */

  for (int dim = 0; dim < GridRank; dim++) {
    GridStart[dim]++;
    GridEnd[dim]--;
  }

  for (k = GridStart[2]; k <= GridEnd[2]; k++)
    for (j = GridStart[1]; j <= GridEnd[1]; j++)
      for (i = GridStart[0]; i <= GridEnd[0]; i++) {
        idx = ELT(i, j, k);

        dCRdt = 0.5 * (Fcx[ELT(i + 1, j, k)] - Fcx[ELT(i - 1, j, k)]) / dx[0];
        if (GridRank > 1)
          dCRdt += 0.5 * (Fcy[ELT(i, j + 1, k)] - Fcy[ELT(i, j - 1, k)]) / dx[1];
        if (GridRank > 2)
          dCRdt += 0.5 * (Fcz[ELT(i, j, k + 1)] - Fcz[ELT(i, j, k - 1)]) / dx[2];

        BaryonField[CRNum][idx] += CRStreamVelocityFactor * dCRdt * dtFixed;

        if ((cr[idx] < 0) || isnan(cr[idx])) {
          enzo::print(
              "CR = {:e} < 0 (after stream), i,j,k = ({}, {}, {}), grid lims = ({}, {}, {}), ({}, "
              "{}, {})\n",
              cr[idx], i, j, k, GridStart[0], GridStart[1], GridStart[2], GridEnd[0], GridEnd[1],
              GridEnd[2]);
          cr[idx] = CRdensFloor;
        }
      }  // triple for loop

  if (ProblemType == 251) {
    for (k = GridStart[2]; k <= GridEnd[2]; k++)
      for (j = GridStart[1]; j <= GridEnd[1]; j++)
        for (i = 0; i <= GridStartIndex[0]; i++) {
          idx = ELT(i, j, k);
          BaryonField[CRNum][idx] = 3.0;
        }
  }

  return SUCCESS;
}
