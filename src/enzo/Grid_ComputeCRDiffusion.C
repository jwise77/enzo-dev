/***********************************************************************
/
/  GRID CLASS (Compute and apply cosmic ray diffusion)
/
/  written by:  Munier A. Salem
/  date:        January, 2011
/
/  PURPOSE:  Calculates and applies cosmic ray diffusion 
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

// Evolves the cosmic-ray energy density field (CR) over dtFixed via explicit
// subcycled isotropic diffusion dE_CR/dt = div(kappa * grad E_CR) in code units,
// converting CGS CRkappa to code units (0 when CRDiffusion <= 0) and limiting subcycles
// by CRCourantSafetyNumber * dt_diff from ComputeCRDiffusionTimeStep. Requires host
// kBaryons RW residency and one ghost layer; allocates workspace via ScratchScope.
int grid::ComputeCRDiffusion() {
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  // Some locals
  int idx, i, j, k, Nsub = 0;
  Real *cr = NULL, crOld = 0.0;
  Real dtSubcycle, dtSoFar;

  Real dx[MAX_DIMENSION] = {Real(CellWidth[0][0]),
                            (GridRank > 1) ? Real(CellWidth[1][0]) : Real(1.0),
                            (GridRank > 2) ? Real(CellWidth[2][0]) : Real(1.0)};

  const auto ctx =
      this->BuildPhysicsContext(enzo::ctx::PhysicsContextOptions::Hydro(false, true, true));
  const int size = ctx.size;
  const int CRNum = ctx.hydro.CR;

  enzo::ScratchScope scratch;
  const std::size_t n_cells = static_cast<std::size_t>(size);
  Real *dCRdt = scratch.alloc<Real>(n_cells);
  Real *kdCRdx = scratch.alloc<Real>(n_cells);
  Real *kdCRdy = scratch.alloc<Real>(n_cells);
  Real *kdCRdz = scratch.alloc<Real>(n_cells);

  cr = BaryonField[CRNum];

  double units =
      ((double)ctx.units.LengthUnits) * ctx.units.LengthUnits / ((double)ctx.units.TimeUnits);
  const Real kappa = (CRDiffusion > 0) ? static_cast<Real>(CRkappa / units) : Real(0.0);

  // Sub-cycle, computing and applying diffusion

  // dtSubcycle = timestep of this subcycle
  // dtSoFar = overall timestep taken
  // dtFixed = fixed timestep for the entire level.

  dtSoFar = 0.0;

  Nsub = 0;  // number of subcycles

  while (dtSoFar < dtFixed) {
    // compute this subcycle timestep

    if (this->ComputeCRDiffusionTimeStep(dtSubcycle) == FAIL) {
      ENZO_FAIL("Error in ComputeConductionTimeStep.");
    }
    dtSubcycle *= CRCourantSafetyNumber;  // for stability

    // make sure we don't extend past dtFixed

    dtSubcycle = enzo::min(dtSubcycle, dtFixed - dtSoFar);

    // compute dCR/dt for each cell.

    int GridStart[] = {0, 0, 0}, GridEnd[] = {0, 0, 0};

    /* Set up start and end indexes to cover all of grid except outermost cells. */

    for (int dim = 0; dim < GridRank; dim++) {
      GridStart[dim] = 1;
      GridEnd[dim] = GridDimension[dim] - 1;
    }

    /* Compute CR fluxes at each cell face. */

    for (k = GridStart[2]; k <= GridEnd[2]; k++)
      for (j = GridStart[1]; j <= GridEnd[1]; j++)
        for (i = GridStart[0]; i <= GridEnd[0]; i++) {
          idx = ELT(i, j, k);

          kdCRdx[idx] = kappa * (cr[idx] - cr[ELT(i - 1, j, k)]) / dx[0];
          if (GridRank > 1)
            kdCRdy[idx] = kappa * (cr[idx] - cr[ELT(i, j - 1, k)]) / dx[1];
          if (GridRank > 2)
            kdCRdz[idx] = kappa * (cr[idx] - cr[ELT(i, j, k - 1)]) / dx[2];
        }  // end triple for

    /* Trim GridEnd so that we don't apply fluxes to cells that don't have
       them computed on both faces. */

    for (int dim = 0; dim < GridRank; dim++) {
      GridEnd[dim]--;
    }

    /* Loop over all all cells and compute cell updats (flux differences) */

    for (k = GridStart[2]; k <= GridEnd[2]; k++)
      for (j = GridStart[1]; j <= GridEnd[1]; j++)
        for (i = GridStart[0]; i <= GridEnd[0]; i++) {
          idx = ELT(i, j, k);

          dCRdt[idx] = (kdCRdx[ELT(i + 1, j, k)] - kdCRdx[idx]) / dx[0];
          if (GridRank > 1)
            dCRdt[idx] += (kdCRdy[ELT(i, j + 1, k)] - kdCRdy[idx]) / dx[1];
          if (GridRank > 2)
            dCRdt[idx] += (kdCRdz[ELT(i, j, k + 1)] - kdCRdz[idx]) / dx[2];
        }  // end triple for

    // And then update the current CR baryon field (Could be combined with step above)

    for (k = GridStart[2]; k <= GridEnd[2]; k++)
      for (j = GridStart[1]; j <= GridEnd[1]; j++)
        for (i = GridStart[0]; i <= GridEnd[0]; i++) {
          idx = ELT(i, j, k);
          crOld = cr[idx];
          cr[idx] += dCRdt[idx] * dtSubcycle;
          if (cr[idx] < 0.0) {
            enzo::print("Negative CR (after diff) i,j,k = {}, {}, {}\n", i, j, k);
            enzo::print("\t\t>> Old CR: {:e}\n", crOld);
          }  // end err if
        }  // triple for loop

    // increment timestep
    dtSoFar += dtSubcycle;
    Nsub++;

  }  // while(dtSoFar < dtFixed)

  if (debug)
    enzo::print("Grid::ComputeCRDiffusion:  Nsubcycles = {}, kappa = {:e}, dx={:e}\n", Nsub, kappa,
                dx[0]);

  return SUCCESS;
}
