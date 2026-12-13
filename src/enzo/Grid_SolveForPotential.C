/***********************************************************************
/
/  GRID CLASS (SOLVE POISSON ON POTENTIAL FIELD)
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

#include "preincludes.h"

#include <stdio.h>
#include <math.h>
#include <vector>
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

/* function prototypes */

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
Eint MultigridSolver(Real *RHS, Real *Solution, Eint Rank, Eint TopDims[], Real &norm, Real &mean,
                     Eint start_depth, Real tolerance, Eint max_iter);
Eint MultigridSolverBatch(Eint num_patches, Real *const RHS_in[], Real *const Sol_in[],
                          const Eint TopDims_in[][MAX_DIMENSION], const Real tol_in[],
                          Eint max_iter);
extern "C" void FORTRAN_NAME(smooth2)(Real *source, Real *dest, Eint *ndim, Eint *sdim1,
                                      Eint *sdim2, Eint *sdim3);

#define TOLERANCE 2.0e-6
#define MAX_ITERATION 20

Eint grid::SolveForPotential(Eint level, FLOAT PotentialTime) {
  /* Return if this grid is not on this processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (GravitatingMassField == NULL)  // if this is not set we have nothing to do.
    return SUCCESS;

  LCAPERF_START("grid_SolveForPotential");
  START_GRID_TIMER;

  /* declarations */

  Eint dim, size = 1, i;
  Real tol_dim = TOLERANCE * enzo::pow(0.1, 3 - GridRank);
  //  if (GridRank == 3)
  //    tol_dim = 1.0e-5;

  /* Compute adot/a at time = t+1/2dt (time-centered). */

  if (PotentialTime < 0)
    PotentialTime = Time + 0.5 * dtFixed;
  FLOAT a = 1, dadt;
  if (ComovingCoordinates)
    if (CosmologyComputeExpansionFactor(PotentialTime, &a, &dadt) == FAIL) {
      ENZO_FAIL("Error in CosmologyComputeExpansionFactor.\n");
    }

  /* Compute right hand side. */

  Real InverseVolumeElement = 1;
  for (dim = 0; dim < GridRank; dim++) {
    size *= GravitatingMassFieldDimension[dim];
    InverseVolumeElement *= (GravitatingMassFieldDimension[dim] - 1);
  }
  tol_dim = enzo::max(sqrt(Real(size)) * 1e-6, tol_dim);

  thread_local std::vector<Real> pot_rhs_buf;
  if (pot_rhs_buf.size() < static_cast<std::size_t>(size)) {
    pot_rhs_buf.resize(static_cast<std::size_t>(size));
  }
  Real *rhs = pot_rhs_buf.data();

  Real Constant =
      GravitationalConstant * InverseVolumeElement * enzo::pow(GravitatingMassFieldCellSize, 2) / a;

#define NO_SMOOTH_SOURCE
#ifdef SMOOTH_SOURCE

  FORTRAN_NAME(smooth2)(GravitatingMassField, rhs, &GridRank, GravitatingMassFieldDimension,
                        GravitatingMassFieldDimension + 1, GravitatingMassFieldDimension + 2);
  for (i = 0; i < size; i++)
    rhs[i] *= Constant;

#else /* SMOOTH_SOURCE */

  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && size >= 8192) num_threads(inner_nt) schedule(static)
#endif
  for (i = 0; i < size; i++)
    rhs[i] = GravitatingMassField[i] * Constant;

#endif /* SMOOTH_SOURCE */

  /* Restrict fields to lower resolution if desired. */

  Eint GravitySmooth = enzo::max(level - MaximumGravityRefinementLevel, 0);
  GravitySmooth = 0;

  /* Iterate with multigrid. */

  Real norm = huge_number, mean = norm;
#ifdef UNUSED
  Eint iteration = 0;
#endif /* UNUSED */

  if (MultigridSolver(rhs, PotentialField, GridRank, GravitatingMassFieldDimension, norm, mean,
                      GravitySmooth, tol_dim, MAX_ITERATION) == FAIL) {
    ENZO_FAIL("Error in MultigridDriver.\n");
  }

#ifdef UNUSED
  while (norm / mean > tol_dim) {
    if (MultigridSolver(rhs, PotentialField, GridRank, GravitatingMassFieldDimension, norm, mean,
                        GravitySmooth) == FAIL) {
      ENZO_FAIL("Error in MultigridDriver.\n");
    }
    enzo::print("{} {:g}\n", iteration, norm / mean);
    if (iteration++ > MAX_ITERATION) {
      ENZO_VFAIL("exceeding iteration count ({})\n", iteration)
    }
  }
#endif /* UNUSED */

  /* rhs uses reusable thread_local buffer. */

#define NO_POTENTIALDEBUGOUTPUT
#ifdef POTENTIALDEBUGOUTPUT
  for (Eint i = 0; i < GridDimension[0]; i++) {
    Eint igrid = GRIDINDEX_NOGHOST(i, (GridEndIndex[0] + GridStartIndex[0]) / 2,
                                   (GridEndIndex[0] + GridStartIndex[0]) / 2);
    enzo::print("i: {} \t SolvedSub {:g}\n", i, PotentialField[igrid]);
  }
  Real maxPot = -1e30, minPot = 1e30;
  Real maxGM = -1e30, minGM = 1e30;
  for (Eint i = 0; i < size; i++) {
    maxPot = enzo::max(maxPot, PotentialField[i]);
    minPot = enzo::min(minPot, PotentialField[i]);
    maxGM = enzo::max(maxGM, GravitatingMassField[i]);
    minGM = enzo::min(minGM, GravitatingMassField[i]);
  }
  if (debug1)
    enzo::print("SolvedPotential: Potential minimum: {:g} \t maximum: {:g}\n", minPot, maxPot);
  if (debug1)
    enzo::print("SolvedPotential: GM minimum: {:g} \t maximum: {:g}\n", minGM, maxGM);

#endif

  LCAPERF_STOP("grid_SolveForPotential");
  END_GRID_TIMER(0);
  return SUCCESS;
}

Eint grid::SolveForPotentialBatch(grid *Grids[], Eint NumberOfGrids, Eint level,
                                  FLOAT PotentialTime) {
  static constexpr Eint kMaxBatch = 16;
  if (NumberOfGrids < 2 || NumberOfGrids > kMaxBatch) {
    for (Eint g = 0; g < NumberOfGrids; g++) {
      if (Grids[g]->SolveForPotential(level, PotentialTime) == FAIL)
        return FAIL;
    }
    return SUCCESS;
  }

  Eint nb = 0;
  grid *active_grids[kMaxBatch];
  Eint sizes[kMaxBatch];
  Real constants[kMaxBatch];
  Real tols[kMaxBatch];
  Eint dims[kMaxBatch][MAX_DIMENSION];
  std::size_t total_rhs = 0;

  for (Eint g = 0; g < NumberOfGrids; g++) {
    grid *cur = Grids[g];
    if (MyProcessorNumber != cur->ProcessorNumber || cur->GravitatingMassField == NULL)
      continue;
    if (cur->GridRank != 3) {
      for (Eint gg = 0; gg < NumberOfGrids; gg++)
        if (Grids[gg]->SolveForPotential(level, PotentialTime) == FAIL)
          return FAIL;
      return SUCCESS;
    }
    FLOAT ptime = (PotentialTime < 0) ? (cur->Time + 0.5 * cur->dtFixed) : PotentialTime;
    FLOAT a = 1, dadt;
    if (ComovingCoordinates) {
      if (CosmologyComputeExpansionFactor(ptime, &a, &dadt) == FAIL) {
        ENZO_FAIL("Error in CosmologyComputeExpansionFactor.\n");
      }
    }
    Eint sz = 1;
    Real inv_vol = 1;
    for (Eint d = 0; d < 3; d++) {
      dims[nb][d] = cur->GravitatingMassFieldDimension[d];
      sz *= dims[nb][d];
      inv_vol *= (dims[nb][d] - 1);
    }
    Real tol_dim = enzo::max(sqrt(Real(sz)) * Real(1e-6), Real(TOLERANCE));
    active_grids[nb] = cur;
    sizes[nb] = sz;
    constants[nb] =
        GravitationalConstant * inv_vol * enzo::pow(cur->GravitatingMassFieldCellSize, 2) / a;
    tols[nb] = tol_dim;
    total_rhs += static_cast<std::size_t>(sz);
    nb++;
  }

  if (nb == 0)
    return SUCCESS;
  if (nb == 1)
    return active_grids[0]->SolveForPotential(level, PotentialTime);

  static std::vector<Real> batch_rhs_buf;
  if (batch_rhs_buf.size() < total_rhs)
    batch_rhs_buf.resize(total_rhs);

  Real *rhs_ptrs[kMaxBatch];
  Real *sol_ptrs[kMaxBatch];
  std::size_t off = 0;
  for (Eint b = 0; b < nb; b++) {
    rhs_ptrs[b] = batch_rhs_buf.data() + off;
    sol_ptrs[b] = active_grids[b]->PotentialField;
    off += static_cast<std::size_t>(sizes[b]);
  }

  [[maybe_unused]] const int max_t = enzo_omp::max_threads();
#ifdef _OPENMP
#pragma omp parallel if (max_t > 1 && total_rhs >= 4096)
#endif
  {
    for (Eint b = 0; b < nb; b++) {
      const Real *gmf = active_grids[b]->GravitatingMassField;
      Real *rhs = rhs_ptrs[b];
      const Real c = constants[b];
      const Eint sz = sizes[b];
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
      for (Eint ii = 0; ii < sz; ii++)
        rhs[ii] = gmf[ii] * c;
    }
  }

  if (MultigridSolverBatch(nb, rhs_ptrs, sol_ptrs, dims, tols, MAX_ITERATION) == FAIL) {
    ENZO_FAIL("Error in MultigridSolverBatch.\n");
  }
  return SUCCESS;
}
