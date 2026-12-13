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
