/***********************************************************************
/
/  GRID CLASS (DEPOSIT POSITIONS ONTO THE GRAVITATING MASS FIELD)
/
/  written by: Greg Bryan
/  date:       March, 1995
/  modified1:
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#ifdef _OPENMP
#include <omp.h>
#endif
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
#include "EnzoCICPrimitives.h"

/*
 * Purpose:
 *   Deposits an arbitrary particle Position/Mass array onto one of this grid's
 *   3D mass or flagging fields (GRAVITATING_MASS_FIELD,
 *   GRAVITATING_MASS_FIELD_PARTICLES, MASS_FLAGGING_FIELD, or
 *   PARTICLE_MASS_FLAGGING_FIELD).
 *
 * Physics & Discretization:
 *   Selects standard 3D Cloud-In-Cell (enzo::cic::deposit_positions_nd with
 *   CloudSize = CellSize) when DepositPositionsParticleSmoothRadius < CellSize,
 *   or large-sphere smoothed deposition (enzo::cic::smooth_deposit_3d)
 *   otherwise. Uses code length and mass/density units matching DepositField.
 *
 * Algorithm Steps:
 *   Step 1: Stage gravitating slabs on host and bind target field geometry.
 *   Step 2: Run lock-free thread-private OpenMP CIC or serial CIC when unsmoothed.
 *   Step 3: Fall back to smooth_deposit_3d when smooth radius >= CellSize.
 *
 * Residency & Invariants:
 *   Stages kGravMass and kGravMassParticles read-write on host when local and
 *   enforces GridRank == 3. For Number >= 8192 and dsize <= 262144 with
 *   inner_nt > 1, deposits lock-free into thread_local dp_cic_all_buf slices
 *   before barrier-synchronized static reduction for deterministic sums.
 */
int grid::DepositPositions(FLOAT *Position[], Real *Mass, int Number, int DepositField) {
  // Step 1: Stage gravitating mass slabs on host and resolve DepositField bounds.
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kGravMass | enzo::target::kGravMassParticles,
                        enzo::target::AccessMode::kReadWrite);
  }
  if (Number == 0)
    return SUCCESS;

  /* DepositField specifies where the particles should go.  Set LeftEdge,
     Dimension, CellSize, DepositFieldPointer according to it. */

  Real *DepositFieldPointer, CellSize;
  FLOAT LeftEdge[MAX_DIMENSION];
  int dim, Dimension[MAX_DIMENSION];

  /* 1) GravitatingMassField. */

  if (DepositField == GRAVITATING_MASS_FIELD) {
    DepositFieldPointer = GravitatingMassField;
    CellSize = Real(GravitatingMassFieldCellSize);
    for (dim = 0; dim < GridRank; dim++) {
      LeftEdge[dim] = GravitatingMassFieldLeftEdge[dim];
      Dimension[dim] = GravitatingMassFieldDimension[dim];
    }
  }

  /* 2) GravitatingMassFieldParticles. */

  else if (DepositField == GRAVITATING_MASS_FIELD_PARTICLES) {
    DepositFieldPointer = GravitatingMassFieldParticles;
    CellSize = Real(GravitatingMassFieldParticlesCellSize);
    for (dim = 0; dim < GridRank; dim++) {
      LeftEdge[dim] = GravitatingMassFieldParticlesLeftEdge[dim];
      Dimension[dim] = GravitatingMassFieldParticlesDimension[dim];
    }
  }

  /* 3) MassFlaggingField */

  else if (DepositField == MASS_FLAGGING_FIELD) {
    DepositFieldPointer = MassFlaggingField;
    CellSize = Real(CellWidth[0][0]);
    for (dim = 0; dim < GridRank; dim++) {
      LeftEdge[dim] = CellLeftEdge[dim][0];
      Dimension[dim] = GridDimension[dim];
    }
  }

  /* 4) ParticleMassFlaggingField */

  else if (DepositField == PARTICLE_MASS_FLAGGING_FIELD) {
    DepositFieldPointer = ParticleMassFlaggingField;
    CellSize = Real(CellWidth[0][0]);
    for (dim = 0; dim < GridRank; dim++) {
      LeftEdge[dim] = CellLeftEdge[dim][0];
      Dimension[dim] = GridDimension[dim];
    }
  }

  /* 5) error */

  else {
    ENZO_VFAIL("DepositField = {} not recognized.\n", DepositField)
  }

  /* Error check. */

  if (DepositFieldPointer == NULL) {
    ENZO_VFAIL("DepositFieldPointer ({}) is NULL, Number = {}.\n", DepositField, Number)
  }

  if (GridRank != 3) {
    ENZO_FAIL("New gravity module currently supports only 3d.\n");
  }

  if (DepositPositionsParticleSmoothRadius < CellSize)

  {
    /* Step 2: Deposit to field using CIC (parallel thread-private on large counts). */

    //  fprintf(stderr, "------DP Call Fortran cic_deposit with CellSize = %" GSYM"\n", CellSize);
    Real CloudSize = CellSize;  // we assume deposit is only on self
    [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
    const std::size_t dsize = static_cast<std::size_t>(Dimension[0]) *
                              static_cast<std::size_t>(Dimension[1]) *
                              static_cast<std::size_t>(Dimension[2]);
    if (inner_nt > 1 && Number >= 8192 && dsize <= 262144) {
      // Allocate/reuse thread_local per-thread CIC grid slab to avoid atomics.
      thread_local std::vector<Real> dp_cic_all_buf;
      const std::size_t total_cic = static_cast<std::size_t>(inner_nt) * dsize;
      if (dp_cic_all_buf.size() < total_cic)
        dp_cic_all_buf.resize(total_cic);
      Real *const dp_cic_base = dp_cic_all_buf.data();
      std::vector<Real *> thread_bufs(static_cast<std::size_t>(inner_nt), NULL);
#ifdef _OPENMP
#pragma omp parallel num_threads(inner_nt)
#endif
      {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
        const int nt = omp_get_num_threads();
#else
        const int tid = 0;
        const int nt = 1;
#endif
        // Zero this thread's private slab and deposit its contiguous particle chunk.
        Real *lbuf = dp_cic_base + static_cast<std::size_t>(tid) * dsize;
        for (std::size_t ci = 0; ci < dsize; ci++)
          lbuf[ci] = 0.0;
        thread_bufs[static_cast<std::size_t>(tid)] = lbuf;

        const int chunk = (Number + nt - 1) / nt;
        const int p0 = tid * chunk;
        const int p1 = enzo::min(Number, p0 + chunk);
        int cnt = p1 - p0;
        if (cnt > 0) {
          const FLOAT *pos_ptrs[3] = {Position[0] + p0, Position[1] + p0, Position[2] + p0};
          enzo::cic::deposit_positions_nd(pos_ptrs, GridRank, cnt, Mass + p0, lbuf, LeftEdge,
                                          Dimension, static_cast<FLOAT>(CellSize),
                                          static_cast<FLOAT>(CloudSize));
        }
        // Barrier-synchronized static reduction preserves deterministic sum order.
#ifdef _OPENMP
#pragma omp barrier
#pragma omp for schedule(static)
#endif
        for (std::size_t ci = 0; ci < dsize; ci++) {
          Real acc = DepositFieldPointer[ci];
          for (int t = 0; t < nt; t++)
            acc += thread_bufs[static_cast<std::size_t>(t)][ci];
          DepositFieldPointer[ci] = acc;
        }
      }
    } else {
      const FLOAT *pos_ptrs[3] = {Position[0], Position[1], Position[2]};
      enzo::cic::deposit_positions_nd(pos_ptrs, GridRank, Number, Mass, DepositFieldPointer,
                                      LeftEdge, Dimension, static_cast<FLOAT>(CellSize),
                                      static_cast<FLOAT>(CloudSize));
    }
  } else {
    /* Step 3: Deposit to field using large-spherical CIC, with radius of
       DepositPositionsParticleSmoothRadius */
    const FLOAT *pos_ptrs[3] = {Position[0], Position[1], Position[2]};
    enzo::cic::smooth_deposit_3d(pos_ptrs, GridRank, Number, Mass, DepositFieldPointer, LeftEdge,
                                 Dimension, static_cast<FLOAT>(CellSize),
                                 DepositPositionsParticleSmoothRadius);
  }

  return SUCCESS;
}
