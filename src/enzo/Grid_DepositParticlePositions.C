/***********************************************************************
/
/  GRID CLASS (DEPOSIT PARTICLE POSITIONS ONTO THE SPECIFIED FIELD)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:
/
/  PURPOSE:
/     This routine deposits the particle living in this grid into either
/       the GravitatingMassField or the GravitatingMassFieldParticles of
/       the TargetGrid, depending on the value of DepositField.
/     It also moves the particles in this grid so they are at the correct
/       time and adjusts their 'mass' to be appropriate for TargetGrid
/       (since particle 'mass' changed from level to level).
/
/  NOTE:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <math.h>
#include <cstdint>
#include <cstring>
#include <map>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoCICPrimitives.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoGravXrank.h"
#include "EnzoLevelPipeline.h"
#include "EnzoOpenMP.h"
#include "EnzoParticleSlabLayout.h"
#include "EnzoTarget.h"
#include "mpi/EnzoMpi.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "StarTypeDescriptors.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "ActiveParticle.h"
#include "communication.h"
#include "mpi/EnzoMpiExchange.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "particles/RankParticleKernels.h"
#include "particles/RankStarChemicalTable.h"
#include "star/PopIIINSMPhysics.h"

/* function prototypes */

int CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);

#ifdef USE_MPI
#endif /* USE_MPI */
double ReturnWallTime(void);

/* This controls the maximum particle mass which will be deposited in
   the MASS_FLAGGING_FIELD.  Only set in Grid_SetFlaggingField. */

Real DepositParticleMaximumParticleMass = 0;
#ifdef _OPENMP
#pragma omp threadprivate(DepositParticleMaximumParticleMass)
#endif

#ifdef USE_MPI
namespace {
// Out-of-line helper so Clang 19 OpenMP offload keeps GPU lambda ordinals
// stable inside grid::DepositParticlePositions (avoids dropped target kernels).
void post_deposit_particles_receive(MPI_Request req, Real *buf, grid *self, grid *target_grid,
                                    FLOAT deposit_time, int deposit_field) {
  enzo::mpi::post_grid_receive(
      req, enzo::mpi::SendRecvSlab::from_typed(buf), self, target_grid, 3,
      /*parallel_safe=*/true,
      [self, target_grid, deposit_time, deposit_field](fluxes **[], int[], TopGridData *) -> int {
        return self->DepositParticlePositions(target_grid, deposit_time, deposit_field);
      });
}
}  // namespace
#endif /* USE_MPI */

// Purpose: Deposits regular and active particle masses living on this grid into
// TargetGrid's GravitatingMassField, GravitatingMassFieldParticles, or MassFlaggingField,
// evaluated at DepositTime (drifting positions temporarily by TimeDifference / a when
// nonzero and rescaling particle mass across refinement levels).
//
// Discretization & Execution Paths:
//   - Comoving drift evaluates expansion factor a(Time + 0.5 * |TimeDifference|).
//   - Cross-level mass scaling multiplies by prod_d RefinementFactors[d]; self-deposits
//     into MASS_FLAGGING_FIELD multiply by cell volume.
//   - Selects GPU CIC (deposit_particle_nd<true>), zero-mutation OpenMP CIC (cache-line
//     aligned per-thread buffers when dsize <= 262144 and N >= 4096), or host fallback.
//
// Algorithm Steps:
//   Step 1: Reject retired blocking cross-rank sends and exit if grid has no particles.
//   Step 2: Select and lazily initialize target field geometry (CellSize, CloudSize).
//   Step 3: Allocate padded bounding-box staging buffer for cross-rank deposits.
//   Step 4: Compute MassFactor, smoothing flag, drift interval, and fast-path selector.
//   Step 5: Execute GPU CIC path directly on device or into a temporary device slab.
//   Step 6: Execute fused zero-mutation OpenMP CIC with thread-local scratch reduction.
//   Step 7: Execute host fallback (smoothing, sink separation, NGP/CIC, active stars).
//   Step 8: Send/post-receive cross-rank buffer and accumulate onto TargetGrid field.
//   Step 9: Restore particle positions when mutated by UpdateParticlePosition.
//
// MPI / OpenMP / GPU Residency Invariants:
//   - Cross-rank transfers require COMMUNICATION_POST_RECEIVE / COMMUNICATION_SEND.
//   - GPU fast path reads kParticles read-only and never mutates ParticlePosition.
//   - Fused OpenMP CIC avoids lock contention by reducing thread-local buffers statically.
int grid::DepositParticlePositions(grid *TargetGrid, FLOAT DepositTime, int DepositField) {
  // Step 1: Retire blocking cross-rank send/receive and skip grids with no particles.
  if (ProcessorNumber != TargetGrid->ProcessorNumber && NumberOfProcessors > 1 &&
      CommunicationDirection == COMMUNICATION_SEND_RECEIVE) {
    ENZO_VFAIL(
        "grid::DepositParticlePositions (P{} -> P{}): cross-rank blocking "
        "COMMUNICATION_SEND_RECEIVE is retired; use COMMUNICATION_POST_RECEIVE + "
        "COMMUNICATION_SEND + CommunicationReceiveHandler().\n",
        ProcessorNumber, TargetGrid->ProcessorNumber);
  }

  /* Return if this doesn't concern us. */

  if (TargetGrid->CommunicationMethodShouldExit(this) ||
      (NumberOfParticles == 0 && NumberOfActiveParticles == 0))
    return SUCCESS;

  // fprintf(stderr, "----DPP: MyPN = %d, PN = %d, TGPN = %d, DIR (R=1,S=2) = %d, NP = %d\n",
  //         MyProcessorNumber, ProcessorNumber, TargetGrid->ProcessorNumber,
  //         CommunicationDirection, NumberOfParticles);

  /* Declarations. */

  int dim, i, j, k, index1, index2;
#ifdef USE_MPI
  int size = 0;
#endif /* USE_MPI */
  int Dimension[] = {1, 1, 1};
  int OriginalDimension[] = {1, 1, 1};
  std::int64_t Offset[] = {0, 0, 0};
  Real MassFactor = 1.0, *ParticleMassPointer = NULL;
  FLOAT CellSize, CloudSize;
  Real *ParticleMassPointerSink = NULL;
  Real TimeDifference = 0;
  bool did_mutate_positions = false;
  thread_local std::vector<Real> dpp_mass_vec;
  FLOAT LeftEdge[MAX_DIMENSION], OriginalLeftEdge[MAX_DIMENSION];
  Real *DepositFieldPointer = NULL, *OriginalDepositFieldPointer = NULL;

  // Step 2: Resolve target field pointer, cell width, cloud width, and grid origin.
  /* 1) GravitatingMassField. */

  if (DepositField == GRAVITATING_MASS_FIELD) {
    if (TargetGrid->GravitatingMassFieldCellSize <= 0)
      TargetGrid->InitializeGravitatingMassField(RefineBy);
    DepositFieldPointer = TargetGrid->GravitatingMassField;
    CellSize = TargetGrid->GravitatingMassFieldCellSize;
    CloudSize = CellWidth[0][0];
    for (dim = 0; dim < GridRank; dim++) {
      LeftEdge[dim] = TargetGrid->GravitatingMassFieldLeftEdge[dim];
      Dimension[dim] = TargetGrid->GravitatingMassFieldDimension[dim];
    }
  }

  /* 2) GravitatingMassFieldParticles. */

  else if (DepositField == GRAVITATING_MASS_FIELD_PARTICLES) {
    if (TargetGrid->GravitatingMassFieldParticlesCellSize <= 0)
      TargetGrid->InitializeGravitatingMassFieldParticles(RefineBy);
    DepositFieldPointer = TargetGrid->GravitatingMassFieldParticles;
    CellSize = TargetGrid->CellWidth[0][0];
    CloudSize = CellWidth[0][0];
    for (dim = 0; dim < GridRank; dim++) {
      LeftEdge[dim] = TargetGrid->GravitatingMassFieldParticlesLeftEdge[dim];
      Dimension[dim] = TargetGrid->GravitatingMassFieldParticlesDimension[dim];
    }
  }

  /* 3) MassFlaggingField */

  else if (DepositField == MASS_FLAGGING_FIELD) {
    DepositFieldPointer = TargetGrid->MassFlaggingField;
    CellSize = TargetGrid->CellWidth[0][0];
    CloudSize = CellWidth[0][0];
    for (dim = 0; dim < GridRank; dim++) {
      LeftEdge[dim] = TargetGrid->CellLeftEdge[dim][0];
      Dimension[dim] = TargetGrid->GridDimension[dim];
    }
  }

  /* 4) ParticleMassFlaggingField */

  //  else if (DepositField == PARTICLE_MASS_FLAGGING_FIELD) {
  //    DepositFieldPointer = TargetGrid->ParticleMassFlaggingField;
  //    CellSize            = float(TargetGrid->CellWidth[0][0]);
  //    for (dim = 0; dim < GridRank; dim++) {
  //      LeftEdge[dim]  = TargetGrid->CellLeftEdge[dim][0];
  //      Dimension[dim] = TargetGrid->GridDimension[dim];
  //    }
  //  }

  /* 5) error */

  else {
    ENZO_VFAIL("DepositField = {} not recognized.\n", DepositField)
  }

  // Step 3: For cross-rank targets, shrink staging box to source grid bounds + 2 cells.
  /* If on different processors, generate a temporary field to hold
     the density. */

  if (ProcessorNumber != TargetGrid->ProcessorNumber) {
    /* If this is the target grid processor, then record the orginal
       field characteristics so we can add it in when the data arrives. */

    for (dim = 0; dim < GridRank; dim++) {
      OriginalLeftEdge[dim] = LeftEdge[dim];
      OriginalDimension[dim] = Dimension[dim];
    }
    OriginalDepositFieldPointer = DepositFieldPointer;

    /* Resize the deposit region so it is just big enough to contain the
       grid where the particles reside. */

#ifdef USE_MPI
    size = 1;
#endif /* USE_MPI */
    for (dim = 0; dim < GridRank; dim++) {
      LeftEdge[dim] = (std::int64_t((FLOAT)GridLeftEdge[dim] / CellSize) - 2) * CellSize;
      Offset[dim] = enzo::nint<std::int64_t>((LeftEdge[dim] - OriginalLeftEdge[dim]) / CellSize);
      if (Offset[dim] < 0) {
        enzo::print(stderr, "P({})(1): dx={}/{} = {}\n", MyProcessorNumber,
                    enzo::full_prec(CellSize), enzo::full_prec(CellWidth[0][0]),
                    enzo::full_prec(CellSize / CellWidth[0][0]));
        enzo::print(stderr, "P({})(2): {} {} {}\n", MyProcessorNumber,
                    enzo::full_prec(OriginalLeftEdge[0]), enzo::full_prec(OriginalLeftEdge[1]),
                    enzo::full_prec(OriginalLeftEdge[2]));
        enzo::print(stderr, "P({})(3): {} {} {}\n", MyProcessorNumber,
                    enzo::full_prec(GridLeftEdge[0]), enzo::full_prec(GridLeftEdge[1]),
                    enzo::full_prec(GridLeftEdge[2]));
        enzo::print(stderr, "P({})(4): {} {} {}\n", MyProcessorNumber,
                    enzo::full_prec(GridRightEdge[0]), enzo::full_prec(GridRightEdge[1]),
                    enzo::full_prec(GridRightEdge[2]));
        enzo::print(stderr, "P({})(5): {} {} {}\n", MyProcessorNumber, enzo::full_prec(LeftEdge[0]),
                    enzo::full_prec(LeftEdge[1]), enzo::full_prec(LeftEdge[2]));
        enzo::print(stderr, "P({})(6): {} {} {} - {} {} {}\n", MyProcessorNumber, Offset[0],
                    Offset[1], Offset[2], Dimension[0], Dimension[1], Dimension[2]);
        enzo::print(stderr, "P({})(7): {} {}\n", MyProcessorNumber,
                    enzo::full_prec((int(GridLeftEdge[dim] / CellSize) - 2) * CellSize),
                    int(GridLeftEdge[dim] / CellSize));

        ENZO_VFAIL("Offset[{}] = {} < 0\n", dim, Offset[dim])
      }
      Dimension[dim] = int((GridRightEdge[dim] - LeftEdge[dim]) / CellSize) + 3;
#ifdef USE_MPI
      size *= Dimension[dim];
#endif /* USE_MPI */
    }

    /* Allocate buffer to communicate deposit region (unless in receive-mode
       in which case the buffer was already allocated in post-receive mode). */

#ifdef USE_MPI
    if (CommunicationDirection == COMMUNICATION_RECEIVE)
      DepositFieldPointer =
          static_cast<Real *>(enzo::mpi::ExchangeContext::current_receive_buffer());
    else {
      DepositFieldPointer = new Real[size];
      if (MyProcessorNumber == ProcessorNumber)
        for (i = 0; i < size; i++)
          DepositFieldPointer[i] = 0;
    }
#endif /* USE_MPI */

  }  // ENDIF different processors

  // Step 4: Determine level mass scaling, smoothing flag, drift delta, and fast path.
  if (MyProcessorNumber == ProcessorNumber) {
    /* If using CIC-mode deposit, then set cloudsize equal to cellsize. */

    if (ParticleSubgridDepositMode == CIC_DEPOSIT)
      CloudSize = CellSize;

    /* If the Target is this grid and the DepositField is MassFlaggingField,
       then multiply the Particle density by the volume to get the mass. */

    if (this == TargetGrid && DepositField == MASS_FLAGGING_FIELD)
      for (dim = 0; dim < GridRank; dim++)
        MassFactor *= CellWidth[dim][0];

    /* If the DepositGrid and this grid are not the same, we must adjust the
       particle 'mass'. */

    if (this != TargetGrid) {
      /* Find the difference in resolution between this grid and TargetGrid. */

      Real RefinementFactors[MAX_DIMENSION];
      this->ComputeRefinementFactorsFloat(TargetGrid, RefinementFactors);

      /* Compute the implied difference in 'mass' between particles in this
   grid and those in TargetGrid. */

      for (dim = 0; dim < GridRank; dim++)
        MassFactor *= RefinementFactors[dim];

    }  // ENDIF (this != TargetGrid)

    /* Check if we are smoothing. */

    int SmoothField = (DepositPositionsParticleSmoothRadius <= CellSize) ? FALSE : TRUE;

    /* Compute difference between current time and DepositTime. */

    TimeDifference = DepositTime - Time;

    /* Check if we can use the fused, zero-mutation parallel CIC fast path:
       computes drifted positions & scaled masses in L1-resident per-thread chunks
       without mutating ParticlePosition or running 2 extra UpdateParticlePosition sweeps. */
    [[maybe_unused]] const int dpp_inner_nt = enzo_omp::inner_threads();
    const std::size_t dpp_dsize = static_cast<std::size_t>(Dimension[0]) *
                                  static_cast<std::size_t>(Dimension[1]) *
                                  static_cast<std::size_t>(Dimension[2]);
    const bool use_gpu_cic = (enzo::target::gpu_active() && SmoothField == FALSE &&
                              NumberOfActiveParticles == 0 && NumberOfParticles > 0 &&
                              (DepositField == GRAVITATING_MASS_FIELD ||
                               DepositField == GRAVITATING_MASS_FIELD_PARTICLES));

    const bool use_fused_cic =
        (!use_gpu_cic && SmoothField == FALSE && GridRank == 3 && NumberOfActiveParticles == 0 &&
         !(ParticleSubgridDepositMode == NGP_DEPOSIT && CellSize > 1.5 * CloudSize) &&
         dpp_inner_nt >= enzo_omp::max_threads() && dpp_inner_nt > 1 && NumberOfParticles >= 4096 &&
         dpp_dsize <= 262144);

    // Step 5: GPU CIC fast path reads device particle arrays without mutating positions.
    if (use_gpu_cic) {
      Real drift_coef = Real(0.0);
      if (TimeDifference != Real(0.0)) {
        FLOAT a = 1.0, dadt = 0.0;
        if (ComovingCoordinates) {
          if (CosmologyComputeExpansionFactor(Time + 0.5 * fabs(TimeDifference), &a, &dadt) ==
              FAIL) {
            ENZO_FAIL("Error in CosmologyComputeExpansionFactors.");
          }
        }
        drift_coef = TimeDifference / a;
      }
      const bool use_ngp =
          (ParticleSubgridDepositMode == NGP_DEPOSIT && CellSize > 1.5 * CloudSize);
      const enzo::cic::DepositParams dp =
          enzo::cic::make_deposit_params(GridRank, Dimension, LeftEdge, CellSize, CloudSize,
                                         drift_coef, MassFactor, false, Real(0.0), use_ngp);

      // Acquire read-only device particle arrays and target slab (or temporary send slab).
      this->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
      const FLOAT *d_px = this->GetDeviceParticlePosition(0);
      const FLOAT *d_py = (GridRank > 1) ? this->GetDeviceParticlePosition(1) : nullptr;
      const FLOAT *d_pz = (GridRank > 2) ? this->GetDeviceParticlePosition(2) : nullptr;
      const Real *d_vx = this->GetDeviceParticleVelocity(0);
      const Real *d_vy = (GridRank > 1) ? this->GetDeviceParticleVelocity(1) : nullptr;
      const Real *d_vz = (GridRank > 2) ? this->GetDeviceParticleVelocity(2) : nullptr;
      const Real *d_pm = this->GetDeviceParticleMass();

      Real *d_field = nullptr;
      Real *d_tmp = nullptr;
      const std::size_t tmp_bytes = dpp_dsize * sizeof(Real);
      if (ProcessorNumber == TargetGrid->ProcessorNumber) {
        const std::uint32_t fg = (DepositField == GRAVITATING_MASS_FIELD)
                                     ? enzo::target::kGravMass
                                     : enzo::target::kGravMassParticles;
        TargetGrid->RequireOnDevice(fg, enzo::target::AccessMode::kReadWrite);
        d_field = (DepositField == GRAVITATING_MASS_FIELD)
                      ? TargetGrid->GetDeviceGravitatingMassField()
                      : TargetGrid->GetDeviceGravitatingMassFieldParticles();
      } else {
        d_tmp = static_cast<Real *>(enzo::device_pool::alloc_device_slab(tmp_bytes));
        enzo::device_pool::zero_device_slab(d_tmp, tmp_bytes);
        d_field = d_tmp;
      }

      // Launch 1D particle-parallel CIC/NGP deposit; copy temporary cross-rank slab back.
      if (d_px != nullptr && d_pm != nullptr && d_field != nullptr) {
        enzo::exec::ExecPolicy pol;
        pol.allow_gpu = true;
        enzo::exec::parallel_for_1d(NumberOfParticles, pol, [=](int pidx) {
          const FLOAT py = (d_py != nullptr) ? d_py[pidx] : FLOAT(0.0);
          const FLOAT pz = (d_pz != nullptr) ? d_pz[pidx] : FLOAT(0.0);
          const Real vx = (d_vx != nullptr) ? d_vx[pidx] : Real(0.0);
          const Real vy = (d_vy != nullptr) ? d_vy[pidx] : Real(0.0);
          const Real vz = (d_vz != nullptr) ? d_vz[pidx] : Real(0.0);
          enzo::cic::deposit_particle_nd<true>(d_px[pidx], py, pz, vx, vy, vz, d_pm[pidx], dp,
                                               d_field);
        });
      }

      if (d_tmp != nullptr) {
        enzo::device_pool::memcpy_d2h(DepositFieldPointer, d_tmp, tmp_bytes, 0,
                                      (DepositField == GRAVITATING_MASS_FIELD)
                                          ? enzo::target::FieldGroupIndex::kGravMass
                                          : enzo::target::FieldGroupIndex::kGravMassParticles);
        enzo::device_pool::free_device_slab(d_tmp, tmp_bytes);
      }
      // Step 6: Fused zero-mutation OpenMP CIC using cache-line-aligned thread scratch.
    } else if (use_fused_cic) {
      Real drift_coef = Real(0);
      if (TimeDifference != Real(0)) {
        FLOAT a = 1.0, dadt = 0.0;
        if (ComovingCoordinates) {
          if (CosmologyComputeExpansionFactor(Time + 0.5 * fabs(TimeDifference), &a, &dadt) ==
              FAIL) {
            ENZO_FAIL("Error in CosmologyComputeExpansionFactors.");
          }
        }
        drift_coef = TimeDifference / a;
      }
      const bool scale_mass = (MassFactor != Real(1.0));
      const bool clamp_mass = (DepositField == MASS_FLAGGING_FIELD &&
                               DepositParticleMaximumParticleMass > 0 && MassFactor != Real(1.0));
      const Real max_pm = DepositParticleMaximumParticleMass;
      Real FCellSize = (Real)CellSize;
      Real FCloudSize = (Real)CloudSize;
      // Size persistent thread-local scratch arrays to avoid per-call heap allocations.
      struct ENZO_CACHELINE_ALIGNED CicThreadScratch {
        std::vector<Real> local_buf;
        std::vector<FLOAT> c_px, c_py, c_pz;
        std::vector<Real> c_pm;
      };
      thread_local std::vector<CicThreadScratch> cic_tls;
      if (cic_tls.size() < static_cast<std::size_t>(dpp_inner_nt)) {
        cic_tls.resize(static_cast<std::size_t>(dpp_inner_nt));
      }
      CicThreadScratch *const cic_tls_ptr = cic_tls.data();
      std::vector<Real *> thread_bufs(static_cast<std::size_t>(dpp_inner_nt), NULL);
#ifdef _OPENMP
#pragma omp parallel num_threads(dpp_inner_nt)
#endif
      {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
        const int nt = omp_get_num_threads();
#else
        const int tid = 0;
        const int nt = 1;
#endif
        // Zero this thread's local field buffer and partition particles evenly by thread.
        CicThreadScratch &ts = cic_tls_ptr[static_cast<std::size_t>(tid)];
        if (ts.local_buf.size() < dpp_dsize)
          ts.local_buf.resize(dpp_dsize);
        Real *lbuf = ts.local_buf.data();
        for (std::size_t ci = 0; ci < dpp_dsize; ci++)
          lbuf[ci] = Real(0);
        thread_bufs[static_cast<std::size_t>(tid)] = lbuf;

        const int chunk = (NumberOfParticles + nt - 1) / nt;
        const int p0 = tid * chunk;
        const int p1 = enzo::min(NumberOfParticles, p0 + chunk);
        int cnt = p1 - p0;
        if (cnt > 0) {
          FLOAT *px_ptr = ParticlePosition[0] + p0;
          FLOAT *py_ptr = ParticlePosition[1] + p0;
          FLOAT *pz_ptr = ParticlePosition[2] + p0;
          Real *pm_ptr = ParticleMass + p0;
          if (drift_coef != Real(0)) {
            if (static_cast<int>(ts.c_px.size()) < cnt) {
              ts.c_px.resize(cnt);
              ts.c_py.resize(cnt);
              ts.c_pz.resize(cnt);
            }
            // Materialize drifted coordinates into thread-local buffers without mutation.
            const FLOAT *sx = ParticlePosition[0] + p0;
            const FLOAT *sy = ParticlePosition[1] + p0;
            const FLOAT *sz = ParticlePosition[2] + p0;
            const Real *vx = ParticleVelocity[0] + p0;
            const Real *vy = ParticleVelocity[1] + p0;
            const Real *vz = ParticleVelocity[2] + p0;
            for (int ci = 0; ci < cnt; ci++) {
              ts.c_px[ci] = sx[ci] + drift_coef * vx[ci];
              ts.c_py[ci] = sy[ci] + drift_coef * vy[ci];
              ts.c_pz[ci] = sz[ci] + drift_coef * vz[ci];
            }
            px_ptr = ts.c_px.data();
            py_ptr = ts.c_py.data();
            pz_ptr = ts.c_pz.data();
          }
          // Scale/clamp particle masses into scratch and run thread-local CIC deposit.
          if (scale_mass) {
            if (static_cast<int>(ts.c_pm.size()) < cnt)
              ts.c_pm.resize(cnt);
            const Real *sm = ParticleMass + p0;
            if (clamp_mass) {
              for (int ci = 0; ci < cnt; ci++)
                ts.c_pm[ci] = enzo::min(max_pm, sm[ci] * MassFactor);
            } else {
              for (int ci = 0; ci < cnt; ci++)
                ts.c_pm[ci] = sm[ci] * MassFactor;
            }
            pm_ptr = ts.c_pm.data();
          }
          const FLOAT *pos_ptrs[3] = {px_ptr, py_ptr, pz_ptr};
          enzo::cic::deposit_positions_nd(pos_ptrs, GridRank, cnt, pm_ptr, lbuf, LeftEdge,
                                          Dimension, static_cast<FLOAT>(FCellSize),
                                          static_cast<FLOAT>(FCloudSize));
        }
        // Synchronize threads and statically reduce private buffers into target field.
#ifdef _OPENMP
#pragma omp barrier
#pragma omp for schedule(static)
#endif
        for (std::size_t ci = 0; ci < dpp_dsize; ci++) {
          Real acc = DepositFieldPointer[ci];
          for (int t = 0; t < nt; t++)
            acc += thread_bufs[static_cast<std::size_t>(t)][ci];
          DepositFieldPointer[ci] = acc;
        }
      }
      // Step 7: Host fallback handles smoothing, sink separation, NGP, and active particles.
    } else {
      if (enzo::target::gpu_active()) {
        if (NumberOfParticles > 0) {
          this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
        }
        if (ProcessorNumber == TargetGrid->ProcessorNumber &&
            (DepositField == GRAVITATING_MASS_FIELD ||
             DepositField == GRAVITATING_MASS_FIELD_PARTICLES)) {
          const std::uint32_t fg = (DepositField == GRAVITATING_MASS_FIELD)
                                       ? enzo::target::kGravMass
                                       : enzo::target::kGravMassParticles;
          TargetGrid->RequireOnHost(fg, enzo::target::AccessMode::kReadWrite);
        }
      }
      /* If required, Change the mass of particles in this grid. */

      if (MassFactor != 1.0 ||
          ((StarParticleCreation == (1 << SINK_PARTICLE)) && SmoothField == TRUE)) {
        if (static_cast<int>(dpp_mass_vec.size()) < NumberOfParticles)
          dpp_mass_vec.resize(NumberOfParticles);
        Real *ParticleMassTemp = dpp_mass_vec.data();
        for (i = 0; i < NumberOfParticles; i++)
          ParticleMassTemp[i] = ParticleMass[i] * MassFactor;
        ParticleMassPointer = ParticleMassTemp;
      } else
        ParticleMassPointer = ParticleMass;

      /* If the target field is MASS_FLAGGING_FIELD, then set masses of
         particles which are too large to zero (to prevent run-away
         refinement). */

      if (DepositField == MASS_FLAGGING_FIELD && DepositParticleMaximumParticleMass > 0 &&
          MassFactor != 1.0)
        for (i = 0; i < NumberOfParticles; i++)
          ParticleMassPointer[i] =
              enzo::min(DepositParticleMaximumParticleMass, ParticleMassPointer[i]);

      /* Move particles to positions at Time + TimeDifference (skip zero dt). */

      if (TimeDifference != Real(0)) {
        this->UpdateParticlePosition(TimeDifference, TRUE);
        did_mutate_positions = true;
      }

      Real FCellSize = (Real)CellSize;
      Real FCloudSize = (Real)CloudSize;
      const FLOAT *pos_ptrs[3] = {ParticlePosition[0], ParticlePosition[1], ParticlePosition[2]};
      // Zero out sink/star particles during primary deposit when smoothed separately.
      if ((this->ReturnNumberOfStarParticles() > 0) &&
          (StarParticleCreation == (1 << SINK_PARTICLE)) && SmoothField == TRUE) {
        ParticleMassPointerSink = new Real[NumberOfParticles];
        for (i = 0; i < NumberOfParticles; i++) {
          if (ParticleType[i] == PARTICLE_TYPE_STAR) {
            ParticleMassPointerSink[i] = ParticleMassPointer[i];
            ParticleMassPointer[i] = 0;
          } else {
            ParticleMassPointerSink[i] = 0;
          }
        }
        if (ParticleSubgridDepositMode == NGP_DEPOSIT && CellSize > 1.5 * CloudSize) {
          enzo::cic::ngp_deposit_nd(pos_ptrs, GridRank, NumberOfParticles, ParticleMassPointerSink,
                                    DepositFieldPointer, LeftEdge, Dimension,
                                    static_cast<FLOAT>(FCellSize));
        } else {
          enzo::cic::deposit_positions_nd(
              pos_ptrs, GridRank, NumberOfParticles, ParticleMassPointerSink, DepositFieldPointer,
              LeftEdge, Dimension, static_cast<FLOAT>(FCellSize), static_cast<FLOAT>(FCloudSize));
        }
      }

      /* Deposit particles. */

      if (SmoothField == FALSE) {
        if (ParticleSubgridDepositMode == NGP_DEPOSIT && CellSize > 1.5 * CloudSize) {
          enzo::cic::ngp_deposit_nd(pos_ptrs, GridRank, NumberOfParticles, ParticleMassPointer,
                                    DepositFieldPointer, LeftEdge, Dimension,
                                    static_cast<FLOAT>(FCellSize));
        } else {
          enzo::cic::deposit_positions_nd(
              pos_ptrs, GridRank, NumberOfParticles, ParticleMassPointer, DepositFieldPointer,
              LeftEdge, Dimension, static_cast<FLOAT>(FCellSize), static_cast<FLOAT>(FCloudSize));
        }
      } else {
        enzo::cic::smooth_deposit_3d(pos_ptrs, GridRank, NumberOfParticles, ParticleMassPointer,
                                     DepositFieldPointer, LeftEdge, Dimension,
                                     static_cast<FLOAT>(FCellSize),
                                     DepositPositionsParticleSmoothRadius);
      }

      // Restore star/sink particle masses masked during the smoothed deposit pass.
      if (ParticleMassPointerSink != NULL) {
        for (i = 0; i < NumberOfParticles; i++) {
          if (ParticleType[i] == PARTICLE_TYPE_STAR) {
            ParticleMassPointer[i] = ParticleMassPointerSink[i];
          }
        }
        delete[] ParticleMassPointerSink;
      }

      // Gather and deposit active particle positions and scaled/clamped masses on host.
      if (NumberOfActiveParticles > 0) {
        FLOAT **ActiveParticlePosition = new FLOAT *[GridRank];
        for (dim = 0; dim < GridRank; dim++)
          ActiveParticlePosition[dim] = new FLOAT[NumberOfActiveParticles];
        this->GetActiveParticlePosition(ActiveParticlePosition);

        Real *ActiveParticleMassPointer = new Real[NumberOfActiveParticles];
        for (i = 0; i < NumberOfActiveParticles; i++) {
          if ((MassFactor != 1.0) || (SmoothField == TRUE))
            ActiveParticleMassPointer[i] = ActiveParticles[i]->ReturnMass() * MassFactor;
          else
            ActiveParticleMassPointer[i] = ActiveParticles[i]->ReturnMass();

          if (DepositField == MASS_FLAGGING_FIELD && DepositParticleMaximumParticleMass > 0 &&
              MassFactor != 1.0)
            ActiveParticleMassPointer[i] =
                enzo::min(DepositParticleMaximumParticleMass, ActiveParticleMassPointer[i]);
        }

        // Dispatch active particles to CIC or Gaussian/spherical smoothing kernel.
        const FLOAT *ap_ptrs[3] = {ActiveParticlePosition[0],
                                   (GridRank > 1) ? ActiveParticlePosition[1] : nullptr,
                                   (GridRank > 2) ? ActiveParticlePosition[2] : nullptr};
        if (SmoothField == FALSE) {
          enzo::cic::deposit_positions_nd(ap_ptrs, GridRank, NumberOfActiveParticles,
                                          ActiveParticleMassPointer, DepositFieldPointer, LeftEdge,
                                          Dimension, static_cast<FLOAT>(FCellSize),
                                          static_cast<FLOAT>(FCloudSize));
        } else {
          enzo::cic::smooth_deposit_3d(ap_ptrs, GridRank, NumberOfActiveParticles,
                                       ActiveParticleMassPointer, DepositFieldPointer, LeftEdge,
                                       Dimension, static_cast<FLOAT>(FCellSize),
                                       DepositPositionsParticleSmoothRadius);
        }

        for (dim = 0; dim < GridRank; dim++)
          delete[] ActiveParticlePosition[dim];
        delete[] ActiveParticlePosition;
        delete[] ActiveParticleMassPointer;
      }
    }

  }  // ENDIF this processor

  /* If on different processors, copy deposited field back to the
     target grid and add to the correct field. */

  // Step 8: Exchange cross-rank deposit buffers and accumulate into TargetGrid field.
  if (ProcessorNumber != TargetGrid->ProcessorNumber) {
#ifdef USE_MPI

    MPI_Datatype DataType = enzo::mpi_type<Real>();
    int Count = size;
    int Source = ProcessorNumber;
    int Dest = TargetGrid->ProcessorNumber;

    double time1 = ReturnWallTime();

    if (MyProcessorNumber == ProcessorNumber)
      CommunicationBufferedSend(DepositFieldPointer, Count, DataType, Dest, MPI_SENDREGION_TAG,
                                MPI_COMM_WORLD, BUFFER_IN_PLACE);

    if (MyProcessorNumber == TargetGrid->ProcessorNumber &&
        CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
      MPI_Request req = MPI_REQUEST_NULL;
      MPI_Irecv(DepositFieldPointer, Count, DataType, Source, MPI_SENDREGION_TAG, MPI_COMM_WORLD,
                &req);
      post_deposit_particles_receive(req, DepositFieldPointer, this, TargetGrid, DepositTime,
                                     DepositField);
    }

    CommunicationTime += ReturnWallTime() - time1;

#endif /* USE_MPI */

    // On target rank (outside post-receive), accumulate sub-box into Original field.
    if (MyProcessorNumber == TargetGrid->ProcessorNumber &&
        CommunicationDirection != COMMUNICATION_POST_RECEIVE) {
      if (enzo::target::gpu_active() && (DepositField == GRAVITATING_MASS_FIELD ||
                                         DepositField == GRAVITATING_MASS_FIELD_PARTICLES)) {
        const std::uint32_t fg = (DepositField == GRAVITATING_MASS_FIELD)
                                     ? enzo::target::kGravMass
                                     : enzo::target::kGravMassParticles;
        const enzo::target::FieldGroupIndex fgi =
            (DepositField == GRAVITATING_MASS_FIELD)
                ? enzo::target::FieldGroupIndex::kGravMass
                : enzo::target::FieldGroupIndex::kGravMassParticles;
        TargetGrid->RequireOnDevice(fg, enzo::target::AccessMode::kReadWrite);
        Real *d_dst = (DepositField == GRAVITATING_MASS_FIELD)
                          ? TargetGrid->GetDeviceGravitatingMassField()
                          : TargetGrid->GetDeviceGravitatingMassFieldParticles();
        // Stage received sub-box onto device and accumulate with 1D offset mapping.
        const int d0 = Dimension[0], d1 = Dimension[1], d2 = Dimension[2];
        const int total = d0 * d1 * d2;
        enzo::staging::StagingPack pack;
        const auto s_recv = pack.reserve<Real>(static_cast<std::size_t>(total));
        pack.allocate();
        pack.copy_in(s_recv, DepositFieldPointer, static_cast<std::size_t>(total));
        pack.upload(0, fgi);
        const Real *d_recv = pack.device_ptr(s_recv);
        const int od0 = OriginalDimension[0], od1 = OriginalDimension[1];
        const int off0 = static_cast<int>(Offset[0]);
        const int off1 = static_cast<int>(Offset[1]);
        const int off2 = static_cast<int>(Offset[2]);
        const int plane = d0 * d1;
        enzo::exec::ExecPolicy pol;
        pol.allow_gpu = true;
        enzo::exec::parallel_for_1d(total, pol, [=](int idx1) {
          const int kk = idx1 / plane;
          const int rem = idx1 - kk * plane;
          const int jj = rem / d0;
          const int ii = rem - jj * d0;
          const std::size_t idx2 =
              (static_cast<std::size_t>(kk + off2) * od1 + static_cast<std::size_t>(jj + off1)) *
                  od0 +
              static_cast<std::size_t>(ii + off0);
          d_dst[idx2] += d_recv[idx1];
        });
        // Fallback host accumulation when GPU path is inactive or field is non-gravity.
      } else {
        index1 = 0;
        for (k = 0; k < Dimension[2]; k++)
          for (j = 0; j < Dimension[1]; j++) {
            index2 =
                ((k + Offset[2]) * OriginalDimension[1] + j + Offset[1]) * OriginalDimension[0] +
                Offset[0];
            for (i = 0; i < Dimension[0]; i++)
              OriginalDepositFieldPointer[index2++] += DepositFieldPointer[index1++];
          }
      }

      if (CommunicationDirection != COMMUNICATION_RECEIVE) {
        delete[] DepositFieldPointer;
      }

    }  // end: if (MyProcessorNumber == TargetGrid->ProcessorNumber)

  }  // end: If (ProcessorNumber != TargetGrid->ProcessorNumber)

  // Step 9: Undo temporary particle drift only when the host fallback mutated positions.
  if (MyProcessorNumber == ProcessorNumber) {
    /* Return particles to positions at Time only if we mutated them. */

    if (did_mutate_positions)
      this->UpdateParticlePosition(-TimeDifference);
  }

  return SUCCESS;
}

// Deposits all GPU-resident particle masses across Grids[StartGrid..EndGrid) onto
// EvaluateTime via DepositRankParticlesToLevel using the level of Grids[StartGrid].
// Returns false when GPU execution is inactive or the input grid range is empty.
bool enzo::level::LevelPipeline::DepositParticleMassFieldLevelDevice(HierarchyEntry *Grids[],
                                                                     int StartGrid, int EndGrid,
                                                                     FLOAT EvaluateTime) {
  if (!enzo::target::gpu_active() || Grids == nullptr || EndGrid <= StartGrid) {
    return false;
  }
  const int lvl = (Grids[StartGrid] != nullptr && Grids[StartGrid]->GridData != nullptr)
                      ? std::max(0, Grids[StartGrid]->GridData->GetStoreGridLevel())
                      : 0;
  return enzo::particles::DepositRankParticlesToLevel(Grids, StartGrid, EndGrid, lvl, EvaluateTime);
}

namespace {

struct StarScanGridDesc {
  const int *d_type;
  int npart;
  int orig_idx;
};

}  // namespace

// Scans grids[0..ngrids-1] for newborn star-formation candidate particle types, writing
// out_status[i] = 0 (none), 1 (candidate present), or 2 (host fallback required). Uses
// device-resident ParticleType arrays via tiled 256-thread GPU batches in a StagingPack
// when GPU mode is active; leaves particle arrays unmodified.
void enzo::level::LevelPipeline::ScanNewStarParticleCandidatesDevice(grid *const *grids, int ngrids,
                                                                     std::uint8_t *out_status) {
  if (ngrids <= 0 || grids == nullptr || out_status == nullptr) {
    return;
  }
  for (int i = 0; i < ngrids; ++i) {
    out_status[i] = 2;
  }
  if (!enzo::target::gpu_active()) {
    return;
  }

  // Query runtime flags controlling radiative-feedback and Pop III NSM type matching.
  const int rad_fb = (StarParticleRadiativeFeedback == TRUE) ? 1 : 0;
  const int scan_pop3_init = (enzo::star::GlobalPopIIINSMParams().enabled != 0 &&
                              !enzo::particles::RankStarChemicalTable::instance().empty())
                                 ? 1
                                 : 0;

  std::vector<StarScanGridDesc> h_descs;
  std::vector<enzo::batch::BatchTile> h_tiles;
  h_descs.reserve(static_cast<std::size_t>(ngrids));

  // Triage grids: scan store-backed slices on host; queue device-valid grids for batching.
  for (int i = 0; i < ngrids; ++i) {
    grid *g = grids[i];
    if (g == nullptr || g->NumberOfParticles <= 0) {
      out_status[i] = 0;
      continue;
    }
    if (g->IsStoreBackedParticleSlice() && g->ParticleType != NULL) {
      bool hit = false;
      for (int p = 0; p < g->NumberOfParticles; ++p) {
        if (enzo::star::IsNewStarCandidateType(g->ParticleType[p], rad_fb != 0)) {
          hit = true;
          break;
        }
      }
      out_status[i] = hit ? 1 : 0;
      continue;
    }
    const auto res = g->DeviceState_.residency(enzo::target::FieldGroupIndex::kParticles);
    if ((res == enzo::target::Residency::kDeviceValid ||
         res == enzo::target::Residency::kBothValid) &&
        g->GetDeviceParticleType() != nullptr) {
      const int di = static_cast<int>(h_descs.size());
      h_descs.push_back({g->GetDeviceParticleType(), g->NumberOfParticles, i});
      enzo::batch::append_batch_tiles(h_tiles, static_cast<std::int32_t>(di),
                                      static_cast<std::int32_t>(g->NumberOfParticles));
    }
  }

  if (h_descs.empty() || h_tiles.empty()) {
    return;
  }

  // Pack descriptors, batch tiles, and zeroed per-grid hit flags into one StagingPack.
  enzo::staging::StagingPack pack;
  const auto s_descs = pack.reserve(h_descs);
  const auto s_tiles = pack.reserve(h_tiles);
  const auto s_flags = pack.reserve<std::int32_t>(h_descs.size());
  pack.allocate();
  pack.copy_in(s_descs, h_descs);
  pack.copy_in(s_tiles, h_tiles);
  pack.zero_in(s_flags);
  pack.upload(0, enzo::target::FieldGroupIndex::kCount);

  const auto *d_descs = pack.device_ptr(s_descs);
  const auto *d_tiles = pack.device_ptr(s_tiles);
  auto *d_flags = pack.device_ptr(s_flags);

  // Launch tiled 256-thread device scan; matching types atomically set d_flags[desc_idx].
  enzo::batch::for_each_tiled_batch<256>(
      d_tiles, h_tiles.size(),
      [d_descs, d_flags, rad_fb, scan_pop3_init](std::int32_t desc_idx,
                                                 std::int32_t pidx_i32) noexcept {
        const StarScanGridDesc gd = d_descs[desc_idx];
        const int pidx = static_cast<int>(pidx_i32);
        if (pidx < gd.npart) {
          const int pt = gd.d_type[pidx];
          if (enzo::star::IsNewStarCandidateType(pt, rad_fb != 0, scan_pop3_init != 0)) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            d_flags[desc_idx] = 1;
          }
        }
      });

  // Download per-grid flags and scatter boolean candidate results to out_status.
  pack.download_slice(s_flags, 0, enzo::target::FieldGroupIndex::kCount);
  const auto *h_flags = pack.host_ptr(s_flags);

  for (std::size_t di = 0; di < h_descs.size(); ++di) {
    out_status[h_descs[di].orig_idx] = (h_flags[di] != 0) ? 1 : 0;
  }
}

void enzo::level::LevelPipeline::ReleaseDevicePMFFBitmask() noexcept {
  enzo::particles::ReleaseRankPMFFBitmask();
}

bool enzo::level::LevelPipeline::TryConsumeDevicePMFFBitmask(int level, grid *const *grids,
                                                             int ngrids,
                                                             const std::uint32_t *&d_bits_out,
                                                             std::int64_t *per_grid_word_off_out) {
  return enzo::particles::TryConsumeRankPMFFBitmask(level, grids, ngrids, d_bits_out,
                                                    per_grid_word_off_out);
}
