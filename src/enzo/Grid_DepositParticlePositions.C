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
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "ActiveParticle.h"
#include "communication.h"
#include "mpi/EnzoMpiExchange.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "EnzoCICPrimitives.h"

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

int grid::DepositParticlePositions(grid *TargetGrid, FLOAT DepositTime, int DepositField) {
  /* Return if this doesn't concern us. */

  if (TargetGrid->CommunicationMethodShouldExit(this) ||
      (NumberOfParticles == 0 && NumberOfActiveParticles == 0))
    return SUCCESS;

  //  fprintf(stderr, "----DPP: MyPN = %" ISYM", PN = %" ISYM", TGPN = %" ISYM", DIR (R=1,S=2) = %" ISYM", NP = %" ISYM"\n",
  //	  MyProcessorNumber, ProcessorNumber, TargetGrid->ProcessorNumber, CommunicationDirection, NumberOfParticles);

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
      struct alignas(64) CicThreadScratch {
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

      if (ParticleMassPointerSink != NULL) {
        for (i = 0; i < NumberOfParticles; i++) {
          if (ParticleType[i] == PARTICLE_TYPE_STAR) {
            ParticleMassPointer[i] = ParticleMassPointerSink[i];
          }
        }
        delete[] ParticleMassPointerSink;
      }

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

  if (ProcessorNumber != TargetGrid->ProcessorNumber) {
#ifdef USE_MPI

    MPI_Status status;
    MPI_Datatype DataType = enzo::mpi_type<Real>();
    int Count = size;
    int Source = ProcessorNumber;
    int Dest = TargetGrid->ProcessorNumber;

    double time1 = ReturnWallTime();

    if (MyProcessorNumber == ProcessorNumber)
      CommunicationBufferedSend(DepositFieldPointer, Count, DataType, Dest, MPI_SENDREGION_TAG,
                                MPI_COMM_WORLD, BUFFER_IN_PLACE);

    if (MyProcessorNumber == TargetGrid->ProcessorNumber &&
        CommunicationDirection == COMMUNICATION_SEND_RECEIVE)
      MPI_Recv(DepositFieldPointer, Count, DataType, Source, MPI_SENDREGION_TAG, MPI_COMM_WORLD,
               &status);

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

  if (MyProcessorNumber == ProcessorNumber) {
    /* Return particles to positions at Time only if we mutated them. */

    if (did_mutate_positions)
      this->UpdateParticlePosition(-TimeDifference);
  }

  return SUCCESS;
}

namespace {

struct DppZeroDesc {
  Real *d_ptr;
  int size;
};

struct DppPairDesc {
  const FLOAT *px, *py, *pz;
  const Real *vx, *vy, *vz;
  const Real *pm;
  Real *d_field;
  enzo::cic::DepositParams dp;
  int npart;
};

}  // namespace

bool enzo::level::LevelPipeline::DepositParticleMassFieldLevelDevice(HierarchyEntry *Grids[],
                                                                     int StartGrid, int EndGrid,
                                                                     FLOAT EvaluateTime) {
  if (!enzo::target::gpu_active() || Grids == NULL || EndGrid <= StartGrid) {
    return false;
  }

  /* Globally replicated eligibility check so all MPI ranks agree. */
  std::vector<HierarchyEntry *> stack;
  stack.reserve(128);
  for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
    grid *tg = Grids[g1]->GridData;
    if (tg->GridRank != 3 || tg->NumberOfActiveParticles > 0) {
      return false;
    }
    if (DepositPositionsParticleSmoothRadius > tg->CellWidth[0][0]) {
      return false;
    }
    if (Grids[g1]->NextGridNextLevel != NULL) {
      stack.push_back(Grids[g1]->NextGridNextLevel);
      while (!stack.empty()) {
        HierarchyEntry *cur = stack.back();
        stack.pop_back();
        grid *cg = cur->GridData;
        if (cg->GridRank != 3 || cg->NumberOfActiveParticles > 0) {
          return false;
        }
        if (cg->ProcessorNumber != tg->ProcessorNumber && cg->NumberOfParticles > 0) {
          if (tg->GravitatingMassFieldParticlesCellSize <= 0) {
            if (tg->InitializeGravitatingMassFieldParticles(RefineBy) == FAIL) {
              return false;
            }
          }
          const FLOAT CellSize = tg->CellWidth[0][0];
          for (int dim = 0; dim < 3; ++dim) {
            const FLOAT LeftEdge =
                (std::int64_t((FLOAT)cg->GridLeftEdge[dim] / CellSize) - 2) * CellSize;
            const std::int64_t Offset = enzo::nint<std::int64_t>(
                (LeftEdge - tg->GravitatingMassFieldParticlesLeftEdge[dim]) / CellSize);
            if (Offset < 0) {
              return false;
            }
          }
        }
        if (cur->NextGridThisLevel != NULL)
          stack.push_back(cur->NextGridThisLevel);
        if (cur->NextGridNextLevel != NULL)
          stack.push_back(cur->NextGridNextLevel);
      }
    }
  }

  std::vector<DppZeroDesc> h_zeros;
  std::vector<enzo::batch::BatchTile> h_ztiles;
  std::vector<DppPairDesc> h_pairs;
  std::vector<enzo::batch::BatchTile> h_ptiles;
  std::vector<DppPairDesc> h_send_pairs;
  std::vector<enzo::batch::BatchTile> h_send_ptiles;
  h_zeros.reserve(static_cast<std::size_t>(EndGrid - StartGrid));
  h_pairs.reserve(static_cast<std::size_t>(EndGrid - StartGrid) * 4);

  auto make_pair_desc = [&](grid *src, grid *target, FLOAT TimeMidStep, Real *d_target_field,
                            const int target_dim[3], const FLOAT target_left[3],
                            DppPairDesc &pd) -> bool {
    if (src->NumberOfParticles <= 0) {
      return false;
    }
    const FLOAT CellSize = target->CellWidth[0][0];
    FLOAT CloudSize = src->CellWidth[0][0];
    if (ParticleSubgridDepositMode == CIC_DEPOSIT) {
      CloudSize = CellSize;
    }
    Real MassFactor = Real(1.0);
    if (src != target) {
      Real RefinementFactors[MAX_DIMENSION] = {1, 1, 1};
      src->ComputeRefinementFactorsFloat(target, RefinementFactors);
      MassFactor *= RefinementFactors[0] * RefinementFactors[1] * RefinementFactors[2];
    }
    const Real TimeDifference = TimeMidStep - src->Time;
    Real drift_coef = Real(0.0);
    if (TimeDifference != Real(0.0)) {
      FLOAT a = 1.0, dadt = 0.0;
      if (ComovingCoordinates) {
        if (CosmologyComputeExpansionFactor(src->Time + 0.5 * fabs(TimeDifference), &a, &dadt) ==
            FAIL) {
          ENZO_FAIL("Error in CosmologyComputeExpansionFactors.");
        }
      }
      drift_coef = TimeDifference / a;
    }
    const bool use_ngp = (ParticleSubgridDepositMode == NGP_DEPOSIT && CellSize > 1.5 * CloudSize);
    src->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
    pd = DppPairDesc{};
    pd.px = src->GetDeviceParticlePosition(0);
    pd.py = src->GetDeviceParticlePosition(1);
    pd.pz = src->GetDeviceParticlePosition(2);
    pd.vx = src->GetDeviceParticleVelocity(0);
    pd.vy = src->GetDeviceParticleVelocity(1);
    pd.vz = src->GetDeviceParticleVelocity(2);
    pd.pm = src->GetDeviceParticleMass();
    pd.d_field = d_target_field;
    pd.dp = enzo::cic::make_deposit_params(3, target_dim, target_left, CellSize, CloudSize,
                                           drift_coef, MassFactor, false, Real(0.0), use_ngp);
    pd.npart = src->NumberOfParticles;
    return (pd.px != nullptr && pd.pm != nullptr && pd.d_field != nullptr);
  };

  auto add_pair = [&](grid *src, grid *target, FLOAT TimeMidStep, Real *d_target_field) {
    DppPairDesc pd{};
    if (!make_pair_desc(src, target, TimeMidStep, d_target_field,
                        target->GravitatingMassFieldParticlesDimension,
                        target->GravitatingMassFieldParticlesLeftEdge, pd)) {
      return;
    }
    const int pidx = static_cast<int>(h_pairs.size());
    h_pairs.push_back(pd);
    enzo::batch::append_batch_tiles(h_ptiles, static_cast<std::int32_t>(pidx),
                                    static_cast<std::int32_t>(pd.npart));
  };

  struct RawRemoteDep {
    grid *src = nullptr;
    grid *tg = nullptr;
    FLOAT TimeMidStep = FLOAT(0.0);
    FLOAT LeftEdge[3] = {0, 0, 0};
    int Offset[3] = {0, 0, 0};
    int Dim[3] = {1, 1, 1};
    std::size_t elems = 0;
  };
  std::map<int, std::vector<RawRemoteDep>> send_by_peer;
  std::map<int, std::vector<RawRemoteDep>> recv_by_peer;

  for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
    HierarchyEntry *he = Grids[g1];
    grid *tg = he->GridData;
    const int tg_proc = tg->ProcessorNumber;
    FLOAT TimeMidStep = EvaluateTime;
    if (TimeMidStep < 0) {
      TimeMidStep = tg->Time + 0.5 * tg->dtFixed;
    }
    if (tg->InitializeGravitatingMassFieldParticles(RefineBy) == FAIL) {
      ENZO_FAIL("Error in grid->InitializeGravitatingMassFieldParticles.\n");
    }

    Real *d_field = nullptr;
    if (tg_proc == MyProcessorNumber) {
      const int gsize = tg->GravitatingMassFieldParticlesDimension[0] *
                        tg->GravitatingMassFieldParticlesDimension[1] *
                        tg->GravitatingMassFieldParticlesDimension[2];
      tg->EnsureGravMassParticlesSlab(gsize, false);
      tg->RequireOnDevice(enzo::target::kGravMassParticles,
                          enzo::target::AccessMode::kWriteOverwrite);
      d_field = tg->GetDeviceGravitatingMassFieldParticles();
      if (d_field == nullptr) {
        ENZO_FAIL("DepositParticleMassFieldLevelDevice: null device GMFP slab.\n");
      }
      const int zidx = static_cast<int>(h_zeros.size());
      h_zeros.push_back({d_field, gsize});
      enzo::batch::append_batch_tiles(h_ztiles, static_cast<std::int32_t>(zidx),
                                      static_cast<std::int32_t>(gsize));
      add_pair(tg, tg, TimeMidStep, d_field);
    }

    if (he->NextGridNextLevel != NULL) {
      const FLOAT CellSize = tg->CellWidth[0][0];
      stack.push_back(he->NextGridNextLevel);
      while (!stack.empty()) {
        HierarchyEntry *cur = stack.back();
        stack.pop_back();
        grid *cg = cur->GridData;
        const int cg_proc = cg->ProcessorNumber;
        if (cg_proc == tg_proc) {
          if (tg_proc == MyProcessorNumber) {
            add_pair(cg, tg, TimeMidStep, d_field);
          }
        } else if (cg->NumberOfParticles > 0 &&
                   (cg_proc == MyProcessorNumber || tg_proc == MyProcessorNumber)) {
          RawRemoteDep rd{};
          rd.src = cg;
          rd.tg = tg;
          rd.TimeMidStep = TimeMidStep;
          std::size_t elems = 1;
          for (int dim = 0; dim < 3; ++dim) {
            rd.LeftEdge[dim] =
                (std::int64_t((FLOAT)cg->GridLeftEdge[dim] / CellSize) - 2) * CellSize;
            rd.Offset[dim] = static_cast<int>(enzo::nint<std::int64_t>(
                (rd.LeftEdge[dim] - tg->GravitatingMassFieldParticlesLeftEdge[dim]) / CellSize));
            rd.Dim[dim] = int((cg->GridRightEdge[dim] - rd.LeftEdge[dim]) / CellSize) + 3;
            elems *= static_cast<std::size_t>(rd.Dim[dim]);
          }
          rd.elems = elems;
          if (cg_proc == MyProcessorNumber) {
            send_by_peer[tg_proc].push_back(rd);
          } else {
            recv_by_peer[cg_proc].push_back(rd);
          }
        }
        if (cur->NextGridThisLevel != NULL)
          stack.push_back(cur->NextGridThisLevel);
        if (cur->NextGridNextLevel != NULL)
          stack.push_back(cur->NextGridNextLevel);
      }
    }
  }

  /* Build cross-rank peer super-buffer layouts. */
  std::vector<enzo::grav_xrank::PeerSpan> send_spans;
  std::size_t total_send_elems = 0;
  for (const auto &kv : send_by_peer) {
    const std::size_t peer_off = total_send_elems;
    for (const RawRemoteDep &rd : kv.second) {
      total_send_elems += rd.elems;
    }
    send_spans.push_back({kv.first, peer_off, total_send_elems - peer_off});
  }

  std::vector<enzo::grav_xrank::PeerSpan> recv_spans;
  std::vector<enzo::grav_xrank::SubBoxAddDesc> h_recv_adds;
  std::vector<enzo::batch::BatchTile> h_recv_tiles;
  std::size_t total_recv_elems = 0;
  for (const auto &kv : recv_by_peer) {
    const std::size_t peer_off = total_recv_elems;
    for (const RawRemoteDep &rd : kv.second) {
      enzo::grav_xrank::SubBoxAddDesc ad{};
      ad.d_dst = rd.tg->GetDeviceGravitatingMassFieldParticles();
      ad.td0 = rd.tg->GravitatingMassFieldParticlesDimension[0];
      ad.td1 = rd.tg->GravitatingMassFieldParticlesDimension[1];
      ad.s0 = rd.Offset[0];
      ad.s1 = rd.Offset[1];
      ad.s2 = rd.Offset[2];
      ad.d0 = rd.Dim[0];
      ad.d1 = rd.Dim[1];
      ad.d2 = rd.Dim[2];
      ad.plane = rd.Dim[0] * rd.Dim[1];
      ad.total = ad.plane * rd.Dim[2];
      ad.buf_off = total_recv_elems;
      const int ai = static_cast<int>(h_recv_adds.size());
      h_recv_adds.push_back(ad);
      enzo::batch::append_batch_tiles(h_recv_tiles, static_cast<std::int32_t>(ai),
                                      static_cast<std::int32_t>(ad.total));
      total_recv_elems += rd.elems;
    }
    recv_spans.push_back({kv.first, peer_off, total_recv_elems - peer_off});
  }

#ifdef USE_MPI
  constexpr int kDepPartTag = enzo::mpi::Tag::kDepositParticleMass;
  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
  enzo::mpi::SendRecvSlabPair<Real> recv_slab(total_recv_elems, /*on_dev=*/true);
  enzo::mpi::SendRecvSlabPair<Real> send_slab(total_send_elems, /*on_dev=*/true);
  std::vector<MPI_Request> requests;

  /* Deposit cross-rank descendant particles directly into GPU send super-buffer. */
  if (send_slab.bytes() > 0) {
    enzo::device_pool::zero_device_slab(send_slab.device_ptr(), send_slab.bytes());
    std::size_t off = 0;
    for (const auto &kv : send_by_peer) {
      for (const RawRemoteDep &rd : kv.second) {
        DppPairDesc pd{};
        if (make_pair_desc(rd.src, rd.tg, rd.TimeMidStep, send_slab.device_ptr() + off, rd.Dim,
                           rd.LeftEdge, pd)) {
          const int pidx = static_cast<int>(h_send_pairs.size());
          h_send_pairs.push_back(pd);
          enzo::batch::append_batch_tiles(h_send_ptiles, static_cast<std::int32_t>(pidx),
                                          static_cast<std::int32_t>(pd.npart));
        }
        off += rd.elems;
      }
    }
    if (!h_send_ptiles.empty()) {
      enzo::staging::StagingPack spack;
      const auto s_sp = spack.reserve(h_send_pairs);
      const auto s_spt = spack.reserve(h_send_ptiles);
      spack.allocate();
      spack.copy_in(s_sp, h_send_pairs);
      spack.copy_in(s_spt, h_send_ptiles);
      spack.upload(0, enzo::target::FieldGroupIndex::kCount);
      const auto *d_sp = spack.device_ptr(s_sp);
      const auto *d_spt = spack.device_ptr(s_spt);
      enzo::batch::for_each_tiled_batch<256>(
          d_spt, h_send_ptiles.size(),
          [d_sp](std::int32_t desc_idx, std::int32_t pidx_i32) noexcept {
            const DppPairDesc pd = d_sp[desc_idx];
            const int pidx = static_cast<int>(pidx_i32);
            if (pidx < pd.npart) {
              const FLOAT py = (pd.py != nullptr) ? pd.py[pidx] : FLOAT(0.0);
              const FLOAT pz = (pd.pz != nullptr) ? pd.pz[pidx] : FLOAT(0.0);
              const Real vx = (pd.vx != nullptr) ? pd.vx[pidx] : Real(0.0);
              const Real vy = (pd.vy != nullptr) ? pd.vy[pidx] : Real(0.0);
              const Real vz = (pd.vz != nullptr) ? pd.vz[pidx] : Real(0.0);
              enzo::cic::deposit_particle_nd<true>(pd.px[pidx], py, pz, vx, vy, vz, pd.pm[pidx],
                                                   pd.dp, pd.d_field);
            }
          });
    }
    send_slab.sync_d2h(0, enzo::target::FieldGroupIndex::kGravMassParticles);
  }
  enzo::mpi::post_peer_spans_p2p_async(send_slab.mpi_ptr(), send_spans, recv_slab.mpi_ptr(),
                                       recv_spans, mpi_real, kDepPartTag, MPI_COMM_WORLD, requests);
#endif

  /* Overlap local GPU zero + particle deposit while MPI messages are in flight. */
  if (!h_ztiles.empty() || !h_ptiles.empty()) {
    enzo::staging::StagingPack pack;
    const auto s_z = pack.reserve<DppZeroDesc>(h_zeros.empty() ? 1 : h_zeros.size());
    const auto s_zt = pack.reserve<enzo::batch::BatchTile>(h_ztiles.empty() ? 1 : h_ztiles.size());
    const auto s_p = pack.reserve<DppPairDesc>(h_pairs.empty() ? 1 : h_pairs.size());
    const auto s_pt = pack.reserve<enzo::batch::BatchTile>(h_ptiles.empty() ? 1 : h_ptiles.size());
    pack.allocate();
    pack.copy_in(s_z, h_zeros);
    pack.copy_in(s_zt, h_ztiles);
    pack.copy_in(s_p, h_pairs);
    pack.copy_in(s_pt, h_ptiles);
    pack.upload(0, enzo::target::FieldGroupIndex::kCount);

    const auto *d_z = pack.device_ptr(s_z);
    const auto *d_zt = pack.device_ptr(s_zt);
    const auto *d_p = pack.device_ptr(s_p);
    const auto *d_pt = pack.device_ptr(s_pt);

    if (!h_ztiles.empty()) {
      enzo::batch::for_each_tiled_batch<256>(
          d_zt, h_ztiles.size(), [d_z](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
            const DppZeroDesc zd = d_z[desc_idx];
            const int idx = static_cast<int>(idx_i32);
            if (idx < zd.size) {
              zd.d_ptr[idx] = Real(0.0);
            }
          });
    }

    if (!h_ptiles.empty()) {
      enzo::batch::for_each_tiled_batch<256>(
          d_pt, h_ptiles.size(), [d_p](std::int32_t desc_idx, std::int32_t pidx_i32) noexcept {
            const DppPairDesc pd = d_p[desc_idx];
            const int pidx = static_cast<int>(pidx_i32);
            if (pidx < pd.npart) {
              const FLOAT py = (pd.py != nullptr) ? pd.py[pidx] : FLOAT(0.0);
              const FLOAT pz = (pd.pz != nullptr) ? pd.pz[pidx] : FLOAT(0.0);
              const Real vx = (pd.vx != nullptr) ? pd.vx[pidx] : Real(0.0);
              const Real vy = (pd.vy != nullptr) ? pd.vy[pidx] : Real(0.0);
              const Real vz = (pd.vz != nullptr) ? pd.vz[pidx] : Real(0.0);
              enzo::cic::deposit_particle_nd<true>(pd.px[pidx], py, pz, vx, vy, vz, pd.pm[pidx],
                                                   pd.dp, pd.d_field);
            }
          });
    }
  }

#ifdef USE_MPI
  if (!requests.empty()) {
    MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
  }
  if (!h_recv_tiles.empty() && recv_slab.bytes() > 0) {
    recv_slab.sync_h2d(0, enzo::target::FieldGroupIndex::kGravMassParticles);
    enzo::staging::StagingPack rpack;
    const auto s_ra = rpack.reserve(h_recv_adds);
    const auto s_rt = rpack.reserve(h_recv_tiles);
    rpack.allocate();
    rpack.copy_in(s_ra, h_recv_adds);
    rpack.copy_in(s_rt, h_recv_tiles);
    rpack.upload(0, enzo::target::FieldGroupIndex::kCount);
    const auto *d_ra = rpack.device_ptr(s_ra);
    const auto *d_rt = rpack.device_ptr(s_rt);
    const Real *in_buf = recv_slab.device_ptr();
    enzo::batch::for_each_tiled_batch<256>(
        d_rt, h_recv_tiles.size(),
        [d_ra, in_buf](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
          const enzo::grav_xrank::SubBoxAddDesc ad = d_ra[desc_idx];
          const int idx = static_cast<int>(idx_i32);
          if (idx >= ad.total)
            return;
          const Real val = in_buf[ad.buf_off + static_cast<std::size_t>(idx)];
          if (val == Real(0.0))
            return;
          const int k = idx / ad.plane;
          const int rem = idx - k * ad.plane;
          const int j = rem / ad.d0;
          const int i = rem - j * ad.d0;
          const std::size_t tidx =
              (static_cast<std::size_t>(k + ad.s2) * static_cast<std::size_t>(ad.td1) +
               static_cast<std::size_t>(j + ad.s1)) *
                  static_cast<std::size_t>(ad.td0) +
              static_cast<std::size_t>(i + ad.s0);
#ifdef _OPENMP
#pragma omp atomic update
#endif
          ad.d_dst[tidx] += val;
        });
  }
#endif

  return true;
}

namespace {

struct StarScanGridDesc {
  const int *d_type;
  int npart;
  int orig_idx;
};

}  // namespace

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

  std::vector<StarScanGridDesc> h_descs;
  std::vector<enzo::batch::BatchTile> h_tiles;
  h_descs.reserve(static_cast<std::size_t>(ngrids));

  for (int i = 0; i < ngrids; ++i) {
    grid *g = grids[i];
    if (g == nullptr || g->NumberOfParticles <= 0) {
      out_status[i] = 0;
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
  const int rad_fb = (StarParticleRadiativeFeedback == TRUE) ? 1 : 0;

  enzo::batch::for_each_tiled_batch<256>(
      d_tiles, h_tiles.size(),
      [d_descs, d_flags, rad_fb](std::int32_t desc_idx, std::int32_t pidx_i32) noexcept {
        const StarScanGridDesc gd = d_descs[desc_idx];
        const int pidx = static_cast<int>(pidx_i32);
        if (pidx < gd.npart) {
          const int pt = gd.d_type[pidx];
          if (pt == -PARTICLE_TYPE_SINGLE_STAR || pt == -PARTICLE_TYPE_BLACK_HOLE ||
              pt == -PARTICLE_TYPE_CLUSTER || pt == -PARTICLE_TYPE_COLOR_STAR ||
              pt == -PARTICLE_TYPE_SIMPLE_SOURCE || pt == PARTICLE_TYPE_MBH ||
              pt == -PARTICLE_TYPE_MBH || (rad_fb != 0 && pt == PARTICLE_TYPE_STAR)) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            d_flags[desc_idx] = 1;
          }
        }
      });

  pack.download_slice(s_flags, 0, enzo::target::FieldGroupIndex::kCount);
  const auto *h_flags = pack.host_ptr(s_flags);

  for (std::size_t di = 0; di < h_descs.size(); ++di) {
    out_status[h_descs[di].orig_idx] = (h_flags[di] != 0) ? 1 : 0;
  }
}

namespace {

struct DevicePMFFLevelCache {
  bool valid = false;
  int level = -1;
  std::vector<grid *> grids;
  std::vector<std::int64_t> word_offs;
  enzo::staging::PersistentDeviceBuffer bits_buf;

  void Release() noexcept {
    bits_buf.release();
    valid = false;
    level = -1;
    grids.clear();
    word_offs.clear();
  }

  ~DevicePMFFLevelCache() = default;
};

DevicePMFFLevelCache &GetDevicePMFFCache() noexcept {
  static DevicePMFFLevelCache cache;
  return cache;
}

struct PmffGridDesc {
  const FLOAT *px;
  const FLOAT *py;
  const FLOAT *pz;
  const Real *pm;
  Real *d_pmff;
  std::uint32_t *d_bits;
  enzo::cic::DepositParams dp;
  int npart;
  int gsize;
  int nwords;
  int grid_idx;
};

}  // namespace

void enzo::level::LevelPipeline::ReleaseDevicePMFFBitmask() noexcept {
  GetDevicePMFFCache().Release();
}

bool enzo::level::LevelPipeline::TryConsumeDevicePMFFBitmask(int level, grid *const *grids,
                                                             int ngrids,
                                                             const std::uint32_t *&d_bits_out,
                                                             std::int64_t *per_grid_word_off_out) {
  d_bits_out = nullptr;
  DevicePMFFLevelCache &c = GetDevicePMFFCache();
  if (!c.valid || c.level != level || static_cast<int>(c.grids.size()) != ngrids) {
    return false;
  }
  for (int i = 0; i < ngrids; ++i) {
    if (c.grids[static_cast<std::size_t>(i)] != grids[i]) {
      return false;
    }
  }
  for (int i = 0; i < ngrids; ++i) {
    per_grid_word_off_out[i] = c.word_offs[static_cast<std::size_t>(i)];
  }
  d_bits_out = c.bits_buf.as<const std::uint32_t>();
  return true;
}

bool enzo::level::LevelPipeline::DepositParticleMassFlaggingFieldLevelDevice(
    LevelHierarchyEntry *LevelArray[], int level, int ParticleMassMethod, int MustRefineMethod) {
  GetDevicePMFFCache().Release();

  if (!enzo::target::gpu_active() || enzo::target::unified_memory_compiled()) {
    return false;
  }
  if (ParticleMassMethod < 0) {
    return false;
  }
  /* Only handle levels where Method 8 (MustRefineParticles) is inactive so Method 4 is pure CIC. */
  if (MustRefineMethod >= 0 && level <= MustRefineParticlesRefineToLevel) {
    return false;
  }
  if (level < MustRefineParticlesRefineToLevel && MustRefineParticlesCreateParticles > 0) {
    return false;
  }
  /* Require the exact same FindSubgridsLevelDevice eligibility so the device bitmask is consumed. */
  if (MultiRefineRegionGeometry[0] >= 0 || ProblemType == 60 || ProblemType == 61 ||
      ProblemType == 7 || ProblemType == 28 || ProblemType == 31 || EOSType != 0 ||
      (HydroMethod == MHD_Li && EOSType == 3) || GadgetEquilibriumCooling || CRModel ||
      HydroMethod == Zeus_Hydro || enzo::hydro::is_mhd(HydroMethod) || NumberOfBufferZones < 0 ||
      NumberOfBufferZones > 2) {
    return false;
  }
  for (int m = 0; m < MAX_FLAGGING_METHODS; ++m) {
    const int cm = CellFlaggingMethod[m];
    if (cm != INT_UNDEFINED && cm != 0 && cm != 2 && cm != 4 && cm != 6 && cm != 8) {
      return false;
    }
  }

  std::vector<grid *> local_grids;
  for (LevelHierarchyEntry *Temp = LevelArray[level]; Temp != NULL;
       Temp = Temp->NextGridThisLevel) {
    grid *g = Temp->GridData;
    if (g->ProcessorNumber != MyProcessorNumber) {
      continue;
    }
    if (g->GridRank != 3 || g->NumberOfBaryonFields <= 0 || g->AccelerationHack != FALSE ||
        g->NumberOfActiveParticles > 0) {
      return false;
    }
    if (NumberOfBufferZones > 1) {
      for (int d = 0; d < 3; ++d) {
        if (g->GridStartIndex[d] < NumberOfBufferZones + 1 ||
            g->GridEndIndex[d] + NumberOfBufferZones + 1 >= g->GridDimension[d]) {
          return false;
        }
      }
    }
    const FLOAT cw0 = g->CellWidth[0][0];
    if (cw0 <= FLOAT(0.0) || g->CellWidth[1][0] != cw0 || g->CellWidth[2][0] != cw0 ||
        DepositPositionsParticleSmoothRadius >= static_cast<Real>(cw0)) {
      return false;
    }
    local_grids.push_back(g);
  }

  const int nloc = static_cast<int>(local_grids.size());
  DevicePMFFLevelCache &cache = GetDevicePMFFCache();
  cache.level = level;
  cache.grids = local_grids;
  cache.word_offs.assign(static_cast<std::size_t>(nloc), -1);

  const Real thresh4 = static_cast<Real>(
      MinimumMassForRefinement[ParticleMassMethod] *
      enzo::pow(RefineBy, level * MinimumMassForRefinementLevelExponent[ParticleMassMethod]));
  const Real max_pmass = Real(0.99999) * thresh4;

  std::vector<PmffGridDesc> h_descs;
  std::vector<enzo::batch::BatchTile> h_ptiles;
  std::vector<enzo::batch::BatchTile> h_wtiles;
  h_descs.reserve(static_cast<std::size_t>(nloc));

  std::size_t total_pmff_elems = 0;
  std::size_t total_bit_words = 0;
  std::vector<std::size_t> pmff_off_elems;
  std::vector<std::size_t> bit_off_words;

  for (int gi = 0; gi < nloc; ++gi) {
    grid *g = local_grids[static_cast<std::size_t>(gi)];
    if (g->ParticleMassFlaggingField != NULL) {
      delete[] g->ParticleMassFlaggingField;
      g->ParticleMassFlaggingField = NULL;
    }
    if (g->NumberOfParticles <= 0) {
      continue;
    }
    g->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
    const FLOAT *px = g->GetDeviceParticlePosition(0);
    const FLOAT *py = g->GetDeviceParticlePosition(1);
    const FLOAT *pz = g->GetDeviceParticlePosition(2);
    const Real *pm = g->GetDeviceParticleMass();
    if (px == nullptr || py == nullptr || pz == nullptr || pm == nullptr) {
      cache.Release();
      return false;
    }
    const int gsize = g->GridDimension[0] * g->GridDimension[1] * g->GridDimension[2];
    const int nwords = (gsize + 31) >> 5;
    const FLOAT cw = g->CellWidth[0][0];
    const Real mass_factor = static_cast<Real>(cw * cw * cw);
    const FLOAT left[3] = {g->CellLeftEdge[0][0], g->CellLeftEdge[1][0], g->CellLeftEdge[2][0]};

    PmffGridDesc gd{};
    gd.px = px;
    gd.py = py;
    gd.pz = pz;
    gd.pm = pm;
    gd.d_pmff = nullptr;
    gd.d_bits = nullptr;
    gd.dp = enzo::cic::make_deposit_params(3, g->GridDimension, left, cw, cw, Real(0.0),
                                           mass_factor, max_pmass > Real(0.0), max_pmass, false);
    gd.npart = g->NumberOfParticles;
    gd.gsize = gsize;
    gd.nwords = nwords;
    gd.grid_idx = gi;

    const int di = static_cast<int>(h_descs.size());
    h_descs.push_back(gd);
    pmff_off_elems.push_back(total_pmff_elems);
    bit_off_words.push_back(total_bit_words);
    total_pmff_elems += static_cast<std::size_t>(gsize);
    total_bit_words += static_cast<std::size_t>(nwords);

    enzo::batch::append_batch_tiles(h_ptiles, static_cast<std::int32_t>(di),
                                    static_cast<std::int32_t>(gd.npart));
    enzo::batch::append_batch_tiles(h_wtiles, static_cast<std::int32_t>(di),
                                    static_cast<std::int32_t>(nwords));
  }

  if (h_descs.empty()) {
    cache.valid = true;
    return true;
  }

  const std::size_t pmff_bytes = total_pmff_elems * sizeof(Real);
  const std::size_t bits_bytes = total_bit_words * sizeof(std::uint32_t);
  auto *d_pmff_base = static_cast<Real *>(enzo::device_pool::alloc_device_slab(pmff_bytes));
  auto *d_bits_base = static_cast<std::uint32_t *>(cache.bits_buf.ensure_bytes(bits_bytes));
  enzo::device_pool::zero_device_slab(d_pmff_base, pmff_bytes);

  for (std::size_t di = 0; di < h_descs.size(); ++di) {
    h_descs[di].d_pmff = d_pmff_base + pmff_off_elems[di];
    h_descs[di].d_bits = d_bits_base + bit_off_words[di];
  }

  enzo::staging::StagingPack pack;
  const auto s_descs = pack.reserve(h_descs);
  const auto s_pt = pack.reserve(h_ptiles);
  const auto s_wt = pack.reserve(h_wtiles);
  const auto s_any = pack.reserve<std::int32_t>(h_descs.size());
  pack.allocate();
  pack.copy_in(s_descs, h_descs);
  pack.copy_in(s_pt, h_ptiles);
  pack.copy_in(s_wt, h_wtiles);
  pack.zero_in(s_any);
  pack.upload(0, enzo::target::FieldGroupIndex::kCount);

  const auto *d_descs = pack.device_ptr(s_descs);
  const auto *d_pt = pack.device_ptr(s_pt);
  const auto *d_wt = pack.device_ptr(s_wt);
  auto *d_any = pack.device_ptr(s_any);

  /* Kernel 1: Batch CIC-deposit all particles on this level into d_pmff_base. */
  enzo::batch::for_each_tiled_batch<256>(
      d_pt, h_ptiles.size(), [d_descs](std::int32_t desc_idx, std::int32_t pidx_i32) noexcept {
        const PmffGridDesc gd = d_descs[desc_idx];
        const int pidx = static_cast<int>(pidx_i32);
        if (pidx < gd.npart) {
          enzo::cic::deposit_particle_nd<true>(gd.px[pidx], gd.py[pidx], gd.pz[pidx], Real(0.0),
                                               Real(0.0), Real(0.0), gd.pm[pidx], gd.dp, gd.d_pmff);
        }
      });

  /* Kernel 2: Threshold d_pmff_base > thresh4 into 1-bit-per-cell words (1 thread per 32 cells,
     0 atomics for bit packing) and flag d_any[desc_idx] when non-zero. */
  enzo::batch::for_each_tiled_batch<256>(
      d_wt, h_wtiles.size(),
      [d_descs, d_any, thresh4](std::int32_t desc_idx, std::int32_t widx_i32) noexcept {
        const PmffGridDesc gd = d_descs[desc_idx];
        const int widx = static_cast<int>(widx_i32);
        if (widx < gd.nwords) {
          const int c0 = widx << 5;
          const int rem = gd.gsize - c0;
          const int cnt = (rem < 32) ? rem : 32;
          std::uint32_t mask = 0u;
          for (int b = 0; b < cnt; ++b) {
            if (gd.d_pmff[c0 + b] > thresh4) {
              mask |= (1u << b);
            }
          }
          gd.d_bits[widx] = mask;
          if (mask != 0u) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            d_any[desc_idx] = 1;
          }
        }
      });

  pack.download_slice(s_any, 0, enzo::target::FieldGroupIndex::kCount);
  const auto *h_any = pack.host_ptr(s_any);
  enzo::device_pool::free_device_slab(d_pmff_base, pmff_bytes);

  bool any_grid_hit = false;
  for (std::size_t di = 0; di < h_descs.size(); ++di) {
    if (h_any[di] != 0) {
      cache.word_offs[static_cast<std::size_t>(h_descs[di].grid_idx)] =
          static_cast<std::int64_t>(bit_off_words[di]);
      any_grid_hit = true;
    }
  }

  if (!any_grid_hit) {
    cache.bits_buf.release();
  }
  cache.valid = true;
  return true;
}
