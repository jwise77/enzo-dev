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
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoCICPrimitives.h"
#include "EnzoDevicePool.h"
#include "EnzoExec.h"
#include "EnzoGpuBatch.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "ActiveParticle.h"
#include "communication.h"

/* function prototypes */

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);

extern "C" void PFORTRAN_NAME(cic_deposit)(FLOAT *posx, FLOAT *posy, FLOAT *posz, Eint *ndim,
                                           Eint *npositions, Real *densfield, Real *field,
                                           FLOAT *leftedge, Eint *dim1, Eint *dim2, Eint *dim3,
                                           Real *cellsize, Real *cloudsize);
extern "C" void PFORTRAN_NAME(ngp_deposit)(FLOAT *posx, FLOAT *posy, FLOAT *posz, Eint *ndim,
                                           Eint *npositions, Real *densfield, Real *field,
                                           FLOAT *leftedge, Eint *dim1, Eint *dim2, Eint *dim3,
                                           Real *cellsize);

extern "C" void PFORTRAN_NAME(smooth_deposit)(FLOAT *posx, FLOAT *posy, FLOAT *posz, Eint *ndim,
                                              Eint *npositions, Real *densfield, Real *field,
                                              FLOAT *leftedge, Eint *dim1, Eint *dim2, Eint *dim3,
                                              Real *cellsize, Real *rsmooth);

#ifdef USE_MPI
Eint CommunicationBufferedSend(void *buffer, Eint size, MPI_Datatype Type, Eint Target, Eint Tag,
                               MPI_Comm CommWorld, Eint BufferSize);
#endif /* USE_MPI */
double ReturnWallTime(void);

/* This controls the maximum particle mass which will be deposited in
   the MASS_FLAGGING_FIELD.  Only set in Grid_SetFlaggingField. */

Real DepositParticleMaximumParticleMass = 0;
#ifdef _OPENMP
#pragma omp threadprivate(DepositParticleMaximumParticleMass)
#endif

Eint grid::DepositParticlePositions(grid *TargetGrid, FLOAT DepositTime, Eint DepositField) {
  /* Return if this doesn't concern us. */

  if (TargetGrid->CommunicationMethodShouldExit(this) ||
      (NumberOfParticles == 0 && NumberOfActiveParticles == 0))
    return SUCCESS;

  //  fprintf(stderr, "----DPP: MyPN = %" ISYM", PN = %" ISYM", TGPN = %" ISYM", DIR (R=1,S=2) = %" ISYM", NP = %" ISYM"\n",
  //	  MyProcessorNumber, ProcessorNumber, TargetGrid->ProcessorNumber, CommunicationDirection, NumberOfParticles);

  /* Declarations. */

  Eint dim, i, j, k, index1, index2;
#ifdef USE_MPI
  Eint size = 0;
#endif /* USE_MPI */
  Eint Dimension[] = {1, 1, 1};
  Eint OriginalDimension[] = {1, 1, 1};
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
                    enzo::full_prec((Eint(GridLeftEdge[dim] / CellSize) - 2) * CellSize),
                    Eint(GridLeftEdge[dim] / CellSize));

        ENZO_VFAIL("Offset[{}] = {} < 0\n", dim, Offset[dim])
      }
      Dimension[dim] = Eint((GridRightEdge[dim] - LeftEdge[dim]) / CellSize) + 3;
#ifdef USE_MPI
      size *= Dimension[dim];
#endif /* USE_MPI */
    }

    /* Allocate buffer to communicate deposit region (unless in receive-mode
       in which case the buffer was already allocated in post-receive mode). */

#ifdef USE_MPI
    if (CommunicationDirection == COMMUNICATION_RECEIVE)
      DepositFieldPointer = CommunicationReceiveBuffer[CommunicationReceiveIndex];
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

    Eint SmoothField = (DepositPositionsParticleSmoothRadius <= CellSize) ? FALSE : TRUE;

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
        enzo::exec::parallel_for_1d(NumberOfParticles, pol, [=](Eint pidx) {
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
      std::vector<Real *> thread_bufs(static_cast<std::size_t>(dpp_inner_nt), NULL);
#ifdef _OPENMP
#pragma omp parallel
#endif
      {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
        const int nt = omp_get_num_threads();
#else
        const int tid = 0;
        const int nt = 1;
#endif
        thread_local std::vector<Real> cic_local_buf;
        if (cic_local_buf.size() < dpp_dsize)
          cic_local_buf.resize(dpp_dsize);
        Real *lbuf = cic_local_buf.data();
        for (std::size_t ci = 0; ci < dpp_dsize; ci++)
          lbuf[ci] = Real(0);
        thread_bufs[static_cast<std::size_t>(tid)] = lbuf;

        const Eint chunk = (NumberOfParticles + nt - 1) / nt;
        const Eint p0 = tid * chunk;
        const Eint p1 = enzo::min(NumberOfParticles, p0 + chunk);
        Eint cnt = p1 - p0;
        if (cnt > 0) {
          FLOAT *px_ptr = ParticlePosition[0] + p0;
          FLOAT *py_ptr = ParticlePosition[1] + p0;
          FLOAT *pz_ptr = ParticlePosition[2] + p0;
          Real *pm_ptr = ParticleMass + p0;
          thread_local std::vector<FLOAT> c_px, c_py, c_pz;
          thread_local std::vector<Real> c_pm;
          if (drift_coef != Real(0)) {
            if (static_cast<Eint>(c_px.size()) < cnt) {
              c_px.resize(cnt);
              c_py.resize(cnt);
              c_pz.resize(cnt);
            }
            const FLOAT *sx = ParticlePosition[0] + p0;
            const FLOAT *sy = ParticlePosition[1] + p0;
            const FLOAT *sz = ParticlePosition[2] + p0;
            const Real *vx = ParticleVelocity[0] + p0;
            const Real *vy = ParticleVelocity[1] + p0;
            const Real *vz = ParticleVelocity[2] + p0;
            for (Eint ci = 0; ci < cnt; ci++) {
              c_px[ci] = sx[ci] + drift_coef * vx[ci];
              c_py[ci] = sy[ci] + drift_coef * vy[ci];
              c_pz[ci] = sz[ci] + drift_coef * vz[ci];
            }
            px_ptr = c_px.data();
            py_ptr = c_py.data();
            pz_ptr = c_pz.data();
          }
          if (scale_mass) {
            if (static_cast<Eint>(c_pm.size()) < cnt)
              c_pm.resize(cnt);
            const Real *sm = ParticleMass + p0;
            if (clamp_mass) {
              for (Eint ci = 0; ci < cnt; ci++)
                c_pm[ci] = enzo::min(max_pm, sm[ci] * MassFactor);
            } else {
              for (Eint ci = 0; ci < cnt; ci++)
                c_pm[ci] = sm[ci] * MassFactor;
            }
            pm_ptr = c_pm.data();
          }
          PFORTRAN_NAME(cic_deposit)
          (px_ptr, py_ptr, pz_ptr, &GridRank, &cnt, pm_ptr, lbuf, LeftEdge, Dimension,
           Dimension + 1, Dimension + 2, &FCellSize, &FCloudSize);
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
        if (static_cast<Eint>(dpp_mass_vec.size()) < NumberOfParticles)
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
          PFORTRAN_NAME(ngp_deposit)(ParticlePosition[0], ParticlePosition[1], ParticlePosition[2],
                                     &GridRank, &NumberOfParticles, ParticleMassPointerSink,
                                     DepositFieldPointer, LeftEdge, Dimension, Dimension + 1,
                                     Dimension + 2, &FCellSize);
        } else {
          PFORTRAN_NAME(cic_deposit)(ParticlePosition[0], ParticlePosition[1], ParticlePosition[2],
                                     &GridRank, &NumberOfParticles, ParticleMassPointerSink,
                                     DepositFieldPointer, LeftEdge, Dimension, Dimension + 1,
                                     Dimension + 2, &FCellSize, &FCloudSize);
        }
      }

      /* Deposit particles. */

      if (SmoothField == FALSE) {
        if (ParticleSubgridDepositMode == NGP_DEPOSIT && CellSize > 1.5 * CloudSize) {
          PFORTRAN_NAME(ngp_deposit)
          (ParticlePosition[0], ParticlePosition[1], ParticlePosition[2], &GridRank,
           &NumberOfParticles, ParticleMassPointer, DepositFieldPointer, LeftEdge, Dimension,
           Dimension + 1, Dimension + 2, &FCellSize);
        } else {
          PFORTRAN_NAME(cic_deposit)
          (ParticlePosition[0], ParticlePosition[1], ParticlePosition[2], &GridRank,
           &NumberOfParticles, ParticleMassPointer, DepositFieldPointer, LeftEdge, Dimension,
           Dimension + 1, Dimension + 2, &FCellSize, &FCloudSize);
        }
      } else {
        PFORTRAN_NAME(smooth_deposit)
        (ParticlePosition[0], ParticlePosition[1], ParticlePosition[2], &GridRank,
         &NumberOfParticles, ParticleMassPointer, DepositFieldPointer, LeftEdge, Dimension,
         Dimension + 1, Dimension + 2, &FCellSize, &DepositPositionsParticleSmoothRadius);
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
                enzo::min(DepositParticleMaximumParticleMass, ParticleMassPointer[i]);
        }

        if (SmoothField == FALSE) {
          PFORTRAN_NAME(cic_deposit)(
              ActiveParticlePosition[0], ActiveParticlePosition[1], ActiveParticlePosition[2],
              &GridRank, &NumberOfActiveParticles, ActiveParticleMassPointer, DepositFieldPointer,
              LeftEdge, Dimension, Dimension + 1, Dimension + 2, &FCellSize, &FCloudSize);

        } else {
          PFORTRAN_NAME(smooth_deposit)(
              ActiveParticlePosition[0], ActiveParticlePosition[1], ActiveParticlePosition[2],
              &GridRank, &NumberOfActiveParticles, ActiveParticleMassPointer, DepositFieldPointer,
              LeftEdge, Dimension, Dimension + 1, Dimension + 2, &FCellSize,
              &DepositPositionsParticleSmoothRadius);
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

    /* If posting a receive, then record details of call. */

    if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
      CommunicationReceiveGridOne[CommunicationReceiveIndex] = this;
      CommunicationReceiveGridTwo[CommunicationReceiveIndex] = TargetGrid;
      CommunicationReceiveCallType[CommunicationReceiveIndex] = 3;
      CommunicationReceiveArgument[0][CommunicationReceiveIndex] = DepositTime;
      CommunicationReceiveArgumentInt[0][CommunicationReceiveIndex] = DepositField;
    }

    MPI_Status status;
    MPI_Datatype DataType = (sizeof(Real) == 4) ? MPI_FLOAT : MPI_DOUBLE;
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
      MPI_Irecv(DepositFieldPointer, Count, DataType, Source, MPI_SENDREGION_TAG, MPI_COMM_WORLD,
                CommunicationReceiveMPI_Request + CommunicationReceiveIndex);
      CommunicationReceiveBuffer[CommunicationReceiveIndex] = DepositFieldPointer;
      CommunicationReceiveDependsOn[CommunicationReceiveIndex] =
          CommunicationReceiveCurrentDependsOn;
      CommunicationReceiveIndex++;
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
        const Eint d0 = Dimension[0], d1 = Dimension[1], d2 = Dimension[2];
        const Eint total = d0 * d1 * d2;
        const std::size_t rbytes = static_cast<std::size_t>(total) * sizeof(Real);
        Real *d_recv = nullptr;
        if (enzo::target::unified_memory_compiled()) {
          d_recv = DepositFieldPointer;
        } else {
          d_recv = static_cast<Real *>(enzo::device_pool::alloc_device_slab(rbytes));
          enzo::device_pool::memcpy_h2d(d_recv, DepositFieldPointer, rbytes, 0, fgi);
        }
        const Eint od0 = OriginalDimension[0], od1 = OriginalDimension[1];
        const Eint off0 = static_cast<Eint>(Offset[0]);
        const Eint off1 = static_cast<Eint>(Offset[1]);
        const Eint off2 = static_cast<Eint>(Offset[2]);
        const Eint plane = d0 * d1;
        enzo::exec::ExecPolicy pol;
        pol.allow_gpu = true;
        enzo::exec::parallel_for_1d(total, pol, [=](Eint idx1) {
          const Eint kk = idx1 / plane;
          const Eint rem = idx1 - kk * plane;
          const Eint jj = rem / d0;
          const Eint ii = rem - jj * d0;
          const std::size_t idx2 =
              (static_cast<std::size_t>(kk + off2) * od1 + static_cast<std::size_t>(jj + off1)) *
                  od0 +
              static_cast<std::size_t>(ii + off0);
          d_dst[idx2] += d_recv[idx1];
        });
        if (!enzo::target::unified_memory_compiled()) {
          enzo::device_pool::free_device_slab(d_recv, rbytes);
        }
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

      delete[] DepositFieldPointer;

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
  Eint size;
};

struct DppPairDesc {
  const FLOAT *px, *py, *pz;
  const Real *vx, *vy, *vz;
  const Real *pm;
  Real *d_field;
  enzo::cic::DepositParams dp;
  Eint npart;
};

struct DppTile {
  Eint desc_idx;
  Eint start_idx;
};

inline std::size_t dpp_align128(std::size_t n) noexcept {
  return (n + std::size_t(127)) & ~std::size_t(127);
}

}  // namespace

bool EnzoGpuBatch::DepositParticleMassFieldLevelDevice(HierarchyEntry *Grids[], Eint StartGrid,
                                                       Eint EndGrid, FLOAT EvaluateTime) {
  if (!enzo::target::gpu_active() || NumberOfProcessors != 1 || Grids == NULL ||
      EndGrid <= StartGrid) {
    return false;
  }

  /* Validate all target grids and descendants before mutating. */
  std::vector<HierarchyEntry *> stack;
  stack.reserve(128);
  for (Eint g1 = StartGrid; g1 < EndGrid; ++g1) {
    grid *tg = Grids[g1]->GridData;
    if (tg->GridRank != 3 || tg->ProcessorNumber != MyProcessorNumber ||
        tg->NumberOfActiveParticles > 0) {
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
        if (cur->GridData->GridRank != 3 || cur->GridData->ProcessorNumber != MyProcessorNumber ||
            cur->GridData->NumberOfActiveParticles > 0) {
          return false;
        }
        if (cur->NextGridThisLevel != NULL)
          stack.push_back(cur->NextGridThisLevel);
        if (cur->NextGridNextLevel != NULL)
          stack.push_back(cur->NextGridNextLevel);
      }
    }
  }

  constexpr Eint kTile = 256;
  std::vector<DppZeroDesc> h_zeros;
  std::vector<DppTile> h_ztiles;
  std::vector<DppPairDesc> h_pairs;
  std::vector<DppTile> h_ptiles;
  h_zeros.reserve(static_cast<std::size_t>(EndGrid - StartGrid));
  h_pairs.reserve(static_cast<std::size_t>(EndGrid - StartGrid) * 4);

  auto add_pair = [&](grid *src, grid *target, FLOAT TimeMidStep, Real *d_target_field) {
    if (src->NumberOfParticles <= 0) {
      return;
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
    const bool use_ngp =
        (ParticleSubgridDepositMode == NGP_DEPOSIT && CellSize > 1.5 * CloudSize);
    src->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
    DppPairDesc pd{};
    pd.px = src->GetDeviceParticlePosition(0);
    pd.py = src->GetDeviceParticlePosition(1);
    pd.pz = src->GetDeviceParticlePosition(2);
    pd.vx = src->GetDeviceParticleVelocity(0);
    pd.vy = src->GetDeviceParticleVelocity(1);
    pd.vz = src->GetDeviceParticleVelocity(2);
    pd.pm = src->GetDeviceParticleMass();
    pd.d_field = d_target_field;
    pd.dp = enzo::cic::make_deposit_params(3, target->GravitatingMassFieldParticlesDimension,
                                           target->GravitatingMassFieldParticlesLeftEdge, CellSize,
                                           CloudSize, drift_coef, MassFactor, false, Real(0.0),
                                           use_ngp);
    pd.npart = src->NumberOfParticles;
    if (pd.px == nullptr || pd.pm == nullptr || pd.d_field == nullptr) {
      return;
    }
    const Eint pidx = static_cast<Eint>(h_pairs.size());
    h_pairs.push_back(pd);
    for (Eint s0 = 0; s0 < pd.npart; s0 += kTile) {
      h_ptiles.push_back({pidx, s0});
    }
  };

  for (Eint g1 = StartGrid; g1 < EndGrid; ++g1) {
    HierarchyEntry *he = Grids[g1];
    grid *tg = he->GridData;
    FLOAT TimeMidStep = EvaluateTime;
    if (TimeMidStep < 0) {
      TimeMidStep = tg->Time + 0.5 * tg->dtFixed;
    }
    if (tg->InitializeGravitatingMassFieldParticles(RefineBy) == FAIL) {
      ENZO_FAIL("Error in grid->InitializeGravitatingMassFieldParticles.\n");
    }
    const Eint gsize = tg->GravitatingMassFieldParticlesDimension[0] *
                       tg->GravitatingMassFieldParticlesDimension[1] *
                       tg->GravitatingMassFieldParticlesDimension[2];
    tg->EnsureGravMassParticlesSlab(gsize, false);
    tg->RequireOnDevice(enzo::target::kGravMassParticles,
                        enzo::target::AccessMode::kWriteOverwrite);
    Real *d_field = tg->GetDeviceGravitatingMassFieldParticles();
    if (d_field == nullptr) {
      return false;
    }
    const Eint zidx = static_cast<Eint>(h_zeros.size());
    h_zeros.push_back({d_field, gsize});
    for (Eint s0 = 0; s0 < gsize; s0 += kTile) {
      h_ztiles.push_back({zidx, s0});
    }

    add_pair(tg, tg, TimeMidStep, d_field);
    if (he->NextGridNextLevel != NULL) {
      stack.push_back(he->NextGridNextLevel);
      while (!stack.empty()) {
        HierarchyEntry *cur = stack.back();
        stack.pop_back();
        add_pair(cur->GridData, tg, TimeMidStep, d_field);
        if (cur->NextGridThisLevel != NULL)
          stack.push_back(cur->NextGridThisLevel);
        if (cur->NextGridNextLevel != NULL)
          stack.push_back(cur->NextGridNextLevel);
      }
    }
  }

  if (h_ztiles.empty() && h_ptiles.empty()) {
    return true;
  }

  const std::size_t b_z = h_zeros.empty() ? sizeof(DppZeroDesc) : (h_zeros.size() * sizeof(DppZeroDesc));
  const std::size_t b_zt = h_ztiles.empty() ? sizeof(DppTile) : (h_ztiles.size() * sizeof(DppTile));
  const std::size_t b_p = h_pairs.empty() ? sizeof(DppPairDesc) : (h_pairs.size() * sizeof(DppPairDesc));
  const std::size_t b_pt = h_ptiles.empty() ? sizeof(DppTile) : (h_ptiles.size() * sizeof(DppTile));
  const std::size_t o_z = 0;
  const std::size_t o_zt = dpp_align128(b_z);
  const std::size_t o_p = dpp_align128(o_zt + b_zt);
  const std::size_t o_pt = dpp_align128(o_p + b_p);
  const std::size_t total_bytes = dpp_align128(o_pt + b_pt);

  std::uint8_t *d_pack = nullptr;
  if (enzo::target::unified_memory_compiled()) {
    std::vector<std::uint8_t> h_pack(total_bytes, 0);
    if (!h_zeros.empty()) std::memcpy(h_pack.data() + o_z, h_zeros.data(), b_z);
    if (!h_ztiles.empty()) std::memcpy(h_pack.data() + o_zt, h_ztiles.data(), b_zt);
    if (!h_pairs.empty()) std::memcpy(h_pack.data() + o_p, h_pairs.data(), b_p);
    if (!h_ptiles.empty()) std::memcpy(h_pack.data() + o_pt, h_ptiles.data(), b_pt);
    d_pack = h_pack.data();
    const auto *d_z = reinterpret_cast<const DppZeroDesc *>(d_pack + o_z);
    const auto *d_zt = reinterpret_cast<const DppTile *>(d_pack + o_zt);
    const auto *d_p = reinterpret_cast<const DppPairDesc *>(d_pack + o_p);
    const auto *d_pt = reinterpret_cast<const DppTile *>(d_pack + o_pt);
    if (!h_ztiles.empty()) {
      const std::uint32_t nthr = static_cast<std::uint32_t>(h_ztiles.size() * kTile);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_z, d_zt)
#endif
      for (std::uint32_t wi = 0; wi < nthr; ++wi) {
        const std::uint32_t bid = wi >> 8;
        const Eint tid = static_cast<Eint>(wi & 255u);
        const DppTile tile = d_zt[bid];
        const DppZeroDesc zd = d_z[tile.desc_idx];
        const Eint idx = tile.start_idx + tid;
        if (idx < zd.size) {
          zd.d_ptr[idx] = Real(0.0);
        }
      }
    }
    if (!h_ptiles.empty()) {
      const std::uint32_t nthr = static_cast<std::uint32_t>(h_ptiles.size() * kTile);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_p, d_pt)
#endif
      for (std::uint32_t wi = 0; wi < nthr; ++wi) {
        const std::uint32_t bid = wi >> 8;
        const Eint tid = static_cast<Eint>(wi & 255u);
        const DppTile tile = d_pt[bid];
        const DppPairDesc pd = d_p[tile.desc_idx];
        const Eint pidx = tile.start_idx + tid;
        if (pidx < pd.npart) {
          const FLOAT py = (pd.py != nullptr) ? pd.py[pidx] : FLOAT(0.0);
          const FLOAT pz = (pd.pz != nullptr) ? pd.pz[pidx] : FLOAT(0.0);
          const Real vx = (pd.vx != nullptr) ? pd.vx[pidx] : Real(0.0);
          const Real vy = (pd.vy != nullptr) ? pd.vy[pidx] : Real(0.0);
          const Real vz = (pd.vz != nullptr) ? pd.vz[pidx] : Real(0.0);
          enzo::cic::deposit_particle_nd<true>(pd.px[pidx], py, pz, vx, vy, vz, pd.pm[pidx], pd.dp,
                                               pd.d_field);
        }
      }
    }
    return true;
  }

  enzo::device_pool::ScopedStagingBuffer stage(total_bytes);
  if (!h_zeros.empty()) std::memcpy(stage.host() + o_z, h_zeros.data(), b_z);
  if (!h_ztiles.empty()) std::memcpy(stage.host() + o_zt, h_ztiles.data(), b_zt);
  if (!h_pairs.empty()) std::memcpy(stage.host() + o_p, h_pairs.data(), b_p);
  if (!h_ptiles.empty()) std::memcpy(stage.host() + o_pt, h_ptiles.data(), b_pt);
  stage.upload(total_bytes, 0, enzo::target::FieldGroupIndex::kCount);
  d_pack = stage.device();

  const auto *d_z = reinterpret_cast<const DppZeroDesc *>(d_pack + o_z);
  const auto *d_zt = reinterpret_cast<const DppTile *>(d_pack + o_zt);
  const auto *d_p = reinterpret_cast<const DppPairDesc *>(d_pack + o_p);
  const auto *d_pt = reinterpret_cast<const DppTile *>(d_pack + o_pt);

  /* Kernel 1: Batch-zero all target GravitatingMassFieldParticles slabs on GPU. */
  if (!h_ztiles.empty()) {
    const std::uint32_t nthr = static_cast<std::uint32_t>(h_ztiles.size() * kTile);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_z, d_zt)
#endif
    for (std::uint32_t wi = 0; wi < nthr; ++wi) {
      const std::uint32_t bid = wi >> 8;
      const Eint tid = static_cast<Eint>(wi & 255u);
      const DppTile tile = d_zt[bid];
      const DppZeroDesc zd = d_z[tile.desc_idx];
      const Eint idx = tile.start_idx + tid;
      if (idx < zd.size) {
        zd.d_ptr[idx] = Real(0.0);
      }
    }
  }

  /* Kernel 2: Batch-deposit all local + descendant particles into GravitatingMassFieldParticles. */
  if (!h_ptiles.empty()) {
    const std::uint32_t nthr = static_cast<std::uint32_t>(h_ptiles.size() * kTile);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_p, d_pt)
#endif
    for (std::uint32_t wi = 0; wi < nthr; ++wi) {
      const std::uint32_t bid = wi >> 8;
      const Eint tid = static_cast<Eint>(wi & 255u);
      const DppTile tile = d_pt[bid];
      const DppPairDesc pd = d_p[tile.desc_idx];
      const Eint pidx = tile.start_idx + tid;
      if (pidx < pd.npart) {
        const FLOAT py = (pd.py != nullptr) ? pd.py[pidx] : FLOAT(0.0);
        const FLOAT pz = (pd.pz != nullptr) ? pd.pz[pidx] : FLOAT(0.0);
        const Real vx = (pd.vx != nullptr) ? pd.vx[pidx] : Real(0.0);
        const Real vy = (pd.vy != nullptr) ? pd.vy[pidx] : Real(0.0);
        const Real vz = (pd.vz != nullptr) ? pd.vz[pidx] : Real(0.0);
        enzo::cic::deposit_particle_nd<true>(pd.px[pidx], py, pz, vx, vy, vz, pd.pm[pidx], pd.dp,
                                             pd.d_field);
      }
    }
  }
  return true;
}

namespace {

struct StarScanGridDesc {
  const Eint *d_type;
  Eint npart;
  Eint orig_idx;
};

struct StarScanTile {
  Eint desc_idx;
  Eint start_idx;
};

}  // namespace

void EnzoGpuBatch::ScanNewStarParticleCandidatesDevice(grid *const *grids, Eint ngrids,
                                                       std::uint8_t *out_status) {
  if (ngrids <= 0 || grids == nullptr || out_status == nullptr) {
    return;
  }
  for (Eint i = 0; i < ngrids; ++i) {
    out_status[i] = 2;
  }
  if (!enzo::target::gpu_active()) {
    return;
  }

  constexpr Eint kTile = 256;
  std::vector<StarScanGridDesc> h_descs;
  std::vector<StarScanTile> h_tiles;
  h_descs.reserve(static_cast<std::size_t>(ngrids));

  for (Eint i = 0; i < ngrids; ++i) {
    grid *g = grids[i];
    if (g == nullptr || g->NumberOfParticles <= 0) {
      out_status[i] = 0;
      continue;
    }
    const auto res = g->DeviceState_.residency(enzo::target::FieldGroupIndex::kParticles);
    if ((res == enzo::target::Residency::kDeviceValid ||
         res == enzo::target::Residency::kBothValid) &&
        g->GetDeviceParticleType() != nullptr) {
      const Eint di = static_cast<Eint>(h_descs.size());
      h_descs.push_back({g->GetDeviceParticleType(), g->NumberOfParticles, i});
      for (Eint p0 = 0; p0 < g->NumberOfParticles; p0 += kTile) {
        h_tiles.push_back({di, p0});
      }
    }
  }

  if (h_descs.empty() || h_tiles.empty()) {
    return;
  }

  auto align16 = [](std::size_t n) noexcept -> std::size_t { return (n + 15u) & ~std::size_t(15u); };
  const std::size_t desc_bytes = h_descs.size() * sizeof(StarScanGridDesc);
  const std::size_t tile_bytes = h_tiles.size() * sizeof(StarScanTile);
  const std::size_t flag_bytes = h_descs.size() * sizeof(std::int32_t);
  const std::size_t off_tiles = align16(desc_bytes);
  const std::size_t off_flags = align16(off_tiles + tile_bytes);
  const std::size_t total_bytes = align16(off_flags + flag_bytes);

  enzo::device_pool::ScopedStagingBuffer stage(total_bytes);
  std::memcpy(stage.host(), h_descs.data(), desc_bytes);
  std::memcpy(stage.host() + off_tiles, h_tiles.data(), tile_bytes);
  std::memset(stage.host() + off_flags, 0, flag_bytes);
  stage.upload(total_bytes, 0, enzo::target::FieldGroupIndex::kCount);

  std::uint8_t *d_pack = stage.device();
  const auto *d_descs = reinterpret_cast<const StarScanGridDesc *>(d_pack);
  const auto *d_tiles = reinterpret_cast<const StarScanTile *>(d_pack + off_tiles);
  auto *d_flags = reinterpret_cast<std::int32_t *>(d_pack + off_flags);
  const std::uint32_t nthr = static_cast<std::uint32_t>(h_tiles.size() * kTile);
  const Eint rad_fb = (StarParticleRadiativeFeedback == TRUE) ? 1 : 0;

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_descs, d_tiles, d_flags)
#endif
  for (std::uint32_t wi = 0; wi < nthr; ++wi) {
    const std::uint32_t bid = wi >> 8;
    const Eint tid = static_cast<Eint>(wi & 255u);
    const StarScanTile tile = d_tiles[bid];
    const StarScanGridDesc gd = d_descs[tile.desc_idx];
    const Eint pidx = tile.start_idx + tid;
    if (pidx < gd.npart) {
      const Eint pt = gd.d_type[pidx];
      if (pt == -PARTICLE_TYPE_SINGLE_STAR || pt == -PARTICLE_TYPE_BLACK_HOLE ||
          pt == -PARTICLE_TYPE_CLUSTER || pt == -PARTICLE_TYPE_COLOR_STAR ||
          pt == -PARTICLE_TYPE_SIMPLE_SOURCE || pt == PARTICLE_TYPE_MBH ||
          pt == -PARTICLE_TYPE_MBH || (rad_fb != 0 && pt == PARTICLE_TYPE_STAR)) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
        d_flags[tile.desc_idx] = 1;
      }
    }
  }

  stage.download_slice(off_flags, flag_bytes, 0, enzo::target::FieldGroupIndex::kCount);
  const auto *h_flags = reinterpret_cast<const std::int32_t *>(stage.host() + off_flags);

  for (std::size_t di = 0; di < h_descs.size(); ++di) {
    out_status[h_descs[di].orig_idx] = (h_flags[di] != 0) ? 1 : 0;
  }
}

namespace {

struct DevicePMFFLevelCache {
  bool valid = false;
  Eint level = -1;
  std::vector<grid *> grids;
  std::vector<std::int64_t> word_offs;
  std::uint32_t *d_bits = nullptr;
  std::size_t bits_bytes = 0;

  void Release() noexcept {
    if (d_bits != nullptr) {
      enzo::device_pool::free_device_slab(d_bits, bits_bytes);
      d_bits = nullptr;
      bits_bytes = 0;
    }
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
  Eint npart;
  Eint gsize;
  Eint nwords;
  Eint grid_idx;
};

struct PmffTile {
  Eint desc_idx;
  Eint start_idx;
};

}  // namespace

void EnzoGpuBatch::ReleaseDevicePMFFBitmask() noexcept { GetDevicePMFFCache().Release(); }

bool EnzoGpuBatch::TryConsumeDevicePMFFBitmask(Eint level, grid *const *grids, Eint ngrids,
                                               const std::uint32_t *&d_bits_out,
                                               std::int64_t *per_grid_word_off_out) {
  d_bits_out = nullptr;
  DevicePMFFLevelCache &c = GetDevicePMFFCache();
  if (!c.valid || c.level != level || static_cast<Eint>(c.grids.size()) != ngrids) {
    return false;
  }
  for (Eint i = 0; i < ngrids; ++i) {
    if (c.grids[static_cast<std::size_t>(i)] != grids[i]) {
      return false;
    }
  }
  for (Eint i = 0; i < ngrids; ++i) {
    per_grid_word_off_out[i] = c.word_offs[static_cast<std::size_t>(i)];
  }
  d_bits_out = c.d_bits;
  return true;
}

bool EnzoGpuBatch::DepositParticleMassFlaggingFieldLevelDevice(LevelHierarchyEntry *LevelArray[],
                                                               Eint level, Eint ParticleMassMethod,
                                                               Eint MustRefineMethod) {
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
      EquationOfState != 0 || GadgetEquilibriumCooling || CRModel || HydroMethod == Zeus_Hydro ||
      UseMHD || NumberOfBufferZones < 0 || NumberOfBufferZones > 2) {
    return false;
  }
  for (Eint m = 0; m < MAX_FLAGGING_METHODS; ++m) {
    const Eint cm = CellFlaggingMethod[m];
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
      for (Eint d = 0; d < 3; ++d) {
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

  const Eint nloc = static_cast<Eint>(local_grids.size());
  DevicePMFFLevelCache &cache = GetDevicePMFFCache();
  cache.level = level;
  cache.grids = local_grids;
  cache.word_offs.assign(static_cast<std::size_t>(nloc), -1);

  const Real thresh4 = static_cast<Real>(
      MinimumMassForRefinement[ParticleMassMethod] *
      enzo::pow(RefineBy, level * MinimumMassForRefinementLevelExponent[ParticleMassMethod]));
  const Real max_pmass = Real(0.99999) * thresh4;

  constexpr Eint kTile = 256;
  std::vector<PmffGridDesc> h_descs;
  std::vector<PmffTile> h_ptiles;
  std::vector<PmffTile> h_wtiles;
  h_descs.reserve(static_cast<std::size_t>(nloc));

  std::size_t total_pmff_elems = 0;
  std::size_t total_bit_words = 0;
  std::vector<std::size_t> pmff_off_elems;
  std::vector<std::size_t> bit_off_words;

  for (Eint gi = 0; gi < nloc; ++gi) {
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
    const Eint gsize = g->GridDimension[0] * g->GridDimension[1] * g->GridDimension[2];
    const Eint nwords = (gsize + 31) >> 5;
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

    const Eint di = static_cast<Eint>(h_descs.size());
    h_descs.push_back(gd);
    pmff_off_elems.push_back(total_pmff_elems);
    bit_off_words.push_back(total_bit_words);
    total_pmff_elems += static_cast<std::size_t>(gsize);
    total_bit_words += static_cast<std::size_t>(nwords);

    for (Eint p0 = 0; p0 < gd.npart; p0 += kTile) {
      h_ptiles.push_back({di, p0});
    }
    for (Eint w0 = 0; w0 < nwords; w0 += kTile) {
      h_wtiles.push_back({di, w0});
    }
  }

  if (h_descs.empty()) {
    cache.valid = true;
    return true;
  }

  const std::size_t pmff_bytes = total_pmff_elems * sizeof(Real);
  const std::size_t bits_bytes = total_bit_words * sizeof(std::uint32_t);
  auto *d_pmff_base = static_cast<Real *>(enzo::device_pool::alloc_device_slab(pmff_bytes));
  auto *d_bits_base =
      static_cast<std::uint32_t *>(enzo::device_pool::alloc_device_slab(bits_bytes));
  enzo::device_pool::zero_device_slab(d_pmff_base, pmff_bytes);

  for (std::size_t di = 0; di < h_descs.size(); ++di) {
    h_descs[di].d_pmff = d_pmff_base + pmff_off_elems[di];
    h_descs[di].d_bits = d_bits_base + bit_off_words[di];
  }

  const std::size_t b_descs = h_descs.size() * sizeof(PmffGridDesc);
  const std::size_t b_pt = h_ptiles.size() * sizeof(PmffTile);
  const std::size_t b_wt = h_wtiles.size() * sizeof(PmffTile);
  const std::size_t b_any = h_descs.size() * sizeof(std::int32_t);
  const std::size_t o_descs = 0;
  const std::size_t o_pt = dpp_align128(b_descs);
  const std::size_t o_wt = dpp_align128(o_pt + b_pt);
  const std::size_t o_any = dpp_align128(o_wt + b_wt);
  const std::size_t stage_bytes = dpp_align128(o_any + b_any);

  enzo::device_pool::ScopedStagingBuffer stage(stage_bytes);
  std::memcpy(stage.host() + o_descs, h_descs.data(), b_descs);
  std::memcpy(stage.host() + o_pt, h_ptiles.data(), b_pt);
  std::memcpy(stage.host() + o_wt, h_wtiles.data(), b_wt);
  std::memset(stage.host() + o_any, 0, b_any);
  stage.upload(stage_bytes, 0, enzo::target::FieldGroupIndex::kCount);

  const auto *d_descs = reinterpret_cast<const PmffGridDesc *>(stage.device() + o_descs);
  const auto *d_pt = reinterpret_cast<const PmffTile *>(stage.device() + o_pt);
  const auto *d_wt = reinterpret_cast<const PmffTile *>(stage.device() + o_wt);
  auto *d_any = reinterpret_cast<std::int32_t *>(stage.device() + o_any);

  /* Kernel 1: Batch CIC-deposit all particles on this level into d_pmff_base. */
  const std::uint32_t nthr_p = static_cast<std::uint32_t>(h_ptiles.size() * kTile);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_descs, d_pt)
#endif
  for (std::uint32_t wi = 0; wi < nthr_p; ++wi) {
    const std::uint32_t bid = wi >> 8;
    const Eint tid = static_cast<Eint>(wi & 255u);
    const PmffTile tile = d_pt[bid];
    const PmffGridDesc gd = d_descs[tile.desc_idx];
    const Eint pidx = tile.start_idx + tid;
    if (pidx < gd.npart) {
      enzo::cic::deposit_particle_nd<true>(gd.px[pidx], gd.py[pidx], gd.pz[pidx], Real(0.0),
                                           Real(0.0), Real(0.0), gd.pm[pidx], gd.dp, gd.d_pmff);
    }
  }

  /* Kernel 2: Threshold d_pmff_base > thresh4 into 1-bit-per-cell words (1 thread per 32 cells,
     0 atomics for bit packing) and flag d_any[desc_idx] when non-zero. */
  const std::uint32_t nthr_w = static_cast<std::uint32_t>(h_wtiles.size() * kTile);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_descs, d_wt, d_any)
#endif
  for (std::uint32_t wi = 0; wi < nthr_w; ++wi) {
    const std::uint32_t bid = wi >> 8;
    const Eint tid = static_cast<Eint>(wi & 255u);
    const PmffTile tile = d_wt[bid];
    const PmffGridDesc gd = d_descs[tile.desc_idx];
    const Eint widx = tile.start_idx + tid;
    if (widx < gd.nwords) {
      const Eint c0 = widx << 5;
      const Eint rem = gd.gsize - c0;
      const Eint cnt = (rem < 32) ? rem : 32;
      std::uint32_t mask = 0u;
      for (Eint b = 0; b < cnt; ++b) {
        if (gd.d_pmff[c0 + b] > thresh4) {
          mask |= (1u << b);
        }
      }
      gd.d_bits[widx] = mask;
      if (mask != 0u) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
        d_any[tile.desc_idx] = 1;
      }
    }
  }

  stage.download_slice(o_any, b_any, 0, enzo::target::FieldGroupIndex::kCount);
  const auto *h_any = reinterpret_cast<const std::int32_t *>(stage.host() + o_any);
  enzo::device_pool::free_device_slab(d_pmff_base, pmff_bytes);

  bool any_grid_hit = false;
  for (std::size_t di = 0; di < h_descs.size(); ++di) {
    if (h_any[di] != 0) {
      cache.word_offs[static_cast<std::size_t>(h_descs[di].grid_idx)] =
          static_cast<std::int64_t>(bit_off_words[di]);
      any_grid_hit = true;
    }
  }

  if (any_grid_hit) {
    cache.d_bits = d_bits_base;
    cache.bits_bytes = bits_bytes;
  } else {
    enzo::device_pool::free_device_slab(d_bits_base, bits_bytes);
    cache.d_bits = nullptr;
    cache.bits_bytes = 0;
  }
  cache.valid = true;
  return true;
}

namespace {

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp declare target
#endif

inline std::size_t pslab_align_bytes(std::size_t bytes) noexcept {
  constexpr std::size_t kA = enzo::target::kSlabAlignBytes;
  return (bytes == 0) ? 0 : (((bytes + kA - 1) / kA) * kA);
}

inline void copy_one_particle_3d(const std::uint8_t *src_slab, Eint src_cap, Eint src_idx,
                                 std::uint8_t *dst_slab, Eint dst_cap, Eint dst_idx, Eint nattr,
                                 Real mass_scale, bool apply_scale) noexcept {
  const std::size_t sc = static_cast<std::size_t>(src_cap);
  const std::size_t dc = static_cast<std::size_t>(dst_cap);
  const std::size_t s_pos_b = pslab_align_bytes(sc * sizeof(FLOAT));
  const std::size_t s_real_b = pslab_align_bytes(sc * sizeof(Real));
  const std::size_t s_pint_b = pslab_align_bytes(sc * sizeof(PINT));
  const std::size_t s_eint_b = pslab_align_bytes(sc * sizeof(Eint));
  const std::size_t d_pos_b = pslab_align_bytes(dc * sizeof(FLOAT));
  const std::size_t d_real_b = pslab_align_bytes(dc * sizeof(Real));
  const std::size_t d_pint_b = pslab_align_bytes(dc * sizeof(PINT));
  const std::size_t d_eint_b = pslab_align_bytes(dc * sizeof(Eint));

  for (Eint d = 0; d < 3; ++d) {
    reinterpret_cast<FLOAT *>(dst_slab + static_cast<std::size_t>(d) * d_pos_b)[dst_idx] =
        reinterpret_cast<const FLOAT *>(src_slab + static_cast<std::size_t>(d) * s_pos_b)[src_idx];
  }
  const std::size_t s_vel0 = 3 * s_pos_b;
  const std::size_t d_vel0 = 3 * d_pos_b;
  for (Eint d = 0; d < 3; ++d) {
    reinterpret_cast<Real *>(dst_slab + d_vel0 + static_cast<std::size_t>(d) * d_real_b)[dst_idx] =
        reinterpret_cast<const Real *>(src_slab + s_vel0 +
                                       static_cast<std::size_t>(d) * s_real_b)[src_idx];
  }
  const std::size_t s_mass = s_vel0 + 3 * s_real_b;
  const std::size_t d_mass = d_vel0 + 3 * d_real_b;
  const Real m = reinterpret_cast<const Real *>(src_slab + s_mass)[src_idx];
  reinterpret_cast<Real *>(dst_slab + d_mass)[dst_idx] = apply_scale ? (m * mass_scale) : m;

  const std::size_t s_num = s_mass + s_real_b;
  const std::size_t d_num = d_mass + d_real_b;
  reinterpret_cast<PINT *>(dst_slab + d_num)[dst_idx] =
      reinterpret_cast<const PINT *>(src_slab + s_num)[src_idx];

  const std::size_t s_type = s_num + s_pint_b;
  const std::size_t d_type = d_num + d_pint_b;
  reinterpret_cast<Eint *>(dst_slab + d_type)[dst_idx] =
      reinterpret_cast<const Eint *>(src_slab + s_type)[src_idx];

  const std::size_t s_attr0 = s_type + s_eint_b;
  const std::size_t d_attr0 = d_type + d_eint_b;
  for (Eint a = 0; a < nattr; ++a) {
    reinterpret_cast<Real *>(dst_slab + d_attr0 + static_cast<std::size_t>(a) * d_real_b)[dst_idx] =
        reinterpret_cast<const Real *>(src_slab + s_attr0 +
                                       static_cast<std::size_t>(a) * s_real_b)[src_idx];
  }
}

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp end declare target
#endif

struct MoveCopyDesc {
  const std::uint8_t *src_slab;
  std::uint8_t *dst_slab;
  Eint src_cap;
  Eint dst_cap;
  Eint npart;
  Eint dst_off;
  Real mass_scale;
  Eint apply_scale;
};

struct MoveTile {
  Eint desc_idx;
  Eint start_idx;
};

struct SibScanDesc {
  const FLOAT *px;
  const FLOAT *py;
  const FLOAT *pz;
  FLOAT cle0, cle1, cle2;
  FLOAT inv_cw0, inv_cw1, inv_cw2;
  Eint gs0, ge0, gs1, ge1, gs2, ge2;
  Eint npart;
  Eint grid_idx;
};

struct DistChildBox {
  Eint si0, ei0, si1, ei1, si2, ei2;
  Eint sid;
};

struct DistParDesc {
  const std::uint8_t *src_slab;
  const FLOAT *px;
  const FLOAT *py;
  const FLOAT *pz;
  FLOAT cle0, cle1, cle2;
  FLOAT inv_cw0, inv_cw1, inv_cw2;
  Eint gs0, ge0, gs1, ge1, gs2, ge2;
  Eint src_cap;
  Eint npart;
  Eint part_off;
  Eint child_start;
  Eint child_end;
  Real mass_inc;
  Eint par_idx;
};

struct DistDstDesc {
  std::uint8_t *d_slab;
  Eint cap;
  Eint pad;
};

}  // namespace

bool EnzoGpuBatch::MoveAllParticlesLevelDevice(grid *const *parents, const Eint *child_offsets,
                                               const Eint *child_counts, grid *const *children,
                                               Eint ngroups) {
  if (!enzo::target::gpu_active() || enzo::target::unified_memory_compiled() || ngroups <= 0 ||
      parents == nullptr || child_offsets == nullptr || child_counts == nullptr ||
      children == nullptr) {
    return false;
  }

  const Eint nattr = NumberOfParticleAttributes;
  if (nattr < 0 || nattr > MAX_NUMBER_OF_PARTICLE_ATTRIBUTES) {
    return false;
  }

  /* Validate all groups and stage any host-only sources to device before allocating outputs. */
  struct ActiveGroup {
    grid *parent;
    Eint child_off;
    Eint child_cnt;
    Eint total_p;
    Real mass_decrease;
    std::uint8_t *d_new_slab;
    std::size_t new_bytes;
  };
  std::vector<ActiveGroup> active_groups;
  active_groups.reserve(static_cast<std::size_t>(ngroups));

  for (Eint gi = 0; gi < ngroups; ++gi) {
    grid *par = parents[gi];
    const Eint coff = child_offsets[gi];
    const Eint ccnt = child_counts[gi];
    if (par == nullptr || ccnt < 1) {
      return false;
    }
    if (par->GridRank != 3 || par->ProcessorNumber != MyProcessorNumber ||
        par->NumberOfActiveParticles > 0) {
      return false;
    }
    Eint sub_np = 0;
    for (Eint ci = 0; ci < ccnt; ++ci) {
      grid *ch = children[coff + ci];
      if (ch == nullptr || ch->GridRank != 3 || ch->ProcessorNumber != MyProcessorNumber ||
          ch->NumberOfActiveParticles > 0) {
        return false;
      }
      sub_np += ch->NumberOfParticles;
    }
    if (sub_np == 0) {
      continue;
    }
    Real ref[MAX_DIMENSION] = {1, 1, 1};
    par->ComputeRefinementFactorsFloat(children[coff], ref);
    Real mass_dec = ref[0] * ref[1] * ref[2];
    mass_dec = Real(1.0) / mass_dec;

    if (par->NumberOfParticles > 0) {
      par->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
      if (par->GetDeviceParticleSlab() == nullptr ||
          par->GetParticleSlabCapacity() < par->NumberOfParticles ||
          par->ParticleSlabNumAttributes_ != nattr) {
        return false;
      }
    }
    for (Eint ci = 0; ci < ccnt; ++ci) {
      grid *ch = children[coff + ci];
      if (ch->NumberOfParticles > 0) {
        ch->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
        if (ch->GetDeviceParticleSlab() == nullptr ||
            ch->GetParticleSlabCapacity() < ch->NumberOfParticles ||
            ch->ParticleSlabNumAttributes_ != nattr) {
          return false;
        }
      }
    }
    active_groups.push_back(
        {par, coff, ccnt, par->NumberOfParticles + sub_np, mass_dec, nullptr, 0});
  }

  if (active_groups.empty()) {
    return true;
  }

  constexpr Eint kTile = 256;
  std::vector<MoveCopyDesc> h_descs;
  std::vector<MoveTile> h_tiles;
  h_descs.reserve(active_groups.size() * 4);

  std::size_t pos_off[MAX_DIMENSION], vel_off[MAX_DIMENSION];
  std::size_t mass_off = 0, num_off = 0, type_off = 0;
  std::size_t attr_off[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];

  for (ActiveGroup &ag : active_groups) {
    grid::ComputeParticleSlabLayout(ag.total_p, 3, nattr, pos_off, vel_off, mass_off, num_off,
                                    type_off, attr_off, ag.new_bytes);
    ag.d_new_slab = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(ag.new_bytes));
    Eint running_off = 0;
    if (ag.parent->NumberOfParticles > 0) {
      const Eint di = static_cast<Eint>(h_descs.size());
      h_descs.push_back({ag.parent->GetDeviceParticleSlab(), ag.d_new_slab,
                         ag.parent->GetParticleSlabCapacity(), ag.total_p,
                         ag.parent->NumberOfParticles, 0, Real(1.0), 0});
      for (Eint p0 = 0; p0 < ag.parent->NumberOfParticles; p0 += kTile) {
        h_tiles.push_back({di, p0});
      }
      running_off += ag.parent->NumberOfParticles;
    }
    for (Eint ci = 0; ci < ag.child_cnt; ++ci) {
      grid *ch = children[ag.child_off + ci];
      if (ch->NumberOfParticles <= 0) {
        continue;
      }
      const Eint di = static_cast<Eint>(h_descs.size());
      h_descs.push_back({ch->GetDeviceParticleSlab(), ag.d_new_slab, ch->GetParticleSlabCapacity(),
                         ag.total_p, ch->NumberOfParticles, running_off, ag.mass_decrease, 1});
      for (Eint p0 = 0; p0 < ch->NumberOfParticles; p0 += kTile) {
        h_tiles.push_back({di, p0});
      }
      running_off += ch->NumberOfParticles;
    }
  }

  const std::size_t b_descs = h_descs.size() * sizeof(MoveCopyDesc);
  const std::size_t b_tiles = h_tiles.size() * sizeof(MoveTile);
  const std::size_t o_tiles = dpp_align128(b_descs);
  const std::size_t stage_bytes = dpp_align128(o_tiles + b_tiles);

  enzo::device_pool::ScopedStagingBuffer stage(stage_bytes);
  std::memcpy(stage.host(), h_descs.data(), b_descs);
  std::memcpy(stage.host() + o_tiles, h_tiles.data(), b_tiles);
  stage.upload(stage_bytes, 0, enzo::target::FieldGroupIndex::kCount);

  const auto *d_descs = reinterpret_cast<const MoveCopyDesc *>(stage.device());
  const auto *d_tiles = reinterpret_cast<const MoveTile *>(stage.device() + o_tiles);
  const std::uint32_t nthr = static_cast<std::uint32_t>(h_tiles.size() * kTile);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_descs, d_tiles)
#endif
  for (std::uint32_t wi = 0; wi < nthr; ++wi) {
    const std::uint32_t bid = wi >> 8;
    const Eint tid = static_cast<Eint>(wi & 255u);
    const MoveTile tile = d_tiles[bid];
    const MoveCopyDesc desc = d_descs[tile.desc_idx];
    const Eint pidx = tile.start_idx + tid;
    if (pidx < desc.npart) {
      copy_one_particle_3d(desc.src_slab, desc.src_cap, pidx, desc.dst_slab, desc.dst_cap,
                           desc.dst_off + pidx, nattr, desc.mass_scale, desc.apply_scale != 0);
    }
  }

  /* All old parent/child slabs have been read; adopt new device slabs and clear children. */
  for (ActiveGroup &ag : active_groups) {
    ag.parent->AdoptNewDeviceParticleSlab(ag.total_p, ag.d_new_slab, ag.new_bytes);
    for (Eint ci = 0; ci < ag.child_cnt; ++ci) {
      grid *ch = children[ag.child_off + ci];
      ch->NumberOfParticles = 0;
      ch->DeleteParticles();
    }
  }
  return true;
}

void EnzoGpuBatch::ScanSiblingParticleCrossersDevice(grid *const *grids, Eint ngrids,
                                                     std::uint8_t *out_status) {
  if (grids == nullptr || out_status == nullptr || ngrids <= 0) {
    return;
  }
  for (Eint gi = 0; gi < ngrids; ++gi) {
    out_status[gi] = 2;
  }
  if (!enzo::target::gpu_active() || enzo::target::unified_memory_compiled()) {
    return;
  }

  constexpr Eint kTile = 256;
  std::vector<SibScanDesc> h_descs;
  std::vector<MoveTile> h_tiles;
  h_descs.reserve(static_cast<std::size_t>(ngrids));

  for (Eint gi = 0; gi < ngrids; ++gi) {
    grid *g = grids[gi];
    if (g == nullptr || g->ProcessorNumber != MyProcessorNumber || g->NumberOfParticles <= 0) {
      out_status[gi] = 0;
      continue;
    }
    if (g->GridRank != 3 || !g->DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kParticles)) {
      out_status[gi] = 2;
      continue;
    }
    const FLOAT *px = g->GetDeviceParticlePosition(0);
    const FLOAT *py = g->GetDeviceParticlePosition(1);
    const FLOAT *pz = g->GetDeviceParticlePosition(2);
    if (px == nullptr || py == nullptr || pz == nullptr) {
      out_status[gi] = 2;
      continue;
    }
    const Eint di = static_cast<Eint>(h_descs.size());
    h_descs.push_back({px, py, pz, g->CellLeftEdge[0][0], g->CellLeftEdge[1][0],
                       g->CellLeftEdge[2][0], FLOAT(1.0) / g->CellWidth[0][0],
                       FLOAT(1.0) / g->CellWidth[1][0], FLOAT(1.0) / g->CellWidth[2][0],
                       g->GridStartIndex[0], g->GridEndIndex[0], g->GridStartIndex[1],
                       g->GridEndIndex[1], g->GridStartIndex[2], g->GridEndIndex[2],
                       g->NumberOfParticles, gi});
    for (Eint p0 = 0; p0 < g->NumberOfParticles; p0 += kTile) {
      h_tiles.push_back({di, p0});
    }
  }

  if (h_descs.empty()) {
    return;
  }

  const std::size_t b_descs = h_descs.size() * sizeof(SibScanDesc);
  const std::size_t b_tiles = h_tiles.size() * sizeof(MoveTile);
  const std::size_t b_flags = h_descs.size() * sizeof(std::int32_t);
  const std::size_t o_tiles = dpp_align128(b_descs);
  const std::size_t o_flags = dpp_align128(o_tiles + b_tiles);
  const std::size_t stage_bytes = dpp_align128(o_flags + b_flags);

  enzo::device_pool::ScopedStagingBuffer stage(stage_bytes);
  std::memcpy(stage.host(), h_descs.data(), b_descs);
  std::memcpy(stage.host() + o_tiles, h_tiles.data(), b_tiles);
  std::memset(stage.host() + o_flags, 0, b_flags);
  stage.upload(stage_bytes, 0, enzo::target::FieldGroupIndex::kCount);

  const auto *d_descs = reinterpret_cast<const SibScanDesc *>(stage.device());
  const auto *d_tiles = reinterpret_cast<const MoveTile *>(stage.device() + o_tiles);
  auto *d_flags = reinterpret_cast<std::int32_t *>(stage.device() + o_flags);
  const std::uint32_t nthr = static_cast<std::uint32_t>(h_tiles.size() * kTile);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_descs, d_tiles, d_flags)
#endif
  for (std::uint32_t wi = 0; wi < nthr; ++wi) {
    const std::uint32_t bid = wi >> 8;
    const Eint tid = static_cast<Eint>(wi & 255u);
    const MoveTile tile = d_tiles[bid];
    const SibScanDesc sd = d_descs[tile.desc_idx];
    const Eint pidx = tile.start_idx + tid;
    if (pidx < sd.npart) {
      const FLOAT fx = (sd.px[pidx] - sd.cle0) * sd.inv_cw0;
      const FLOAT fy = (sd.py[pidx] - sd.cle1) * sd.inv_cw1;
      const FLOAT fz = (sd.pz[pidx] - sd.cle2) * sd.inv_cw2;
      const bool inside =
          (fx >= static_cast<FLOAT>(sd.gs0) && fx < static_cast<FLOAT>(sd.ge0 + 1) &&
           fy >= static_cast<FLOAT>(sd.gs1) && fy < static_cast<FLOAT>(sd.ge1 + 1) &&
           fz >= static_cast<FLOAT>(sd.gs2) && fz < static_cast<FLOAT>(sd.ge2 + 1));
      if (!inside) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
        d_flags[tile.desc_idx] = 1;
      }
    }
  }

  stage.download_slice(o_flags, b_flags, 0, enzo::target::FieldGroupIndex::kCount);
  const auto *h_flags = reinterpret_cast<const std::int32_t *>(stage.host() + o_flags);
  for (std::size_t di = 0; di < h_descs.size(); ++di) {
    out_status[h_descs[di].grid_idx] = (h_flags[di] != 0) ? 1 : 0;
  }
}

bool EnzoGpuBatch::DistributeSubgridParticlesLocalDevice(HierarchyEntry *GridHierarchyPointer[],
                                                         Eint NumberOfGrids,
                                                         grid *SubgridPointers[],
                                                         Eint NumberOfSubgrids) {
  if (!enzo::target::gpu_active() || enzo::target::unified_memory_compiled() ||
      NumberOfProcessors != 1 || GridHierarchyPointer == nullptr || SubgridPointers == nullptr ||
      NumberOfGrids <= 0 || NumberOfSubgrids <= 0) {
    return false;
  }
  if (Unigrid == 1 && (ProblemType == 30 || ProblemType == 60 || ProblemType >= 400)) {
    return false;
  }

  const Eint nattr = NumberOfParticleAttributes;
  if (nattr < 0 || nattr > MAX_NUMBER_OF_PARTICLE_ATTRIBUTES) {
    return false;
  }

  constexpr Eint kTile = 256;
  std::vector<grid *> active_pars;
  std::vector<DistParDesc> h_pars;
  std::vector<DistChildBox> h_boxes;
  std::vector<MoveTile> h_tiles;
  active_pars.reserve(static_cast<std::size_t>(NumberOfGrids));
  h_pars.reserve(static_cast<std::size_t>(NumberOfGrids));
  h_boxes.reserve(static_cast<std::size_t>(NumberOfSubgrids));

  Eint total_p = 0;

  for (Eint gj = 0; gj < NumberOfGrids; ++gj) {
    HierarchyEntry *he = GridHierarchyPointer[gj];
    if (he == nullptr || he->NextGridNextLevel == nullptr) {
      continue;
    }
    grid *par = he->GridData;
    if (par == nullptr || par->NumberOfParticles <= 0) {
      continue;
    }
    if (par->GridRank != 3 || par->ProcessorNumber != MyProcessorNumber ||
        par->NumberOfActiveParticles > 0) {
      return false;
    }

    const Eint cstart = static_cast<Eint>(h_boxes.size());
    for (HierarchyEntry *sg = he->NextGridNextLevel; sg != nullptr; sg = sg->NextGridThisLevel) {
      grid *ch = sg->GridData;
      if (ch == nullptr || ch->GridRank != 3 || ch->ProcessorNumber != MyProcessorNumber ||
          ch->NumberOfParticles > 0 || ch->NumberOfActiveParticles > 0) {
        return false;
      }
      const Eint sid = ch->GetGridID();
      if (sid < 0 || sid >= NumberOfSubgrids || SubgridPointers[sid] != ch) {
        return false;
      }
      bool overlaps = true;
      Eint si[3] = {0, 0, 0};
      Eint ei[3] = {0, 0, 0};
      for (Eint d = 0; d < 3; ++d) {
        if (ch->GridRightEdge[d] <= par->GridLeftEdge[d] ||
            ch->GridLeftEdge[d] >= par->GridRightEdge[d]) {
          overlaps = false;
          break;
        }
        si[d] = enzo::nint((ch->GridLeftEdge[d] - par->GridLeftEdge[d]) / par->CellWidth[d][0]) +
                par->GridStartIndex[d];
        ei[d] = enzo::nint((ch->GridRightEdge[d] - par->GridLeftEdge[d]) / par->CellWidth[d][0]) +
                par->GridStartIndex[d] - 1;
        si[d] = enzo::max(si[d], par->GridStartIndex[d]);
        ei[d] = enzo::min(ei[d], par->GridEndIndex[d]);
        if (si[d] > ei[d]) {
          overlaps = false;
          break;
        }
      }
      if (overlaps) {
        h_boxes.push_back({si[0], ei[0], si[1], ei[1], si[2], ei[2], sid});
      }
    }
    const Eint cend = static_cast<Eint>(h_boxes.size());
    if (cend == cstart) {
      continue;
    }

    par->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
    const std::uint8_t *d_slab = par->GetDeviceParticleSlab();
    const FLOAT *px = par->GetDeviceParticlePosition(0);
    const FLOAT *py = par->GetDeviceParticlePosition(1);
    const FLOAT *pz = par->GetDeviceParticlePosition(2);
    if (d_slab == nullptr || px == nullptr || py == nullptr || pz == nullptr ||
        par->GetParticleSlabCapacity() < par->NumberOfParticles ||
        par->ParticleSlabNumAttributes_ != nattr) {
      return false;
    }

    Real ref[MAX_DIMENSION] = {1, 1, 1};
    par->ComputeRefinementFactorsFloat(SubgridPointers[0], ref);
    const Real mass_inc = ref[0] * ref[1] * ref[2];

    const Eint pi = static_cast<Eint>(active_pars.size());
    active_pars.push_back(par);
    h_pars.push_back({d_slab, px, py, pz, par->CellLeftEdge[0][0], par->CellLeftEdge[1][0],
                      par->CellLeftEdge[2][0], FLOAT(1.0) / par->CellWidth[0][0],
                      FLOAT(1.0) / par->CellWidth[1][0], FLOAT(1.0) / par->CellWidth[2][0],
                      par->GridStartIndex[0], par->GridEndIndex[0], par->GridStartIndex[1],
                      par->GridEndIndex[1], par->GridStartIndex[2], par->GridEndIndex[2],
                      par->GetParticleSlabCapacity(), par->NumberOfParticles, total_p, cstart, cend,
                      mass_inc, pi});
    for (Eint p0 = 0; p0 < par->NumberOfParticles; p0 += kTile) {
      h_tiles.push_back({pi, p0});
    }
    total_p += par->NumberOfParticles;
  }

  if (active_pars.empty() || total_p <= 0) {
    return true;
  }

  const Eint nsub = NumberOfSubgrids;
  const Eint npar = static_cast<Eint>(active_pars.size());
  const Eint nslots = nsub + npar;

  const std::size_t dest_sid_bytes = static_cast<std::size_t>(total_p) * sizeof(Eint);
  auto *d_dest_sid = static_cast<Eint *>(enzo::device_pool::alloc_device_slab(dest_sid_bytes));

  const std::size_t b_pars = h_pars.size() * sizeof(DistParDesc);
  const std::size_t b_boxes = h_boxes.size() * sizeof(DistChildBox);
  const std::size_t b_tiles = h_tiles.size() * sizeof(MoveTile);
  const std::size_t b_counts = static_cast<std::size_t>(nslots) * sizeof(Eint);
  const std::size_t o_boxes = dpp_align128(b_pars);
  const std::size_t o_tiles = dpp_align128(o_boxes + b_boxes);
  const std::size_t o_counts = dpp_align128(o_tiles + b_tiles);
  const std::size_t stage1_bytes = dpp_align128(o_counts + b_counts);

  enzo::device_pool::ScopedStagingBuffer stage1(stage1_bytes);
  std::memcpy(stage1.host(), h_pars.data(), b_pars);
  std::memcpy(stage1.host() + o_boxes, h_boxes.data(), b_boxes);
  std::memcpy(stage1.host() + o_tiles, h_tiles.data(), b_tiles);
  std::memset(stage1.host() + o_counts, 0, b_counts);
  stage1.upload(stage1_bytes, 0, enzo::target::FieldGroupIndex::kCount);

  const auto *d_pars = reinterpret_cast<const DistParDesc *>(stage1.device());
  const auto *d_boxes = reinterpret_cast<const DistChildBox *>(stage1.device() + o_boxes);
  const auto *d_tiles = reinterpret_cast<const MoveTile *>(stage1.device() + o_tiles);
  auto *d_counts = reinterpret_cast<Eint *>(stage1.device() + o_counts);
  const std::uint32_t nthr = static_cast<std::uint32_t>(h_tiles.size() * kTile);

  /* Kernel 1: Classify every parent particle against direct child integer bounds
     (reverse scan matches ZeroSolutionUnderSubgrid last-writer-wins bit-for-bit). */
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_pars, d_boxes, d_tiles, d_dest_sid, d_counts)
#endif
  for (std::uint32_t wi = 0; wi < nthr; ++wi) {
    const std::uint32_t bid = wi >> 8;
    const Eint tid = static_cast<Eint>(wi & 255u);
    const MoveTile tile = d_tiles[bid];
    const DistParDesc pd = d_pars[tile.desc_idx];
    const Eint pidx = tile.start_idx + tid;
    if (pidx < pd.npart) {
      Eint i0 = static_cast<Eint>((pd.px[pidx] - pd.cle0) * pd.inv_cw0);
      Eint j0 = static_cast<Eint>((pd.py[pidx] - pd.cle1) * pd.inv_cw1);
      Eint k0 = static_cast<Eint>((pd.pz[pidx] - pd.cle2) * pd.inv_cw2);
      if (i0 < pd.gs0)
        i0 = pd.gs0;
      else if (i0 > pd.ge0)
        i0 = pd.ge0;
      if (j0 < pd.gs1)
        j0 = pd.gs1;
      else if (j0 > pd.ge1)
        j0 = pd.ge1;
      if (k0 < pd.gs2)
        k0 = pd.gs2;
      else if (k0 > pd.ge2)
        k0 = pd.ge2;

      Eint sid = -1;
      for (Eint c = pd.child_end - 1; c >= pd.child_start; --c) {
        const DistChildBox b = d_boxes[c];
        if (i0 >= b.si0 && i0 <= b.ei0 && j0 >= b.si1 && j0 <= b.ei1 && k0 >= b.si2 &&
            k0 <= b.ei2) {
          sid = b.sid;
          break;
        }
      }
      d_dest_sid[pd.part_off + pidx] = sid;
      const Eint slot = (sid >= 0) ? sid : (nsub + pd.par_idx);
#ifdef _OPENMP
#pragma omp atomic update
#endif
      d_counts[slot] += 1;
    }
  }

  stage1.download_slice(o_counts, b_counts, 0, enzo::target::FieldGroupIndex::kCount);
  const auto *h_counts = reinterpret_cast<const Eint *>(stage1.host() + o_counts);

  Eint total_moved = 0;
  for (Eint sid = 0; sid < nsub; ++sid) {
    total_moved += h_counts[sid];
  }
  if (total_moved == 0) {
    enzo::device_pool::free_device_slab(d_dest_sid, dest_sid_bytes);
    return true;
  }

  std::vector<DistDstDesc> h_dst(static_cast<std::size_t>(nslots), {nullptr, 0, 0});
  std::vector<std::size_t> sub_bytes(static_cast<std::size_t>(nsub), 0);
  std::vector<std::size_t> par_bytes(static_cast<std::size_t>(npar), 0);

  std::size_t pos_off[MAX_DIMENSION], vel_off[MAX_DIMENSION];
  std::size_t mass_off = 0, num_off = 0, type_off = 0;
  std::size_t attr_off[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];

  for (Eint sid = 0; sid < nsub; ++sid) {
    const Eint cnt = h_counts[sid];
    if (cnt > 0) {
      std::size_t bytes = 0;
      grid::ComputeParticleSlabLayout(cnt, 3, nattr, pos_off, vel_off, mass_off, num_off, type_off,
                                      attr_off, bytes);
      auto *d_s = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(bytes));
      sub_bytes[static_cast<std::size_t>(sid)] = bytes;
      h_dst[static_cast<std::size_t>(sid)] = {d_s, cnt, 0};
    }
  }
  for (Eint pi = 0; pi < npar; ++pi) {
    const Eint stay = h_counts[nsub + pi];
    const Eint orig = active_pars[static_cast<std::size_t>(pi)]->NumberOfParticles;
    if (stay > 0 && stay < orig) {
      std::size_t bytes = 0;
      grid::ComputeParticleSlabLayout(stay, 3, nattr, pos_off, vel_off, mass_off, num_off, type_off,
                                      attr_off, bytes);
      auto *d_s = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(bytes));
      par_bytes[static_cast<std::size_t>(pi)] = bytes;
      h_dst[static_cast<std::size_t>(nsub + pi)] = {d_s, stay, 0};
    }
  }

  const std::size_t b_dst = h_dst.size() * sizeof(DistDstDesc);
  const std::size_t b_cur = static_cast<std::size_t>(nslots) * sizeof(Eint);
  const std::size_t o_cur = dpp_align128(b_dst);
  const std::size_t stage2_bytes = dpp_align128(o_cur + b_cur);

  enzo::device_pool::ScopedStagingBuffer stage2(stage2_bytes);
  std::memcpy(stage2.host(), h_dst.data(), b_dst);
  std::memset(stage2.host() + o_cur, 0, b_cur);
  stage2.upload(stage2_bytes, 0, enzo::target::FieldGroupIndex::kCount);

  const auto *d_dst = reinterpret_cast<const DistDstDesc *>(stage2.device());
  auto *d_cur = reinterpret_cast<Eint *>(stage2.device() + o_cur);

  /* Kernel 2: Scatter particles directly device-to-device into new subgrid slabs
     (with MassIncrease) and compacting parent slabs (unchanged mass). */
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_pars, d_tiles, d_dest_sid, d_dst, d_cur)
#endif
  for (std::uint32_t wi = 0; wi < nthr; ++wi) {
    const std::uint32_t bid = wi >> 8;
    const Eint tid = static_cast<Eint>(wi & 255u);
    const MoveTile tile = d_tiles[bid];
    const DistParDesc pd = d_pars[tile.desc_idx];
    const Eint pidx = tile.start_idx + tid;
    if (pidx < pd.npart) {
      const Eint sid = d_dest_sid[pd.part_off + pidx];
      const Eint slot = (sid >= 0) ? sid : (nsub + pd.par_idx);
      const DistDstDesc dst = d_dst[slot];
      if (dst.d_slab != nullptr) {
        Eint didx = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
        {
          didx = d_cur[slot];
          d_cur[slot] += 1;
        }
        copy_one_particle_3d(pd.src_slab, pd.src_cap, pidx, dst.d_slab, dst.cap, didx, nattr,
                             pd.mass_inc, sid >= 0);
      }
    }
  }

  enzo::device_pool::free_device_slab(d_dest_sid, dest_sid_bytes);

  /* Adopt new kDeviceValid particle slabs on receiving subgrids and shrinking parents. */
  for (Eint sid = 0; sid < nsub; ++sid) {
    const Eint cnt = h_counts[sid];
    if (cnt > 0) {
      SubgridPointers[sid]->AdoptNewDeviceParticleSlab(
          cnt, h_dst[static_cast<std::size_t>(sid)].d_slab,
          sub_bytes[static_cast<std::size_t>(sid)]);
    }
  }
  for (Eint pi = 0; pi < npar; ++pi) {
    grid *par = active_pars[static_cast<std::size_t>(pi)];
    const Eint stay = h_counts[nsub + pi];
    if (stay == par->NumberOfParticles) {
      continue;
    }
    if (stay == 0) {
      par->NumberOfParticles = 0;
      par->DeleteParticles();
    } else {
      par->AdoptNewDeviceParticleSlab(stay, h_dst[static_cast<std::size_t>(nsub + pi)].d_slab,
                                      par_bytes[static_cast<std::size_t>(pi)]);
    }
  }
  return true;
}
