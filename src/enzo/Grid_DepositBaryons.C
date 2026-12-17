/***********************************************************************
/
/  GRID CLASS (DEPOSIT BARYON FIELD IN TO TARGET GRAVITATING MASS FIELD)
/
/  written by: Greg Bryan
/  date:       March, 1999
/  modified1:  Robert Harkness
/  date:       March, 2004
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <cstdint>
#include <cstring>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoDevicePool.h"
#include "EnzoExec.h"
#include "EnzoGpuBatch.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "FastSiblingLocator.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "communication.h"

/* function prototypes */

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);

#ifdef USE_MPI
Eint CommunicationBufferedSend(void *buffer, Eint size, MPI_Datatype Type, Eint Target, Eint Tag,
                               MPI_Comm CommWorld, Eint BufferSize);
#endif /* USE_MPI */

extern "C" void FORTRAN_NAME(dep_grid_cic)(Real *source, Real *dest, Real *velx, Real *vely,
                                           Real *velz, Real *dt, Real *rfield, Eint *ndim,
                                           hydro_method *ihydro, Real *delx, Real *dely, Real *delz,
                                           Eint *sdim1, Eint *sdim2, Eint *sdim3, Eint *sstart1,
                                           Eint *sstart2, Eint *sstart3, Eint *send1, Eint *send2,
                                           Eint *send3, Real *offset1, Real *offset2, Real *offset3,
                                           Eint *ddim1, Eint *ddim2, Eint *ddim3, Eint *refine1,
                                           Eint *refine2, Eint *refine3);

extern "C" void FORTRAN_NAME(dep_grid_ngp)(Real *source, Real *dest, Real *temp, Real *velx,
                                           Real *vely, Real *velz, Real *dt, Real *rfield,
                                           Eint *ndim, hydro_method *ihydro, Real *delx, Real *dely,
                                           Real *delz, Eint *sdim1, Eint *sdim2, Eint *sdim3,
                                           Eint *sstart1, Eint *sstart2, Eint *sstart3, Eint *send1,
                                           Eint *send2, Eint *send3, Real *offset1, Real *offset2,
                                           Real *offset3, Eint *ddim1, Eint *ddim2, Eint *ddim3,
                                           Eint *refine1, Eint *refine2, Eint *refine3);

Eint RK2SecondStepBaryonDeposit = 0;
extern bool g_enzo_atomic_deposit_baryons;

/* InterpolateBoundaryFromParent function */
Eint FindField(Eint field, Eint farray[], Eint numfields);

Eint grid::DepositBaryons(grid *TargetGrid, FLOAT DepositTime) {
  /* If this doesn't concern us, return. */
  if (TargetGrid->CommunicationMethodShouldExit(this) || NumberOfBaryonFields == 0)
    return SUCCESS;

  TargetGrid->DebugCheck("DepositBaryons_target");
  this->DebugCheck("DepositBaryons_this");

  /* Declarations. */

  Real GridStart[MAX_DIMENSION] = {0, 0, 0};
  Eint GridOffset[MAX_DIMENSION] = {0, 0, 0}, Refinement[MAX_DIMENSION],
       RegionDim[MAX_DIMENSION] = {1, 1, 1}, GridOffsetEnd[MAX_DIMENSION], i, j, k, index, gmindex,
       dim, size = 1;

  /* Find fields: density, total energy, velocity1-3. */

  Eint DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }

  /* Error check: subgrid covering field must exist on entry. */

  if (MyProcessorNumber == ProcessorNumber && BaryonField[NumberOfBaryonFields] == NULL) {
    ENZO_FAIL("subgrid covering field missing\n");
  }

  /* Compute refinement factors. */

  TargetGrid->ComputeRefinementFactors(this, Refinement);

  /* Use CIC deposition for this grid, NGP for subgrids. */

  Eint DepositGridCIC = FALSE;
  if (TargetGrid == this)
    DepositGridCIC = TRUE;

  /* This routine will create a temporary patch with cell width equal to
     the target grid.  The current grid then deposits into this patch.
     Compute the TargetOffset (in grid units) and TargetStartIndex and
     the region dim (in Target units). */

  for (dim = 0; dim < GridRank; dim++) {
    /* GridOffset is the number of TargetGrid cells from the edge of
       the TargetGrid mass field and the region to be deposited by this
       grid.  It must not extended beyond the active region of TargetGrid
       (if we are depositing in self). */

    GridOffset[dim] =
        enzo::nint((GridLeftEdge[dim] - TargetGrid->GravitatingMassFieldLeftEdge[dim]) /
                   TargetGrid->GravitatingMassFieldCellSize) -
        1;

    if (TargetGrid == this)
      GridOffset[dim] =
          enzo::max(GridOffset[dim], enzo::nint((TargetGrid->GridLeftEdge[dim] -
                                                 TargetGrid->GravitatingMassFieldLeftEdge[dim]) /
                                                TargetGrid->GravitatingMassFieldCellSize));

    /* GridStart is the distance (float) in target grid cell units between
       the exact value of GridOffset and it's integer version. */

    GridStart[dim] = (GridLeftEdge[dim] - TargetGrid->GravitatingMassFieldLeftEdge[dim]) /
                         TargetGrid->GravitatingMassFieldCellSize -
                     Real(GridOffset[dim]);

    /* RegionDim is the size, in TargetGrid cell units, of the region (patch)
       to be deposited. It must not extend beyond the edge of the active
       region of TargetGrid. */

    GridOffsetEnd[dim] =
        enzo::nint((GridRightEdge[dim] - TargetGrid->GravitatingMassFieldLeftEdge[dim]) /
                   TargetGrid->GravitatingMassFieldCellSize);

    if (TargetGrid == this)
      GridOffsetEnd[dim] =
          enzo::min(GridOffsetEnd[dim], enzo::nint((TargetGrid->GridRightEdge[dim] -
                                                    TargetGrid->GravitatingMassFieldLeftEdge[dim]) /
                                                   TargetGrid->GravitatingMassFieldCellSize) -
                                            1);

    RegionDim[dim] = GridOffsetEnd[dim] - GridOffset[dim] + 1;

    size *= RegionDim[dim];

    if (TargetGrid != this && GridOffset[dim] < 0) {
      enzo::print(stderr, "GridOffsetEnd[{}] = {} \n", dim, GridOffsetEnd[dim]);
      enzo::print(stderr, "GridOffset[{}] = {} \n", dim, GridOffset[dim]);
      ENZO_VFAIL("GridOffset[{}] = {} < 0.\n", dim, GridOffset[dim])
    }

    if (RegionDim[dim] < 2) {
      enzo::print(stderr, "GridStart[{}] = {:f} \n", dim, GridStart[dim]);
      enzo::print(stderr, "GridOffsetEnd[{}] = {}\n", dim, GridOffsetEnd[dim]);
      enzo::print(stderr, "GridOffset[{}] = {}\n", dim, GridOffset[dim]);
      ENZO_VFAIL("RegionDim[{}] = {} < 2!\n", dim, RegionDim[dim])
    }
  }

  /* Fast 3D on-device self-deposit path (0 B baryon D2H; keeps GMF resident on device). */
  if (enzo::target::gpu_active() && GridRank == 3 && TargetGrid == this &&
      ProcessorNumber == MyProcessorNumber && QuantumPressure == 0) {
    FLOAT a = 1, dadt;
    if (ComovingCoordinates)
      if (CosmologyComputeExpansionFactor(0.5 * (Time + DepositTime), &a, &dadt) == FAIL) {
        ENZO_FAIL("Error in CosmologyComputeExpansionFactors.\n");
      }
    Real dt = static_cast<Real>((DepositTime - Time) / a);
    if (HydroMethod < 3 || RK2SecondStepBaryonDeposit == 1)
      dt = Real(0.0);

    const bool use_old = (RK2SecondStepBaryonDeposit == 1 && OldBaryonField[DensNum] != NULL);
    this->RequireOnDevice(
        enzo::target::kBaryons | (use_old ? enzo::target::kOldBaryons : enzo::target::kNone),
        enzo::target::AccessMode::kReadOnly);
    this->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadWrite);

    const Real *d_bslab = this->GetDeviceBaryonSlab();
    const Eint fstride = this->GetBaryonFieldStride();
    const Real *d_rho = d_bslab + static_cast<std::size_t>(DensNum) * fstride;
    const Real *d_rho_old =
        use_old ? (this->GetDeviceOldBaryonSlab() +
                   static_cast<std::size_t>(DensNum) * this->GetOldBaryonFieldStride())
                : d_rho;
    const Real *d_vx = d_bslab + static_cast<std::size_t>(Vel1Num) * fstride;
    const Real *d_vy = d_bslab + static_cast<std::size_t>(Vel2Num) * fstride;
    const Real *d_vz = d_bslab + static_cast<std::size_t>(Vel3Num) * fstride;
    Real *d_gmf = this->GetDeviceGravitatingMassField();

    const Eint csize = GridDimension[0] * GridDimension[1] * GridDimension[2];
    const Real *h_rfield = BaryonField[NumberOfBaryonFields];
    bool rfield_nonzero = false;
    if (h_rfield != NULL) {
      for (Eint ci = 0; ci < csize; ++ci) {
        if (h_rfield[ci] != Real(0.0)) {
          rfield_nonzero = true;
          break;
        }
      }
    }
    Real *d_rfield = nullptr;
    const std::size_t rf_bytes = static_cast<std::size_t>(csize) * sizeof(Real);
    if (rfield_nonzero) {
      if (enzo::target::unified_memory_compiled()) {
        d_rfield = const_cast<Real *>(h_rfield);
      } else {
        d_rfield = static_cast<Real *>(enzo::device_pool::alloc_device_slab(rf_bytes));
        enzo::device_pool::memcpy_h2d(d_rfield, h_rfield, rf_bytes, 0,
                                      enzo::target::FieldGroupIndex::kGravMass);
      }
    }

    const Eint sdim0 = GridDimension[0], sdim1 = GridDimension[1];
    const Eint ss0 = GridStartIndex[0], ss1 = GridStartIndex[1], ss2 = GridStartIndex[2];
    const Eint se0 = GridEndIndex[0], se1 = GridEndIndex[1], se2 = GridEndIndex[2];
    const Eint nx = se0 - ss0 + 1, ny = se1 - ss1 + 1, nz = se2 - ss2 + 1;
    const Eint gdim0 = GravitatingMassFieldDimension[0];
    const Eint gdim1 = GravitatingMassFieldDimension[1];
    const Eint go0 = GridOffset[0], go1 = GridOffset[1], go2 = GridOffset[2];
    const Eint rdim0 = RegionDim[0], rdim1 = RegionDim[1], rdim2 = RegionDim[2];
    const bool simple_self =
        (dt == Real(0.0) && Refinement[0] == 1 && Refinement[1] == 1 && Refinement[2] == 1 &&
         enzo::abs(GridStart[0]) < Real(1e-5) && enzo::abs(GridStart[1]) < Real(1e-5) &&
         enzo::abs(GridStart[2]) < Real(1e-5));
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;

    if (simple_self) {
      const Eint aplane = nx * ny;
      const Eint atotal = aplane * nz;
      const Real *rf_ptr = d_rfield;
      enzo::exec::parallel_for_1d(atotal, pol, [=](Eint aidx) {
        const Eint kk = aidx / aplane;
        const Eint rem = aidx - kk * aplane;
        const Eint jj = rem / nx;
        const Eint ii = rem - jj * nx;
        const std::size_t sidx =
            (static_cast<std::size_t>(ss2 + kk) * sdim1 + static_cast<std::size_t>(ss1 + jj)) *
                sdim0 +
            static_cast<std::size_t>(ss0 + ii);
        const Real rho_v = use_old ? (Real(0.5) * (d_rho[sidx] + d_rho_old[sidx])) : d_rho[sidx];
        const Real mask = (rf_ptr != nullptr) ? (Real(1.0) - rf_ptr[sidx]) : Real(1.0);
        const std::size_t gidx =
            (static_cast<std::size_t>(go2 + kk) * gdim1 + static_cast<std::size_t>(go1 + jj)) *
                gdim0 +
            static_cast<std::size_t>(go0 + ii);
        d_gmf[gidx] += mask * rho_v;
      });
    } else {
      /* General 3D drifted dep_grid_cic on device with hardware atomics. */
      const std::size_t temp_bytes = static_cast<std::size_t>(4 * size) * sizeof(Real);
      Real *d_temp = static_cast<Real *>(enzo::device_pool::alloc_device_slab(temp_bytes));
      enzo::device_pool::zero_device_slab(d_temp, temp_bytes);
      const Real fact1 = Real(1.0) / static_cast<Real>(Refinement[0]);
      const Real fact2 = Real(1.0) / static_cast<Real>(Refinement[1]);
      const Real fact3 = Real(1.0) / static_cast<Real>(Refinement[2]);
      const Real weight = fact1 * fact2 * fact3;
      const Real coef1 = dt / static_cast<Real>(CellWidth[0][0]) * fact1;
      const Real coef2 = dt / static_cast<Real>(CellWidth[1][0]) * fact2;
      const Real coef3 = dt / static_cast<Real>(CellWidth[2][0]) * fact3;
      const Real start1 = -static_cast<Real>(ss0) - Real(0.5) + GridStart[0] * Refinement[0];
      const Real start2 = -static_cast<Real>(ss1) - Real(0.5) + GridStart[1] * Refinement[1];
      const Real start3 = -static_cast<Real>(ss2) - Real(0.5) + GridStart[2] * Refinement[2];
      const Real half = Real(0.5001);
      const Real edge1 = static_cast<Real>(rdim0) - half;
      const Real edge2 = static_cast<Real>(rdim1) - half;
      const Real edge3 = static_cast<Real>(rdim2) - half;
      const Eint rplane = rdim0 * rdim1;
      const Eint aplane = nx * ny;
      const Eint atotal = aplane * nz;
      const bool is_zeus = (HydroMethod == Zeus_Hydro);
      const Real *rf_ptr = d_rfield;
      const Real tiny_v = static_cast<Real>(tiny_number);

      /* Pass 1: scatter mass and mass*v into d_temp[0..3] */
      enzo::exec::parallel_for_1d(atotal, pol, [=](Eint aidx) {
        const Eint kk = aidx / aplane;
        const Eint rem = aidx - kk * aplane;
        const Eint jj = rem / nx;
        const Eint ii = rem - jj * nx;
        const Eint ci = ss0 + ii, cj = ss1 + jj, ck = ss2 + kk;
        const std::size_t sidx =
            (static_cast<std::size_t>(ck) * sdim1 + static_cast<std::size_t>(cj)) * sdim0 +
            static_cast<std::size_t>(ci);
        const Real mask = (rf_ptr != nullptr) ? (Real(1.0) - rf_ptr[sidx]) : Real(1.0);
        const Real rho_v = use_old ? (Real(0.5) * (d_rho[sidx] + d_rho_old[sidx])) : d_rho[sidx];
        const Real mass = mask * weight * rho_v;
        if (mass == Real(0.0))
          return;

        const Real x =
            enzo::min(enzo::max((start1 + static_cast<Real>(ci + 1)) * fact1, half), edge1);
        const Real y =
            enzo::min(enzo::max((start2 + static_cast<Real>(cj + 1)) * fact2, half), edge2);
        const Real z =
            enzo::min(enzo::max((start3 + static_cast<Real>(ck + 1)) * fact3, half), edge3);
        const Eint i1 = static_cast<Eint>(x + Real(0.5)) - 1;
        const Eint j1 = static_cast<Eint>(y + Real(0.5)) - 1;
        const Eint k1 = static_cast<Eint>(z + Real(0.5)) - 1;
        const Real dx = static_cast<Real>(i1 + 1) + Real(0.5) - x;
        const Real dy = static_cast<Real>(j1 + 1) + Real(0.5) - y;
        const Real dz = static_cast<Real>(k1 + 1) + Real(0.5) - z;

        const Real vx = is_zeus ? Real(0.5) * (d_vx[sidx] + d_vx[sidx + 1]) : d_vx[sidx];
        const Real vy = is_zeus ? Real(0.5) * (d_vy[sidx] + d_vy[sidx + sdim0]) : d_vy[sidx];
        const Real vz =
            is_zeus ? Real(0.5) * (d_vz[sidx] + d_vz[sidx + sdim0 * sdim1]) : d_vz[sidx];
        const Real vals[4] = {mass, mass * vx, mass * vy, mass * vz};

        const Real wx[2] = {dx, Real(1.0) - dx};
        const Real wy[2] = {dy, Real(1.0) - dy};
        const Real wz[2] = {dz, Real(1.0) - dz};
        for (Eint oz = 0; oz < 2; ++oz) {
          for (Eint oy = 0; oy < 2; ++oy) {
            for (Eint ox = 0; ox < 2; ++ox) {
              const Real w = wx[ox] * wy[oy] * wz[oz];
              const std::size_t tidx =
                  (static_cast<std::size_t>(k1 + oz) * rdim1 + static_cast<std::size_t>(j1 + oy)) *
                      rdim0 +
                  static_cast<std::size_t>(i1 + ox);
              for (Eint c = 0; c < 4; ++c) {
                const Real add = vals[c] * w;
#ifdef _OPENMP
#pragma omp atomic update
#endif
                d_temp[static_cast<std::size_t>(c) * size + tidx] += add;
              }
            }
          }
        }
      });

      /* Pass 2: drift mass by dt*v and deposit into d_gmf */
      enzo::exec::parallel_for_1d(size, pol, [=](Eint tidx) {
        const Real mass = d_temp[tidx];
        if (mass == Real(0.0))
          return;
        const Eint k0 = tidx / rplane;
        const Eint rem = tidx - k0 * rplane;
        const Eint j0 = rem / rdim0;
        const Eint i0 = rem - j0 * rdim0;
        const Real inv_m = Real(1.0) / enzo::max(mass, tiny_v);
        const Real shift1 = d_temp[static_cast<std::size_t>(size) + tidx] * inv_m * coef1;
        const Real shift2 = d_temp[static_cast<std::size_t>(2) * size + tidx] * inv_m * coef2;
        const Real shift3 = d_temp[static_cast<std::size_t>(3) * size + tidx] * inv_m * coef3;
        const Real x =
            enzo::min(enzo::max(static_cast<Real>(i0 + 1) - Real(0.5) + shift1, half), edge1);
        const Real y =
            enzo::min(enzo::max(static_cast<Real>(j0 + 1) - Real(0.5) + shift2, half), edge2);
        const Real z =
            enzo::min(enzo::max(static_cast<Real>(k0 + 1) - Real(0.5) + shift3, half), edge3);
        const Eint i1 = static_cast<Eint>(x + Real(0.5)) - 1;
        const Eint j1 = static_cast<Eint>(y + Real(0.5)) - 1;
        const Eint k1 = static_cast<Eint>(z + Real(0.5)) - 1;
        const Real dx = static_cast<Real>(i1 + 1) + Real(0.5) - x;
        const Real dy = static_cast<Real>(j1 + 1) + Real(0.5) - y;
        const Real dz = static_cast<Real>(k1 + 1) + Real(0.5) - z;
        const Real wx[2] = {dx, Real(1.0) - dx};
        const Real wy[2] = {dy, Real(1.0) - dy};
        const Real wz[2] = {dz, Real(1.0) - dz};
        for (Eint oz = 0; oz < 2; ++oz) {
          for (Eint oy = 0; oy < 2; ++oy) {
            for (Eint ox = 0; ox < 2; ++ox) {
              const Real add = mass * wx[ox] * wy[oy] * wz[oz];
              const std::size_t gidx = (static_cast<std::size_t>(go2 + k1 + oz) * gdim1 +
                                        static_cast<std::size_t>(go1 + j1 + oy)) *
                                           gdim0 +
                                       static_cast<std::size_t>(go0 + i1 + ox);
#ifdef _OPENMP
#pragma omp atomic update
#endif
              d_gmf[gidx] += add;
            }
          }
        }
      });

      enzo::device_pool::free_device_slab(d_temp, temp_bytes);
    }

    if (d_rfield != nullptr && !enzo::target::unified_memory_compiled()) {
      enzo::device_pool::free_device_slab(d_rfield, rf_bytes);
    }
    this->FreeBaryonFieldSlot(NumberOfBaryonFields);
    return SUCCESS;
  }

  if (enzo::target::gpu_active()) {
    if (ProcessorNumber == MyProcessorNumber) {
      const std::uint32_t bmask =
          enzo::target::kBaryons |
          ((RK2SecondStepBaryonDeposit == 1) ? enzo::target::kOldBaryons : enzo::target::kNone);
      this->RequireOnHost(bmask, enzo::target::AccessMode::kReadOnly);
    }
    if (MyProcessorNumber == TargetGrid->ProcessorNumber &&
        CommunicationDirection != COMMUNICATION_POST_RECEIVE) {
      TargetGrid->RequireOnHost(enzo::target::kGravMass, enzo::target::AccessMode::kReadWrite);
    }
  }

  /* Prepare the density field (reuse thread_local scratch for local deposits). */

  thread_local std::vector<Real> db_dens_buf;
  bool dens_heap_alloc = false;
  Real *dens_field = NULL;
#ifdef USE_MPI
  if (CommunicationDirection == COMMUNICATION_RECEIVE) {
    dens_field = CommunicationReceiveBuffer[CommunicationReceiveIndex];
    dens_heap_alloc = true;
  } else if (ProcessorNumber != TargetGrid->ProcessorNumber) {
    dens_field = new Real[size];
    dens_heap_alloc = true;
  } else
#endif /* USE_MPI */
  {
    if (static_cast<Eint>(db_dens_buf.size()) < size)
      db_dens_buf.resize(size);
    dens_field = db_dens_buf.data();
  }

  if (ProcessorNumber == MyProcessorNumber) {
    /* Compute the dt to advance from current time to DepositTime. */

    FLOAT a = 1, dadt;
    if (ComovingCoordinates)
      if (CosmologyComputeExpansionFactor(0.5 * (Time + DepositTime), &a, &dadt) == FAIL) {
        ENZO_FAIL("Error in CosmologyComputeExpansionFactors.\n");
      }
    Real dt = (DepositTime - Time) / a;
    if (HydroMethod < 3)
      dt = 0;

    /* Set up a float version of cell size to pass to fortran. */

    Real dxfloat[MAX_DIMENSION] = {0, 0, 0};
    for (dim = 0; dim < GridRank; dim++)
      dxfloat[dim] = Real(CellWidth[dim][0]);

    Real *input_velx = BaryonField[Vel1Num];
    Real *input_vely = BaryonField[Vel2Num];
    Real *input_velz = BaryonField[Vel3Num];

    thread_local std::vector<Real> db_input_dens_buf;
    Real *input_density = BaryonField[DensNum];
    if (RK2SecondStepBaryonDeposit == 1 || QuantumPressure == 1) {
      Eint c_size = 1;
      for (dim = 0; dim < GridRank; dim++)
        c_size *= GridDimension[dim];
      if (static_cast<Eint>(db_input_dens_buf.size()) < c_size)
        db_input_dens_buf.resize(c_size);
      input_density = db_input_dens_buf.data();
      for (Eint ci = 0; ci < c_size; ci++)
        input_density[ci] = BaryonField[DensNum][ci];

      if (RK2SecondStepBaryonDeposit == 1) {
        dt = 0;
        if (OldBaryonField[DensNum] != NULL) {
          for (Eint ci = 0; ci < c_size; ci++)
            input_density[ci] = (BaryonField[DensNum][ci] + OldBaryonField[DensNum][ci]) * 0.5;
        }
      }

      if (QuantumPressure == 1) {
        Eint FDMDensNum = FindField(FDMDensity, FieldType, NumberOfBaryonFields);
        if (!UseHydro) {
          for (Eint ci = 0; ci < c_size; ci++)
            input_density[ci] = BaryonField[FDMDensNum][ci];
        } else {
          for (Eint ci = 0; ci < c_size; ci++)
            input_density[ci] += BaryonField[FDMDensNum][ci];
        }
      }
    }

    if (DepositGridCIC == TRUE) {
      FORTRAN_NAME(dep_grid_cic)(
          input_density, dens_field, input_velx, input_vely, input_velz, &dt,
          BaryonField[NumberOfBaryonFields], &GridRank, &HydroMethod, dxfloat, dxfloat + 1,
          dxfloat + 2, GridDimension, GridDimension + 1, GridDimension + 2, GridStartIndex,
          GridStartIndex + 1, GridStartIndex + 2, GridEndIndex, GridEndIndex + 1, GridEndIndex + 2,
          GridStart, GridStart + 1, GridStart + 2, RegionDim, RegionDim + 1, RegionDim + 2,
          Refinement, Refinement + 1, Refinement + 2);
    } else {
      thread_local std::vector<Real> db_vel_buf;
      if (static_cast<Eint>(db_vel_buf.size()) < size * 4)
        db_vel_buf.resize(size * 4);
      Real *vel_field = db_vel_buf.data();
      FORTRAN_NAME(dep_grid_ngp)(
          input_density, dens_field, vel_field, input_velx, input_vely, input_velz, &dt,
          BaryonField[NumberOfBaryonFields], &GridRank, &HydroMethod, dxfloat, dxfloat + 1,
          dxfloat + 2, GridDimension, GridDimension + 1, GridDimension + 2, GridStartIndex,
          GridStartIndex + 1, GridStartIndex + 2, GridEndIndex, GridEndIndex + 1, GridEndIndex + 2,
          GridStart, GridStart + 1, GridStart + 2, RegionDim, RegionDim + 1, RegionDim + 2,
          Refinement, Refinement + 1, Refinement + 2);
    }

  }  // end: if (ProcessorNumber == MyProcessorNumber)

  /* If necessary, copy data from this processor to target grid's processor.
     Note: this really needs to be put into it's own transfer routine. */

  if (ProcessorNumber != TargetGrid->ProcessorNumber) {
#ifdef USE_MPI

    MPI_Status status;
    MPI_Datatype DataType = (sizeof(Real) == 4) ? MPI_FLOAT : MPI_DOUBLE;

    double time1 = MPI_Wtime();

    /* If posting a receive, then record details of call. */

    if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
      CommunicationReceiveGridOne[CommunicationReceiveIndex] = this;
      CommunicationReceiveGridTwo[CommunicationReceiveIndex] = TargetGrid;
      CommunicationReceiveCallType[CommunicationReceiveIndex] = 5;
      CommunicationReceiveArgument[0][CommunicationReceiveIndex] = DepositTime;
    }

    /* Send Mode */

    if (MyProcessorNumber == ProcessorNumber)
      CommunicationBufferedSend(dens_field, size, DataType, TargetGrid->ProcessorNumber,
                                MPI_SENDREGION_TAG, MPI_COMM_WORLD, BUFFER_IN_PLACE);

    /* Send/Recv Mode */

    if (MyProcessorNumber == TargetGrid->ProcessorNumber &&
        CommunicationDirection == COMMUNICATION_SEND_RECEIVE)
      MPI_Recv(dens_field, size, DataType, ProcessorNumber, MPI_SENDREGION_TAG, MPI_COMM_WORLD,
               &status);

    /* Post receive call */

    if (MyProcessorNumber == TargetGrid->ProcessorNumber &&
        CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
      MPI_Irecv(dens_field, size, DataType, ProcessorNumber, MPI_SENDREGION_TAG, MPI_COMM_WORLD,
                CommunicationReceiveMPI_Request + CommunicationReceiveIndex);
      CommunicationReceiveBuffer[CommunicationReceiveIndex] = dens_field;
      CommunicationReceiveDependsOn[CommunicationReceiveIndex] =
          CommunicationReceiveCurrentDependsOn;
      CommunicationReceiveIndex++;
    }

    double time3 = MPI_Wtime();

    CommunicationTime += time3 - time1;

#endif /* USE_MPI */

  }  // end: if (ProcessorNumber != TargetGrid->ProcessorNumber)

  if (MyProcessorNumber == ProcessorNumber) {
    this->FreeBaryonFieldSlot(NumberOfBaryonFields);
  }

  /* Return if this is not our concern. */

  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE ||

      MyProcessorNumber != TargetGrid->ProcessorNumber)
    return SUCCESS;

  /* Add dens_field to GravitatingMassField in target grid. */

  index = 0;
  if (g_enzo_atomic_deposit_baryons) {
    for (k = 0; k < RegionDim[2]; k++)
      for (j = 0; j < RegionDim[1]; j++) {
        gmindex = (j + GridOffset[1] +
                   (k + GridOffset[2]) * TargetGrid->GravitatingMassFieldDimension[1]) *
                      TargetGrid->GravitatingMassFieldDimension[0] +
                  GridOffset[0];
        for (i = 0; i < RegionDim[0]; i++, gmindex++, index++) {
          const Real val = dens_field[index];
          if (val != Real(0)) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
            TargetGrid->GravitatingMassField[gmindex] += val;
          }
        }
      }
  } else {
    for (k = 0; k < RegionDim[2]; k++)
      for (j = 0; j < RegionDim[1]; j++) {
        gmindex = (j + GridOffset[1] +
                   (k + GridOffset[2]) * TargetGrid->GravitatingMassFieldDimension[1]) *
                      TargetGrid->GravitatingMassFieldDimension[0] +
                  GridOffset[0];
        for (i = 0; i < RegionDim[0]; i++, gmindex++, index++)
          TargetGrid->GravitatingMassField[gmindex] += dens_field[index];
      }
  }

  /* Clean up */

  if (dens_heap_alloc)
    delete[] dens_field;

  return SUCCESS;
}

namespace {

inline std::size_t pdf_align128(std::size_t n) noexcept {
  return (n + std::size_t(127)) & ~std::size_t(127);
}

struct PdfTile {
  Eint desc_idx;
  Eint start_idx;
};

struct Pgm1Desc {
  Real *d_dst;
  const Real *d_src;
  Eint gdim0, gdim1, gdim2, gplane, total;
  Eint pdim0, pdim1;
  Eint ex0, ex1, ex2;
  Eint ex0_hi, ex1_hi, ex2_hi;
  Eint po0, po1, po2;
  Eint r0, r1, r2;
  Real comov_off;
  Eint copy_parent;
};

struct SubCoverBox {
  Eint lo0, hi0;
  Eint lo1, hi1;
  Eint lo2, hi2;
};

struct BaryDepDesc {
  const Real *d_rho;
  Real *d_gmf;
  Eint sdim0, sdim1;
  Eint ss0, ss1, ss2;
  Eint nx, ny, nz, aplane, nact;
  Eint gdim0, gdim1;
  Eint go0, go1, go2;
  Eint rdim0, rdim1, rdim2;
  Real start1, start2, start3;
  Real fact1, fact2, fact3;
  Real weight;
  Eint box_start, box_end;
  Eint is_self_simple;
};

struct GravOverlapBoxDesc {
  Real *d_dst;
  const Real *d_src;
  Eint td0, td1;
  Eint od0, od1;
  Eint s0, s1, s2;
  Eint so0, so1, so2;
  Eint d0, d1, d2, plane, total;
};

struct ComovSubDesc {
  Real *d_gmf;
  Eint size;
};

struct PotProlongDesc {
  Real *d_dst;
  const Real *d_src;
  Eint ddim0, ddim1, dplane, size;
  Eint sdim0, sdim1, sdim2, sstride;
  Eint start0, start1, start2;
  Real fact0, fact1, fact2;
};

template <typename Fn>
void pdf_for_each_periodic_offset(const grid *cur, const grid *sib, const FLOAT cle_lo[3],
                                  const FLOAT cle_hi[3], const boundary_type LeftBC[],
                                  const boundary_type RightBC[], bool do_self, Fn &&fn) {
  FLOAT EdgeOffset[MAX_DIMENSION] = {0.0, 0.0, 0.0};
  if (cur != sib || do_self) {
    fn(EdgeOffset);
  }
  bool BoundaryCheck[6];
  FLOAT DomainWidth[3];
  for (Eint d = 0; d < 3; ++d) {
    BoundaryCheck[2 * d] = (LeftBC[d] == periodic && cle_lo[d] < DomainLeftEdge[d]);
    BoundaryCheck[2 * d + 1] = (RightBC[d] == periodic && cle_hi[d] > DomainRightEdge[d]);
    DomainWidth[d] = DomainRightEdge[d] - DomainLeftEdge[d];
  }
  for (Eint k = -1; k <= 1; ++k) {
    EdgeOffset[2] = static_cast<FLOAT>(k) * DomainWidth[2];
    const bool zcheck = (k != 1 || BoundaryCheck[4]) && (k != -1 || BoundaryCheck[5]);
    if (!zcheck) continue;
    for (Eint j = -1; j <= 1; ++j) {
      EdgeOffset[1] = static_cast<FLOAT>(j) * DomainWidth[1];
      const bool ycheck = (j != 1 || BoundaryCheck[2]) && (j != -1 || BoundaryCheck[3]);
      if (!ycheck) continue;
      for (Eint i = -1; i <= 1; ++i) {
        if (i == 0 && j == 0 && k == 0) continue;
        if ((i != 1 || BoundaryCheck[0]) && (i != -1 || BoundaryCheck[1])) {
          EdgeOffset[0] = static_cast<FLOAT>(i) * DomainWidth[0];
          fn(EdgeOffset);
        }
      }
    }
  }
}

}  // namespace

bool EnzoGpuBatch::PrepareGMF1LevelDevice(HierarchyEntry *Grids[], Eint StartGrid, Eint EndGrid) {
  if (!enzo::target::gpu_active() || NumberOfProcessors != 1 || Grids == NULL ||
      EndGrid <= StartGrid) {
    return false;
  }

  for (Eint g1 = StartGrid; g1 < EndGrid; ++g1) {
    grid *g = Grids[g1]->GridData;
    if (g->GridRank != 3 || g->ProcessorNumber != MyProcessorNumber) {
      return false;
    }
  }

  constexpr Eint kTile = 256;
  std::vector<Pgm1Desc> h_descs;
  std::vector<PdfTile> h_tiles;
  h_descs.reserve(static_cast<std::size_t>(EndGrid - StartGrid));
  const Real comov_off = ComovingCoordinates ? Real(1.0) : Real(0.0);

  for (Eint g1 = StartGrid; g1 < EndGrid; ++g1) {
    HierarchyEntry *he = Grids[g1];
    grid *g = he->GridData;
    if (g->InitializeGravitatingMassField(RefineBy) == FAIL) {
      ENZO_FAIL("Error in grid->InitializeGravitatingMassField.\n");
    }
    const Eint gdim0 = g->GravitatingMassFieldDimension[0];
    const Eint gdim1 = g->GravitatingMassFieldDimension[1];
    const Eint gdim2 = g->GravitatingMassFieldDimension[2];
    const Eint total = gdim0 * gdim1 * gdim2;
    g->EnsureGravMassSlab(total, false);
    g->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kWriteOverwrite);

    Pgm1Desc d{};
    d.d_dst = g->GetDeviceGravitatingMassField();
    d.gdim0 = gdim0;
    d.gdim1 = gdim1;
    d.gdim2 = gdim2;
    d.gplane = gdim0 * gdim1;
    d.total = total;
    d.comov_off = comov_off;
    d.copy_parent = 0;

    if (he->ParentGrid != NULL && g->GravityBoundaryType == SubGridIsolated) {
      grid *parent = he->ParentGrid->GridData;
      Eint Refinement[MAX_DIMENSION] = {1, 1, 1};
      parent->ComputeRefinementFactors(g, Refinement);
      Eint ParentOffset[3], SubGridExtra[3];
      for (Eint dim = 0; dim < 3; ++dim) {
        SubGridExtra[dim] =
            enzo::nint((g->GridLeftEdge[dim] - g->GravitatingMassFieldLeftEdge[dim]) /
                       g->GravitatingMassFieldCellSize);
        ParentOffset[dim] = enzo::nint((g->GravitatingMassFieldLeftEdge[dim] -
                                        parent->GravitatingMassFieldLeftEdge[dim]) /
                                       g->GravitatingMassFieldCellSize);
        const Eint pstart = ParentOffset[dim] / Refinement[dim] - 1;
        const Eint ptdim =
            (ParentOffset[dim] + g->GravitatingMassFieldDimension[dim] - 1) / Refinement[dim] -
            pstart + 3;
        if (pstart < 0 || pstart + ptdim > parent->GravitatingMassFieldDimension[dim]) {
          ENZO_VFAIL("ParentStartIndex[{}] = {} ParentTempDim = {}({}).\n", dim, pstart, ptdim,
                     parent->GravitatingMassFieldDimension[dim])
        }
      }
      parent->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadOnly);
      d.d_src = parent->GetDeviceGravitatingMassField();
      if (d.d_src == nullptr) {
        return false;
      }
      d.pdim0 = parent->GravitatingMassFieldDimension[0];
      d.pdim1 = parent->GravitatingMassFieldDimension[1];
      d.ex0 = SubGridExtra[0];
      d.ex1 = SubGridExtra[1];
      d.ex2 = SubGridExtra[2];
      d.ex0_hi = gdim0 - d.ex0;
      d.ex1_hi = gdim1 - d.ex1;
      d.ex2_hi = gdim2 - d.ex2;
      d.po0 = ParentOffset[0];
      d.po1 = ParentOffset[1];
      d.po2 = ParentOffset[2];
      d.r0 = Refinement[0];
      d.r1 = Refinement[1];
      d.r2 = Refinement[2];
      d.copy_parent = 1;
    }

    const Eint di = static_cast<Eint>(h_descs.size());
    h_descs.push_back(d);
    for (Eint s0 = 0; s0 < total; s0 += kTile) {
      h_tiles.push_back({di, s0});
    }
  }

  if (h_tiles.empty()) {
    return true;
  }

  const std::size_t b_d = h_descs.size() * sizeof(Pgm1Desc);
  const std::size_t b_t = h_tiles.size() * sizeof(PdfTile);
  const std::size_t o_t = pdf_align128(b_d);
  const std::size_t total_bytes = pdf_align128(o_t + b_t);

  std::vector<std::uint8_t> h_pack(total_bytes, 0);
  std::memcpy(h_pack.data(), h_descs.data(), b_d);
  std::memcpy(h_pack.data() + o_t, h_tiles.data(), b_t);

  std::uint8_t *d_pack = nullptr;
  if (enzo::target::unified_memory_compiled()) {
    d_pack = h_pack.data();
  } else {
    d_pack = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(total_bytes));
    enzo::device_pool::memcpy_h2d(d_pack, h_pack.data(), total_bytes, 0,
                                  enzo::target::FieldGroupIndex::kCount);
  }

  const auto *d_descs = reinterpret_cast<const Pgm1Desc *>(d_pack);
  const auto *d_tiles = reinterpret_cast<const PdfTile *>(d_pack + o_t);
  const std::size_t nthr = h_tiles.size() * static_cast<std::size_t>(kTile);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_descs, d_tiles)
#endif
  for (std::size_t wi = 0; wi < nthr; ++wi) {
    const std::size_t bid = wi / static_cast<std::size_t>(kTile);
    const Eint tid = static_cast<Eint>(wi - bid * static_cast<std::size_t>(kTile));
    const PdfTile tile = d_tiles[bid];
    const Pgm1Desc d = d_descs[tile.desc_idx];
    const Eint idx = tile.start_idx + tid;
    if (idx >= d.total) continue;
    if (!d.copy_parent) {
      d.d_dst[idx] = Real(0.0);
      continue;
    }
    const Eint k = idx / d.gplane;
    const Eint rem = idx - k * d.gplane;
    const Eint j = rem / d.gdim0;
    const Eint i = rem - j * d.gdim0;
    if (k >= d.ex2 && k < d.ex2_hi && j >= d.ex1 && j < d.ex1_hi && i >= d.ex0 && i < d.ex0_hi) {
      d.d_dst[idx] = Real(0.0);
    } else {
      const Eint kp = (k + d.po2) / d.r2;
      const Eint jp = (j + d.po1) / d.r1;
      const Eint ip = (i + d.po0) / d.r0;
      const std::size_t pidx =
          (static_cast<std::size_t>(kp) * d.pdim1 + static_cast<std::size_t>(jp)) * d.pdim0 +
          static_cast<std::size_t>(ip);
      d.d_dst[idx] = d.d_src[pidx] + d.comov_off;
    }
  }

  if (!enzo::target::unified_memory_compiled()) {
    enzo::device_pool::free_device_slab(d_pack, total_bytes);
  }
  return true;
}

bool EnzoGpuBatch::PrepareGMF2aLevelDevice(HierarchyEntry *Grids[], Eint StartGrid, Eint EndGrid,
                                           SiblingGridList SiblingList[], TopGridData *MetaData,
                                           Eint /*level*/, FLOAT /*When*/) {
  if (!enzo::target::gpu_active() || NumberOfProcessors != 1 || Grids == NULL ||
      SiblingList == NULL || MetaData == NULL || EndGrid <= StartGrid) {
    return false;
  }
  if (ShearingBoundaryDirection != -1 || QuantumPressure != 0 || HydroMethod >= 3 ||
      RK2SecondStepBaryonDeposit != 0) {
    return false;
  }
  if (ComovingCoordinates && GravitationalConstant != 1) {
    return false;
  }

  constexpr Eint kTile = 256;
  std::vector<BaryDepDesc> h_bdeps;
  std::vector<PdfTile> h_btiles;
  std::vector<SubCoverBox> h_boxes;
  std::vector<GravOverlapBoxDesc> h_ovl;
  std::vector<PdfTile> h_otiles;
  std::vector<ComovSubDesc> h_comov;
  std::vector<PdfTile> h_ctiles;

  const Eint ng = EndGrid - StartGrid;
  h_bdeps.reserve(static_cast<std::size_t>(ng) * 4);
  h_ovl.reserve(static_cast<std::size_t>(ng) * 6);
  h_comov.reserve(static_cast<std::size_t>(ng));

  auto add_baryon_dep = [&](HierarchyEntry *src_he, grid *target, bool is_self) -> bool {
    grid *src = src_he->GridData;
    if (src->NumberOfBaryonFields <= 0) {
      return true;
    }
    if (src->GridRank != 3 || src->ProcessorNumber != MyProcessorNumber) {
      return false;
    }
    Eint DensNum = FindField(Density, src->FieldType, src->NumberOfBaryonFields);
    if (DensNum < 0) {
      return false;
    }

    Eint Refinement[MAX_DIMENSION] = {1, 1, 1};
    target->ComputeRefinementFactors(src, Refinement);
    Eint GridOffset[3], GridOffsetEnd[3], RegionDim[3];
    Real GridStart[3];
    for (Eint dim = 0; dim < 3; ++dim) {
      GridOffset[dim] =
          enzo::nint((src->GridLeftEdge[dim] - target->GravitatingMassFieldLeftEdge[dim]) /
                     target->GravitatingMassFieldCellSize) -
          1;
      if (is_self) {
        GridOffset[dim] =
            enzo::max(GridOffset[dim],
                      enzo::nint((target->GridLeftEdge[dim] -
                                  target->GravitatingMassFieldLeftEdge[dim]) /
                                 target->GravitatingMassFieldCellSize));
      }
      GridStart[dim] = (src->GridLeftEdge[dim] - target->GravitatingMassFieldLeftEdge[dim]) /
                           target->GravitatingMassFieldCellSize -
                       Real(GridOffset[dim]);
      GridOffsetEnd[dim] =
          enzo::nint((src->GridRightEdge[dim] - target->GravitatingMassFieldLeftEdge[dim]) /
                     target->GravitatingMassFieldCellSize);
      if (is_self) {
        GridOffsetEnd[dim] =
            enzo::min(GridOffsetEnd[dim],
                      enzo::nint((target->GridRightEdge[dim] -
                                  target->GravitatingMassFieldLeftEdge[dim]) /
                                 target->GravitatingMassFieldCellSize) -
                          1);
      }
      RegionDim[dim] = GridOffsetEnd[dim] - GridOffset[dim] + 1;
      if ((!is_self && GridOffset[dim] < 0) || RegionDim[dim] < 2) {
        return false;
      }
    }

    const bool simple_self =
        (is_self && Refinement[0] == 1 && Refinement[1] == 1 && Refinement[2] == 1 &&
         enzo::abs(GridStart[0]) < Real(1e-5) && enzo::abs(GridStart[1]) < Real(1e-5) &&
         enzo::abs(GridStart[2]) < Real(1e-5));
    if (is_self && !simple_self) {
      return false;
    }

    src->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const Real *d_bslab = src->GetDeviceBaryonSlab();
    Real *d_gmf = target->GetDeviceGravitatingMassField();
    if (d_bslab == nullptr || d_gmf == nullptr) {
      return false;
    }

    /* Record child subgrid covering boxes for src (replaces host ZeroSolutionUnderSubgrid). */
    const Eint box_start = static_cast<Eint>(h_boxes.size());
    for (HierarchyEntry *sub_he = src_he->NextGridNextLevel; sub_he != NULL;
         sub_he = sub_he->NextGridThisLevel) {
      grid *sub = sub_he->GridData;
      SubCoverBox box{};
      bool ov = true;
      for (Eint dim = 0; dim < 3; ++dim) {
        if (sub->GridRightEdge[dim] <= src->GridLeftEdge[dim] ||
            sub->GridLeftEdge[dim] >= src->GridRightEdge[dim]) {
          ov = false;
          break;
        }
        Eint lo =
            enzo::nint((sub->GridLeftEdge[dim] - src->GridLeftEdge[dim]) / src->CellWidth[dim][0]) +
            src->GridStartIndex[dim];
        Eint hi = enzo::nint((sub->GridRightEdge[dim] - src->GridLeftEdge[dim]) /
                             src->CellWidth[dim][0]) +
                  src->GridStartIndex[dim] - 1;
        lo = enzo::max(lo, src->GridStartIndex[dim]);
        hi = enzo::min(hi, src->GridEndIndex[dim]);
        if (hi < lo) {
          ov = false;
          break;
        }
        if (dim == 0) {
          box.lo0 = lo;
          box.hi0 = hi;
        } else if (dim == 1) {
          box.lo1 = lo;
          box.hi1 = hi;
        } else {
          box.lo2 = lo;
          box.hi2 = hi;
        }
      }
      if (ov) {
        h_boxes.push_back(box);
      }
    }
    const Eint box_end = static_cast<Eint>(h_boxes.size());

    BaryDepDesc bd{};
    bd.d_rho = d_bslab + static_cast<std::size_t>(DensNum) *
                             static_cast<std::size_t>(src->GetBaryonFieldStride());
    bd.d_gmf = d_gmf;
    bd.sdim0 = src->GridDimension[0];
    bd.sdim1 = src->GridDimension[1];
    bd.ss0 = src->GridStartIndex[0];
    bd.ss1 = src->GridStartIndex[1];
    bd.ss2 = src->GridStartIndex[2];
    bd.nx = src->GridEndIndex[0] - bd.ss0 + 1;
    bd.ny = src->GridEndIndex[1] - bd.ss1 + 1;
    bd.nz = src->GridEndIndex[2] - bd.ss2 + 1;
    bd.aplane = bd.nx * bd.ny;
    bd.nact = bd.aplane * bd.nz;
    bd.gdim0 = target->GravitatingMassFieldDimension[0];
    bd.gdim1 = target->GravitatingMassFieldDimension[1];
    bd.go0 = GridOffset[0];
    bd.go1 = GridOffset[1];
    bd.go2 = GridOffset[2];
    bd.rdim0 = RegionDim[0];
    bd.rdim1 = RegionDim[1];
    bd.rdim2 = RegionDim[2];
    bd.fact1 = Real(1.0) / static_cast<Real>(Refinement[0]);
    bd.fact2 = Real(1.0) / static_cast<Real>(Refinement[1]);
    bd.fact3 = Real(1.0) / static_cast<Real>(Refinement[2]);
    bd.start1 = -static_cast<Real>(bd.ss0) + GridStart[0] * static_cast<Real>(Refinement[0]);
    bd.start2 = -static_cast<Real>(bd.ss1) + GridStart[1] * static_cast<Real>(Refinement[1]);
    bd.start3 = -static_cast<Real>(bd.ss2) + GridStart[2] * static_cast<Real>(Refinement[2]);
    bd.weight = bd.fact1 * bd.fact2 * bd.fact3;
    bd.box_start = box_start;
    bd.box_end = box_end;
    bd.is_self_simple = simple_self ? 1 : 0;

    const Eint bi = static_cast<Eint>(h_bdeps.size());
    h_bdeps.push_back(bd);
    for (Eint s0 = 0; s0 < bd.nact; s0 += kTile) {
      h_btiles.push_back({bi, s0});
    }
    return true;
  };

  std::vector<HierarchyEntry *> stack;
  stack.reserve(128);
  for (Eint g1 = StartGrid; g1 < EndGrid; ++g1) {
    HierarchyEntry *he = Grids[g1];
    grid *cur = he->GridData;
    if (cur->GridRank != 3 || cur->ProcessorNumber != MyProcessorNumber) {
      return false;
    }
    cur->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadWrite);
    Real *d_dst_gmf = cur->GetDeviceGravitatingMassField();
    if (d_dst_gmf == nullptr) {
      return false;
    }

    if (!SelfGravityGasOff) {
      if (!add_baryon_dep(he, cur, true)) {
        return false;
      }
      if (he->NextGridNextLevel != NULL) {
        stack.push_back(he->NextGridNextLevel);
        while (!stack.empty()) {
          HierarchyEntry *desc = stack.back();
          stack.pop_back();
          if (!add_baryon_dep(desc, cur, false)) {
            return false;
          }
          if (desc->NextGridThisLevel != NULL)
            stack.push_back(desc->NextGridThisLevel);
          if (desc->NextGridNextLevel != NULL)
            stack.push_back(desc->NextGridNextLevel);
        }
      }
    }

    /* Sibling + self AddOverlappingParticleMassField boxes. */
    for (Eint s2 = 0; s2 < SiblingList[g1].NumberOfSiblings; ++s2) {
      grid *sib = SiblingList[g1].GridList[s2];
      if (sib->ProcessorNumber != MyProcessorNumber) {
        return false;
      }
      sib->RequireOnDevice(enzo::target::kGravMassParticles, enzo::target::AccessMode::kReadOnly);
      const Real *d_src_pmf = sib->GetDeviceGravitatingMassFieldParticles();
      if (d_src_pmf == nullptr) {
        continue;
      }
      const FLOAT cle_lo[3] = {cur->CellLeftEdge[0][0], cur->CellLeftEdge[1][0],
                               cur->CellLeftEdge[2][0]};
      const FLOAT cle_hi[3] = {cur->CellLeftEdge[0][cur->GridDimension[0] - 1],
                               cur->CellLeftEdge[1][cur->GridDimension[1] - 1],
                               cur->CellLeftEdge[2][cur->GridDimension[2] - 1]};
      pdf_for_each_periodic_offset(
          cur, sib, cle_lo, cle_hi, MetaData->LeftFaceBoundaryCondition,
          MetaData->RightFaceBoundaryCondition,
          /*do_self=*/true, [&](const FLOAT EdgeOffset[MAX_DIMENSION]) {
            FLOAT Left[3], Right[3];
            for (Eint d = 0; d < 3; ++d) {
              Left[d] = enzo::max(cur->GravitatingMassFieldLeftEdge[d] + EdgeOffset[d],
                                  sib->GravitatingMassFieldParticlesLeftEdge[d]);
              Right[d] = enzo::min(
                  cur->GravitatingMassFieldLeftEdge[d] +
                      cur->GravitatingMassFieldCellSize * cur->GravitatingMassFieldDimension[d] +
                      EdgeOffset[d],
                  sib->GravitatingMassFieldParticlesLeftEdge[d] +
                      sib->GravitatingMassFieldParticlesCellSize *
                          sib->GravitatingMassFieldParticlesDimension[d]);
              if (Left[d] + 0.5 * cur->GravitatingMassFieldCellSize >= Right[d]) {
                return;
              }
            }
            GravOverlapBoxDesc od{};
            od.d_dst = d_dst_gmf;
            od.d_src = d_src_pmf;
            od.td0 = cur->GravitatingMassFieldDimension[0];
            od.td1 = cur->GravitatingMassFieldDimension[1];
            od.od0 = sib->GravitatingMassFieldParticlesDimension[0];
            od.od1 = sib->GravitatingMassFieldParticlesDimension[1];
            Eint Start[3], Dim[3], StartOther[3];
            for (Eint d = 0; d < 3; ++d) {
              Start[d] = enzo::nint((Left[d] - (cur->GravitatingMassFieldLeftEdge[d] +
                                                EdgeOffset[d])) /
                                    cur->GravitatingMassFieldCellSize);
              const Eint End = enzo::nint((Right[d] - (cur->GravitatingMassFieldLeftEdge[d] +
                                                       EdgeOffset[d])) /
                                          cur->GravitatingMassFieldCellSize) -
                               1;
              Dim[d] = End - Start[d] + 1;
              if (Dim[d] <= 0) {
                return;
              }
              StartOther[d] =
                  enzo::nint((Left[d] - sib->GravitatingMassFieldParticlesLeftEdge[d]) /
                             sib->GravitatingMassFieldParticlesCellSize);
            }
            od.s0 = Start[0];
            od.s1 = Start[1];
            od.s2 = Start[2];
            od.so0 = StartOther[0];
            od.so1 = StartOther[1];
            od.so2 = StartOther[2];
            od.d0 = Dim[0];
            od.d1 = Dim[1];
            od.d2 = Dim[2];
            od.plane = Dim[0] * Dim[1];
            od.total = od.plane * Dim[2];
            const Eint oi = static_cast<Eint>(h_ovl.size());
            h_ovl.push_back(od);
            for (Eint s0 = 0; s0 < od.total; s0 += kTile) {
              h_otiles.push_back({oi, s0});
            }
          });
    }

    if (ComovingCoordinates) {
      const Eint gsize = cur->GravitatingMassFieldDimension[0] *
                         cur->GravitatingMassFieldDimension[1] *
                         cur->GravitatingMassFieldDimension[2];
      const Eint ci = static_cast<Eint>(h_comov.size());
      h_comov.push_back({d_dst_gmf, gsize});
      for (Eint s0 = 0; s0 < gsize; s0 += kTile) {
        h_ctiles.push_back({ci, s0});
      }
    }
  }

  if (h_btiles.empty() && h_otiles.empty() && h_ctiles.empty()) {
    return true;
  }

  const std::size_t b_bd = h_bdeps.empty() ? sizeof(BaryDepDesc) : (h_bdeps.size() * sizeof(BaryDepDesc));
  const std::size_t b_bt = h_btiles.empty() ? sizeof(PdfTile) : (h_btiles.size() * sizeof(PdfTile));
  const std::size_t b_bx = h_boxes.empty() ? sizeof(SubCoverBox) : (h_boxes.size() * sizeof(SubCoverBox));
  const std::size_t b_ov = h_ovl.empty() ? sizeof(GravOverlapBoxDesc) : (h_ovl.size() * sizeof(GravOverlapBoxDesc));
  const std::size_t b_ot = h_otiles.empty() ? sizeof(PdfTile) : (h_otiles.size() * sizeof(PdfTile));
  const std::size_t b_cm = h_comov.empty() ? sizeof(ComovSubDesc) : (h_comov.size() * sizeof(ComovSubDesc));
  const std::size_t b_ct = h_ctiles.empty() ? sizeof(PdfTile) : (h_ctiles.size() * sizeof(PdfTile));

  const std::size_t o_bd = 0;
  const std::size_t o_bt = pdf_align128(b_bd);
  const std::size_t o_bx = pdf_align128(o_bt + b_bt);
  const std::size_t o_ov = pdf_align128(o_bx + b_bx);
  const std::size_t o_ot = pdf_align128(o_ov + b_ov);
  const std::size_t o_cm = pdf_align128(o_ot + b_ot);
  const std::size_t o_ct = pdf_align128(o_cm + b_cm);
  const std::size_t total_bytes = pdf_align128(o_ct + b_ct);

  std::vector<std::uint8_t> h_pack(total_bytes, 0);
  if (!h_bdeps.empty()) std::memcpy(h_pack.data() + o_bd, h_bdeps.data(), b_bd);
  if (!h_btiles.empty()) std::memcpy(h_pack.data() + o_bt, h_btiles.data(), b_bt);
  if (!h_boxes.empty()) std::memcpy(h_pack.data() + o_bx, h_boxes.data(), b_bx);
  if (!h_ovl.empty()) std::memcpy(h_pack.data() + o_ov, h_ovl.data(), b_ov);
  if (!h_otiles.empty()) std::memcpy(h_pack.data() + o_ot, h_otiles.data(), b_ot);
  if (!h_comov.empty()) std::memcpy(h_pack.data() + o_cm, h_comov.data(), b_cm);
  if (!h_ctiles.empty()) std::memcpy(h_pack.data() + o_ct, h_ctiles.data(), b_ct);

  std::uint8_t *d_pack = nullptr;
  if (enzo::target::unified_memory_compiled()) {
    d_pack = h_pack.data();
  } else {
    d_pack = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(total_bytes));
    enzo::device_pool::memcpy_h2d(d_pack, h_pack.data(), total_bytes, 0,
                                  enzo::target::FieldGroupIndex::kCount);
  }

  const auto *d_bd = reinterpret_cast<const BaryDepDesc *>(d_pack + o_bd);
  const auto *d_bt = reinterpret_cast<const PdfTile *>(d_pack + o_bt);
  const auto *d_bx = reinterpret_cast<const SubCoverBox *>(d_pack + o_bx);
  const auto *d_ov = reinterpret_cast<const GravOverlapBoxDesc *>(d_pack + o_ov);
  const auto *d_ot = reinterpret_cast<const PdfTile *>(d_pack + o_ot);
  const auto *d_cm = reinterpret_cast<const ComovSubDesc *>(d_pack + o_cm);
  const auto *d_ct = reinterpret_cast<const PdfTile *>(d_pack + o_ct);

  /* Kernel 1: Batched self + descendant baryon deposit into GravitatingMassField. */
  if (!h_btiles.empty()) {
    const std::size_t nthr = h_btiles.size() * static_cast<std::size_t>(kTile);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_bd, d_bt, d_bx)
#endif
    for (std::size_t wi = 0; wi < nthr; ++wi) {
      const std::size_t bid = wi / static_cast<std::size_t>(kTile);
      const Eint tid = static_cast<Eint>(wi - bid * static_cast<std::size_t>(kTile));
      const PdfTile tile = d_bt[bid];
      const BaryDepDesc bd = d_bd[tile.desc_idx];
      const Eint aidx = tile.start_idx + tid;
      if (aidx >= bd.nact) continue;

      const Eint kk = aidx / bd.aplane;
      const Eint rem = aidx - kk * bd.aplane;
      const Eint jj = rem / bd.nx;
      const Eint ii = rem - jj * bd.nx;
      const Eint ci = bd.ss0 + ii;
      const Eint cj = bd.ss1 + jj;
      const Eint ck = bd.ss2 + kk;

      bool covered = false;
      for (Eint b = bd.box_start; b < bd.box_end; ++b) {
        const SubCoverBox sb = d_bx[b];
        if (ci >= sb.lo0 && ci <= sb.hi0 && cj >= sb.lo1 && cj <= sb.hi1 && ck >= sb.lo2 &&
            ck <= sb.hi2) {
          covered = true;
          break;
        }
      }
      if (covered) continue;

      const std::size_t sidx =
          (static_cast<std::size_t>(ck) * bd.sdim1 + static_cast<std::size_t>(cj)) * bd.sdim0 +
          static_cast<std::size_t>(ci);
      const Real rho_v = bd.d_rho[sidx];

      if (bd.is_self_simple) {
        const std::size_t gidx =
            (static_cast<std::size_t>(bd.go2 + kk) * bd.gdim1 +
             static_cast<std::size_t>(bd.go1 + jj)) *
                bd.gdim0 +
            static_cast<std::size_t>(bd.go0 + ii);
#ifdef _OPENMP
#pragma omp atomic update
#endif
        bd.d_gmf[gidx] += rho_v;
      } else {
        const Eint i1 = enzo::min(
            enzo::max(static_cast<Eint>((bd.start1 + static_cast<Real>(ci + 1) - Real(0.5)) *
                                        bd.fact1),
                      0),
            bd.rdim0 - 1);
        const Eint j1 = enzo::min(
            enzo::max(static_cast<Eint>((bd.start2 + static_cast<Real>(cj + 1) - Real(0.5)) *
                                        bd.fact2),
                      0),
            bd.rdim1 - 1);
        const Eint k1 = enzo::min(
            enzo::max(static_cast<Eint>((bd.start3 + static_cast<Real>(ck + 1) - Real(0.5)) *
                                        bd.fact3),
                      0),
            bd.rdim2 - 1);
        const std::size_t gidx =
            (static_cast<std::size_t>(bd.go2 + k1) * bd.gdim1 +
             static_cast<std::size_t>(bd.go1 + j1)) *
                bd.gdim0 +
            static_cast<std::size_t>(bd.go0 + i1);
        const Real add_val = bd.weight * rho_v;
#ifdef _OPENMP
#pragma omp atomic update
#endif
        bd.d_gmf[gidx] += add_val;
      }
    }
  }

  /* Kernel 2: Batched AddOverlappingParticleMassField across all local siblings. */
  if (!h_otiles.empty()) {
    const std::size_t nthr = h_otiles.size() * static_cast<std::size_t>(kTile);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_ov, d_ot)
#endif
    for (std::size_t wi = 0; wi < nthr; ++wi) {
      const std::size_t bid = wi / static_cast<std::size_t>(kTile);
      const Eint tid = static_cast<Eint>(wi - bid * static_cast<std::size_t>(kTile));
      const PdfTile tile = d_ot[bid];
      const GravOverlapBoxDesc od = d_ov[tile.desc_idx];
      const Eint idx = tile.start_idx + tid;
      if (idx >= od.total) continue;
      const Eint kk = idx / od.plane;
      const Eint rem = idx - kk * od.plane;
      const Eint jj = rem / od.d0;
      const Eint ii = rem - jj * od.d0;
      const std::size_t tidx =
          (static_cast<std::size_t>(kk + od.s2) * od.td1 + static_cast<std::size_t>(jj + od.s1)) *
              od.td0 +
          static_cast<std::size_t>(ii + od.s0);
      const std::size_t oidx =
          (static_cast<std::size_t>(kk + od.so2) * od.od1 + static_cast<std::size_t>(jj + od.so1)) *
              od.od0 +
          static_cast<std::size_t>(ii + od.so0);
      const Real val = od.d_src[oidx];
      if (val != Real(0.0)) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
        od.d_dst[tidx] += val;
      }
    }
  }

  /* Kernel 3: Batched ComovingGravitySourceTerm (-AverageDensity). */
  if (!h_ctiles.empty()) {
    const Real avg_dens =
        (ProblemType == 50 || ProblemType == 60 || ProblemType == 61) ? Real(0.0) : Real(1.0);
    if (avg_dens != Real(0.0)) {
      const std::size_t nthr = h_ctiles.size() * static_cast<std::size_t>(kTile);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_cm, d_ct)
#endif
      for (std::size_t wi = 0; wi < nthr; ++wi) {
        const std::size_t bid = wi / static_cast<std::size_t>(kTile);
        const Eint tid = static_cast<Eint>(wi - bid * static_cast<std::size_t>(kTile));
        const PdfTile tile = d_ct[bid];
        const ComovSubDesc cd = d_cm[tile.desc_idx];
        const Eint idx = tile.start_idx + tid;
        if (idx < cd.size) {
          cd.d_gmf[idx] -= avg_dens;
        }
      }
    }
  }

  if (!enzo::target::unified_memory_compiled()) {
    enzo::device_pool::free_device_slab(d_pack, total_bytes);
  }
  return true;
}

bool EnzoGpuBatch::PrepareGMF2bLevelDevice(HierarchyEntry *Grids[], Eint StartGrid, Eint EndGrid,
                                           Eint level) {
  if (!enzo::target::gpu_active() || NumberOfProcessors != 1 || Grids == NULL ||
      EndGrid <= StartGrid) {
    return false;
  }
  if (level <= 0) {
    return true;
  }

  constexpr Eint kTile = 256;
  std::vector<PotProlongDesc> h_descs;
  std::vector<PdfTile> h_tiles;
  h_descs.reserve(static_cast<std::size_t>(EndGrid - StartGrid));

  for (Eint g1 = StartGrid; g1 < EndGrid; ++g1) {
    HierarchyEntry *he = Grids[g1];
    grid *child = he->GridData;
    grid *parent = (he->ParentGrid != NULL) ? he->ParentGrid->GridData : NULL;
    if (parent == NULL || child->GridRank != 3 || child->ProcessorNumber != MyProcessorNumber ||
        parent->ProcessorNumber != MyProcessorNumber) {
      return false;
    }
    const Eint d0 = child->GravitatingMassFieldDimension[0];
    const Eint d1 = child->GravitatingMassFieldDimension[1];
    const Eint d2 = child->GravitatingMassFieldDimension[2];
    const Eint size = d0 * d1 * d2;
    child->EnsurePotentialSlab(size, false);
    child->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kWriteOverwrite);
    parent->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
    Real *d_dst = child->GetDevicePotentialField();
    const Real *d_src = parent->GetDevicePotentialField();
    if (d_dst == nullptr || d_src == nullptr) {
      return false;
    }

    Eint Refinement[MAX_DIMENSION] = {1, 1, 1};
    parent->ComputeRefinementFactors(child, Refinement);
    Eint ParentOffset[3];
    for (Eint dim = 0; dim < 3; ++dim) {
      ParentOffset[dim] = enzo::nint((child->GravitatingMassFieldLeftEdge[dim] -
                                      parent->GravitatingMassFieldLeftEdge[dim]) /
                                     child->GravitatingMassFieldCellSize);
      const Eint pstart = ParentOffset[dim] / Refinement[dim] - 1;
      const Eint ptdim =
          (ParentOffset[dim] + child->GravitatingMassFieldDimension[dim] - 1) / Refinement[dim] -
          pstart + 3;
      if (pstart < 0 || pstart + ptdim > parent->GravitatingMassFieldDimension[dim]) {
        ENZO_VFAIL("ParentStartIndex[{}] = {} ParentTempDim = {}({}).\n", dim, pstart, ptdim,
                   parent->GravitatingMassFieldDimension[dim])
      }
    }

    PotProlongDesc pd{};
    pd.d_dst = d_dst;
    pd.d_src = d_src;
    pd.ddim0 = d0;
    pd.ddim1 = d1;
    pd.dplane = d0 * d1;
    pd.size = size;
    pd.sdim0 = parent->GravitatingMassFieldDimension[0];
    pd.sdim1 = parent->GravitatingMassFieldDimension[1];
    pd.sdim2 = parent->GravitatingMassFieldDimension[2];
    pd.sstride = pd.sdim0 * pd.sdim1;
    pd.start0 = ParentOffset[0];
    pd.start1 = ParentOffset[1];
    pd.start2 = ParentOffset[2];
    pd.fact0 = Real(1.0) / static_cast<Real>(Refinement[0]);
    pd.fact1 = Real(1.0) / static_cast<Real>(Refinement[1]);
    pd.fact2 = Real(1.0) / static_cast<Real>(Refinement[2]);

    const Eint di = static_cast<Eint>(h_descs.size());
    h_descs.push_back(pd);
    for (Eint s0 = 0; s0 < size; s0 += kTile) {
      h_tiles.push_back({di, s0});
    }
  }

  if (h_tiles.empty()) {
    return true;
  }

  const std::size_t b_d = h_descs.size() * sizeof(PotProlongDesc);
  const std::size_t b_t = h_tiles.size() * sizeof(PdfTile);
  const std::size_t o_t = pdf_align128(b_d);
  const std::size_t total_bytes = pdf_align128(o_t + b_t);

  std::vector<std::uint8_t> h_pack(total_bytes, 0);
  std::memcpy(h_pack.data(), h_descs.data(), b_d);
  std::memcpy(h_pack.data() + o_t, h_tiles.data(), b_t);

  std::uint8_t *d_pack = nullptr;
  if (enzo::target::unified_memory_compiled()) {
    d_pack = h_pack.data();
  } else {
    d_pack = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(total_bytes));
    enzo::device_pool::memcpy_h2d(d_pack, h_pack.data(), total_bytes, 0,
                                  enzo::target::FieldGroupIndex::kCount);
  }

  const auto *d_descs = reinterpret_cast<const PotProlongDesc *>(d_pack);
  const auto *d_tiles = reinterpret_cast<const PdfTile *>(d_pack + o_t);
  const std::size_t nthr = h_tiles.size() * static_cast<std::size_t>(kTile);
  const Real half = Real(0.5001);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_descs, d_tiles)
#endif
  for (std::size_t wi = 0; wi < nthr; ++wi) {
    const std::size_t bid = wi / static_cast<std::size_t>(kTile);
    const Eint tid = static_cast<Eint>(wi - bid * static_cast<std::size_t>(kTile));
    const PdfTile tile = d_tiles[bid];
    const PotProlongDesc pd = d_descs[tile.desc_idx];
    const Eint idx = tile.start_idx + tid;
    if (idx >= pd.size) continue;

    const Eint k0 = idx / pd.dplane;
    const Eint rem = idx - k0 * pd.dplane;
    const Eint j0 = rem / pd.ddim0;
    const Eint i0 = rem - j0 * pd.ddim0;
    const Eint k = k0 + 1, j = j0 + 1, i = i0 + 1;

    const Real edge0 = static_cast<Real>(pd.sdim0) - half;
    const Real edge1 = static_cast<Real>(pd.sdim1) - half;
    const Real edge2 = static_cast<Real>(pd.sdim2) - half;

    const Real z = enzo::min(enzo::max((static_cast<Real>(k + pd.start2) - Real(0.5)) * pd.fact2,
                                       half),
                             edge2);
    const Eint k1 = static_cast<Eint>(z + Real(0.5)) - 1;
    const Real dz = static_cast<Real>(k1 + 1) + Real(0.5) - z;
    const Real om_dz = Real(1.0) - dz;

    const Real y = enzo::min(enzo::max((static_cast<Real>(j + pd.start1) - Real(0.5)) * pd.fact1,
                                       half),
                             edge1);
    const Eint j1 = static_cast<Eint>(y + Real(0.5)) - 1;
    const Real dy = static_cast<Real>(j1 + 1) + Real(0.5) - y;
    const Real om_dy = Real(1.0) - dy;

    const Real x = enzo::min(enzo::max((static_cast<Real>(i + pd.start0) - Real(0.5)) * pd.fact0,
                                       half),
                             edge0);
    const Eint i1 = static_cast<Eint>(x + Real(0.5)) - 1;
    const Real dx = static_cast<Real>(i1 + 1) + Real(0.5) - x;
    const Real om_dx = Real(1.0) - dx;

    const Real w00 = dy * dz;
    const Real w01 = om_dy * dz;
    const Real w10 = dy * om_dz;
    const Real w11 = om_dy * om_dz;
    const std::size_t s00 = static_cast<std::size_t>(k1) * pd.sstride +
                            static_cast<std::size_t>(j1) * pd.sdim0 + static_cast<std::size_t>(i1);
    const std::size_t s01 = s00 + static_cast<std::size_t>(pd.sdim0);
    const std::size_t s10 = s00 + static_cast<std::size_t>(pd.sstride);
    const std::size_t s11 = s10 + static_cast<std::size_t>(pd.sdim0);
    pd.d_dst[idx] = (pd.d_src[s00] * dx + pd.d_src[s00 + 1] * om_dx) * w00 +
                    (pd.d_src[s01] * dx + pd.d_src[s01 + 1] * om_dx) * w01 +
                    (pd.d_src[s10] * dx + pd.d_src[s10 + 1] * om_dx) * w10 +
                    (pd.d_src[s11] * dx + pd.d_src[s11 + 1] * om_dx) * w11;
  }

  if (!enzo::target::unified_memory_compiled()) {
    enzo::device_pool::free_device_slab(d_pack, total_bytes);
  }
  return true;
}

bool EnzoGpuBatch::CopyOverlappingMassFieldLevelDevice(HierarchyEntry *Grids[], Eint StartGrid,
                                                       Eint EndGrid, SiblingGridList SiblingList[],
                                                       TopGridData *MetaData) {
  if (!enzo::target::gpu_active() || NumberOfProcessors != 1 || Grids == NULL ||
      SiblingList == NULL || MetaData == NULL || EndGrid <= StartGrid) {
    return false;
  }
  if (ShearingBoundaryDirection != -1) {
    return false;
  }

  constexpr Eint kTile = 256;
  std::vector<GravOverlapBoxDesc> h_boxes;
  std::vector<PdfTile> h_tiles;
  h_boxes.reserve(static_cast<std::size_t>(EndGrid - StartGrid) * 4);

  for (Eint g1 = StartGrid; g1 < EndGrid; ++g1) {
    grid *cur = Grids[g1]->GridData;
    if (cur->GridRank != 3 || cur->ProcessorNumber != MyProcessorNumber) {
      return false;
    }
    cur->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadWrite);
    Real *d_dst = cur->GetDeviceGravitatingMassField();
    if (d_dst == nullptr) {
      return false;
    }
    for (Eint s2 = 0; s2 < SiblingList[g1].NumberOfSiblings; ++s2) {
      grid *sib = SiblingList[g1].GridList[s2];
      if (sib->ProcessorNumber != MyProcessorNumber) {
        return false;
      }
      sib->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadOnly);
      const Real *d_src = sib->GetDeviceGravitatingMassField();
      if (d_src == nullptr) {
        return false;
      }
      const FLOAT cle_lo[3] = {cur->CellLeftEdge[0][0], cur->CellLeftEdge[1][0],
                               cur->CellLeftEdge[2][0]};
      const FLOAT cle_hi[3] = {cur->CellLeftEdge[0][cur->GridDimension[0] - 1],
                               cur->CellLeftEdge[1][cur->GridDimension[1] - 1],
                               cur->CellLeftEdge[2][cur->GridDimension[2] - 1]};
      pdf_for_each_periodic_offset(
          cur, sib, cle_lo, cle_hi, MetaData->LeftFaceBoundaryCondition,
          MetaData->RightFaceBoundaryCondition,
          /*do_self=*/false, [&](const FLOAT EdgeOffset[MAX_DIMENSION]) {
            FLOAT Left[3], Right[3];
            for (Eint d = 0; d < 3; ++d) {
              Left[d] = enzo::max(cur->GravitatingMassFieldLeftEdge[d] + EdgeOffset[d],
                                  sib->GridLeftEdge[d]);
              Right[d] = enzo::min(cur->GravitatingMassFieldLeftEdge[d] + EdgeOffset[d] +
                                       cur->GravitatingMassFieldCellSize *
                                           cur->GravitatingMassFieldDimension[d],
                                   sib->GridRightEdge[d]);
              if (Left[d] >= Right[d]) {
                return;
              }
            }
            Eint Start[3], Dim[3], StartOther[3];
            for (Eint d = 0; d < 3; ++d) {
              Start[d] = enzo::nint((Left[d] - (cur->GravitatingMassFieldLeftEdge[d] +
                                                EdgeOffset[d])) /
                                    cur->GravitatingMassFieldCellSize);
              const Eint End = enzo::nint((Right[d] - (cur->GravitatingMassFieldLeftEdge[d] +
                                                       EdgeOffset[d])) /
                                          cur->GravitatingMassFieldCellSize) -
                               1;
              if (End - Start[d] < 0) {
                return;
              }
              Dim[d] = End - Start[d] + 1;
              StartOther[d] = enzo::nint((Left[d] - sib->GravitatingMassFieldLeftEdge[d]) /
                                         sib->GravitatingMassFieldCellSize);
            }
            GravOverlapBoxDesc bd{};
            bd.d_dst = d_dst;
            bd.d_src = d_src;
            bd.td0 = cur->GravitatingMassFieldDimension[0];
            bd.td1 = cur->GravitatingMassFieldDimension[1];
            bd.od0 = sib->GravitatingMassFieldDimension[0];
            bd.od1 = sib->GravitatingMassFieldDimension[1];
            bd.s0 = Start[0];
            bd.s1 = Start[1];
            bd.s2 = Start[2];
            bd.so0 = StartOther[0];
            bd.so1 = StartOther[1];
            bd.so2 = StartOther[2];
            bd.d0 = Dim[0];
            bd.d1 = Dim[1];
            bd.d2 = Dim[2];
            bd.plane = Dim[0] * Dim[1];
            bd.total = bd.plane * Dim[2];
            const Eint bi = static_cast<Eint>(h_boxes.size());
            h_boxes.push_back(bd);
            for (Eint s0 = 0; s0 < bd.total; s0 += kTile) {
              h_tiles.push_back({bi, s0});
            }
          });
    }
  }

  if (h_tiles.empty()) {
    return true;
  }

  const std::size_t b_b = h_boxes.size() * sizeof(GravOverlapBoxDesc);
  const std::size_t b_t = h_tiles.size() * sizeof(PdfTile);
  const std::size_t o_t = pdf_align128(b_b);
  const std::size_t total_bytes = pdf_align128(o_t + b_t);

  std::vector<std::uint8_t> h_pack(total_bytes, 0);
  std::memcpy(h_pack.data(), h_boxes.data(), b_b);
  std::memcpy(h_pack.data() + o_t, h_tiles.data(), b_t);

  std::uint8_t *d_pack = nullptr;
  if (enzo::target::unified_memory_compiled()) {
    d_pack = h_pack.data();
  } else {
    d_pack = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(total_bytes));
    enzo::device_pool::memcpy_h2d(d_pack, h_pack.data(), total_bytes, 0,
                                  enzo::target::FieldGroupIndex::kCount);
  }

  const auto *d_boxes = reinterpret_cast<const GravOverlapBoxDesc *>(d_pack);
  const auto *d_tiles = reinterpret_cast<const PdfTile *>(d_pack + o_t);
  const std::size_t nthr = h_tiles.size() * static_cast<std::size_t>(kTile);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_boxes, d_tiles)
#endif
  for (std::size_t wi = 0; wi < nthr; ++wi) {
    const std::size_t bid = wi / static_cast<std::size_t>(kTile);
    const Eint tid = static_cast<Eint>(wi - bid * static_cast<std::size_t>(kTile));
    const PdfTile tile = d_tiles[bid];
    const GravOverlapBoxDesc bd = d_boxes[tile.desc_idx];
    const Eint idx = tile.start_idx + tid;
    if (idx >= bd.total) continue;
    const Eint kk = idx / bd.plane;
    const Eint rem = idx - kk * bd.plane;
    const Eint jj = rem / bd.d0;
    const Eint ii = rem - jj * bd.d0;
    const std::size_t tidx =
        (static_cast<std::size_t>(kk + bd.s2) * bd.td1 + static_cast<std::size_t>(jj + bd.s1)) *
            bd.td0 +
        static_cast<std::size_t>(ii + bd.s0);
    const std::size_t oidx =
        (static_cast<std::size_t>(kk + bd.so2) * bd.od1 + static_cast<std::size_t>(jj + bd.so1)) *
            bd.od0 +
        static_cast<std::size_t>(ii + bd.so0);
    bd.d_dst[tidx] = bd.d_src[oidx];
  }

  if (!enzo::target::unified_memory_compiled()) {
    enzo::device_pool::free_device_slab(d_pack, total_bytes);
  }
  return true;
}
