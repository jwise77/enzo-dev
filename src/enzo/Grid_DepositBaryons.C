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
#include <map>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoBoxGeometry.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoGravXrank.h"
#include "EnzoLevelPipeline.h"
#include "EnzoProlongationKernels.h"
#include "EnzoTarget.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "FastSiblingLocator.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "communication.h"
#include "mpi/EnzoMpiExchange.h"

/* function prototypes */

#ifdef USE_MPI
#endif /* USE_MPI */

extern "C" void FORTRAN_NAME(dep_grid_cic)(Real *source, Real *dest, Real *velx, Real *vely,
                                           Real *velz, Real *dt, Real *rfield, int *ndim,
                                           hydro_method *ihydro, Real *delx, Real *dely, Real *delz,
                                           int *sdim1, int *sdim2, int *sdim3, int *sstart1,
                                           int *sstart2, int *sstart3, int *send1, int *send2,
                                           int *send3, Real *offset1, Real *offset2, Real *offset3,
                                           int *ddim1, int *ddim2, int *ddim3, int *refine1,
                                           int *refine2, int *refine3);

extern "C" void FORTRAN_NAME(dep_grid_ngp)(Real *source, Real *dest, Real *temp, Real *velx,
                                           Real *vely, Real *velz, Real *dt, Real *rfield,
                                           int *ndim, hydro_method *ihydro, Real *delx, Real *dely,
                                           Real *delz, int *sdim1, int *sdim2, int *sdim3,
                                           int *sstart1, int *sstart2, int *sstart3, int *send1,
                                           int *send2, int *send3, Real *offset1, Real *offset2,
                                           Real *offset3, int *ddim1, int *ddim2, int *ddim3,
                                           int *refine1, int *refine2, int *refine3);

int RK2SecondStepBaryonDeposit = 0;
extern bool g_enzo_atomic_deposit_baryons;

/* InterpolateBoundaryFromParent function */

#ifdef USE_MPI
namespace {
// Out-of-line helper so Clang 19 OpenMP offload keeps GPU lambda ordinals
// stable inside grid::DepositBaryons (avoids dropped target kernels).
void post_deposit_baryons_receive(MPI_Request req, Real *dens_field, grid *self, grid *target_grid,
                                  FLOAT deposit_time) {
  enzo::mpi::post_grid_receive(
      req, enzo::mpi::SendRecvSlab::from_typed(dens_field), self, target_grid, 5,
      /*parallel_safe=*/true,
      [self, target_grid, deposit_time](fluxes **[], int[], TopGridData *) -> int {
        return self->DepositBaryons(target_grid, deposit_time);
      });
}
}  // namespace
#endif /* USE_MPI */

int grid::DepositBaryons(grid *TargetGrid, FLOAT DepositTime) {
  if (ProcessorNumber != TargetGrid->ProcessorNumber && NumberOfProcessors > 1 &&
      CommunicationDirection == COMMUNICATION_SEND_RECEIVE) {
    ENZO_VFAIL(
        "grid::DepositBaryons (P{} -> P{}): cross-rank blocking "
        "COMMUNICATION_SEND_RECEIVE is retired; use COMMUNICATION_POST_RECEIVE + "
        "COMMUNICATION_SEND + CommunicationReceiveHandler().\n",
        ProcessorNumber, TargetGrid->ProcessorNumber);
  }

  /* If this doesn't concern us, return. */
  if (TargetGrid->CommunicationMethodShouldExit(this) || NumberOfBaryonFields == 0)
    return SUCCESS;

  TargetGrid->DebugCheck("DepositBaryons_target");
  this->DebugCheck("DepositBaryons_this");

  /* Declarations. */

  Real GridStart[MAX_DIMENSION] = {0, 0, 0};
  int GridOffset[MAX_DIMENSION] = {0, 0, 0}, Refinement[MAX_DIMENSION],
      RegionDim[MAX_DIMENSION] = {1, 1, 1}, GridOffsetEnd[MAX_DIMENSION], i, j, k, index, gmindex,
      dim, size = 1;

  /* Find fields: density, total energy, velocity1-3. */

  int DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum;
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

  int DepositGridCIC = FALSE;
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
    const int fstride = this->GetBaryonFieldStride();
    const Real *d_rho = d_bslab + static_cast<std::size_t>(DensNum) * fstride;
    const Real *d_rho_old =
        use_old ? (this->GetDeviceOldBaryonSlab() +
                   static_cast<std::size_t>(DensNum) * this->GetOldBaryonFieldStride())
                : d_rho;
    const Real *d_vx = d_bslab + static_cast<std::size_t>(Vel1Num) * fstride;
    const Real *d_vy = d_bslab + static_cast<std::size_t>(Vel2Num) * fstride;
    const Real *d_vz = d_bslab + static_cast<std::size_t>(Vel3Num) * fstride;
    Real *d_gmf = this->GetDeviceGravitatingMassField();

    const int csize = GridDimension[0] * GridDimension[1] * GridDimension[2];
    const Real *h_rfield = BaryonField[NumberOfBaryonFields];
    bool rfield_nonzero = false;
    if (h_rfield != NULL) {
      for (int ci = 0; ci < csize; ++ci) {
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

    const int sdim0 = GridDimension[0], sdim1 = GridDimension[1];
    const int ss0 = GridStartIndex[0], ss1 = GridStartIndex[1], ss2 = GridStartIndex[2];
    const int se0 = GridEndIndex[0], se1 = GridEndIndex[1], se2 = GridEndIndex[2];
    const int nx = se0 - ss0 + 1, ny = se1 - ss1 + 1, nz = se2 - ss2 + 1;
    const int gdim0 = GravitatingMassFieldDimension[0];
    const int gdim1 = GravitatingMassFieldDimension[1];
    const int go0 = GridOffset[0], go1 = GridOffset[1], go2 = GridOffset[2];
    const int rdim0 = RegionDim[0], rdim1 = RegionDim[1], rdim2 = RegionDim[2];
    const bool simple_self =
        (dt == Real(0.0) && Refinement[0] == 1 && Refinement[1] == 1 && Refinement[2] == 1 &&
         enzo::abs(GridStart[0]) < Real(1e-5) && enzo::abs(GridStart[1]) < Real(1e-5) &&
         enzo::abs(GridStart[2]) < Real(1e-5));
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;

    if (simple_self) {
      const int aplane = nx * ny;
      const int atotal = aplane * nz;
      const Real *rf_ptr = d_rfield;
      enzo::exec::parallel_for_1d(atotal, pol, [=](int aidx) {
        const int kk = aidx / aplane;
        const int rem = aidx - kk * aplane;
        const int jj = rem / nx;
        const int ii = rem - jj * nx;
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
      const int rplane = rdim0 * rdim1;
      const int aplane = nx * ny;
      const int atotal = aplane * nz;
      const bool is_zeus = (HydroMethod == Zeus_Hydro);
      const Real *rf_ptr = d_rfield;
      const Real tiny_v = static_cast<Real>(tiny_number);

      /* Pass 1: scatter mass and mass*v into d_temp[0..3] */
      enzo::exec::parallel_for_1d(atotal, pol, [=](int aidx) {
        const int kk = aidx / aplane;
        const int rem = aidx - kk * aplane;
        const int jj = rem / nx;
        const int ii = rem - jj * nx;
        const int ci = ss0 + ii, cj = ss1 + jj, ck = ss2 + kk;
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
        const int i1 = static_cast<int>(x + Real(0.5)) - 1;
        const int j1 = static_cast<int>(y + Real(0.5)) - 1;
        const int k1 = static_cast<int>(z + Real(0.5)) - 1;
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
        for (int oz = 0; oz < 2; ++oz) {
          for (int oy = 0; oy < 2; ++oy) {
            for (int ox = 0; ox < 2; ++ox) {
              const Real w = wx[ox] * wy[oy] * wz[oz];
              const std::size_t tidx =
                  (static_cast<std::size_t>(k1 + oz) * rdim1 + static_cast<std::size_t>(j1 + oy)) *
                      rdim0 +
                  static_cast<std::size_t>(i1 + ox);
              for (int c = 0; c < 4; ++c) {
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
      enzo::exec::parallel_for_1d(size, pol, [=](int tidx) {
        const Real mass = d_temp[tidx];
        if (mass == Real(0.0))
          return;
        const int k0 = tidx / rplane;
        const int rem = tidx - k0 * rplane;
        const int j0 = rem / rdim0;
        const int i0 = rem - j0 * rdim0;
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
        const int i1 = static_cast<int>(x + Real(0.5)) - 1;
        const int j1 = static_cast<int>(y + Real(0.5)) - 1;
        const int k1 = static_cast<int>(z + Real(0.5)) - 1;
        const Real dx = static_cast<Real>(i1 + 1) + Real(0.5) - x;
        const Real dy = static_cast<Real>(j1 + 1) + Real(0.5) - y;
        const Real dz = static_cast<Real>(k1 + 1) + Real(0.5) - z;
        const Real wx[2] = {dx, Real(1.0) - dx};
        const Real wy[2] = {dy, Real(1.0) - dy};
        const Real wz[2] = {dz, Real(1.0) - dz};
        for (int oz = 0; oz < 2; ++oz) {
          for (int oy = 0; oy < 2; ++oy) {
            for (int ox = 0; ox < 2; ++ox) {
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
    dens_field = static_cast<Real *>(enzo::mpi::ExchangeContext::current_receive_buffer());
    dens_heap_alloc = false;  // Owned and freed by ExchangeContext.
  } else if (ProcessorNumber != TargetGrid->ProcessorNumber) {
    dens_field = new Real[size];
    dens_heap_alloc = true;
  } else
#endif /* USE_MPI */
  {
    if (static_cast<int>(db_dens_buf.size()) < size)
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
      int c_size = 1;
      for (dim = 0; dim < GridRank; dim++)
        c_size *= GridDimension[dim];
      if (static_cast<int>(db_input_dens_buf.size()) < c_size)
        db_input_dens_buf.resize(c_size);
      input_density = db_input_dens_buf.data();
      for (int ci = 0; ci < c_size; ci++)
        input_density[ci] = BaryonField[DensNum][ci];

      if (RK2SecondStepBaryonDeposit == 1) {
        dt = 0;
        if (OldBaryonField[DensNum] != NULL) {
          for (int ci = 0; ci < c_size; ci++)
            input_density[ci] = (BaryonField[DensNum][ci] + OldBaryonField[DensNum][ci]) * 0.5;
        }
      }

      if (QuantumPressure == 1) {
        int FDMDensNum = FindField(FDMDensity, FieldType, NumberOfBaryonFields);
        if (!enzo::hydro::is_active(HydroMethod)) {
          for (int ci = 0; ci < c_size; ci++)
            input_density[ci] = BaryonField[FDMDensNum][ci];
        } else {
          for (int ci = 0; ci < c_size; ci++)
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
      if (static_cast<int>(db_vel_buf.size()) < size * 4)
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

    MPI_Datatype DataType = enzo::mpi_type<Real>();

    double time1 = MPI_Wtime();

    /* Send Mode */

    if (MyProcessorNumber == ProcessorNumber)
      CommunicationBufferedSend(dens_field, size, DataType, TargetGrid->ProcessorNumber,
                                MPI_SENDREGION_TAG, MPI_COMM_WORLD, BUFFER_IN_PLACE);

    /* Post receive call */

    if (MyProcessorNumber == TargetGrid->ProcessorNumber &&
        CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
      MPI_Request req = MPI_REQUEST_NULL;
      MPI_Irecv(dens_field, size, DataType, ProcessorNumber, MPI_SENDREGION_TAG, MPI_COMM_WORLD,
                &req);
      post_deposit_baryons_receive(req, dens_field, this, TargetGrid, DepositTime);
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

struct Pgm1Desc {
  Real *d_dst;
  const Real *d_src;
  int gdim0, gdim1, gdim2, gplane, total;
  int pdim0, pdim1;
  int ex0, ex1, ex2;
  int ex0_hi, ex1_hi, ex2_hi;
  int po0, po1, po2;
  int r0, r1, r2;
  Real comov_off;
  int copy_parent;
};

struct SubCoverBox {
  int lo0, hi0;
  int lo1, hi1;
  int lo2, hi2;
};

struct BaryDepDesc {
  const Real *d_rho;
  const Real *d_rho_old;
  Real *d_gmf;
  int sdim0, sdim1;
  int ss0, ss1, ss2;
  int nx, ny, nz, aplane, nact;
  int gdim0, gdim1;
  int go0, go1, go2;
  int rdim0, rdim1, rdim2;
  Real start1, start2, start3;
  Real fact1, fact2, fact3;
  Real weight;
  int box_start, box_end;
  int is_self_simple;
  int use_old;
};

struct SelfDriftDepDesc {
  const Real *d_rho;
  const Real *d_vx;
  const Real *d_vy;
  const Real *d_vz;
  Real *d_temp;
  Real *d_gmf;
  int sdim0, sdim1;
  int ss0, ss1, ss2;
  int nx, ny, nz, aplane, nact;
  int gdim0, gdim1;
  int go0, go1, go2;
  int rdim0, rdim1, rdim2, rplane, rsize;
  Real start1, start2, start3;
  Real fact1, fact2, fact3;
  Real weight;
  Real coef1, coef2, coef3;
  Real edge1, edge2, edge3;
  int box_start, box_end;
  int is_zeus;
};

struct GravOverlapBoxDesc {
  Real *d_dst;
  const Real *d_src;
  int td0, td1;
  int od0, od1;
  int s0, s1, s2;
  int so0, so1, so2;
  int d0, d1, d2, plane, total;
};

struct ComovSubDesc {
  Real *d_gmf;
  int size;
};

struct PotProlongDesc {
  Real *d_dst;
  const Real *d_src;
  int ddim0, ddim1, dplane, size;
  int sdim0, sdim1, sdim2, sstride;
  int start0, start1, start2;
  Real fact0, fact1, fact2;
};

#ifdef USE_MPI
void launch_pack_subboxes(const std::vector<enzo::grav_xrank::SubBoxPackDesc> &h_packs,
                          const std::vector<enzo::batch::BatchTile> &h_tiles, Real *d_out) {
  if (h_tiles.empty() || d_out == nullptr) {
    return;
  }
  enzo::staging::StagingPack spack;
  const auto s_p = spack.reserve(h_packs);
  const auto s_t = spack.reserve(h_tiles);
  spack.allocate();
  spack.copy_in(s_p, h_packs);
  spack.copy_in(s_t, h_tiles);
  spack.upload(0, enzo::target::FieldGroupIndex::kCount);
  const auto *d_p = spack.device_ptr(s_p);
  const auto *d_t = spack.device_ptr(s_t);
  enzo::batch::for_each_tiled_batch<256>(
      d_t, h_tiles.size(), [d_p, d_out](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
        const enzo::grav_xrank::SubBoxPackDesc pd = d_p[desc_idx];
        const int idx = static_cast<int>(idx_i32);
        if (idx >= pd.total || pd.d_src == nullptr)
          return;
        int i = 0, j = 0, k = 0;
        enzo::geo::unflatten_3d_plane(idx, pd.d0, pd.plane, i, j, k);
        const std::size_t sidx =
            enzo::geo::grid_offset_3d(i + pd.so0, j + pd.so1, k + pd.so2, pd.odim0, pd.odim1);
        d_out[pd.buf_off + static_cast<std::size_t>(idx)] = pd.d_src[sidx];
      });
}

void launch_add_subboxes(const std::vector<enzo::grav_xrank::SubBoxAddDesc> &h_adds,
                         const std::vector<enzo::batch::BatchTile> &h_tiles, const Real *d_in,
                         bool overwrite) {
  if (h_tiles.empty() || d_in == nullptr) {
    return;
  }
  enzo::staging::StagingPack rpack;
  const auto s_a = rpack.reserve(h_adds);
  const auto s_t = rpack.reserve(h_tiles);
  rpack.allocate();
  rpack.copy_in(s_a, h_adds);
  rpack.copy_in(s_t, h_tiles);
  rpack.upload(0, enzo::target::FieldGroupIndex::kCount);
  const auto *d_a = rpack.device_ptr(s_a);
  const auto *d_t = rpack.device_ptr(s_t);
  if (overwrite) {
    enzo::batch::for_each_tiled_batch<256>(
        d_t, h_tiles.size(), [d_a, d_in](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
          const enzo::grav_xrank::SubBoxAddDesc ad = d_a[desc_idx];
          const int idx = static_cast<int>(idx_i32);
          if (idx >= ad.total || ad.d_dst == nullptr)
            return;
          int i = 0, j = 0, k = 0;
          enzo::geo::unflatten_3d_plane(idx, ad.d0, ad.plane, i, j, k);
          const std::size_t tidx =
              enzo::geo::grid_offset_3d(i + ad.s0, j + ad.s1, k + ad.s2, ad.td0, ad.td1);
          ad.d_dst[tidx] = d_in[ad.buf_off + static_cast<std::size_t>(idx)];
        });
  } else {
    enzo::batch::for_each_tiled_batch<256>(
        d_t, h_tiles.size(), [d_a, d_in](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
          const enzo::grav_xrank::SubBoxAddDesc ad = d_a[desc_idx];
          const int idx = static_cast<int>(idx_i32);
          if (idx >= ad.total || ad.d_dst == nullptr)
            return;
          const Real val = d_in[ad.buf_off + static_cast<std::size_t>(idx)];
          if (val == Real(0.0))
            return;
          int i = 0, j = 0, k = 0;
          enzo::geo::unflatten_3d_plane(idx, ad.d0, ad.plane, i, j, k);
          const std::size_t tidx =
              enzo::geo::grid_offset_3d(i + ad.s0, j + ad.s1, k + ad.s2, ad.td0, ad.td1);
#ifdef _OPENMP
#pragma omp atomic update
#endif
          ad.d_dst[tidx] += val;
        });
  }
}
#endif  // USE_MPI

template <int BlockSize, typename BodyFn>
inline void for_each_tile_offsets_batch(const std::int32_t *d_tile_offs, std::int32_t n_descs,
                                        std::int32_t total_tiles, BodyFn body) {
  if (n_descs <= 0 || total_tiles <= 0) {
    return;
  }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active()) {
    const int dev = enzo::target::target_device();
    const std::int64_t total_threads =
        static_cast<std::int64_t>(total_tiles) * static_cast<std::int64_t>(BlockSize);
#pragma omp target teams distribute parallel for thread_limit(BlockSize) \
    is_device_ptr(d_tile_offs) device(dev) firstprivate(n_descs, total_threads, body)
    for (std::int64_t gtid = 0; gtid < total_threads; ++gtid) {
      const std::int32_t tile_id = static_cast<std::int32_t>(gtid / BlockSize);
      const std::int32_t lane =
          static_cast<std::int32_t>(gtid - static_cast<std::int64_t>(tile_id) * BlockSize);
      std::int32_t lo = 0;
      std::int32_t hi = n_descs;
      while (lo + 1 < hi) {
        const std::int32_t mid = lo + ((hi - lo) >> 1);
        if (d_tile_offs[mid] <= tile_id) {
          lo = mid;
        } else {
          hi = mid;
        }
      }
      const std::int32_t idx = (tile_id - d_tile_offs[lo]) * BlockSize + lane;
      body(lo, idx);
    }
    return;
  }
#endif
  for (std::int32_t di = 0; di < n_descs; ++di) {
    const std::int32_t limit = (d_tile_offs[di + 1] - d_tile_offs[di]) * BlockSize;
    for (std::int32_t idx = 0; idx < limit; ++idx) {
      body(di, idx);
    }
  }
}

inline void append_tile_offset(std::vector<std::int32_t> &tile_offs, std::int32_t count,
                               int block_size = 256) {
  const std::int32_t prev = tile_offs.empty() ? 0 : tile_offs.back();
  const std::int32_t nt = (count > 0) ? ((count + block_size - 1) / block_size) : 0;
  tile_offs.push_back(prev + nt);
}

void run_baryon_dep_kernel_device(const BaryDepDesc *d_bd, const std::int32_t *d_toffs,
                                  std::int32_t n_descs, std::int32_t total_tiles,
                                  const SubCoverBox *d_bx) {
  if (n_descs <= 0 || total_tiles <= 0) {
    return;
  }
  for_each_tile_offsets_batch<256>(
      d_toffs, n_descs, total_tiles,
      [d_bd, d_bx](std::int32_t desc_idx, std::int32_t aidx_i32) noexcept {
        const BaryDepDesc bd = d_bd[desc_idx];
        const int aidx = static_cast<int>(aidx_i32);
        if (aidx >= bd.nact)
          return;
        int ii = 0, jj = 0, kk = 0;
        enzo::geo::unflatten_3d_plane(aidx, bd.nx, bd.aplane, ii, jj, kk);
        const int ci = bd.ss0 + ii;
        const int cj = bd.ss1 + jj;
        const int ck = bd.ss2 + kk;
        for (int b = bd.box_start; b < bd.box_end; ++b) {
          const SubCoverBox sb = d_bx[b];
          if (ci >= sb.lo0 && ci <= sb.hi0 && cj >= sb.lo1 && cj <= sb.hi1 && ck >= sb.lo2 &&
              ck <= sb.hi2) {
            return;
          }
        }
        const std::size_t sidx = enzo::geo::grid_offset_3d(ci, cj, ck, bd.sdim0, bd.sdim1);
        const Real rho_v =
            bd.use_old ? (Real(0.5) * (bd.d_rho[sidx] + bd.d_rho_old[sidx])) : bd.d_rho[sidx];
        if (bd.is_self_simple) {
          const std::size_t gidx =
              enzo::geo::grid_offset_3d(bd.go0 + ii, bd.go1 + jj, bd.go2 + kk, bd.gdim0, bd.gdim1);
#ifdef _OPENMP
#pragma omp atomic update
#endif
          bd.d_gmf[gidx] += rho_v;
        } else {
          const int i1 = enzo::min(
              enzo::max(
                  static_cast<int>((bd.start1 + static_cast<Real>(ci + 1) - Real(0.5)) * bd.fact1),
                  0),
              bd.rdim0 - 1);
          const int j1 = enzo::min(
              enzo::max(
                  static_cast<int>((bd.start2 + static_cast<Real>(cj + 1) - Real(0.5)) * bd.fact2),
                  0),
              bd.rdim1 - 1);
          const int k1 = enzo::min(
              enzo::max(
                  static_cast<int>((bd.start3 + static_cast<Real>(ck + 1) - Real(0.5)) * bd.fact3),
                  0),
              bd.rdim2 - 1);
          const std::size_t gidx =
              enzo::geo::grid_offset_3d(bd.go0 + i1, bd.go1 + j1, bd.go2 + k1, bd.gdim0, bd.gdim1);
          const Real add_val = bd.weight * rho_v;
#ifdef _OPENMP
#pragma omp atomic update
#endif
          bd.d_gmf[gidx] += add_val;
        }
      });
}

void run_baryon_dep_kernel(const std::vector<BaryDepDesc> &h_bdeps,
                           const std::vector<std::int32_t> &h_btoffs,
                           const std::vector<SubCoverBox> &h_boxes) {
  if (h_bdeps.empty() || h_btoffs.size() < 2 || h_btoffs.back() <= 0) {
    return;
  }
  enzo::staging::StagingPack pack;
  const auto s_bd = pack.reserve(h_bdeps);
  const auto s_bt = pack.reserve(h_btoffs);
  const auto s_bx = pack.reserve<SubCoverBox>(h_boxes.empty() ? 1 : h_boxes.size());
  pack.allocate();
  pack.copy_in(s_bd, h_bdeps);
  pack.copy_in(s_bt, h_btoffs);
  pack.copy_in(s_bx, h_boxes);
  pack.upload(0, enzo::target::FieldGroupIndex::kCount);
  run_baryon_dep_kernel_device(pack.device_ptr(s_bd), pack.device_ptr(s_bt),
                               static_cast<std::int32_t>(h_bdeps.size()), h_btoffs.back(),
                               pack.device_ptr(s_bx));
}

void run_self_drift_kernel(const std::vector<SelfDriftDepDesc> &h_drifts,
                           const std::vector<enzo::batch::BatchTile> &h_dtiles_act,
                           const std::vector<enzo::batch::BatchTile> &h_dtiles_reg,
                           const std::vector<SubCoverBox> &h_boxes) {
  if (h_drifts.empty()) {
    return;
  }
  enzo::staging::StagingPack pack;
  const auto s_dd = pack.reserve(h_drifts);
  const auto s_ta = pack.reserve(h_dtiles_act);
  const auto s_tr = pack.reserve(h_dtiles_reg);
  const auto s_bx = pack.reserve<SubCoverBox>(h_boxes.empty() ? 1 : h_boxes.size());
  pack.allocate();
  pack.copy_in(s_dd, h_drifts);
  pack.copy_in(s_ta, h_dtiles_act);
  pack.copy_in(s_tr, h_dtiles_reg);
  pack.copy_in(s_bx, h_boxes);
  pack.upload(0, enzo::target::FieldGroupIndex::kCount);
  const auto *d_dd = pack.device_ptr(s_dd);
  const auto *d_ta = pack.device_ptr(s_ta);
  const auto *d_tr = pack.device_ptr(s_tr);
  const auto *d_bx = pack.device_ptr(s_bx);

  const Real half = Real(0.5001);
  const Real tiny_v = static_cast<Real>(tiny_number);

  // Pass 1: scatter mass and mass*v into each grid's 4*rsize temp slice.
  enzo::batch::for_each_tiled_batch<256>(
      d_ta, h_dtiles_act.size(),
      [d_dd, d_bx, half](std::int32_t desc_idx, std::int32_t aidx_i32) noexcept {
        const SelfDriftDepDesc sd = d_dd[desc_idx];
        const int aidx = static_cast<int>(aidx_i32);
        if (aidx >= sd.nact)
          return;
        int ii = 0, jj = 0, kk = 0;
        enzo::geo::unflatten_3d_plane(aidx, sd.nx, sd.aplane, ii, jj, kk);
        const int ci = sd.ss0 + ii;
        const int cj = sd.ss1 + jj;
        const int ck = sd.ss2 + kk;
        for (int b = sd.box_start; b < sd.box_end; ++b) {
          const SubCoverBox sb = d_bx[b];
          if (ci >= sb.lo0 && ci <= sb.hi0 && cj >= sb.lo1 && cj <= sb.hi1 && ck >= sb.lo2 &&
              ck <= sb.hi2) {
            return;
          }
        }
        const std::size_t sidx = enzo::geo::grid_offset_3d(ci, cj, ck, sd.sdim0, sd.sdim1);
        const Real mass = sd.weight * sd.d_rho[sidx];
        if (mass == Real(0.0))
          return;
        const Real x = enzo::min(
            enzo::max((sd.start1 + static_cast<Real>(ci + 1)) * sd.fact1, half), sd.edge1);
        const Real y = enzo::min(
            enzo::max((sd.start2 + static_cast<Real>(cj + 1)) * sd.fact2, half), sd.edge2);
        const Real z = enzo::min(
            enzo::max((sd.start3 + static_cast<Real>(ck + 1)) * sd.fact3, half), sd.edge3);
        const int i1 = static_cast<int>(x + Real(0.5)) - 1;
        const int j1 = static_cast<int>(y + Real(0.5)) - 1;
        const int k1 = static_cast<int>(z + Real(0.5)) - 1;
        const Real dx = static_cast<Real>(i1 + 1) + Real(0.5) - x;
        const Real dy = static_cast<Real>(j1 + 1) + Real(0.5) - y;
        const Real dz = static_cast<Real>(k1 + 1) + Real(0.5) - z;
        const Real vx =
            sd.is_zeus ? Real(0.5) * (sd.d_vx[sidx] + sd.d_vx[sidx + 1]) : sd.d_vx[sidx];
        const Real vy =
            sd.is_zeus ? Real(0.5) * (sd.d_vy[sidx] + sd.d_vy[sidx + sd.sdim0]) : sd.d_vy[sidx];
        const Real vz = sd.is_zeus
                            ? Real(0.5) * (sd.d_vz[sidx] + sd.d_vz[sidx + sd.sdim0 * sd.sdim1])
                            : sd.d_vz[sidx];
        const Real vals[4] = {mass, mass * vx, mass * vy, mass * vz};
        const Real wx[2] = {dx, Real(1.0) - dx};
        const Real wy[2] = {dy, Real(1.0) - dy};
        const Real wz[2] = {dz, Real(1.0) - dz};
        const std::size_t rsz = static_cast<std::size_t>(sd.rsize);
        for (int oz = 0; oz < 2; ++oz) {
          for (int oy = 0; oy < 2; ++oy) {
            for (int ox = 0; ox < 2; ++ox) {
              const Real w = wx[ox] * wy[oy] * wz[oz];
              const std::size_t tidx =
                  enzo::geo::grid_offset_3d(i1 + ox, j1 + oy, k1 + oz, sd.rdim0, sd.rdim1);
              for (int c = 0; c < 4; ++c) {
                const Real add = vals[c] * w;
#ifdef _OPENMP
#pragma omp atomic update
#endif
                sd.d_temp[static_cast<std::size_t>(c) * rsz + tidx] += add;
              }
            }
          }
        }
      });

  // Pass 2: drift mass by dt*v and deposit into sd.d_gmf.
  enzo::batch::for_each_tiled_batch<256>(
      d_tr, h_dtiles_reg.size(),
      [d_dd, half, tiny_v](std::int32_t desc_idx, std::int32_t tidx_i32) noexcept {
        const SelfDriftDepDesc sd = d_dd[desc_idx];
        const int tidx = static_cast<int>(tidx_i32);
        if (tidx >= sd.rsize)
          return;
        const Real mass = sd.d_temp[tidx];
        if (mass == Real(0.0))
          return;
        int i0 = 0, j0 = 0, k0 = 0;
        enzo::geo::unflatten_3d_plane(tidx, sd.rdim0, sd.rplane, i0, j0, k0);
        const std::size_t rsz = static_cast<std::size_t>(sd.rsize);
        const Real inv_m = Real(1.0) / enzo::max(mass, tiny_v);
        const Real sh1 = sd.d_temp[rsz + static_cast<std::size_t>(tidx)] * inv_m * sd.coef1;
        const Real sh2 = sd.d_temp[2u * rsz + static_cast<std::size_t>(tidx)] * inv_m * sd.coef2;
        const Real sh3 = sd.d_temp[3u * rsz + static_cast<std::size_t>(tidx)] * inv_m * sd.coef3;
        const Real x =
            enzo::min(enzo::max(static_cast<Real>(i0 + 1) - Real(0.5) + sh1, half), sd.edge1);
        const Real y =
            enzo::min(enzo::max(static_cast<Real>(j0 + 1) - Real(0.5) + sh2, half), sd.edge2);
        const Real z =
            enzo::min(enzo::max(static_cast<Real>(k0 + 1) - Real(0.5) + sh3, half), sd.edge3);
        const int i1 = static_cast<int>(x + Real(0.5)) - 1;
        const int j1 = static_cast<int>(y + Real(0.5)) - 1;
        const int k1 = static_cast<int>(z + Real(0.5)) - 1;
        const Real dx = static_cast<Real>(i1 + 1) + Real(0.5) - x;
        const Real dy = static_cast<Real>(j1 + 1) + Real(0.5) - y;
        const Real dz = static_cast<Real>(k1 + 1) + Real(0.5) - z;
        const Real wx[2] = {dx, Real(1.0) - dx};
        const Real wy[2] = {dy, Real(1.0) - dy};
        const Real wz[2] = {dz, Real(1.0) - dz};
        for (int oz = 0; oz < 2; ++oz) {
          for (int oy = 0; oy < 2; ++oy) {
            for (int ox = 0; ox < 2; ++ox) {
              const Real add = mass * wx[ox] * wy[oy] * wz[oz];
              const std::size_t gidx = enzo::geo::grid_offset_3d(
                  sd.go0 + i1 + ox, sd.go1 + j1 + oy, sd.go2 + k1 + oz, sd.gdim0, sd.gdim1);
#ifdef _OPENMP
#pragma omp atomic update
#endif
              sd.d_gmf[gidx] += add;
            }
          }
        }
      });
}

}  // namespace

bool enzo::level::LevelPipeline::PrepareGMF1LevelDevice(HierarchyEntry *Grids[], int StartGrid,
                                                        int EndGrid) {
  if (!enzo::target::gpu_active() || Grids == NULL || EndGrid <= StartGrid) {
    return false;
  }

  /* Globally replicated eligibility check so all MPI ranks agree. */
  for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
    if (Grids[g1]->GridData->GridRank != 3) {
      return false;
    }
  }

  static thread_local std::vector<Pgm1Desc> h_descs;
  static thread_local std::vector<std::int32_t> h_toffs;
  h_descs.clear();
  h_toffs.clear();
  h_descs.reserve(static_cast<std::size_t>(EndGrid - StartGrid));
  h_toffs.reserve(static_cast<std::size_t>(EndGrid - StartGrid) + 1);
  h_toffs.push_back(0);
  const Real comov_off = ComovingCoordinates ? Real(1.0) : Real(0.0);

  struct RawParentSend {
    grid *parent = nullptr;
    int pstart[3] = {0, 0, 0};
    int ptdim[3] = {1, 1, 1};
    std::size_t elems = 0;
  };
  struct RawParentRecv {
    grid *child = nullptr;
    int pstart[3] = {0, 0, 0};
    int ptdim[3] = {1, 1, 1};
    int po[3] = {0, 0, 0};
    int ref[3] = {1, 1, 1};
    int ex[3] = {0, 0, 0};
    std::size_t buf_off = 0;
    std::size_t elems = 0;
  };
  std::map<int, std::vector<RawParentSend>> send_by_peer;
  std::map<int, std::vector<RawParentRecv>> recv_by_peer;

  for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
    HierarchyEntry *he = Grids[g1];
    grid *g = he->GridData;
    const int gp = g->ProcessorNumber;
    if (g->InitializeGravitatingMassField(RefineBy) == FAIL) {
      ENZO_FAIL("Error in grid->InitializeGravitatingMassField.\n");
    }

    const bool has_parent_copy =
        (he->ParentGrid != NULL && g->GravityBoundaryType == SubGridIsolated);
    grid *parent = has_parent_copy ? he->ParentGrid->GridData : NULL;
    const int pp = has_parent_copy ? parent->ProcessorNumber : gp;

    int pstart[3] = {0, 0, 0};
    int ptdim[3] = {1, 1, 1};
    int ParentOffset[3] = {0, 0, 0};
    int SubGridExtra[3] = {0, 0, 0};
    int Refinement[MAX_DIMENSION] = {1, 1, 1};
    if (has_parent_copy && (gp == MyProcessorNumber || pp == MyProcessorNumber)) {
      if (parent->GravitatingMassFieldCellSize <= FLOAT(0.0)) {
        if (parent->InitializeGravitatingMassField(RefineBy) == FAIL) {
          ENZO_FAIL("Error in parent->InitializeGravitatingMassField.\n");
        }
      }
      parent->ComputeRefinementFactors(g, Refinement);
      for (int dim = 0; dim < 3; ++dim) {
        SubGridExtra[dim] =
            enzo::nint((g->GridLeftEdge[dim] - g->GravitatingMassFieldLeftEdge[dim]) /
                       g->GravitatingMassFieldCellSize);
        ParentOffset[dim] = enzo::nint(
            (g->GravitatingMassFieldLeftEdge[dim] - parent->GravitatingMassFieldLeftEdge[dim]) /
            g->GravitatingMassFieldCellSize);
        pstart[dim] = ParentOffset[dim] / Refinement[dim] - 1;
        ptdim[dim] =
            (ParentOffset[dim] + g->GravitatingMassFieldDimension[dim] - 1) / Refinement[dim] -
            pstart[dim] + 3;
        if (pstart[dim] < 0 ||
            pstart[dim] + ptdim[dim] > parent->GravitatingMassFieldDimension[dim]) {
          ENZO_VFAIL("ParentStartIndex[{}] = {} ParentTempDim = {}({}).\n", dim, pstart[dim],
                     ptdim[dim], parent->GravitatingMassFieldDimension[dim])
        }
      }
    }

    if (has_parent_copy && gp != pp) {
      const std::size_t elems = static_cast<std::size_t>(ptdim[0]) *
                                static_cast<std::size_t>(ptdim[1]) *
                                static_cast<std::size_t>(ptdim[2]);
      if (pp == MyProcessorNumber) {
        send_by_peer[gp].push_back(
            {parent, {pstart[0], pstart[1], pstart[2]}, {ptdim[0], ptdim[1], ptdim[2]}, elems});
      }
      if (gp == MyProcessorNumber) {
        const int gdim0 = g->GravitatingMassFieldDimension[0];
        const int gdim1 = g->GravitatingMassFieldDimension[1];
        const int gdim2 = g->GravitatingMassFieldDimension[2];
        const int total = gdim0 * gdim1 * gdim2;
        g->EnsureGravMassSlab(total, false);
        g->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kWriteOverwrite);
        recv_by_peer[pp].push_back({g,
                                    {pstart[0], pstart[1], pstart[2]},
                                    {ptdim[0], ptdim[1], ptdim[2]},
                                    {ParentOffset[0], ParentOffset[1], ParentOffset[2]},
                                    {Refinement[0], Refinement[1], Refinement[2]},
                                    {SubGridExtra[0], SubGridExtra[1], SubGridExtra[2]},
                                    0,
                                    elems});
      }
      continue;
    }

    if (gp != MyProcessorNumber) {
      continue;
    }

    const int gdim0 = g->GravitatingMassFieldDimension[0];
    const int gdim1 = g->GravitatingMassFieldDimension[1];
    const int gdim2 = g->GravitatingMassFieldDimension[2];
    const int total = gdim0 * gdim1 * gdim2;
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

    if (has_parent_copy) {
      parent->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadOnly);
      d.d_src = parent->GetDeviceGravitatingMassField();
      if (d.d_src == nullptr) {
        ENZO_FAIL("PrepareGMF1LevelDevice: null local parent device GMF.\n");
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

    h_descs.push_back(d);
    append_tile_offset(h_toffs, static_cast<std::int32_t>(total));
  }

  auto launch_pgm1 = [&](const std::vector<Pgm1Desc> &descs,
                         const std::vector<std::int32_t> &toffs) {
    if (descs.empty() || toffs.size() < 2 || toffs.back() <= 0) {
      return;
    }
    enzo::staging::StagingPack pack;
    const auto s_descs = pack.reserve(descs);
    const auto s_toffs = pack.reserve(toffs);
    pack.allocate();
    pack.copy_in(s_descs, descs);
    pack.copy_in(s_toffs, toffs);
    pack.upload(0, enzo::target::FieldGroupIndex::kCount);
    const auto *d_descs = pack.device_ptr(s_descs);
    const auto *d_toffs = pack.device_ptr(s_toffs);
    for_each_tile_offsets_batch<256>(
        d_toffs, static_cast<std::int32_t>(descs.size()), toffs.back(),
        [d_descs](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
          const Pgm1Desc d = d_descs[desc_idx];
          const int idx = static_cast<int>(idx_i32);
          if (idx >= d.total)
            return;
          if (!d.copy_parent) {
            d.d_dst[idx] = Real(0.0);
            return;
          }
          int i = 0, j = 0, k = 0;
          enzo::geo::unflatten_3d_plane(idx, d.gdim0, d.gplane, i, j, k);
          if (k >= d.ex2 && k < d.ex2_hi && j >= d.ex1 && j < d.ex1_hi && i >= d.ex0 &&
              i < d.ex0_hi) {
            d.d_dst[idx] = Real(0.0);
          } else {
            const int kp = (k + d.po2) / d.r2;
            const int jp = (j + d.po1) / d.r1;
            const int ip = (i + d.po0) / d.r0;
            const std::size_t pidx = enzo::geo::grid_offset_3d(ip, jp, kp, d.pdim0, d.pdim1);
            d.d_dst[idx] = d.d_src[pidx] + d.comov_off;
          }
        });
  };

#ifdef USE_MPI
  constexpr int kPgm1Tag = enzo::mpi::Tag::kPrepareGmf1;
  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();

  std::vector<enzo::grav_xrank::PeerSpan> send_spans;
  std::vector<enzo::grav_xrank::SubBoxPackDesc> h_packs;
  std::vector<enzo::batch::BatchTile> h_ptiles;
  std::size_t total_send = 0;
  for (const auto &kv : send_by_peer) {
    const std::size_t peer_off = total_send;
    for (const RawParentSend &rs : kv.second) {
      rs.parent->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadOnly);
      enzo::grav_xrank::SubBoxPackDesc pd{};
      pd.d_src = rs.parent->GetDeviceGravitatingMassField();
      pd.odim0 = rs.parent->GravitatingMassFieldDimension[0];
      pd.odim1 = rs.parent->GravitatingMassFieldDimension[1];
      pd.so0 = rs.pstart[0];
      pd.so1 = rs.pstart[1];
      pd.so2 = rs.pstart[2];
      pd.d0 = rs.ptdim[0];
      pd.d1 = rs.ptdim[1];
      pd.d2 = rs.ptdim[2];
      pd.plane = rs.ptdim[0] * rs.ptdim[1];
      pd.total = pd.plane * rs.ptdim[2];
      pd.buf_off = total_send;
      const int pi = static_cast<int>(h_packs.size());
      h_packs.push_back(pd);
      enzo::batch::append_batch_tiles(h_ptiles, static_cast<std::int32_t>(pi),
                                      static_cast<std::int32_t>(pd.total));
      total_send += rs.elems;
    }
    send_spans.push_back({kv.first, peer_off, total_send - peer_off});
  }

  std::vector<enzo::grav_xrank::PeerSpan> recv_spans;
  std::size_t total_recv = 0;
  for (auto &kv : recv_by_peer) {
    const std::size_t peer_off = total_recv;
    for (RawParentRecv &rr : kv.second) {
      rr.buf_off = total_recv;
      total_recv += rr.elems;
    }
    recv_spans.push_back({kv.first, peer_off, total_recv - peer_off});
  }

  enzo::mpi::SendRecvSlabPair<Real> send_slab(total_send, /*on_dev=*/true);
  enzo::mpi::SendRecvSlabPair<Real> recv_slab(total_recv, /*on_dev=*/true);

  std::vector<MPI_Request> requests;
  if (!h_ptiles.empty() && send_slab.bytes() > 0) {
    launch_pack_subboxes(h_packs, h_ptiles, send_slab.device_ptr());
    send_slab.sync_d2h(0, enzo::target::FieldGroupIndex::kGravMass);
  }
  enzo::mpi::post_peer_spans_p2p_async(send_slab.mpi_ptr(), send_spans, recv_slab.mpi_ptr(),
                                       recv_spans, mpi_real, kPgm1Tag, MPI_COMM_WORLD, requests);

  // Overlap local grids while cross-rank parent GMF boxes are in flight.
  launch_pgm1(h_descs, h_toffs);

  if (!requests.empty()) {
    MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
  }
  if (recv_slab.bytes() > 0) {
    recv_slab.sync_h2d(0, enzo::target::FieldGroupIndex::kGravMass);
    std::vector<Pgm1Desc> r_descs;
    std::vector<std::int32_t> r_toffs;
    r_toffs.push_back(0);
    for (const auto &kv : recv_by_peer) {
      for (const RawParentRecv &rr : kv.second) {
        const int gdim0 = rr.child->GravitatingMassFieldDimension[0];
        const int gdim1 = rr.child->GravitatingMassFieldDimension[1];
        const int gdim2 = rr.child->GravitatingMassFieldDimension[2];
        const int total = gdim0 * gdim1 * gdim2;
        Pgm1Desc d{};
        d.d_dst = rr.child->GetDeviceGravitatingMassField();
        d.d_src = recv_slab.device_ptr() + rr.buf_off;
        d.gdim0 = gdim0;
        d.gdim1 = gdim1;
        d.gdim2 = gdim2;
        d.gplane = gdim0 * gdim1;
        d.total = total;
        d.pdim0 = rr.ptdim[0];
        d.pdim1 = rr.ptdim[1];
        d.ex0 = rr.ex[0];
        d.ex1 = rr.ex[1];
        d.ex2 = rr.ex[2];
        d.ex0_hi = gdim0 - rr.ex[0];
        d.ex1_hi = gdim1 - rr.ex[1];
        d.ex2_hi = gdim2 - rr.ex[2];
        d.po0 = rr.po[0] - rr.pstart[0] * rr.ref[0];
        d.po1 = rr.po[1] - rr.pstart[1] * rr.ref[1];
        d.po2 = rr.po[2] - rr.pstart[2] * rr.ref[2];
        d.r0 = rr.ref[0];
        d.r1 = rr.ref[1];
        d.r2 = rr.ref[2];
        d.comov_off = comov_off;
        d.copy_parent = 1;
        r_descs.push_back(d);
        append_tile_offset(r_toffs, static_cast<std::int32_t>(total));
      }
    }
    launch_pgm1(r_descs, r_toffs);
  }
#else
  launch_pgm1(h_descs, h_toffs);
#endif
  return true;
}

bool enzo::level::LevelPipeline::PrepareGMF2aLevelDevice(HierarchyEntry *Grids[], int StartGrid,
                                                         int EndGrid, SiblingGridList SiblingList[],
                                                         TopGridData *MetaData, int /*level*/,
                                                         FLOAT When) {
  if (!enzo::target::gpu_active() || Grids == NULL || SiblingList == NULL || MetaData == NULL ||
      EndGrid <= StartGrid) {
    return false;
  }
  if (ShearingBoundaryDirection != -1 || QuantumPressure != 0) {
    return false;
  }
  if (ComovingCoordinates && GravitationalConstant != 1) {
    return false;
  }

  /* Globally replicated eligibility check so all MPI ranks agree. */
  std::vector<HierarchyEntry *> stack;
  stack.reserve(128);
  for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
    HierarchyEntry *he = Grids[g1];
    if (he->GridData->GridRank != 3) {
      return false;
    }
    if (!SelfGravityGasOff && he->NextGridNextLevel != NULL) {
      stack.push_back(he->NextGridNextLevel);
      while (!stack.empty()) {
        HierarchyEntry *desc = stack.back();
        stack.pop_back();
        if (desc->GridData->GridRank != 3) {
          return false;
        }
        if (desc->NextGridThisLevel != NULL)
          stack.push_back(desc->NextGridThisLevel);
        if (desc->NextGridNextLevel != NULL)
          stack.push_back(desc->NextGridNextLevel);
      }
    }
  }

  static thread_local std::vector<BaryDepDesc> h_bdeps;
  static thread_local std::vector<std::int32_t> h_btoffs;
  static thread_local std::vector<BaryDepDesc> h_send_bdeps;
  static thread_local std::vector<std::int32_t> h_send_btoffs;
  static thread_local std::vector<SelfDriftDepDesc> h_drifts;
  static thread_local std::vector<enzo::batch::BatchTile> h_dtiles_act;
  static thread_local std::vector<enzo::batch::BatchTile> h_dtiles_reg;
  static thread_local std::vector<std::size_t> drift_temp_offs;
  std::size_t drift_temp_elems = 0;
  static thread_local std::vector<SubCoverBox> h_boxes;
  static thread_local std::vector<GravOverlapBoxDesc> h_ovl;
  static thread_local std::vector<std::int32_t> h_otoffs;
  static thread_local std::vector<ComovSubDesc> h_comov;
  static thread_local std::vector<std::int32_t> h_ctoffs;

  h_bdeps.clear();
  h_btoffs.clear();
  h_btoffs.push_back(0);
  h_send_bdeps.clear();
  h_send_btoffs.clear();
  h_send_btoffs.push_back(0);
  h_drifts.clear();
  h_dtiles_act.clear();
  h_dtiles_reg.clear();
  drift_temp_offs.clear();
  h_boxes.clear();
  h_ovl.clear();
  h_otoffs.clear();
  h_otoffs.push_back(0);
  h_comov.clear();
  h_ctoffs.clear();
  h_ctoffs.push_back(0);

  const int ng = EndGrid - StartGrid;
  h_bdeps.reserve(static_cast<std::size_t>(ng) * 4);
  h_btoffs.reserve(static_cast<std::size_t>(ng) * 4 + 1);
  h_ovl.reserve(static_cast<std::size_t>(ng) * 6);
  h_otoffs.reserve(static_cast<std::size_t>(ng) * 6 + 1);
  h_comov.reserve(static_cast<std::size_t>(ng));
  h_ctoffs.reserve(static_cast<std::size_t>(ng) + 1);

  int cached_dens_num = -1;
  int cached_vel1_num = -1, cached_vel2_num = -1, cached_vel3_num = -1;
  // Pre-ensure each local grid's kGravMassParticles once (instead of once per sibling pair).
  for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
    grid *cur = Grids[g1]->GridData;
    if (cur->ProcessorNumber == MyProcessorNumber) {
      if (cur->GravitatingMassFieldCellSize <= FLOAT(0.0)) {
        cur->InitializeGravitatingMassField(RefineBy);
      }
      if (cur->GravitatingMassFieldParticlesCellSize <= FLOAT(0.0)) {
        cur->InitializeGravitatingMassFieldParticles(RefineBy);
      }
      cur->RequireOnDevice(enzo::target::kGravMassParticles, enzo::target::AccessMode::kReadOnly);
    }
  }

  auto record_cover_boxes = [&](HierarchyEntry *src_he, grid *src, int &box_start, int &box_end) {
    box_start = static_cast<int>(h_boxes.size());
    for (HierarchyEntry *sub_he = src_he->NextGridNextLevel; sub_he != NULL;
         sub_he = sub_he->NextGridThisLevel) {
      grid *sub = sub_he->GridData;
      SubCoverBox box{};
      bool ov = true;
      for (int dim = 0; dim < 3; ++dim) {
        if (sub->GridRightEdge[dim] <= src->GridLeftEdge[dim] ||
            sub->GridLeftEdge[dim] >= src->GridRightEdge[dim]) {
          ov = false;
          break;
        }
        int lo =
            enzo::nint((sub->GridLeftEdge[dim] - src->GridLeftEdge[dim]) / src->CellWidth[dim][0]) +
            src->GridStartIndex[dim];
        int hi = enzo::nint((sub->GridRightEdge[dim] - src->GridLeftEdge[dim]) /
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
    box_end = static_cast<int>(h_boxes.size());
  };

  auto compute_bary_geom = [&](grid *src, grid *target, bool is_self, int Refinement[MAX_DIMENSION],
                               int GridOffset[3], Real GridStart[3], int RegionDim[3]) -> bool {
    if (target->GravitatingMassFieldCellSize <= FLOAT(0.0)) {
      if (target->InitializeGravitatingMassField(RefineBy) == FAIL) {
        return false;
      }
    }
    target->ComputeRefinementFactors(src, Refinement);
    for (int dim = 0; dim < 3; ++dim) {
      GridOffset[dim] =
          enzo::nint((src->GridLeftEdge[dim] - target->GravitatingMassFieldLeftEdge[dim]) /
                     target->GravitatingMassFieldCellSize) -
          1;
      if (is_self) {
        GridOffset[dim] = enzo::max(
            GridOffset[dim],
            enzo::nint((target->GridLeftEdge[dim] - target->GravitatingMassFieldLeftEdge[dim]) /
                       target->GravitatingMassFieldCellSize));
      }
      GridStart[dim] = (src->GridLeftEdge[dim] - target->GravitatingMassFieldLeftEdge[dim]) /
                           target->GravitatingMassFieldCellSize -
                       Real(GridOffset[dim]);
      int GridOffsetEnd =
          enzo::nint((src->GridRightEdge[dim] - target->GravitatingMassFieldLeftEdge[dim]) /
                     target->GravitatingMassFieldCellSize);
      if (is_self) {
        GridOffsetEnd = enzo::min(
            GridOffsetEnd,
            enzo::nint((target->GridRightEdge[dim] - target->GravitatingMassFieldLeftEdge[dim]) /
                       target->GravitatingMassFieldCellSize) -
                1);
      }
      RegionDim[dim] = GridOffsetEnd - GridOffset[dim] + 1;
      if ((!is_self && GridOffset[dim] < 0) || RegionDim[dim] < 2) {
        return false;
      }
    }
    return true;
  };

  auto add_baryon_dep = [&](HierarchyEntry *src_he, grid *target, bool is_self,
                            Real *d_dst_override, const int *go_override, const int *gdim_override,
                            std::vector<BaryDepDesc> &out_descs,
                            std::vector<std::int32_t> &out_toffs) {
    grid *src = src_he->GridData;
    if (src->NumberOfBaryonFields <= 0) {
      return;
    }
    int DensNum = cached_dens_num;
    int Vel1Num = cached_vel1_num, Vel2Num = cached_vel2_num, Vel3Num = cached_vel3_num;
    if (DensNum < 0 || DensNum >= src->NumberOfBaryonFields ||
        src->FieldType[DensNum] != Density ||
        (HydroMethod >= 3 && (Vel1Num < 0 || Vel1Num >= src->NumberOfBaryonFields ||
                              src->FieldType[Vel1Num] != Velocity1))) {
      int GENum = 0, TENum = 0;
      if (src->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) ==
              FAIL ||
          DensNum < 0) {
        ENZO_FAIL("PrepareGMF2aLevelDevice: failed IdentifyPhysicalQuantities.\n");
      }
      cached_dens_num = DensNum;
      cached_vel1_num = Vel1Num;
      cached_vel2_num = Vel2Num;
      cached_vel3_num = Vel3Num;
    }

    int Refinement[MAX_DIMENSION] = {1, 1, 1};
    int GridOffset[3] = {0, 0, 0};
    int RegionDim[3] = {1, 1, 1};
    Real GridStart[3] = {0, 0, 0};
    if (!compute_bary_geom(src, target, is_self, Refinement, GridOffset, GridStart, RegionDim)) {
      ENZO_FAIL("PrepareGMF2aLevelDevice: invalid baryon deposit geometry.\n");
    }

    const FLOAT TimeMidStep = target->Time + When * target->dtFixed;
    Real dt = Real(0.0);
    if (is_self && HydroMethod >= 3 && RK2SecondStepBaryonDeposit == 0) {
      FLOAT a = 1.0, dadt = 0.0;
      if (ComovingCoordinates) {
        if (CosmologyComputeExpansionFactor(0.5 * (src->Time + TimeMidStep), &a, &dadt) == FAIL) {
          ENZO_FAIL("Error in CosmologyComputeExpansionFactors.\n");
        }
      }
      dt = static_cast<Real>((TimeMidStep - src->Time) / a);
    }

    const bool use_old = (RK2SecondStepBaryonDeposit == 1 && src->OldBaryonField[DensNum] != NULL);
    src->RequireOnDevice(
        enzo::target::kBaryons | (use_old ? enzo::target::kOldBaryons : enzo::target::kNone),
        enzo::target::AccessMode::kReadOnly);
    const Real *d_bslab = src->GetDeviceBaryonSlab();
    const std::size_t fstride = static_cast<std::size_t>(src->GetBaryonFieldStride());
    Real *d_gmf =
        (d_dst_override != nullptr) ? d_dst_override : target->GetDeviceGravitatingMassField();
    if (d_bslab == nullptr || d_gmf == nullptr) {
      ENZO_FAIL("PrepareGMF2aLevelDevice: null device slab pointer.\n");
    }

    int box_start = 0, box_end = 0;
    record_cover_boxes(src_he, src, box_start, box_end);

    const bool simple_self =
        (is_self && dt == Real(0.0) && Refinement[0] == 1 && Refinement[1] == 1 &&
         Refinement[2] == 1 && enzo::abs(GridStart[0]) < Real(1e-5) &&
         enzo::abs(GridStart[1]) < Real(1e-5) && enzo::abs(GridStart[2]) < Real(1e-5));

    const int ss0 = src->GridStartIndex[0];
    const int ss1 = src->GridStartIndex[1];
    const int ss2 = src->GridStartIndex[2];
    const int nx = src->GridEndIndex[0] - ss0 + 1;
    const int ny = src->GridEndIndex[1] - ss1 + 1;
    const int nz = src->GridEndIndex[2] - ss2 + 1;
    const int aplane = nx * ny;
    const int nact = aplane * nz;
    const Real fact1 = Real(1.0) / static_cast<Real>(Refinement[0]);
    const Real fact2 = Real(1.0) / static_cast<Real>(Refinement[1]);
    const Real fact3 = Real(1.0) / static_cast<Real>(Refinement[2]);

    if (is_self && !simple_self) {
      // Velocity-drifted 3D self-deposit (HydroMethod >= 3, RK/MHD-CT with When != 0).
      const int rplane = RegionDim[0] * RegionDim[1];
      const int rsize = rplane * RegionDim[2];
      SelfDriftDepDesc sd{};
      sd.d_rho = d_bslab + static_cast<std::size_t>(DensNum) * fstride;
      sd.d_vx = d_bslab + static_cast<std::size_t>(Vel1Num) * fstride;
      sd.d_vy = d_bslab + static_cast<std::size_t>(Vel2Num) * fstride;
      sd.d_vz = d_bslab + static_cast<std::size_t>(Vel3Num) * fstride;
      sd.d_temp = nullptr;
      sd.d_gmf = d_gmf;
      sd.sdim0 = src->GridDimension[0];
      sd.sdim1 = src->GridDimension[1];
      sd.ss0 = ss0;
      sd.ss1 = ss1;
      sd.ss2 = ss2;
      sd.nx = nx;
      sd.ny = ny;
      sd.nz = nz;
      sd.aplane = aplane;
      sd.nact = nact;
      sd.gdim0 = target->GravitatingMassFieldDimension[0];
      sd.gdim1 = target->GravitatingMassFieldDimension[1];
      sd.go0 = GridOffset[0];
      sd.go1 = GridOffset[1];
      sd.go2 = GridOffset[2];
      sd.rdim0 = RegionDim[0];
      sd.rdim1 = RegionDim[1];
      sd.rdim2 = RegionDim[2];
      sd.rplane = rplane;
      sd.rsize = rsize;
      sd.fact1 = fact1;
      sd.fact2 = fact2;
      sd.fact3 = fact3;
      sd.weight = fact1 * fact2 * fact3;
      sd.start1 =
          -static_cast<Real>(ss0) - Real(0.5) + GridStart[0] * static_cast<Real>(Refinement[0]);
      sd.start2 =
          -static_cast<Real>(ss1) - Real(0.5) + GridStart[1] * static_cast<Real>(Refinement[1]);
      sd.start3 =
          -static_cast<Real>(ss2) - Real(0.5) + GridStart[2] * static_cast<Real>(Refinement[2]);
      sd.coef1 = dt / static_cast<Real>(src->CellWidth[0][0]) * fact1;
      sd.coef2 = dt / static_cast<Real>(src->CellWidth[1][0]) * fact2;
      sd.coef3 = dt / static_cast<Real>(src->CellWidth[2][0]) * fact3;
      sd.edge1 = static_cast<Real>(RegionDim[0]) - Real(0.5001);
      sd.edge2 = static_cast<Real>(RegionDim[1]) - Real(0.5001);
      sd.edge3 = static_cast<Real>(RegionDim[2]) - Real(0.5001);
      sd.box_start = box_start;
      sd.box_end = box_end;
      sd.is_zeus = (HydroMethod == Zeus_Hydro) ? 1 : 0;
      const int di = static_cast<int>(h_drifts.size());
      h_drifts.push_back(sd);
      drift_temp_offs.push_back(drift_temp_elems);
      drift_temp_elems +=
          enzo::target::align_up_elements(static_cast<std::size_t>(4 * rsize), sizeof(Real));
      enzo::batch::append_batch_tiles(h_dtiles_act, static_cast<std::int32_t>(di),
                                      static_cast<std::int32_t>(nact));
      enzo::batch::append_batch_tiles(h_dtiles_reg, static_cast<std::int32_t>(di),
                                      static_cast<std::int32_t>(rsize));
      return;
    }

    BaryDepDesc bd{};
    bd.d_rho = d_bslab + static_cast<std::size_t>(DensNum) * fstride;
    bd.d_rho_old = use_old ? (src->GetDeviceOldBaryonSlab() +
                              static_cast<std::size_t>(DensNum) *
                                  static_cast<std::size_t>(src->GetOldBaryonFieldStride()))
                           : bd.d_rho;
    bd.d_gmf = d_gmf;
    bd.sdim0 = src->GridDimension[0];
    bd.sdim1 = src->GridDimension[1];
    bd.ss0 = ss0;
    bd.ss1 = ss1;
    bd.ss2 = ss2;
    bd.nx = nx;
    bd.ny = ny;
    bd.nz = nz;
    bd.aplane = aplane;
    bd.nact = nact;
    bd.gdim0 =
        (gdim_override != nullptr) ? gdim_override[0] : target->GravitatingMassFieldDimension[0];
    bd.gdim1 =
        (gdim_override != nullptr) ? gdim_override[1] : target->GravitatingMassFieldDimension[1];
    bd.go0 = (go_override != nullptr) ? go_override[0] : GridOffset[0];
    bd.go1 = (go_override != nullptr) ? go_override[1] : GridOffset[1];
    bd.go2 = (go_override != nullptr) ? go_override[2] : GridOffset[2];
    bd.rdim0 = RegionDim[0];
    bd.rdim1 = RegionDim[1];
    bd.rdim2 = RegionDim[2];
    bd.fact1 = fact1;
    bd.fact2 = fact2;
    bd.fact3 = fact3;
    bd.start1 = -static_cast<Real>(ss0) + GridStart[0] * static_cast<Real>(Refinement[0]);
    bd.start2 = -static_cast<Real>(ss1) + GridStart[1] * static_cast<Real>(Refinement[1]);
    bd.start3 = -static_cast<Real>(ss2) + GridStart[2] * static_cast<Real>(Refinement[2]);
    bd.weight = fact1 * fact2 * fact3;
    bd.box_start = box_start;
    bd.box_end = box_end;
    bd.is_self_simple = simple_self ? 1 : 0;
    bd.use_old = use_old ? 1 : 0;

    out_descs.push_back(bd);
    append_tile_offset(out_toffs, static_cast<std::int32_t>(bd.nact));
  };

  struct RawBaryRemote {
    HierarchyEntry *src_he = nullptr;
    grid *target = nullptr;
    int GridOffset[3] = {0, 0, 0};
    int RegionDim[3] = {1, 1, 1};
    std::size_t elems = 0;
  };
  struct RawSibRemote {
    grid *src = nullptr;
    grid *dst = nullptr;
    int s0 = 0, s1 = 0, s2 = 0;
    int so0 = 0, so1 = 0, so2 = 0;
    int d0 = 0, d1 = 0, d2 = 0;
    std::size_t elems = 0;
  };
  std::map<int, std::vector<RawBaryRemote>> bary_send_by_peer;
  std::map<int, std::vector<RawBaryRemote>> bary_recv_by_peer;
  std::map<int, std::vector<RawSibRemote>> sib_send_by_peer;
  std::map<int, std::vector<RawSibRemote>> sib_recv_by_peer;

  const bool par_sib = (ng >= 32);

  for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
    HierarchyEntry *he = Grids[g1];
    grid *cur = he->GridData;
    const int p1 = cur->ProcessorNumber;
    Real *d_dst_gmf = nullptr;
    if (p1 == MyProcessorNumber) {
      cur->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadWrite);
      d_dst_gmf = cur->GetDeviceGravitatingMassField();
      if (d_dst_gmf == nullptr) {
        ENZO_FAIL("PrepareGMF2aLevelDevice: null destination GMF slab.\n");
      }
      if (par_sib) {
        if (cur->GetDeviceGravitatingMassFieldParticles() == nullptr) {
          cur->RequireOnDevice(enzo::target::kGravMassParticles,
                               enzo::target::AccessMode::kReadOnly);
        }
      }
    }
    if (par_sib) {
      if (cur->GravitatingMassFieldCellSize <= FLOAT(0.0)) {
        cur->InitializeGravitatingMassField(RefineBy);
      }
      if (cur->GravitatingMassFieldParticlesCellSize <= FLOAT(0.0)) {
        cur->InitializeGravitatingMassFieldParticles(RefineBy);
      }
    }

    if (!SelfGravityGasOff) {
      if (p1 == MyProcessorNumber) {
        add_baryon_dep(he, cur, true, nullptr, nullptr, nullptr, h_bdeps, h_btoffs);
      }
      if (he->NextGridNextLevel != NULL) {
        stack.push_back(he->NextGridNextLevel);
        while (!stack.empty()) {
          HierarchyEntry *desc = stack.back();
          stack.pop_back();
          grid *dg = desc->GridData;
          const int dp = dg->ProcessorNumber;
          if (dp == p1) {
            if (p1 == MyProcessorNumber) {
              add_baryon_dep(desc, cur, false, nullptr, nullptr, nullptr, h_bdeps, h_btoffs);
            }
          } else if (dg->NumberOfBaryonFields > 0 &&
                     (dp == MyProcessorNumber || p1 == MyProcessorNumber)) {
            int Ref[MAX_DIMENSION] = {1, 1, 1};
            int GOff[3] = {0, 0, 0};
            int RDim[3] = {1, 1, 1};
            Real GStart[3] = {0, 0, 0};
            if (!compute_bary_geom(dg, cur, false, Ref, GOff, GStart, RDim)) {
              ENZO_FAIL("PrepareGMF2aLevelDevice: invalid remote baryon deposit geometry.\n");
            }
            const std::size_t elems = static_cast<std::size_t>(RDim[0]) *
                                      static_cast<std::size_t>(RDim[1]) *
                                      static_cast<std::size_t>(RDim[2]);
            RawBaryRemote rb{
                desc, cur, {GOff[0], GOff[1], GOff[2]}, {RDim[0], RDim[1], RDim[2]}, elems};
            if (dp == MyProcessorNumber) {
              bary_send_by_peer[p1].push_back(rb);
            } else {
              bary_recv_by_peer[dp].push_back(rb);
            }
          }
          if (desc->NextGridThisLevel != NULL)
            stack.push_back(desc->NextGridThisLevel);
          if (desc->NextGridNextLevel != NULL)
            stack.push_back(desc->NextGridNextLevel);
        }
      }
    }

    if (!par_sib) {
      /* Sibling + self AddOverlappingParticleMassField boxes. */
      for (int s2 = 0; s2 < SiblingList[g1].NumberOfSiblings; ++s2) {
        grid *sib = SiblingList[g1].GridList[s2];
        const int p2 = sib->ProcessorNumber;
        if (p1 != MyProcessorNumber && p2 != MyProcessorNumber) {
          continue;
        }
        if (cur->GravitatingMassFieldCellSize <= FLOAT(0.0)) {
          cur->InitializeGravitatingMassField(RefineBy);
        }
        if (sib->GravitatingMassFieldParticlesCellSize <= FLOAT(0.0)) {
          sib->InitializeGravitatingMassFieldParticles(RefineBy);
        }
        const Real *d_src_pmf = nullptr;
        if (p2 == MyProcessorNumber) {
          d_src_pmf = sib->GetDeviceGravitatingMassFieldParticles();
          if (d_src_pmf == nullptr) {
            sib->RequireOnDevice(enzo::target::kGravMassParticles,
                                 enzo::target::AccessMode::kReadOnly);
            d_src_pmf = sib->GetDeviceGravitatingMassFieldParticles();
            if (d_src_pmf == nullptr) {
              continue;
            }
          }
        }
        const FLOAT cle_lo[3] = {cur->CellLeftEdge[0][0], cur->CellLeftEdge[1][0],
                                 cur->CellLeftEdge[2][0]};
        const FLOAT cle_hi[3] = {cur->CellLeftEdge[0][cur->GridDimension[0] - 1],
                                 cur->CellLeftEdge[1][cur->GridDimension[1] - 1],
                                 cur->CellLeftEdge[2][cur->GridDimension[2] - 1]};
        enzo::geo::enumerate_periodic_images_3d(
            3, cle_lo, cle_hi, MetaData->LeftFaceBoundaryCondition,
            MetaData->RightFaceBoundaryCondition, DomainLeftEdge, DomainRightEdge,
            /*include_zero_shift=*/true, [&](const FLOAT EdgeOffset[MAX_DIMENSION]) {
              FLOAT Left[3], Right[3];
              for (int d = 0; d < 3; ++d) {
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
              int Start[3], Dim[3], StartOther[3];
              for (int d = 0; d < 3; ++d) {
                Start[d] =
                    enzo::nint((Left[d] - (cur->GravitatingMassFieldLeftEdge[d] + EdgeOffset[d])) /
                               cur->GravitatingMassFieldCellSize);
                const int End =
                    enzo::nint((Right[d] - (cur->GravitatingMassFieldLeftEdge[d] + EdgeOffset[d])) /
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
              if (p1 == p2) {
                GravOverlapBoxDesc od{};
                od.d_dst = d_dst_gmf;
                od.d_src = d_src_pmf;
                od.td0 = cur->GravitatingMassFieldDimension[0];
                od.td1 = cur->GravitatingMassFieldDimension[1];
                od.od0 = sib->GravitatingMassFieldParticlesDimension[0];
                od.od1 = sib->GravitatingMassFieldParticlesDimension[1];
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
                h_ovl.push_back(od);
                append_tile_offset(h_otoffs, static_cast<std::int32_t>(od.total));
              } else {
                const std::size_t elems = static_cast<std::size_t>(Dim[0]) *
                                          static_cast<std::size_t>(Dim[1]) *
                                          static_cast<std::size_t>(Dim[2]);
                RawSibRemote rs{sib,      cur,           Start[0],      Start[1],
                                Start[2], StartOther[0], StartOther[1], StartOther[2],
                                Dim[0],   Dim[1],        Dim[2],        elems};
                if (p2 == MyProcessorNumber) {
                  sib_send_by_peer[p1].push_back(rs);
                } else {
                  sib_recv_by_peer[p2].push_back(rs);
                }
              }
            });
      }
    }

    if (ComovingCoordinates && p1 == MyProcessorNumber) {
      const int gsize = cur->GravitatingMassFieldDimension[0] *
                        cur->GravitatingMassFieldDimension[1] *
                        cur->GravitatingMassFieldDimension[2];
      h_comov.push_back({d_dst_gmf, gsize});
      append_tile_offset(h_ctoffs, static_cast<std::int32_t>(gsize));
    }
  }

  if (par_sib) {
    /* OpenMP-parallel read-only sibling overlap box discovery (single- and multi-rank):
       all kGravMass and kGravMassParticles slabs are already initialized and device-resident.
       schedule(static) + tid-ordered merge preserves exact peer send/recv ordering across ranks. */
    const int n_thr = enzo_omp::max_threads();
    std::vector<std::vector<GravOverlapBoxDesc>> t_ovls(static_cast<std::size_t>(n_thr));
    std::vector<std::map<int, std::vector<RawSibRemote>>> t_send(static_cast<std::size_t>(n_thr));
    std::vector<std::map<int, std::vector<RawSibRemote>>> t_recv(static_cast<std::size_t>(n_thr));
#ifdef _OPENMP
#pragma omp parallel num_threads(n_thr)
#endif
    {
#ifdef _OPENMP
      const int tid = omp_get_thread_num();
#else
      const int tid = 0;
#endif
      auto &my_ovl = t_ovls[static_cast<std::size_t>(tid)];
      auto &my_send = t_send[static_cast<std::size_t>(tid)];
      auto &my_recv = t_recv[static_cast<std::size_t>(tid)];
      my_ovl.reserve(static_cast<std::size_t>(ng / n_thr + 1) * 8u);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
        grid *cur = Grids[g1]->GridData;
        const int p1 = cur->ProcessorNumber;
        Real *d_dst_gmf = (p1 == MyProcessorNumber) ? cur->GetDeviceGravitatingMassField() : nullptr;
        const FLOAT cle_lo[3] = {cur->CellLeftEdge[0][0], cur->CellLeftEdge[1][0],
                                 cur->CellLeftEdge[2][0]};
        const FLOAT cle_hi[3] = {cur->CellLeftEdge[0][cur->GridDimension[0] - 1],
                                 cur->CellLeftEdge[1][cur->GridDimension[1] - 1],
                                 cur->CellLeftEdge[2][cur->GridDimension[2] - 1]};
        const int nsib = SiblingList[g1].NumberOfSiblings;
        for (int s2 = 0; s2 < nsib; ++s2) {
          grid *sib = SiblingList[g1].GridList[s2];
          const int p2 = sib->ProcessorNumber;
          if (p1 != MyProcessorNumber && p2 != MyProcessorNumber) {
            continue;
          }
          const Real *d_src_pmf = nullptr;
          if (p2 == MyProcessorNumber) {
            d_src_pmf = sib->GetDeviceGravitatingMassFieldParticles();
            if (d_src_pmf == nullptr) {
              continue;
            }
          }
          enzo::geo::enumerate_periodic_images_3d(
              3, cle_lo, cle_hi, MetaData->LeftFaceBoundaryCondition,
              MetaData->RightFaceBoundaryCondition, DomainLeftEdge, DomainRightEdge,
              /*include_zero_shift=*/true, [&](const FLOAT EdgeOffset[MAX_DIMENSION]) {
                FLOAT Left[3], Right[3];
                for (int d = 0; d < 3; ++d) {
                  Left[d] = enzo::max(cur->GravitatingMassFieldLeftEdge[d] + EdgeOffset[d],
                                      sib->GravitatingMassFieldParticlesLeftEdge[d]);
                  Right[d] = enzo::min(cur->GravitatingMassFieldLeftEdge[d] +
                                           cur->GravitatingMassFieldCellSize *
                                               cur->GravitatingMassFieldDimension[d] +
                                           EdgeOffset[d],
                                       sib->GravitatingMassFieldParticlesLeftEdge[d] +
                                           sib->GravitatingMassFieldParticlesCellSize *
                                               sib->GravitatingMassFieldParticlesDimension[d]);
                  if (Left[d] + 0.5 * cur->GravitatingMassFieldCellSize >= Right[d]) {
                    return;
                  }
                }
                int Start[3], Dim[3], StartOther[3];
                for (int d = 0; d < 3; ++d) {
                  Start[d] = enzo::nint(
                      (Left[d] - (cur->GravitatingMassFieldLeftEdge[d] + EdgeOffset[d])) /
                      cur->GravitatingMassFieldCellSize);
                  const int End = enzo::nint((Right[d] - (cur->GravitatingMassFieldLeftEdge[d] +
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
                if (p1 == p2) {
                  GravOverlapBoxDesc od{};
                  od.d_dst = d_dst_gmf;
                  od.d_src = d_src_pmf;
                  od.td0 = cur->GravitatingMassFieldDimension[0];
                  od.td1 = cur->GravitatingMassFieldDimension[1];
                  od.od0 = sib->GravitatingMassFieldParticlesDimension[0];
                  od.od1 = sib->GravitatingMassFieldParticlesDimension[1];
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
                  my_ovl.push_back(od);
                } else {
                  const std::size_t elems = static_cast<std::size_t>(Dim[0]) *
                                            static_cast<std::size_t>(Dim[1]) *
                                            static_cast<std::size_t>(Dim[2]);
                  RawSibRemote rs{sib,      cur,           Start[0],      Start[1],
                                  Start[2], StartOther[0], StartOther[1], StartOther[2],
                                  Dim[0],   Dim[1],        Dim[2],        elems};
                  if (p2 == MyProcessorNumber) {
                    my_send[p1].push_back(rs);
                  } else {
                    my_recv[p2].push_back(rs);
                  }
                }
              });
        }
      }
    }
    std::size_t tot_ovl = 0;
    for (const auto &v : t_ovls) {
      tot_ovl += v.size();
    }
    h_ovl.reserve(tot_ovl);
    h_otoffs.reserve(tot_ovl + 1u);
    for (int t = 0; t < n_thr; ++t) {
      for (const GravOverlapBoxDesc &od : t_ovls[static_cast<std::size_t>(t)]) {
        h_ovl.push_back(od);
        append_tile_offset(h_otoffs, static_cast<std::int32_t>(od.total));
      }
      for (const auto &kv : t_send[static_cast<std::size_t>(t)]) {
        auto &dst_vec = sib_send_by_peer[kv.first];
        dst_vec.insert(dst_vec.end(), kv.second.begin(), kv.second.end());
      }
      for (const auto &kv : t_recv[static_cast<std::size_t>(t)]) {
        auto &dst_vec = sib_recv_by_peer[kv.first];
        dst_vec.insert(dst_vec.end(), kv.second.begin(), kv.second.end());
      }
    }
  }

#ifdef USE_MPI
  constexpr int kBaryDepTag = enzo::mpi::Tag::kPrepareGmf2aBaryon;
  constexpr int kSibPmfTag = enzo::mpi::Tag::kPrepareGmf2aSibling;
  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();

  std::vector<enzo::grav_xrank::PeerSpan> bary_send_spans, bary_recv_spans;
  std::vector<enzo::grav_xrank::SubBoxAddDesc> bary_recv_adds;
  std::vector<enzo::batch::BatchTile> bary_recv_tiles;
  std::size_t bary_send_elems = 0, bary_recv_elems = 0;
  for (const auto &kv : bary_send_by_peer) {
    const std::size_t off = bary_send_elems;
    for (const RawBaryRemote &rb : kv.second)
      bary_send_elems += rb.elems;
    bary_send_spans.push_back({kv.first, off, bary_send_elems - off});
  }
  for (const auto &kv : bary_recv_by_peer) {
    const std::size_t off = bary_recv_elems;
    for (const RawBaryRemote &rb : kv.second) {
      enzo::grav_xrank::SubBoxAddDesc ad{};
      ad.d_dst = rb.target->GetDeviceGravitatingMassField();
      ad.td0 = rb.target->GravitatingMassFieldDimension[0];
      ad.td1 = rb.target->GravitatingMassFieldDimension[1];
      ad.s0 = rb.GridOffset[0];
      ad.s1 = rb.GridOffset[1];
      ad.s2 = rb.GridOffset[2];
      ad.d0 = rb.RegionDim[0];
      ad.d1 = rb.RegionDim[1];
      ad.d2 = rb.RegionDim[2];
      ad.plane = rb.RegionDim[0] * rb.RegionDim[1];
      ad.total = ad.plane * rb.RegionDim[2];
      ad.buf_off = bary_recv_elems;
      const int ai = static_cast<int>(bary_recv_adds.size());
      bary_recv_adds.push_back(ad);
      enzo::batch::append_batch_tiles(bary_recv_tiles, static_cast<std::int32_t>(ai),
                                      static_cast<std::int32_t>(ad.total));
      bary_recv_elems += rb.elems;
    }
    bary_recv_spans.push_back({kv.first, off, bary_recv_elems - off});
  }

  std::vector<enzo::grav_xrank::PeerSpan> sib_send_spans, sib_recv_spans;
  std::vector<enzo::grav_xrank::SubBoxPackDesc> sib_packs;
  std::vector<enzo::batch::BatchTile> sib_ptiles;
  std::vector<enzo::grav_xrank::SubBoxAddDesc> sib_recv_adds;
  std::vector<enzo::batch::BatchTile> sib_recv_tiles;
  std::size_t sib_send_elems = 0, sib_recv_elems = 0;
  for (const auto &kv : sib_send_by_peer) {
    const std::size_t off = sib_send_elems;
    for (const RawSibRemote &rs : kv.second) {
      enzo::grav_xrank::SubBoxPackDesc pd{};
      pd.d_src = rs.src->GetDeviceGravitatingMassFieldParticles();
      pd.odim0 = rs.src->GravitatingMassFieldParticlesDimension[0];
      pd.odim1 = rs.src->GravitatingMassFieldParticlesDimension[1];
      pd.so0 = rs.so0;
      pd.so1 = rs.so1;
      pd.so2 = rs.so2;
      pd.d0 = rs.d0;
      pd.d1 = rs.d1;
      pd.d2 = rs.d2;
      pd.plane = rs.d0 * rs.d1;
      pd.total = pd.plane * rs.d2;
      pd.buf_off = sib_send_elems;
      const int pi = static_cast<int>(sib_packs.size());
      sib_packs.push_back(pd);
      enzo::batch::append_batch_tiles(sib_ptiles, static_cast<std::int32_t>(pi),
                                      static_cast<std::int32_t>(pd.total));
      sib_send_elems += rs.elems;
    }
    sib_send_spans.push_back({kv.first, off, sib_send_elems - off});
  }
  for (const auto &kv : sib_recv_by_peer) {
    const std::size_t off = sib_recv_elems;
    for (const RawSibRemote &rs : kv.second) {
      enzo::grav_xrank::SubBoxAddDesc ad{};
      ad.d_dst = rs.dst->GetDeviceGravitatingMassField();
      ad.td0 = rs.dst->GravitatingMassFieldDimension[0];
      ad.td1 = rs.dst->GravitatingMassFieldDimension[1];
      ad.s0 = rs.s0;
      ad.s1 = rs.s1;
      ad.s2 = rs.s2;
      ad.d0 = rs.d0;
      ad.d1 = rs.d1;
      ad.d2 = rs.d2;
      ad.plane = rs.d0 * rs.d1;
      ad.total = ad.plane * rs.d2;
      ad.buf_off = sib_recv_elems;
      const int ai = static_cast<int>(sib_recv_adds.size());
      sib_recv_adds.push_back(ad);
      enzo::batch::append_batch_tiles(sib_recv_tiles, static_cast<std::int32_t>(ai),
                                      static_cast<std::int32_t>(ad.total));
      sib_recv_elems += rs.elems;
    }
    sib_recv_spans.push_back({kv.first, off, sib_recv_elems - off});
  }

  enzo::mpi::SendRecvSlabPair<Real> bsend_slab(bary_send_elems, /*on_dev=*/true);
  enzo::mpi::SendRecvSlabPair<Real> brecv_slab(bary_recv_elems, /*on_dev=*/true);
  enzo::mpi::SendRecvSlabPair<Real> ssend_slab(sib_send_elems, /*on_dev=*/true);
  enzo::mpi::SendRecvSlabPair<Real> srecv_slab(sib_recv_elems, /*on_dev=*/true);

  std::vector<MPI_Request> requests;

  // Deposit remote descendant baryons into bsend_slab on GPU and send.
  if (bary_send_elems > 0) {
    enzo::device_pool::zero_device_slab(bsend_slab.device_ptr(), bsend_slab.bytes());
    const int zero_go[3] = {0, 0, 0};
    std::size_t off = 0;
    for (const auto &kv : bary_send_by_peer) {
      for (const RawBaryRemote &rb : kv.second) {
        add_baryon_dep(rb.src_he, rb.target, false, bsend_slab.device_ptr() + off, zero_go,
                       rb.RegionDim, h_send_bdeps, h_send_btoffs);
        off += rb.elems;
      }
    }
    run_baryon_dep_kernel(h_send_bdeps, h_send_btoffs, h_boxes);
    bsend_slab.sync_d2h(0, enzo::target::FieldGroupIndex::kGravMass);
  }
  enzo::mpi::post_peer_spans_p2p_async(bsend_slab.mpi_ptr(), bary_send_spans, brecv_slab.mpi_ptr(),
                                       bary_recv_spans, mpi_real, kBaryDepTag, MPI_COMM_WORLD,
                                       requests);

  // Pack remote sibling particle-mass overlaps on GPU and send.
  if (sib_send_elems > 0) {
    launch_pack_subboxes(sib_packs, sib_ptiles, ssend_slab.device_ptr());
    ssend_slab.sync_d2h(0, enzo::target::FieldGroupIndex::kGravMassParticles);
  }
  enzo::mpi::post_peer_spans_p2p_async(ssend_slab.mpi_ptr(), sib_send_spans, srecv_slab.mpi_ptr(),
                                       sib_recv_spans, mpi_real, kSibPmfTag, MPI_COMM_WORLD,
                                       requests);
#endif

  // Pack local baryon deposits, sibling particle-mass overlaps, and ComovingGravitySourceTerm
  // descriptors + compact tile offsets into ONE StagingPack upload (saving 2 H2D round-trips
  // and ~10 MiB of per-tile BatchTile H2D on Level 1).
  const Real avg_dens =
      (ProblemType == 50 || ProblemType == 60 || ProblemType == 61) ? Real(0.0) : Real(1.0);
  const bool run_bary = (!h_bdeps.empty() && h_btoffs.back() > 0);
  const bool run_ovl = (!h_ovl.empty() && h_otoffs.back() > 0);
  const bool run_comov = (!h_comov.empty() && h_ctoffs.back() > 0 && avg_dens != Real(0.0));

  enzo::staging::StagingPack main_pack;
  const auto s_bd = run_bary ? main_pack.reserve(h_bdeps) : enzo::staging::Slice<BaryDepDesc>{};
  const auto s_bt = run_bary ? main_pack.reserve(h_btoffs) : enzo::staging::Slice<std::int32_t>{};
  const auto s_bx = run_bary ? main_pack.reserve<SubCoverBox>(h_boxes.empty() ? 1 : h_boxes.size())
                             : enzo::staging::Slice<SubCoverBox>{};
  const auto s_ov =
      run_ovl ? main_pack.reserve(h_ovl) : enzo::staging::Slice<GravOverlapBoxDesc>{};
  const auto s_ot = run_ovl ? main_pack.reserve(h_otoffs) : enzo::staging::Slice<std::int32_t>{};
  const auto s_cm =
      run_comov ? main_pack.reserve(h_comov) : enzo::staging::Slice<ComovSubDesc>{};
  const auto s_ct = run_comov ? main_pack.reserve(h_ctoffs) : enzo::staging::Slice<std::int32_t>{};
  if (main_pack.total_bytes() > 0) {
    main_pack.allocate();
    if (run_bary) {
      main_pack.copy_in(s_bd, h_bdeps);
      main_pack.copy_in(s_bt, h_btoffs);
      main_pack.copy_in(s_bx, h_boxes);
    }
    if (run_ovl) {
      main_pack.copy_in(s_ov, h_ovl);
      main_pack.copy_in(s_ot, h_otoffs);
    }
    if (run_comov) {
      main_pack.copy_in(s_cm, h_comov);
      main_pack.copy_in(s_ct, h_ctoffs);
    }
    main_pack.upload(0, enzo::target::FieldGroupIndex::kCount);
  }

  // Overlap local baryon deposits (simple + drifted) and local sibling particle-mass overlaps.
  if (run_bary) {
    run_baryon_dep_kernel_device(main_pack.device_ptr(s_bd), main_pack.device_ptr(s_bt),
                                 static_cast<std::int32_t>(h_bdeps.size()), h_btoffs.back(),
                                 main_pack.device_ptr(s_bx));
  }
  if (!h_drifts.empty()) {
    const std::size_t temp_bytes = drift_temp_elems * sizeof(Real);
    Real *d_temp_all = static_cast<Real *>(enzo::device_pool::alloc_device_slab(temp_bytes));
    enzo::device_pool::zero_device_slab(d_temp_all, temp_bytes);
    for (std::size_t i = 0; i < h_drifts.size(); ++i) {
      h_drifts[i].d_temp = d_temp_all + drift_temp_offs[i];
    }
    run_self_drift_kernel(h_drifts, h_dtiles_act, h_dtiles_reg, h_boxes);
    enzo::device_pool::free_device_slab(d_temp_all, temp_bytes);
  }
  if (run_ovl) {
    const auto *d_ov = main_pack.device_ptr(s_ov);
    const auto *d_ot = main_pack.device_ptr(s_ot);
    for_each_tile_offsets_batch<256>(
        d_ot, static_cast<std::int32_t>(h_ovl.size()), h_otoffs.back(),
        [d_ov](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
          const GravOverlapBoxDesc od = d_ov[desc_idx];
          const int idx = static_cast<int>(idx_i32);
          if (idx >= od.total)
            return;
          int ii = 0, jj = 0, kk = 0;
          enzo::geo::unflatten_3d_plane(idx, od.d0, od.plane, ii, jj, kk);
          const std::size_t tidx =
              enzo::geo::grid_offset_3d(ii + od.s0, jj + od.s1, kk + od.s2, od.td0, od.td1);
          const std::size_t oidx =
              enzo::geo::grid_offset_3d(ii + od.so0, jj + od.so1, kk + od.so2, od.od0, od.od1);
          const Real val = od.d_src[oidx];
          if (val != Real(0.0)) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
            od.d_dst[tidx] += val;
          }
        });
  }

#ifdef USE_MPI
  if (!requests.empty()) {
    MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
  }
  if (bary_recv_elems > 0) {
    brecv_slab.sync_h2d(0, enzo::target::FieldGroupIndex::kGravMass);
    launch_add_subboxes(bary_recv_adds, bary_recv_tiles, brecv_slab.device_ptr(),
                        /*overwrite=*/false);
  }
  if (sib_recv_elems > 0) {
    srecv_slab.sync_h2d(0, enzo::target::FieldGroupIndex::kGravMassParticles);
    launch_add_subboxes(sib_recv_adds, sib_recv_tiles, srecv_slab.device_ptr(),
                        /*overwrite=*/false);
  }
#endif

  /* ComovingGravitySourceTerm (-AverageDensity) after all local + remote additions. */
  if (run_comov) {
    const auto *d_cm = main_pack.device_ptr(s_cm);
    const auto *d_ct = main_pack.device_ptr(s_ct);
    for_each_tile_offsets_batch<256>(
        d_ct, static_cast<std::int32_t>(h_comov.size()), h_ctoffs.back(),
        [d_cm, avg_dens](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
          const ComovSubDesc cd = d_cm[desc_idx];
          const int idx = static_cast<int>(idx_i32);
          if (idx < cd.size) {
            cd.d_gmf[idx] -= avg_dens;
          }
        });
  }

  return true;
}

bool enzo::level::LevelPipeline::PrepareGMF2bLevelDevice(HierarchyEntry *Grids[], int StartGrid,
                                                         int EndGrid, int level) {
  if (!enzo::target::gpu_active() || Grids == NULL || EndGrid <= StartGrid) {
    return false;
  }
  if (level <= 0) {
    return true;
  }

  for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
    HierarchyEntry *he = Grids[g1];
    if (he->ParentGrid == NULL || he->GridData->GridRank != 3) {
      return false;
    }
  }

  static thread_local std::vector<PotProlongDesc> h_descs;
  static thread_local std::vector<std::int32_t> h_toffs;
  h_descs.clear();
  h_toffs.clear();
  h_descs.reserve(static_cast<std::size_t>(EndGrid - StartGrid));
  h_toffs.reserve(static_cast<std::size_t>(EndGrid - StartGrid) + 1);
  h_toffs.push_back(0);

  struct RawPotSend {
    grid *parent = nullptr;
    int pstart[3] = {0, 0, 0};
    int ptdim[3] = {1, 1, 1};
    std::size_t elems = 0;
  };
  struct RawPotRecv {
    grid *child = nullptr;
    int pstart[3] = {0, 0, 0};
    int ptdim[3] = {1, 1, 1};
    int po[3] = {0, 0, 0};
    int ref[3] = {1, 1, 1};
    std::size_t buf_off = 0;
    std::size_t elems = 0;
  };
  std::map<int, std::vector<RawPotSend>> send_by_peer;
  std::map<int, std::vector<RawPotRecv>> recv_by_peer;

  for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
    HierarchyEntry *he = Grids[g1];
    grid *child = he->GridData;
    grid *parent = he->ParentGrid->GridData;
    const int cp = child->ProcessorNumber;
    const int pp = parent->ProcessorNumber;
    if (cp != MyProcessorNumber && pp != MyProcessorNumber) {
      continue;
    }

    int Refinement[MAX_DIMENSION] = {1, 1, 1};
    int ParentOffset[3] = {0, 0, 0};
    int pstart[3] = {0, 0, 0};
    int ptdim[3] = {1, 1, 1};
    parent->ComputeRefinementFactors(child, Refinement);
    for (int dim = 0; dim < 3; ++dim) {
      ParentOffset[dim] = enzo::nint(
          (child->GravitatingMassFieldLeftEdge[dim] - parent->GravitatingMassFieldLeftEdge[dim]) /
          child->GravitatingMassFieldCellSize);
      pstart[dim] = ParentOffset[dim] / Refinement[dim] - 1;
      ptdim[dim] =
          (ParentOffset[dim] + child->GravitatingMassFieldDimension[dim] - 1) / Refinement[dim] -
          pstart[dim] + 3;
      if (pstart[dim] < 0 ||
          pstart[dim] + ptdim[dim] > parent->GravitatingMassFieldDimension[dim]) {
        ENZO_VFAIL("ParentStartIndex[{}] = {} ParentTempDim = {}({}).\n", dim, pstart[dim],
                   ptdim[dim], parent->GravitatingMassFieldDimension[dim])
      }
    }

    if (cp != pp) {
      const std::size_t elems = static_cast<std::size_t>(ptdim[0]) *
                                static_cast<std::size_t>(ptdim[1]) *
                                static_cast<std::size_t>(ptdim[2]);
      if (pp == MyProcessorNumber) {
        send_by_peer[cp].push_back(
            {parent, {pstart[0], pstart[1], pstart[2]}, {ptdim[0], ptdim[1], ptdim[2]}, elems});
      }
      if (cp == MyProcessorNumber) {
        const int sz = child->GravitatingMassFieldDimension[0] *
                       child->GravitatingMassFieldDimension[1] *
                       child->GravitatingMassFieldDimension[2];
        child->EnsurePotentialSlab(sz, false);
        child->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kWriteOverwrite);
        recv_by_peer[pp].push_back({child,
                                    {pstart[0], pstart[1], pstart[2]},
                                    {ptdim[0], ptdim[1], ptdim[2]},
                                    {ParentOffset[0], ParentOffset[1], ParentOffset[2]},
                                    {Refinement[0], Refinement[1], Refinement[2]},
                                    0,
                                    elems});
      }
      continue;
    }

    const int d0 = child->GravitatingMassFieldDimension[0];
    const int d1 = child->GravitatingMassFieldDimension[1];
    const int d2 = child->GravitatingMassFieldDimension[2];
    const int size = d0 * d1 * d2;
    child->EnsurePotentialSlab(size, false);
    child->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kWriteOverwrite);
    parent->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
    Real *d_dst = child->GetDevicePotentialField();
    const Real *d_src = parent->GetDevicePotentialField();
    if (d_dst == nullptr || d_src == nullptr) {
      ENZO_FAIL("PrepareGMF2bLevelDevice: null device potential slab.\n");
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
    h_descs.push_back(pd);
    append_tile_offset(h_toffs, static_cast<std::int32_t>(size));
  }

  auto launch_prolong = [&](const std::vector<PotProlongDesc> &descs,
                            const std::vector<std::int32_t> &toffs) {
    if (descs.empty() || toffs.size() < 2 || toffs.back() <= 0) {
      return;
    }
    enzo::staging::StagingPack pack;
    const auto s_descs = pack.reserve(descs);
    const auto s_toffs = pack.reserve(toffs);
    pack.allocate();
    pack.copy_in(s_descs, descs);
    pack.copy_in(s_toffs, toffs);
    pack.upload(0, enzo::target::FieldGroupIndex::kCount);
    const auto *d_descs = pack.device_ptr(s_descs);
    const auto *d_toffs = pack.device_ptr(s_toffs);
    for_each_tile_offsets_batch<256>(
        d_toffs, static_cast<std::int32_t>(descs.size()), toffs.back(),
        [d_descs](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
          const PotProlongDesc pd = d_descs[desc_idx];
          const int idx = static_cast<int>(idx_i32);
          if (idx >= pd.size)
            return;
          int i0 = 0, j0 = 0, k0 = 0;
          enzo::geo::unflatten_3d_plane(idx, pd.ddim0, pd.dplane, i0, j0, k0);
          pd.d_dst[idx] = enzo::prolong::prolong_potential_cell_3d(
              pd.d_src, pd.sdim0, pd.sdim1, pd.sdim2, static_cast<std::size_t>(pd.sstride),
              pd.start0, pd.start1, pd.start2, pd.fact0, pd.fact1, pd.fact2, i0 + 1, j0 + 1,
              k0 + 1);
        });
  };

#ifdef USE_MPI
  constexpr int kPgm2bTag = enzo::mpi::Tag::kPrepareGmf2b;
  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();

  std::vector<enzo::grav_xrank::PeerSpan> send_spans, recv_spans;
  std::vector<enzo::grav_xrank::SubBoxPackDesc> h_packs;
  std::vector<enzo::batch::BatchTile> h_ptiles;
  std::size_t total_send = 0, total_recv = 0;
  for (const auto &kv : send_by_peer) {
    const std::size_t off = total_send;
    for (const RawPotSend &rs : kv.second) {
      rs.parent->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
      enzo::grav_xrank::SubBoxPackDesc pd{};
      pd.d_src = rs.parent->GetDevicePotentialField();
      pd.odim0 = rs.parent->GravitatingMassFieldDimension[0];
      pd.odim1 = rs.parent->GravitatingMassFieldDimension[1];
      pd.so0 = rs.pstart[0];
      pd.so1 = rs.pstart[1];
      pd.so2 = rs.pstart[2];
      pd.d0 = rs.ptdim[0];
      pd.d1 = rs.ptdim[1];
      pd.d2 = rs.ptdim[2];
      pd.plane = rs.ptdim[0] * rs.ptdim[1];
      pd.total = pd.plane * rs.ptdim[2];
      pd.buf_off = total_send;
      const int pi = static_cast<int>(h_packs.size());
      h_packs.push_back(pd);
      enzo::batch::append_batch_tiles(h_ptiles, static_cast<std::int32_t>(pi),
                                      static_cast<std::int32_t>(pd.total));
      total_send += rs.elems;
    }
    send_spans.push_back({kv.first, off, total_send - off});
  }
  for (auto &kv : recv_by_peer) {
    const std::size_t off = total_recv;
    for (RawPotRecv &rr : kv.second) {
      rr.buf_off = total_recv;
      total_recv += rr.elems;
    }
    recv_spans.push_back({kv.first, off, total_recv - off});
  }

  enzo::mpi::SendRecvSlabPair<Real> send_slab(total_send, /*on_dev=*/true);
  enzo::mpi::SendRecvSlabPair<Real> recv_slab(total_recv, /*on_dev=*/true);

  std::vector<MPI_Request> requests;
  if (!h_ptiles.empty() && send_slab.bytes() > 0) {
    launch_pack_subboxes(h_packs, h_ptiles, send_slab.device_ptr());
    send_slab.sync_d2h(0, enzo::target::FieldGroupIndex::kPotential);
  }
  enzo::mpi::post_peer_spans_p2p_async(send_slab.mpi_ptr(), send_spans, recv_slab.mpi_ptr(),
                                       recv_spans, mpi_real, kPgm2bTag, MPI_COMM_WORLD, requests);

  launch_prolong(h_descs, h_toffs);

  if (!requests.empty()) {
    MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
  }
  if (recv_slab.bytes() > 0) {
    recv_slab.sync_h2d(0, enzo::target::FieldGroupIndex::kPotential);
    std::vector<PotProlongDesc> r_descs;
    std::vector<std::int32_t> r_toffs;
    r_toffs.push_back(0);
    for (const auto &kv : recv_by_peer) {
      for (const RawPotRecv &rr : kv.second) {
        const int d0 = rr.child->GravitatingMassFieldDimension[0];
        const int d1 = rr.child->GravitatingMassFieldDimension[1];
        const int d2 = rr.child->GravitatingMassFieldDimension[2];
        const int size = d0 * d1 * d2;
        PotProlongDesc pd{};
        pd.d_dst = rr.child->GetDevicePotentialField();
        pd.d_src = recv_slab.device_ptr() + rr.buf_off;
        pd.ddim0 = d0;
        pd.ddim1 = d1;
        pd.dplane = d0 * d1;
        pd.size = size;
        pd.sdim0 = rr.ptdim[0];
        pd.sdim1 = rr.ptdim[1];
        pd.sdim2 = rr.ptdim[2];
        pd.sstride = pd.sdim0 * pd.sdim1;
        pd.start0 = rr.po[0] - rr.pstart[0] * rr.ref[0];
        pd.start1 = rr.po[1] - rr.pstart[1] * rr.ref[1];
        pd.start2 = rr.po[2] - rr.pstart[2] * rr.ref[2];
        pd.fact0 = Real(1.0) / static_cast<Real>(rr.ref[0]);
        pd.fact1 = Real(1.0) / static_cast<Real>(rr.ref[1]);
        pd.fact2 = Real(1.0) / static_cast<Real>(rr.ref[2]);
        r_descs.push_back(pd);
        append_tile_offset(r_toffs, static_cast<std::int32_t>(size));
      }
    }
    launch_prolong(r_descs, r_toffs);
  }
#else
  launch_prolong(h_descs, h_toffs);
#endif
  return true;
}

bool enzo::level::LevelPipeline::CopyOverlappingMassFieldLevelDevice(HierarchyEntry *Grids[],
                                                                     int StartGrid, int EndGrid,
                                                                     SiblingGridList SiblingList[],
                                                                     TopGridData *MetaData,
                                                                     int level) {
  if (!enzo::target::gpu_active() || Grids == NULL || SiblingList == NULL || MetaData == NULL ||
      EndGrid <= StartGrid) {
    return false;
  }
  if (ShearingBoundaryDirection != -1) {
    return false;
  }

  for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
    if (Grids[g1]->GridData->GridRank != 3) {
      return false;
    }
  }

  static thread_local std::vector<GravOverlapBoxDesc> h_boxes;
  static thread_local std::vector<std::int32_t> h_toffs;
  h_boxes.clear();
  h_toffs.clear();
  h_boxes.reserve(static_cast<std::size_t>(EndGrid - StartGrid) * 4);
  h_toffs.reserve(static_cast<std::size_t>(EndGrid - StartGrid) * 4 + 1);
  h_toffs.push_back(0);

  struct RawComfRemote {
    grid *src = nullptr;
    grid *dst = nullptr;
    int s0 = 0, s1 = 0, s2 = 0;
    int so0 = 0, so1 = 0, so2 = 0;
    int d0 = 0, d1 = 0, d2 = 0;
    std::size_t elems = 0;
  };
  std::map<int, std::vector<RawComfRemote>> send_by_peer;
  std::map<int, std::vector<RawComfRemote>> recv_by_peer;

  const int ng = EndGrid - StartGrid;
  const bool par_comf = (ng >= 32);
  if (par_comf) {
    for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
      grid *cur = Grids[g1]->GridData;
      if (cur->ProcessorNumber == MyProcessorNumber) {
        cur->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadWrite);
        if (cur->GetDeviceGravitatingMassField() == nullptr) {
          ENZO_FAIL("CopyOverlappingMassFieldLevelDevice: null destination GMF slab.\n");
        }
      }
      if (cur->GravitatingMassFieldCellSize <= FLOAT(0.0)) {
        cur->InitializeGravitatingMassField(RefineBy);
      }
    }
    const int n_thr = enzo_omp::max_threads();
    std::vector<std::vector<GravOverlapBoxDesc>> t_boxes(static_cast<std::size_t>(n_thr));
    std::vector<std::map<int, std::vector<RawComfRemote>>> t_send(static_cast<std::size_t>(n_thr));
    std::vector<std::map<int, std::vector<RawComfRemote>>> t_recv(static_cast<std::size_t>(n_thr));
#ifdef _OPENMP
#pragma omp parallel num_threads(n_thr)
#endif
    {
#ifdef _OPENMP
      const int tid = omp_get_thread_num();
#else
      const int tid = 0;
#endif
      auto &my_boxes = t_boxes[static_cast<std::size_t>(tid)];
      auto &my_send = t_send[static_cast<std::size_t>(tid)];
      auto &my_recv = t_recv[static_cast<std::size_t>(tid)];
      my_boxes.reserve(static_cast<std::size_t>(ng / n_thr + 1) * 4u);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
        grid *cur = Grids[g1]->GridData;
        const int p1 = cur->ProcessorNumber;
        Real *d_dst = (p1 == MyProcessorNumber) ? cur->GetDeviceGravitatingMassField() : nullptr;
        const FLOAT cle_lo[3] = {cur->CellLeftEdge[0][0], cur->CellLeftEdge[1][0],
                                 cur->CellLeftEdge[2][0]};
        const FLOAT cle_hi[3] = {cur->CellLeftEdge[0][cur->GridDimension[0] - 1],
                                 cur->CellLeftEdge[1][cur->GridDimension[1] - 1],
                                 cur->CellLeftEdge[2][cur->GridDimension[2] - 1]};
        const int nsib = SiblingList[g1].NumberOfSiblings;
        for (int s2 = 0; s2 < nsib; ++s2) {
          grid *sib = SiblingList[g1].GridList[s2];
          const int p2 = sib->ProcessorNumber;
          if (p1 != MyProcessorNumber && p2 != MyProcessorNumber) {
            continue;
          }
          const Real *d_src = nullptr;
          if (p2 == MyProcessorNumber) {
            d_src = sib->GetDeviceGravitatingMassField();
            if (d_src == nullptr) {
              continue;
            }
          }
          enzo::geo::enumerate_periodic_images_3d(
              3, cle_lo, cle_hi, MetaData->LeftFaceBoundaryCondition,
              MetaData->RightFaceBoundaryCondition, DomainLeftEdge, DomainRightEdge,
              /*include_zero_shift=*/(cur != sib), [&](const FLOAT EdgeOffset[MAX_DIMENSION]) {
                FLOAT Left[3], Right[3];
                for (int d = 0; d < 3; ++d) {
                  Left[d] = enzo::max(cur->GravitatingMassFieldLeftEdge[d] + EdgeOffset[d],
                                      sib->GridLeftEdge[d]);
                  Right[d] = enzo::min(
                      cur->GravitatingMassFieldLeftEdge[d] + EdgeOffset[d] +
                          cur->GravitatingMassFieldCellSize * cur->GravitatingMassFieldDimension[d],
                      sib->GridRightEdge[d]);
                  if (Left[d] >= Right[d]) {
                    return;
                  }
                }
                int Start[3], Dim[3], StartOther[3];
                for (int d = 0; d < 3; ++d) {
                  Start[d] = enzo::nint(
                      (Left[d] - (cur->GravitatingMassFieldLeftEdge[d] + EdgeOffset[d])) /
                      cur->GravitatingMassFieldCellSize);
                  const int End = enzo::nint((Right[d] - (cur->GravitatingMassFieldLeftEdge[d] +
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
                if (p1 == p2) {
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
                  my_boxes.push_back(bd);
                } else {
                  const std::size_t elems = static_cast<std::size_t>(Dim[0]) *
                                            static_cast<std::size_t>(Dim[1]) *
                                            static_cast<std::size_t>(Dim[2]);
                  RawComfRemote rc{sib,      cur,           Start[0],      Start[1],
                                   Start[2], StartOther[0], StartOther[1], StartOther[2],
                                   Dim[0],   Dim[1],        Dim[2],        elems};
                  if (p2 == MyProcessorNumber) {
                    my_send[p1].push_back(rc);
                  } else {
                    my_recv[p2].push_back(rc);
                  }
                }
              });
        }
      }
    }
    std::size_t tot_boxes = 0;
    for (const auto &v : t_boxes) {
      tot_boxes += v.size();
    }
    h_boxes.reserve(tot_boxes);
    h_toffs.reserve(tot_boxes + 1u);
    for (int t = 0; t < n_thr; ++t) {
      for (const GravOverlapBoxDesc &bd : t_boxes[static_cast<std::size_t>(t)]) {
        h_boxes.push_back(bd);
        append_tile_offset(h_toffs, static_cast<std::int32_t>(bd.total));
      }
      for (const auto &kv : t_send[static_cast<std::size_t>(t)]) {
        auto &dst_vec = send_by_peer[kv.first];
        dst_vec.insert(dst_vec.end(), kv.second.begin(), kv.second.end());
      }
      for (const auto &kv : t_recv[static_cast<std::size_t>(t)]) {
        auto &dst_vec = recv_by_peer[kv.first];
        dst_vec.insert(dst_vec.end(), kv.second.begin(), kv.second.end());
      }
    }
  } else {
    for (int g1 = StartGrid; g1 < EndGrid; ++g1) {
      grid *cur = Grids[g1]->GridData;
      const int p1 = cur->ProcessorNumber;
      Real *d_dst = nullptr;
      if (p1 == MyProcessorNumber) {
        cur->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadWrite);
        d_dst = cur->GetDeviceGravitatingMassField();
        if (d_dst == nullptr) {
          ENZO_FAIL("CopyOverlappingMassFieldLevelDevice: null destination GMF slab.\n");
        }
      }
      for (int s2 = 0; s2 < SiblingList[g1].NumberOfSiblings; ++s2) {
        grid *sib = SiblingList[g1].GridList[s2];
        const int p2 = sib->ProcessorNumber;
        if (p1 != MyProcessorNumber && p2 != MyProcessorNumber) {
          continue;
        }
        if (cur->GravitatingMassFieldCellSize <= FLOAT(0.0)) {
          cur->InitializeGravitatingMassField(RefineBy);
        }
        if (sib->GravitatingMassFieldCellSize <= FLOAT(0.0)) {
          sib->InitializeGravitatingMassField(RefineBy);
        }
        const Real *d_src = nullptr;
        if (p2 == MyProcessorNumber) {
          d_src = sib->GetDeviceGravitatingMassField();
          if (d_src == nullptr) {
            sib->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadOnly);
            d_src = sib->GetDeviceGravitatingMassField();
            if (d_src == nullptr) {
              continue;
            }
          }
        }
        const FLOAT cle_lo[3] = {cur->CellLeftEdge[0][0], cur->CellLeftEdge[1][0],
                                 cur->CellLeftEdge[2][0]};
        const FLOAT cle_hi[3] = {cur->CellLeftEdge[0][cur->GridDimension[0] - 1],
                                 cur->CellLeftEdge[1][cur->GridDimension[1] - 1],
                                 cur->CellLeftEdge[2][cur->GridDimension[2] - 1]};
        enzo::geo::enumerate_periodic_images_3d(
            3, cle_lo, cle_hi, MetaData->LeftFaceBoundaryCondition,
            MetaData->RightFaceBoundaryCondition, DomainLeftEdge, DomainRightEdge,
            /*include_zero_shift=*/(cur != sib), [&](const FLOAT EdgeOffset[MAX_DIMENSION]) {
              FLOAT Left[3], Right[3];
              for (int d = 0; d < 3; ++d) {
                Left[d] = enzo::max(cur->GravitatingMassFieldLeftEdge[d] + EdgeOffset[d],
                                    sib->GridLeftEdge[d]);
                Right[d] = enzo::min(
                    cur->GravitatingMassFieldLeftEdge[d] + EdgeOffset[d] +
                        cur->GravitatingMassFieldCellSize * cur->GravitatingMassFieldDimension[d],
                    sib->GridRightEdge[d]);
                if (Left[d] >= Right[d]) {
                  return;
                }
              }
              int Start[3], Dim[3], StartOther[3];
              for (int d = 0; d < 3; ++d) {
                Start[d] =
                    enzo::nint((Left[d] - (cur->GravitatingMassFieldLeftEdge[d] + EdgeOffset[d])) /
                               cur->GravitatingMassFieldCellSize);
                const int End =
                    enzo::nint((Right[d] - (cur->GravitatingMassFieldLeftEdge[d] + EdgeOffset[d])) /
                               cur->GravitatingMassFieldCellSize) -
                    1;
                if (End - Start[d] < 0) {
                  return;
                }
                Dim[d] = End - Start[d] + 1;
                StartOther[d] = enzo::nint((Left[d] - sib->GravitatingMassFieldLeftEdge[d]) /
                                           sib->GravitatingMassFieldCellSize);
              }
              if (p1 == p2) {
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
                h_boxes.push_back(bd);
                append_tile_offset(h_toffs, static_cast<std::int32_t>(bd.total));
              } else {
                const std::size_t elems = static_cast<std::size_t>(Dim[0]) *
                                          static_cast<std::size_t>(Dim[1]) *
                                          static_cast<std::size_t>(Dim[2]);
                RawComfRemote rc{sib,      cur,           Start[0],      Start[1],
                                 Start[2], StartOther[0], StartOther[1], StartOther[2],
                                 Dim[0],   Dim[1],        Dim[2],        elems};
                if (p2 == MyProcessorNumber) {
                  send_by_peer[p1].push_back(rc);
                } else {
                  recv_by_peer[p2].push_back(rc);
                }
              }
            });
      }
    }
  }

#ifdef USE_MPI
  constexpr int kComfTag = enzo::mpi::Tag::kCopyOverlappingMass;
  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
  std::vector<enzo::grav_xrank::PeerSpan> send_spans, recv_spans;
  std::vector<enzo::grav_xrank::SubBoxPackDesc> h_packs;
  std::vector<enzo::batch::BatchTile> h_ptiles;
  std::vector<enzo::grav_xrank::SubBoxAddDesc> h_radds;
  std::vector<enzo::batch::BatchTile> h_rtiles;
  std::size_t total_send = 0, total_recv = 0;
  for (const auto &kv : send_by_peer) {
    const std::size_t off = total_send;
    for (const RawComfRemote &rc : kv.second) {
      enzo::grav_xrank::SubBoxPackDesc pd{};
      pd.d_src = rc.src->GetDeviceGravitatingMassField();
      pd.odim0 = rc.src->GravitatingMassFieldDimension[0];
      pd.odim1 = rc.src->GravitatingMassFieldDimension[1];
      pd.so0 = rc.so0;
      pd.so1 = rc.so1;
      pd.so2 = rc.so2;
      pd.d0 = rc.d0;
      pd.d1 = rc.d1;
      pd.d2 = rc.d2;
      pd.plane = rc.d0 * rc.d1;
      pd.total = pd.plane * rc.d2;
      pd.buf_off = total_send;
      const int pi = static_cast<int>(h_packs.size());
      h_packs.push_back(pd);
      enzo::batch::append_batch_tiles(h_ptiles, static_cast<std::int32_t>(pi),
                                      static_cast<std::int32_t>(pd.total));
      total_send += rc.elems;
    }
    send_spans.push_back({kv.first, off, total_send - off});
  }
  for (const auto &kv : recv_by_peer) {
    const std::size_t off = total_recv;
    for (const RawComfRemote &rc : kv.second) {
      enzo::grav_xrank::SubBoxAddDesc ad{};
      ad.d_dst = rc.dst->GetDeviceGravitatingMassField();
      ad.td0 = rc.dst->GravitatingMassFieldDimension[0];
      ad.td1 = rc.dst->GravitatingMassFieldDimension[1];
      ad.s0 = rc.s0;
      ad.s1 = rc.s1;
      ad.s2 = rc.s2;
      ad.d0 = rc.d0;
      ad.d1 = rc.d1;
      ad.d2 = rc.d2;
      ad.plane = rc.d0 * rc.d1;
      ad.total = ad.plane * rc.d2;
      ad.buf_off = total_recv;
      const int ai = static_cast<int>(h_radds.size());
      h_radds.push_back(ad);
      enzo::batch::append_batch_tiles(h_rtiles, static_cast<std::int32_t>(ai),
                                      static_cast<std::int32_t>(ad.total));
      total_recv += rc.elems;
    }
    recv_spans.push_back({kv.first, off, total_recv - off});
  }

  enzo::mpi::SendRecvSlabPair<Real> send_slab(total_send, /*on_dev=*/true);
  enzo::mpi::SendRecvSlabPair<Real> recv_slab(total_recv, /*on_dev=*/true);
  std::vector<MPI_Request> requests;
  if (!h_ptiles.empty() && send_slab.bytes() > 0) {
    launch_pack_subboxes(h_packs, h_ptiles, send_slab.device_ptr());
    send_slab.sync_d2h(0, enzo::target::FieldGroupIndex::kGravMass);
  }
  const enzo::mpi::NeighborhoodPlanKey nb_key{enzo::mpi::NeighborhoodSlot::kCopyOverlappingMass,
                                              level, 1, 0};
  enzo::mpi::exchange_peer_spans_collective_async(nb_key, send_slab.mpi_ptr(), send_spans,
                                                  recv_slab.mpi_ptr(), recv_spans, mpi_real,
                                                  kComfTag, MPI_COMM_WORLD, requests);
#endif

  if (!h_boxes.empty() && h_toffs.back() > 0) {
    enzo::staging::StagingPack pack;
    const auto s_boxes = pack.reserve(h_boxes);
    const auto s_toffs = pack.reserve(h_toffs);
    pack.allocate();
    pack.copy_in(s_boxes, h_boxes);
    pack.copy_in(s_toffs, h_toffs);
    pack.upload(0, enzo::target::FieldGroupIndex::kCount);
    const auto *d_boxes = pack.device_ptr(s_boxes);
    const auto *d_toffs = pack.device_ptr(s_toffs);
    for_each_tile_offsets_batch<256>(
        d_toffs, static_cast<std::int32_t>(h_boxes.size()), h_toffs.back(),
        [d_boxes](std::int32_t desc_idx, std::int32_t idx_i32) noexcept {
          const GravOverlapBoxDesc bd = d_boxes[desc_idx];
          const int idx = static_cast<int>(idx_i32);
          if (idx >= bd.total)
            return;
          int ii = 0, jj = 0, kk = 0;
          enzo::geo::unflatten_3d_plane(idx, bd.d0, bd.plane, ii, jj, kk);
          const std::size_t tidx =
              enzo::geo::grid_offset_3d(ii + bd.s0, jj + bd.s1, kk + bd.s2, bd.td0, bd.td1);
          const std::size_t oidx =
              enzo::geo::grid_offset_3d(ii + bd.so0, jj + bd.so1, kk + bd.so2, bd.od0, bd.od1);
          bd.d_dst[tidx] = bd.d_src[oidx];
        });
  }

#ifdef USE_MPI
  if (!requests.empty()) {
    MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
  }
  if (!h_rtiles.empty() && recv_slab.bytes() > 0) {
    recv_slab.sync_h2d(0, enzo::target::FieldGroupIndex::kGravMass);
    launch_add_subboxes(h_radds, h_rtiles, recv_slab.device_ptr(), /*overwrite=*/true);
  }
#endif
  return true;
}
