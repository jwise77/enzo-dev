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
FLOAT RK4BaryonDepositStageWhen = FLOAT(0.0);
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

// Deposits baryon mass (and FDMDensity when QuantumPressure == 1) from this
// grid's active region into TargetGrid->GravitatingMassField, masked by the
// subgrid covering field BaryonField[NumberOfBaryonFields].
//
// Physics and discretization:
//   - Self-deposit (TargetGrid == this) uses Cloud-in-Cell (CIC); subgrid
//     deposit uses Nearest-Grid-Point (NGP) onto TargetGrid's coarser mesh.
//   - Positions drift by dt = (DepositTime - Time) / a using the midpoint
//     expansion factor a(0.5*(Time + DepositTime)) in comoving coordinates;
//     dt is forced to zero when HydroMethod < 3 or RK2SecondStepBaryonDeposit
//     is active (averaging rho with OldBaryonField when present).
//   - Subgrid covering field rfield masks refined cells via (1 - rfield) to
//     avoid double-counting child-grid mass, then is released via
//     FreeBaryonFieldSlot on the owning rank.
//
// Algorithm steps:
//   Step 1: Reject retired blocking cross-rank mode and look up baryon fields.
//   Step 2: Compute GridOffset, fractional GridStart, and RegionDim in
//           TargetGrid GMF cell units (clamped to active edges on self-deposit).
//   Step 3: Execute 3D on-device self-deposit fast path (direct copy when
//           unshifted/undrifted, or two-pass atomic drifted CIC via d_temp).
//   Step 4: On host, prepare scratch density buffer, compute dt, apply RK2 and
//           FDM adjustments, and invoke Fortran dep_grid_cic or dep_grid_ngp.
//   Step 5: Transfer dens_field across MPI ranks (buffered send / Irecv).
//   Step 6: Accumulate dens_field into TargetGrid->GravitatingMassField
//           (atomically when g_enzo_atomic_deposit_baryons is enabled).
//
// MPI, OpenMP, and GPU invariants: cross-rank callers must use
// COMMUNICATION_POST_RECEIVE + COMMUNICATION_SEND + CommunicationReceiveHandler().
// The GPU fast path keeps kBaryons, optional kOldBaryons, and kGravMass on
// device with zero baryon D2H (uploading only nonzero rfield when not UM).
int grid::DepositBaryons(grid *TargetGrid, FLOAT DepositTime) {
  // Step 1: Reject retired blocking cross-rank mode and verify participation.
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

  // Step 2: Compute GridOffset (integer GMF offset), GridStart (fractional
  // target-cell offset), and RegionDim (patch extent in TargetGrid cell units),
  // clamping self-deposits to TargetGrid's active region.

  for (dim = 0; dim < GridRank; dim++) {
    const FLOAT target_dx = (TargetGrid->CellWidth[dim] != NULL)
                                ? TargetGrid->CellWidth[dim][0]
                                : TargetGrid->GravitatingMassFieldCellSize;
    /* GridOffset is the number of TargetGrid cells from the edge of
       the TargetGrid mass field and the region to be deposited by this
       grid.  It must not extended beyond the active region of TargetGrid
       (if we are depositing in self). */

    GridOffset[dim] =
        enzo::nint((GridLeftEdge[dim] - TargetGrid->GravitatingMassFieldLeftEdge[dim]) /
                   target_dx) -
        1;

    if (TargetGrid == this)
      GridOffset[dim] =
          enzo::max(GridOffset[dim], enzo::nint((TargetGrid->GridLeftEdge[dim] -
                                                 TargetGrid->GravitatingMassFieldLeftEdge[dim]) /
                                                target_dx));

    /* GridStart is the distance (float) in target grid cell units between
       the exact value of GridOffset and it's integer version. */

    GridStart[dim] =
        (GridLeftEdge[dim] - TargetGrid->GravitatingMassFieldLeftEdge[dim]) / target_dx -
        Real(GridOffset[dim]);

    /* RegionDim is the size, in TargetGrid cell units, of the region (patch)
       to be deposited. It must not extend beyond the edge of the active
       region of TargetGrid. */

    GridOffsetEnd[dim] = enzo::nint(
        (GridRightEdge[dim] - TargetGrid->GravitatingMassFieldLeftEdge[dim]) / target_dx);

    if (TargetGrid == this)
      GridOffsetEnd[dim] =
          enzo::min(GridOffsetEnd[dim], enzo::nint((TargetGrid->GridRightEdge[dim] -
                                                    TargetGrid->GravitatingMassFieldLeftEdge[dim]) /
                                                   target_dx) -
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

  // Step 3: Fast 3D on-device self-deposit path (0 B baryon D2H; keeps GMF
  // resident on device and uploads BaryonField[NumberOfBaryonFields] only when
  // nonzero).
  if (enzo::target::gpu_active() && GridRank == 3 && TargetGrid == this &&
      ProcessorNumber == MyProcessorNumber && QuantumPressure == 0) {
    FLOAT eff_time = Time;
    if (TimeStepping == 4 && RK4BaryonDepositStageWhen > FLOAT(0.0)) {
      eff_time = Time + RK4BaryonDepositStageWhen * dtFixed;
    }
    FLOAT a = 1, dadt;
    if (ComovingCoordinates)
      if (CosmologyComputeExpansionFactor(0.5 * (eff_time + DepositTime), &a, &dadt) == FAIL) {
        ENZO_FAIL("Error in CosmologyComputeExpansionFactors.\n");
      }
    Real dt = static_cast<Real>((DepositTime - eff_time) / a);
    if (TimeStepping == 4 && RK4BaryonDepositStageWhen > FLOAT(0.0) && dt < Real(0.0))
      dt = Real(0.0);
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

    // Scan subgrid covering field rfield on host so unrefined grids skip both
    // temporary slab allocation and H2D upload.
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

    // Direct 1-to-1 accumulation requires no scratch buffer or atomics when
    // dt == 0, unit refinement holds, and GridStart aligns with GMF cells.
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

      // Pass 1: scatter masked cell mass and momentum into d_temp[0..3],
      // matching Fortran dep_grid_cic clamping at [0.5001, rdim - 0.5001].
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

        // Average staggered Zeus face velocities to cell center before CIC
        // atomic accumulation of (mass, mass*vx, mass*vy, mass*vz).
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

      // Pass 2: drift accumulated mass by (momentum / max(mass, tiny_number)) *
      // (dt / dx / Refinement) and deposit atomically into d_gmf.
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
        // Trilinear CIC scatter weights from the clamped drifted cell position.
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

  // Step 4: Host/MPI path -- ensure required baryon and GMF slabs are on host
  // (skipping GMF pull during COMMUNICATION_POST_RECEIVE).
  const bool use_old_rk2 =
      (TargetGrid == this && RK2SecondStepBaryonDeposit == 1 && OldBaryonField[DensNum] != NULL);
  if (enzo::target::gpu_active()) {
    if (ProcessorNumber == MyProcessorNumber) {
      const std::uint32_t bmask =
          enzo::target::kBaryons |
          (use_old_rk2 ? enzo::target::kOldBaryons : enzo::target::kNone);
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

    FLOAT eff_time = Time;
    if (TargetGrid == this && TimeStepping == 4 && RK4BaryonDepositStageWhen > FLOAT(0.0)) {
      eff_time = Time + RK4BaryonDepositStageWhen * dtFixed;
    }
    FLOAT a = 1, dadt;
    if (ComovingCoordinates)
      if (CosmologyComputeExpansionFactor(0.5 * (eff_time + DepositTime), &a, &dadt) == FAIL) {
        ENZO_FAIL("Error in CosmologyComputeExpansionFactors.\n");
      }
    Real dt = (DepositTime - eff_time) / a;
    if (TargetGrid == this && TimeStepping == 4 && RK4BaryonDepositStageWhen > FLOAT(0.0) &&
        dt < Real(0.0)) {
      dt = Real(0.0);
    }
    if (HydroMethod < 3)
      dt = 0;

    /* Set up a float version of cell size to pass to fortran. */

    Real dxfloat[MAX_DIMENSION] = {0, 0, 0};
    for (dim = 0; dim < GridRank; dim++)
      dxfloat[dim] = Real(CellWidth[dim][0]);

    Real *input_velx = BaryonField[Vel1Num];
    Real *input_vely = BaryonField[Vel2Num];
    Real *input_velz = BaryonField[Vel3Num];

    // Copy baryon density into thread_local scratch for RK2 midpoint averaging
    // (forcing dt = 0) and/or fuzzy dark matter FDMDensity contribution.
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
        if (use_old_rk2) {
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

    // Dispatch CIC for self-deposit or NGP (with thread_local 4-field momentum
    // workspace) for subgrid-to-parent deposit.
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

  // Step 5: Transfer dens_field to TargetGrid's rank if remote.
  // Note: this transfer should eventually move into its own helper routine.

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

  // Step 6: Add dens_field to TargetGrid->GravitatingMassField (atomically and
  // skipping zeros when concurrent OpenMP deposits share a parent GMF).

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
