/***********************************************************************
/
/  GRID CLASS (COMPUTE PARTICLE AND GRID ACCELERATIONS)
/
/  written by: Greg Bryan
/  date:       January, 1998
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include <cstring>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "phys_constants.h"
#include "EnzoAccelKernels.h"
#include "EnzoBatchExec.h"
#include "EnzoBoxGeometry.h"
#include "EnzoCICPrimitives.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "particles/RankParticleKernels.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"

/* function prototypes */

int CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);

/*
 * Compute gravitational accelerations for particles (`ParticleAcceleration`) and baryon cells
 * (`AccelerationField`) on this grid at `level`. For 3D non-Zeus grids with regular particles
 * only, fuses the `(0.5*dtFixed)/a_exp` particle drift (with `a_exp` at `Time+0.25*|dtFixed|`)
 * and trilinear CIC gather (`gather_cic_3d_vec3`) on GPU (`kAccel`/`kParticles` read-only,
 * `kParticleAccel` write-overwrite) or OpenMP host without mutating stored particle positions.
 * Otherwise falls back to host `UpdateParticlePosition(+/-0.5*dtFixed)` + interpolation, and
 * recomputes staggered `AccelerationField` when `HydroMethod == Zeus_Hydro`.
 */

int grid::ComputeAccelerations(int level) {
  /* Return if this grid is not on this processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  int DiffType;
  bool accel_reusable = false;

  if (NumberOfParticles > 0 || NumberOfActiveParticles > 0) {
    /* Set differencing type to be used (normal, face-centered) or
       staggered (cell-centered).  Staggered will generate a self-force. */

    DiffType = DIFFERENCE_TYPE_NORMAL;
    //    DiffType = DIFFERENCE_TYPE_STAGGERED;

    /* Compute the acceleration field for particles from potential. */

    if (this->ComputeAccelerationField(DiffType, level) == FAIL) {
      ENZO_FAIL("Error in grid->ComputeAccelerationField.\n");
    }

    /* Clear particle accelerations. */

    this->DeleteParticleAcceleration();

    // Fused drift-plus-CIC path applies to 3D non-Zeus grids with regular particles only.
    const bool use_fused_cic =
        (NumberOfParticles > 0 && NumberOfActiveParticles == 0 && GridRank == 3 &&
         !ComputePotential && ProblemType != 29 && DiffType == DIFFERENCE_TYPE_NORMAL &&
         AccelerationField[0] != NULL && AccelerationField[1] != NULL &&
         AccelerationField[2] != NULL && GravitatingMassFieldCellSize > 0 &&
         ParticleVelocity[0] != NULL && ParticleVelocity[1] != NULL && ParticleVelocity[2] != NULL);

    if (use_fused_cic) {
      // Time-center expansion factor at t + 0.25*|dtFixed| to match UpdateParticlePosition(0.5*dt).
      FLOAT a_exp = 1.0, dadt_exp;
      if (ComovingCoordinates) {
        if (CosmologyComputeExpansionFactor(Time + 0.5 * fabs(0.5 * dtFixed), &a_exp, &dadt_exp) ==
            FAIL) {
          ENZO_FAIL("Error in CosmologyComputeExpansionFactors.");
        }
      }
      const Real half_coef = (Real(0.5) * dtFixed) / a_exp;
      this->AllocateParticleAccelSlab(NumberOfParticles, false, false);

      const FLOAT le0 = CellLeftEdge[0][0];
      const FLOAT le1 = CellLeftEdge[1][0];
      const FLOAT le2 = CellLeftEdge[2][0];
      const FLOAT fact = FLOAT(1.0) / GravitatingMassFieldCellSize;
      const int dim0 = GridDimension[0];
      const int dim1 = GridDimension[1];
      const int dim2 = GridDimension[2];

      if (enzo::target::gpu_active()) {
        // GPU fused CIC gather: acquire read-only field/particle slabs and overwrite ParticleAccel.
        this->RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
        this->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
        this->RequireOnDevice(enzo::target::kParticleAccel,
                              enzo::target::AccessMode::kWriteOverwrite);
        const FLOAT *px = this->GetDeviceParticlePosition(0);
        const FLOAT *py = this->GetDeviceParticlePosition(1);
        const FLOAT *pz = this->GetDeviceParticlePosition(2);
        const Real *vx = this->GetDeviceParticleVelocity(0);
        const Real *vy = this->GetDeviceParticleVelocity(1);
        const Real *vz = this->GetDeviceParticleVelocity(2);
        const Real *ax_f = this->GetDeviceAccelerationField(0);
        const Real *ay_f = this->GetDeviceAccelerationField(1);
        const Real *az_f = this->GetDeviceAccelerationField(2);
        Real *pax = this->GetDeviceParticleAcceleration(0);
        Real *pay = this->GetDeviceParticleAcceleration(1);
        Real *paz = this->GetDeviceParticleAcceleration(2);
        enzo::exec::ExecPolicy pol;
        pol.allow_gpu = true;
        enzo::exec::parallel_for_1d(NumberOfParticles, pol, [=](int p) {
          enzo::cic::gather_cic_3d_vec3(px[p], py[p], pz[p], vx[p], vy[p], vz[p], half_coef, le0,
                                        le1, le2, fact, dim0, dim1, dim2, ax_f, ay_f, az_f, pax[p],
                                        pay[p], paz[p]);
        });
      } else {
        // Host fused CIC gather using static OpenMP parallel loop when particle count >= 2048.
        const FLOAT *px = ParticlePosition[0];
        const FLOAT *py = ParticlePosition[1];
        const FLOAT *pz = ParticlePosition[2];
        const Real *vx = ParticleVelocity[0];
        const Real *vy = ParticleVelocity[1];
        const Real *vz = ParticleVelocity[2];
        const Real *ax_f = AccelerationField[0];
        const Real *ay_f = AccelerationField[1];
        const Real *az_f = AccelerationField[2];
        Real *pax = ParticleAcceleration[0];
        Real *pay = ParticleAcceleration[1];
        Real *paz = ParticleAcceleration[2];

        [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && NumberOfParticles >= 2048) schedule(static)
#endif
        for (int p = 0; p < NumberOfParticles; p++) {
          enzo::cic::gather_cic_3d_vec3(px[p], py[p], pz[p], vx[p], vy[p], vz[p], half_coef, le0,
                                        le1, le2, fact, dim0, dim1, dim2, ax_f, ay_f, az_f, pax[p],
                                        pay[p], paz[p]);
        }
      }
    } else {
      if (enzo::target::gpu_active()) {
        this->RequireOnHost(enzo::target::kAccel | enzo::target::kParticles,
                            enzo::target::AccessMode::kReadWrite);
      }
      this->ClearParticleAccelerations();

      /* Move particles 1/2 step forward in preparation for interpolation. */

      this->UpdateParticlePosition(0.5 * dtFixed);

      /* Interpolate the accelerations back to the grid and particles. */

      this->InterpolateParticlePositions(this, DiffType);

      /* Move particles 1/2 step backwards to return to original positions. */

      this->UpdateParticlePosition(-0.5 * dtFixed);
    }

    /* Reuse AccelerationField for baryon cells when DiffType matches (non-Zeus). */

    if (NumberOfBaryonFields > 0 && HydroMethod != Zeus_Hydro) {
      accel_reusable = true;
    } else {
      this->DeleteAccelerationField();
    }

  }  // end: if (NumberOfParticles > 0)

  /* Compute acceleration field for cells. */

  if (NumberOfBaryonFields > 0 && !accel_reusable) {
    /* Zeus hydro requires the acceleration field to be face-centered,
       while ppm assumed it is cell-centered. */

    DiffType = (HydroMethod == Zeus_Hydro) ? DIFFERENCE_TYPE_STAGGERED : DIFFERENCE_TYPE_NORMAL;

    if (this->ComputeAccelerationField(DiffType, level) == FAIL) {
      ENZO_FAIL("Error in grid->ComputeAccelerationField.\n");
    }

  }  // end: if (NumberOfBaryonFields > 0)

  return SUCCESS;
}

namespace {

struct GravPotAccelGridDesc {
  const Real *d_pot;
  Real *d_acc;
  std::size_t astride;
  int ddim0, ddim1, ddim2;
  int sdim0, sdim1;
  int st0, st1, st2;
  Real dx, dy, dz;
};

struct GravRadPresGridDesc {
  Real *d_acc;
  const Real *d_baryon;
  std::size_t astride;
  std::size_t bstride;
  int dim0, dim1;
  int gs0, gs1, gs2;
  int nx, ny, nz;
  int rp0, rp1, rp2;
};

}  // namespace

/*
 * Purpose:
 *   GPU-batched level-wide driver replacing per-grid `grid::ComputeAccelerations` and
 *   radiation-pressure acceleration launches across all local 3D grids at `level`. Returns
 *   `false` to fall back to per-grid execution whenever any eligibility precondition fails.
 *
 * Physics & Discretization:
 *   Evaluates symmetric 2nd/4th/6th-order potential gradients `a = -grad(Phi) / (a_full * dx)`
 *   with `a_full` evaluated at `gtime + 0.5*gdt` (code units), gathers particle accelerations
 *   onto `RankParticleStore` via half-step-drifted CIC, and (under `TRANSFER` +
 *   `RadiationPressure`) accumulates baryon radiation-pressure accelerations on active cells.
 *
 * Algorithm Steps:
 *   Step 1: Guard GPU offload, gravity/hydro options, 3D grid geometry, and `RankParticleStore`.
 *   Step 2: Populate thread-local descriptor and 256-cell tile-offset tables with residency.
 *   Step 3: Upload all descriptor and tile-offset tables via a single `StagingPack` transfer.
 *   Step 4: Launch batched potential-gradient, rank-particle CIC gather, and rad-pressure kernels.
 *
 * MPI / OpenMP / GPU Residency Invariants:
 *   Filters `Grids` to `MyProcessorNumber` only; reuses `static thread_local` host vectors
 *   and one H2D `StagingPack` buffer per level call; preserves `kAccel` `kWriteOverwrite` ->
 *   `kReadWrite` residency ordering between Kernel 1 and Kernel 3.
 */
bool EnzoComputeLevelGravityAccelBatch(grid **Grids, int NumberOfGrids, int level) {
  // Step 1: Guard GPU offload, SelfGravity, non-Zeus hydro, and problem-type preconditions.
  if (!enzo::target::gpu_active() || !SelfGravity || NumberOfGrids <= 0 || Grids == NULL)
    return false;
  if (level > MaximumGravityRefinementLevel || HydroMethod == Zeus_Hydro || ComputePotential ||
      ProblemType == 29) {
    return false;
  }
#ifdef SMOOTH_ACCEL
  if (level > MaximumGravityRefinementLevel)
    return false;
#endif

  // Verify local grids are 3D without active particles and RankParticleStore gather is eligible.
  bool has_local_particles = false;
  for (int gi = 0; gi < NumberOfGrids; ++gi) {
    grid *g = Grids[gi];
    if (g == NULL || g->ReturnProcessorNumber() != MyProcessorNumber)
      continue;
    if (g->GetGridRank() != 3 || g->ReturnNumberOfActiveParticles() > 0)
      return false;
    if (g->ReturnNumberOfParticles() > 0) {
      has_local_particles = true;
    }
    if ((g->ReturnNumberOfParticles() > 0 || g->ReturnNumberOfBaryonFields() > 0) &&
        g->ReturnGravitatingMassFieldCellSize() <= FLOAT(0.0)) {
      return false;
    }
  }
  if (has_local_particles && !enzo::particles::CanInterpolateRankParticleAccelerationsLevel(
                                 Grids, NumberOfGrids, level, DIFFERENCE_TYPE_NORMAL)) {
    return false;
  }

  // Step 2: Build thread-local POD descriptor tables and 256-cell tile offsets per local grid.
  static thread_local std::vector<GravPotAccelGridDesc> h_pot_grids;
  static thread_local std::vector<std::int32_t> h_pot_toffs;
  static thread_local std::vector<GravRadPresGridDesc> h_rp_grids;
  static thread_local std::vector<std::int32_t> h_rp_toffs;
  h_pot_grids.clear();
  h_pot_toffs.clear();
  h_pot_toffs.push_back(0);
  h_rp_grids.clear();
  h_rp_toffs.clear();
  h_rp_toffs.push_back(0);
  bool any_particles = false;
#ifdef TRANSFER
  int cached_rp0 = -1, cached_rp1 = -1, cached_rp2 = -1;
#endif

  h_pot_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
  h_pot_toffs.reserve(static_cast<std::size_t>(NumberOfGrids) + 1);
#ifdef TRANSFER
  const bool do_rpres = (RadiativeTransfer && RadiationPressure);
  if (do_rpres)
    h_rp_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
#else
  const bool do_rpres = false;
#endif

  bool have_exp = false;
  FLOAT exp_time = FLOAT(0.0);
  Real exp_dt = Real(0.0);
  FLOAT a_full = 1.0;

  for (int gi = 0; gi < NumberOfGrids; ++gi) {
    grid *g = Grids[gi];
    if (g == NULL || g->ReturnProcessorNumber() != MyProcessorNumber)
      continue;

    const int npart = g->ReturnNumberOfParticles();
    const int nbary = g->ReturnNumberOfBaryonFields();
    if (npart == 0 && nbary == 0 && !do_rpres)
      continue;

    // Extract active interior dimensions, cell widths, and ghost-inclusive left edges.
    int rank = 0;
    int dims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT left[MAX_DIMENSION] = {0, 0, 0};
    FLOAT right[MAX_DIMENSION] = {0, 0, 0};
    g->ReturnGridInfo(&rank, dims, left, right);
    const int gs0 = g->GetGridStartIndex(0);
    const int gs1 = g->GetGridStartIndex(1);
    const int gs2 = g->GetGridStartIndex(2);
    const int ge0 = g->GetGridEndIndex(0);
    const int ge1 = g->GetGridEndIndex(1);
    const int ge2 = g->GetGridEndIndex(2);
    const int nx = ge0 - gs0 + 1;
    const int ny = ge1 - gs1 + 1;
    const int nz = ge2 - gs2 + 1;
    const FLOAT cw0 = (right[0] - left[0]) / FLOAT(nx);
    const FLOAT cw1 = (right[1] - left[1]) / FLOAT(ny);
    const FLOAT cw2 = (right[2] - left[2]) / FLOAT(nz);
    const FLOAT cle0 = left[0] - FLOAT(gs0) * cw0;
    const FLOAT cle1 = left[1] - FLOAT(gs1) * cw1;
    const FLOAT cle2 = left[2] - FLOAT(gs2) * cw2;
    const int size = dims[0] * dims[1] * dims[2];

    // Cache expansion factor a_full at t + 0.5*dt across grids sharing (Time, dtFixed).
    const FLOAT gtime = g->ReturnTime();
    const Real gdt = g->ReturnTimeStep();
    if (!have_exp || gtime != exp_time || gdt != exp_dt) {
      FLOAT dadt = 0.0;
      a_full = 1.0;
      if (ComovingCoordinates) {
        if (CosmologyComputeExpansionFactor(gtime + 0.5 * gdt, &a_full, &dadt) == FAIL) {
          ENZO_FAIL("EnzoComputeLevelGravityAccelBatch: CosmologyComputeExpansionFactor failed.");
        }
      }
      exp_time = gtime;
      exp_dt = gdt;
      have_exp = true;
    }

    if (npart > 0 || nbary > 0) {
      // Ensure accel slab on device, bind kPotential/kAccel residency, and record GMF offsets.
      g->EnsureAccelSlab(size, false);
      g->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
      g->RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kWriteOverwrite);
      const Real *d_pot = g->GetDevicePotentialField();
      Real *d_acc = g->GetDeviceAccelSlab();
      const std::size_t astride = static_cast<std::size_t>(g->GetAccelFieldStride());
      const FLOAT gmf_cs = g->ReturnGravitatingMassFieldCellSize();

      GravPotAccelGridDesc pd{};
      pd.d_pot = d_pot;
      pd.d_acc = d_acc;
      pd.astride = astride;
      pd.ddim0 = dims[0];
      pd.ddim1 = dims[1];
      pd.ddim2 = dims[2];
      pd.sdim0 = g->ReturnGravitatingMassFieldDimension(0);
      pd.sdim1 = g->ReturnGravitatingMassFieldDimension(1);
      pd.st0 = enzo::nint((cle0 - g->ReturnGravitatingMassFieldLeftEdge(0)) / cw0);
      pd.st1 = enzo::nint((cle1 - g->ReturnGravitatingMassFieldLeftEdge(1)) / cw1);
      pd.st2 = enzo::nint((cle2 - g->ReturnGravitatingMassFieldLeftEdge(2)) / cw2);
      pd.dx = static_cast<Real>(a_full * gmf_cs);
      pd.dy = pd.dx;
      pd.dz = pd.dx;

      h_pot_grids.push_back(pd);
      enzo::batch::append_tile_offset(h_pot_toffs, static_cast<std::int64_t>(size), 256);
      if (npart > 0) {
        any_particles = true;
      }
    }

#ifdef TRANSFER
    if (do_rpres && nbary > 0) {
      // Cache radiation-pressure field indices across uniform grids before acquiring residency.
      int rp0 = cached_rp0, rp1 = cached_rp1, rp2 = cached_rp2;
      if (rp0 < 0 || rp0 >= nbary || g->getField(rp0) != RadPressure0) {
        if (g->IdentifyRadiationPressureFields(rp0, rp1, rp2) == FAIL) {
          ENZO_FAIL("EnzoComputeLevelGravityAccelBatch: IdentifyRadiationPressureFields failed.");
        }
        cached_rp0 = rp0;
        cached_rp1 = rp1;
        cached_rp2 = rp2;
      }
      g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      g->RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kReadWrite);
      // Record active interior bounds and SoA slab strides for batched radiation pressure.
      GravRadPresGridDesc rpd{};
      rpd.d_acc = g->GetDeviceAccelSlab();
      rpd.d_baryon = g->GetDeviceBaryonSlab();
      rpd.astride = static_cast<std::size_t>(g->GetAccelFieldStride());
      rpd.bstride = static_cast<std::size_t>(g->GetBaryonFieldStride());
      rpd.dim0 = dims[0];
      rpd.dim1 = dims[1];
      rpd.gs0 = gs0;
      rpd.gs1 = gs1;
      rpd.gs2 = gs2;
      rpd.nx = nx;
      rpd.ny = ny;
      rpd.nz = nz;
      rpd.rp0 = rp0;
      rpd.rp1 = rp1;
      rpd.rp2 = rp2;
      const int nact = nx * ny * nz;
      if (rpd.d_acc != nullptr && rpd.d_baryon != nullptr && nact > 0) {
        h_rp_grids.push_back(rpd);
        enzo::batch::append_tile_offset(h_rp_toffs, static_cast<std::int64_t>(nact), 256);
      }
    }
#endif
  }

  const bool has_pot = (!h_pot_grids.empty() && h_pot_toffs.back() > 0);
  const bool has_rp = (!h_rp_grids.empty() && h_rp_toffs.back() > 0);
  if (!has_pot && !any_particles && !has_rp)
    return true;

  // Step 3: Pack Potential and RadPressure descriptors and tile offsets into one upload.
  enzo::staging::StagingPack pack;
  const auto s_pg = pack.reserve(h_pot_grids);
  const auto s_pt = pack.reserve(h_pot_toffs);
  const auto s_rg = pack.reserve(h_rp_grids);
  const auto s_rt = pack.reserve(h_rp_toffs);
  pack.allocate();
  pack.copy_in(s_pg, h_pot_grids);
  pack.copy_in(s_pt, h_pot_toffs);
  pack.copy_in(s_rg, h_rp_grids);
  pack.copy_in(s_rt, h_rp_toffs);
  pack.upload(0, enzo::target::FieldGroupIndex::kCount);

  const auto *d_pg = pack.device_ptr(s_pg);
  const auto *d_pt = pack.device_ptr(s_pt);
  const auto *d_rg = pack.device_ptr(s_rg);
  const auto *d_rt = pack.device_ptr(s_rt);

  // Step 4: Kernel 1 - Batched ComputeAccelerationField (Potential -> AccelerationField).
  if (has_pot) {
    enzo::batch::for_each_tile_offsets_batch<256>(
        d_pt, h_pot_grids.size(), h_pot_toffs.back(),
        [d_pg](std::int32_t grid_idx, std::int32_t idx_i32) noexcept {
          const GravPotAccelGridDesc pd = d_pg[grid_idx];
          const int idx = static_cast<int>(idx_i32);
          const int size = pd.ddim0 * pd.ddim1 * pd.ddim2;
          if (idx < size) {
            int i = 0, j = 0, k = 0;
            enzo::geo::unflatten_3d_plane(idx, pd.ddim0, pd.ddim0 * pd.ddim1, i, j, k);
            const std::size_t sy = static_cast<std::size_t>(pd.sdim0);
            const std::size_t sz = sy * static_cast<std::size_t>(pd.sdim1);
            const std::size_t sidx =
                enzo::geo::grid_offset_3d(i + pd.st0, j + pd.st1, k + pd.st2, pd.sdim0, pd.sdim1);
            enzo::accel::compute_potential_gradient_cell(pd.d_pot, pd.d_acc, sidx,
                                                         static_cast<std::size_t>(idx), pd.astride,
                                                         sy, sz, pd.dx, pd.dy, pd.dz);
          }
        });
  }

  // Step 4b: Kernel 2 - Direct rank-slice CIC particle acceleration gather onto RankParticleStore.
  if (any_particles) {
    if (!enzo::particles::InterpolateRankParticleAccelerationsLevel(Grids, NumberOfGrids, level,
                                                                    DIFFERENCE_TYPE_NORMAL)) {
      return false;
    }
  }

  // Step 4c: Kernel 3 - Batched AddRadiationPressureAcceleration on active interior cells.
  if (has_rp) {
    enzo::batch::for_each_tile_offsets_batch<256>(
        d_rt, h_rp_grids.size(), h_rp_toffs.back(),
        [d_rg](std::int32_t grid_idx, std::int32_t c_i32) noexcept {
          const GravRadPresGridDesc rpd = d_rg[grid_idx];
          const int c = static_cast<int>(c_i32);
          const int nact = rpd.nx * rpd.ny * rpd.nz;
          if (c < nact) {
            int ii = 0, jj = 0, kk = 0;
            enzo::geo::unflatten_3d_plane(c, rpd.nx, rpd.nx * rpd.ny, ii, jj, kk);
            const std::size_t idx = enzo::geo::grid_offset_3d(ii + rpd.gs0, jj + rpd.gs1,
                                                              kk + rpd.gs2, rpd.dim0, rpd.dim1);
            enzo::accel::add_radiation_pressure_accel_cell(
                rpd.d_acc, rpd.d_baryon, idx, rpd.astride, rpd.bstride, rpd.rp0, rpd.rp1, rpd.rp2);
          }
        });
  }

  return true;
}
