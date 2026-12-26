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

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <math.h>
#include <cstring>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "phys_constants.h"
#include "EnzoBatchExec.h"
#include "EnzoBoxGeometry.h"
#include "EnzoCICPrimitives.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "mpi/EnzoMpi.h"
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

/* EvolveHierarchy function */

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

    const bool use_fused_cic =
        (NumberOfParticles > 0 && NumberOfActiveParticles == 0 && GridRank == 3 &&
         !ComputePotential && ProblemType != 29 && DiffType == DIFFERENCE_TYPE_NORMAL &&
         AccelerationField[0] != NULL && AccelerationField[1] != NULL &&
         AccelerationField[2] != NULL && GravitatingMassFieldCellSize > 0 &&
         ParticleVelocity[0] != NULL && ParticleVelocity[1] != NULL && ParticleVelocity[2] != NULL);

    if (use_fused_cic) {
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

ENZO_BEGIN_DECLARE_TARGET

inline Real compute_potential_gradient_axis(const Real *d_pot, std::size_t sidx, std::size_t stride,
                                            Real dx) noexcept {
#if defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  const Real f = Real(-1.0) / (dx * Real(12.0));
  return f * (-d_pot[sidx + 2 * stride] + Real(8.0) * d_pot[sidx + stride] -
              Real(8.0) * d_pot[sidx - stride] + d_pot[sidx - 2 * stride]);
#elif defined(GRAVITY_6S)
  const Real f = Real(-1.0) / (dx * Real(60.0));
  return f * (d_pot[sidx + 3 * stride] - Real(9.0) * d_pot[sidx + 2 * stride] +
              Real(45.0) * d_pot[sidx + stride] - Real(45.0) * d_pot[sidx - stride] +
              Real(9.0) * d_pot[sidx - 2 * stride] - d_pot[sidx - 3 * stride]);
#else
  const Real f = Real(-0.5) / dx;
  return f * (d_pot[sidx + stride] - d_pot[sidx - stride]);
#endif
}

inline void compute_potential_gradient_cell(const Real *d_pot, Real *d_acc, std::size_t sidx,
                                            std::size_t idx, std::size_t astride, std::size_t sy,
                                            std::size_t sz, Real dx, Real dy, Real dz) noexcept {
  d_acc[idx] = compute_potential_gradient_axis(d_pot, sidx, std::size_t(1), dx);
  d_acc[astride + idx] = compute_potential_gradient_axis(d_pot, sidx, sy, dy);
  d_acc[2 * astride + idx] = compute_potential_gradient_axis(d_pot, sidx, sz, dz);
}

inline void add_radiation_pressure_accel_cell(Real *d_acc, const Real *d_baryon, std::size_t idx,
                                              std::size_t astride, std::size_t bstride, int rp0,
                                              int rp1, int rp2) noexcept {
  d_acc[idx] += d_baryon[static_cast<std::size_t>(rp0) * bstride + idx];
  d_acc[astride + idx] += d_baryon[static_cast<std::size_t>(rp1) * bstride + idx];
  d_acc[2 * astride + idx] += d_baryon[static_cast<std::size_t>(rp2) * bstride + idx];
}

ENZO_END_DECLARE_TARGET

}  // namespace

bool EnzoComputeLevelGravityAccelBatch(grid **Grids, int NumberOfGrids, int level) {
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

  /* Validate all local grids are 3D, have no active particles, and (when any particles exist)
     satisfy RankParticleStore acceleration gather eligibility before launching Kernel 1. */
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
  int cached_rp0 = -1, cached_rp1 = -1, cached_rp2 = -1;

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
  FLOAT a_full = 1.0, a_half = 1.0;

  for (int gi = 0; gi < NumberOfGrids; ++gi) {
    grid *g = Grids[gi];
    if (g == NULL || g->ReturnProcessorNumber() != MyProcessorNumber)
      continue;

    const int npart = g->ReturnNumberOfParticles();
    const int nbary = g->ReturnNumberOfBaryonFields();
    if (npart == 0 && nbary == 0 && !do_rpres)
      continue;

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

    const FLOAT gtime = g->ReturnTime();
    const Real gdt = g->ReturnTimeStep();
    if (!have_exp || gtime != exp_time || gdt != exp_dt) {
      FLOAT dadt = 0.0;
      a_full = 1.0;
      a_half = 1.0;
      if (ComovingCoordinates) {
        if (CosmologyComputeExpansionFactor(gtime + 0.5 * gdt, &a_full, &dadt) == FAIL) {
          ENZO_FAIL("EnzoComputeLevelGravityAccelBatch: CosmologyComputeExpansionFactor failed.");
        }
        if (CosmologyComputeExpansionFactor(gtime + 0.5 * fabs(0.5 * gdt), &a_half, &dadt) ==
            FAIL) {
          ENZO_FAIL("EnzoComputeLevelGravityAccelBatch: CosmologyComputeExpansionFactor failed.");
        }
      }
      exp_time = gtime;
      exp_dt = gdt;
      have_exp = true;
    }

    if (npart > 0 || nbary > 0) {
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

  /* Pack Potential + RadPressure descriptor+tile_offset tables into ONE staging buffer. */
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

  /* Kernel 1: Batched ComputeAccelerationField (Potential -> AccelerationField) */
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
            compute_potential_gradient_cell(pd.d_pot, pd.d_acc, sidx, static_cast<std::size_t>(idx),
                                            pd.astride, sy, sz, pd.dx, pd.dy, pd.dz);
          }
        });
  }

  /* Kernel 2: Direct rank-slice CIC particle acceleration gather onto RankParticleStore */
  if (any_particles) {
    if (!enzo::particles::InterpolateRankParticleAccelerationsLevel(Grids, NumberOfGrids, level,
                                                                    DIFFERENCE_TYPE_NORMAL)) {
      return false;
    }
  }

  /* Kernel 3: Batched AddRadiationPressureAcceleration (gas AccelerationField) */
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
            add_radiation_pressure_accel_cell(rpd.d_acc, rpd.d_baryon, idx, rpd.astride,
                                              rpd.bstride, rpd.rp0, rpd.rp1, rpd.rp2);
          }
        });
  }

  return true;
}

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
namespace {

struct L0FftGridDesc {
  const Real *d_gmf;
  Real *d_pot;
  int gdim0, gdim1, gdim2;
  int gstart0, gstart1, gstart2;
  int dstart0, dstart1, dstart2;
  int act0, act1, act2;
};

inline bool is_power_of_two(int n) noexcept {
  return n > 1 && ((n & (n - 1)) == 0);
}

// Pure OpenMP-target 1D out-of-place Stockham radix-2 FFT along one axis of a 3D complex
// volume [n2][n1][n0] (interleaved re/im). Zero external FFT library dependencies, works
// across all GPU vendors/architectures (sm_70..sm_100, AMD, Intel).
void stockham_fft_axis_device(Real *&d_in, Real *&d_out, int n0, int n1, int n2, int axis,
                              Real sign_val, int dev) {
  const int axis_n = (axis == 0) ? n0 : ((axis == 1) ? n1 : n2);
  const std::size_t n_tot =
      static_cast<std::size_t>(n0) * static_cast<std::size_t>(n1) * static_cast<std::size_t>(n2);
  const std::size_t n_bf = n_tot >> 1;
  const int half_n = axis_n >> 1;
  const std::size_t stride_axis =
      (axis == 0) ? std::size_t(1)
                  : ((axis == 1) ? static_cast<std::size_t>(n0)
                                 : static_cast<std::size_t>(n0) * static_cast<std::size_t>(n1));
  const int n_other0 = (axis == 0) ? n1 : n0;
  const std::size_t stride_o0 =
      (axis == 0) ? static_cast<std::size_t>(n0) : std::size_t(1);
  const std::size_t stride_o1 =
      (axis == 2) ? static_cast<std::size_t>(n0)
                  : static_cast<std::size_t>(n0) * static_cast<std::size_t>(n1);
  auto log2_pow2 = [](int v) noexcept -> int {
    int s = 0;
    while ((1 << s) < v) {
      ++s;
    }
    return s;
  };
  const int sh_bf = log2_pow2(half_n);
  const std::size_t mask_bf = static_cast<std::size_t>(half_n - 1);
  const int sh_o0 = log2_pow2(n_other0);
  const std::size_t mask_o0 = static_cast<std::size_t>(n_other0 - 1);
  const Real pi_val = static_cast<Real>(pi);

  // Fast single-launch team-shared 1D radix-2 FFT for power-of-2 axis_n <= 512 (e.g., 256):
  // executes all log2(axis_n) butterfly stages inside 4 KiB team-private shared memory
  // (1 HBM2 pass instead of log2(N) passes, cutting 48 launches -> 6 launches!).
  if (axis_n >= 2 && axis_n <= 512 && (axis_n & (axis_n - 1)) == 0) {
    const int log2_n = log2_pow2(axis_n);
    const std::size_t n_lines = n_tot / static_cast<std::size_t>(axis_n);
    Real *data = d_in;
#pragma omp target teams distribute num_teams(n_lines) thread_limit(half_n) device(dev) \
    is_device_ptr(data) firstprivate(n_lines, axis_n, half_n, log2_n, sh_o0, mask_o0,   \
                                     stride_axis, stride_o0, stride_o1, sign_val, pi_val)
    for (std::size_t line_id = 0; line_id < n_lines; ++line_id) {
      Real s_re[512];
      Real s_im[512];
      const std::size_t o1 = line_id >> sh_o0;
      const std::size_t o0 = line_id & mask_o0;
      const std::size_t base = o1 * stride_o1 + o0 * stride_o0;
#pragma omp parallel num_threads(half_n)
      {
        const int b = omp_get_thread_num();
        auto bit_rev = [log2_n](int x) noexcept -> int {
          int r = 0;
          for (int k = 0; k < log2_n; ++k) {
            r = (r << 1) | ((x >> k) & 1);
          }
          return r;
        };
        const std::size_t in0 = base + static_cast<std::size_t>(b) * stride_axis;
        const std::size_t in1 = base + static_cast<std::size_t>(b + half_n) * stride_axis;
        const int r0 = bit_rev(b);
        const int r1 = bit_rev(b + half_n);
        s_re[r0] = data[2u * in0];
        s_im[r0] = data[2u * in0 + 1u];
        s_re[r1] = data[2u * in1];
        s_im[r1] = data[2u * in1 + 1u];
#pragma omp barrier

        for (int m = 1; m < axis_n; m <<= 1) {
          const int q = b & (m - 1);
          const int i0 = ((b - q) << 1) + q;
          const int i1 = i0 + m;
          const Real theta = static_cast<Real>(q) * (sign_val * pi_val / static_cast<Real>(m));
          const Real wr = std::cos(theta);
          const Real wi = std::sin(theta);
          const Real ur = s_re[i0];
          const Real ui = s_im[i0];
          const Real vr = s_re[i1];
          const Real vi = s_im[i1];
          const Real tr = wr * vr - wi * vi;
          const Real ti = wr * vi + wi * vr;
          s_re[i0] = ur + tr;
          s_im[i0] = ui + ti;
          s_re[i1] = ur - tr;
          s_im[i1] = ui - ti;
#pragma omp barrier
        }

        data[2u * in0] = s_re[b];
        data[2u * in0 + 1u] = s_im[b];
        data[2u * in1] = s_re[b + half_n];
        data[2u * in1 + 1u] = s_im[b + half_n];
      }
    }
    return;
  }

  for (int m = 1; m < axis_n; m <<= 1) {
    const Real ang_step = sign_val * pi_val / static_cast<Real>(m);
    const Real *src = d_in;
    Real *dst = d_out;
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(src, dst)                                                    \
    firstprivate(n_bf, sh_bf, mask_bf, sh_o0, mask_o0, half_n, m, ang_step, stride_axis, \
                     stride_o0, stride_o1)
    for (std::size_t idx = 0; idx < n_bf; ++idx) {
      const std::size_t line_id = idx >> sh_bf;
      const int b = static_cast<int>(idx & mask_bf);
      const std::size_t o1 = line_id >> sh_o0;
      const std::size_t o0 = line_id & mask_o0;
      const std::size_t base = o1 * stride_o1 + o0 * stride_o0;

      const int q = b & (m - 1);
      const int k = b - q;  // k_sub * m
      const std::size_t in0 = base + static_cast<std::size_t>(b) * stride_axis;
      const std::size_t in1 = base + static_cast<std::size_t>(b + half_n) * stride_axis;
      const std::size_t out0 = base + static_cast<std::size_t>(2 * k + q) * stride_axis;
      const std::size_t out1 = base + static_cast<std::size_t>(2 * k + q + m) * stride_axis;

      const Real theta = static_cast<Real>(q) * ang_step;
      const Real wr = std::cos(theta);
      const Real wi = std::sin(theta);

      const Real ur = src[2u * in0];
      const Real ui = src[2u * in0 + 1u];
      const Real vr = src[2u * in1];
      const Real vi = src[2u * in1 + 1u];

      const Real tr = vr * wr - vi * wi;
      const Real ti = vr * wi + vi * wr;

      dst[2u * out0] = ur + tr;
      dst[2u * out0 + 1u] = ui + ti;
      dst[2u * out1] = ur - tr;
      dst[2u * out1 + 1u] = ui - ti;
    }
    Real *tmp = d_in;
    d_in = d_out;
    d_out = tmp;
  }
}

}  // namespace
#endif

bool EnzoComputePotentialLevelZeroGpuFFT([[maybe_unused]] TopGridData *MetaData,
                                         [[maybe_unused]] HierarchyEntry *Grids[],
                                         [[maybe_unused]] int NumberOfGrids,
                                         [[maybe_unused]] Real coef) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (!enzo::target::gpu_active() || enzo::target::unified_memory_compiled() ||
      MetaData == nullptr || Grids == nullptr || NumberOfGrids <= 0 ||
      MetaData->TopGridRank != 3 || MetaData->GravityBoundary != TopGridPeriodic) {
    return false;
  }
#ifndef USE_MPI
  if (NumberOfProcessors != 1) {
    return false;
  }
#endif

  grid *g0 = nullptr;
  for (int gi = 0; gi < NumberOfGrids; ++gi) {
    if (Grids[gi] != nullptr && Grids[gi]->GridData != nullptr &&
        Grids[gi]->GridData->ReturnGravitatingMassFieldCellSize() > FLOAT(0.0)) {
      g0 = Grids[gi]->GridData;
      break;
    }
  }
  if (g0 == nullptr) {
    return false;
  }
  const FLOAT cs = g0->ReturnGravitatingMassFieldCellSize();
  const Real dom_size0 = static_cast<Real>(DomainRightEdge[0] - DomainLeftEdge[0]);
  const Real dom_size1 = static_cast<Real>(DomainRightEdge[1] - DomainLeftEdge[1]);
  const Real dom_size2 = static_cast<Real>(DomainRightEdge[2] - DomainLeftEdge[2]);
  const int n0 = enzo::nint((DomainRightEdge[0] - DomainLeftEdge[0]) / cs);
  const int n1 = enzo::nint((DomainRightEdge[1] - DomainLeftEdge[1]) / cs);
  const int n2 = enzo::nint((DomainRightEdge[2] - DomainLeftEdge[2]) / cs);
  if (!is_power_of_two(n0) || !is_power_of_two(n1) || !is_power_of_two(n2)) {
    return false;
  }

  const std::size_t n_tot =
      static_cast<std::size_t>(n0) * static_cast<std::size_t>(n1) * static_cast<std::size_t>(n2);
  const std::size_t cplx_bytes = n_tot * 2u * sizeof(Real);
  constexpr std::size_t kMultiRankMaxCplxBytes = 256ull * 1024ull * 1024ull;
  if (NumberOfProcessors > 1 && cplx_bytes > kMultiRankMaxCplxBytes) {
    return false;
  }

  std::vector<L0FftGridDesc> h_descs;
  std::vector<enzo::batch::BatchTile> h_gather_tiles;
  std::vector<enzo::batch::BatchTile> h_scatter_tiles;
  h_descs.reserve(static_cast<std::size_t>(NumberOfGrids));

  struct L0RemoteBoxDesc {
    int dstart0 = 0;
    int dstart1 = 0;
    int dstart2 = 0;
    int act0 = 0;
    int act1 = 0;
    int act2 = 0;
    std::size_t buf_off = 0;
  };
  std::vector<L0RemoteBoxDesc> h_local_pack_boxes;
  std::vector<L0RemoteBoxDesc> h_remote_scatter_boxes;
  std::vector<int> rank_counts(static_cast<std::size_t>(std::max(1, NumberOfProcessors)), 0);
  std::vector<std::vector<L0RemoteBoxDesc>> boxes_by_rank(
      static_cast<std::size_t>(std::max(1, NumberOfProcessors)));

  for (int gi = 0; gi < NumberOfGrids; ++gi) {
    grid *g = Grids[gi]->GridData;
    if (g == nullptr || g->GetGridRank() != 3) {
      return false;
    }
    int rank = 0;
    int dims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT left[MAX_DIMENSION] = {0, 0, 0};
    FLOAT right[MAX_DIMENSION] = {0, 0, 0};
    g->ReturnGridInfo(&rank, dims, left, right);
    const int dstart0 = enzo::nint((left[0] - DomainLeftEdge[0]) / cs);
    const int dstart1 = enzo::nint((left[1] - DomainLeftEdge[1]) / cs);
    const int dstart2 = enzo::nint((left[2] - DomainLeftEdge[2]) / cs);
    const int act0 = g->GetGridEndIndex(0) - g->GetGridStartIndex(0) + 1;
    const int act1 = g->GetGridEndIndex(1) - g->GetGridStartIndex(1) + 1;
    const int act2 = g->GetGridEndIndex(2) - g->GetGridStartIndex(2) + 1;
    const int nact = act0 * act1 * act2;
    const int proc = g->ReturnProcessorNumber();

    if (NumberOfProcessors > 1) {
      L0RemoteBoxDesc rb{};
      rb.dstart0 = dstart0;
      rb.dstart1 = dstart1;
      rb.dstart2 = dstart2;
      rb.act0 = act0;
      rb.act1 = act1;
      rb.act2 = act2;
      rb.buf_off = static_cast<std::size_t>(rank_counts[static_cast<std::size_t>(proc)]);
      boxes_by_rank[static_cast<std::size_t>(proc)].push_back(rb);
      rank_counts[static_cast<std::size_t>(proc)] += nact;
    }

    if (proc != MyProcessorNumber) {
      continue;
    }

    const int gd0 = g->ReturnGravitatingMassFieldDimension(0);
    const int gd1 = g->ReturnGravitatingMassFieldDimension(1);
    const int gd2 = g->ReturnGravitatingMassFieldDimension(2);
    const int pot_sz = gd0 * gd1 * gd2;
    if (pot_sz <= 0) {
      return false;
    }

    g->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadOnly);
    g->EnsurePotentialSlab(pot_sz, false);
    g->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kWriteOverwrite);
    const Real *d_gmf = g->GetDeviceGravitatingMassField();
    Real *d_pot = g->GetDevicePotentialField();
    if (d_gmf == nullptr || d_pot == nullptr) {
      return false;
    }

    L0FftGridDesc d{};
    d.d_gmf = d_gmf;
    d.d_pot = d_pot;
    d.gdim0 = gd0;
    d.gdim1 = gd1;
    d.gdim2 = gd2;
    d.gstart0 = enzo::nint((left[0] - g->ReturnGravitatingMassFieldLeftEdge(0)) / cs);
    d.gstart1 = enzo::nint((left[1] - g->ReturnGravitatingMassFieldLeftEdge(1)) / cs);
    d.gstart2 = enzo::nint((left[2] - g->ReturnGravitatingMassFieldLeftEdge(2)) / cs);
    d.dstart0 = dstart0;
    d.dstart1 = dstart1;
    d.dstart2 = dstart2;
    d.act0 = act0;
    d.act1 = act1;
    d.act2 = act2;

    const int idx_g = static_cast<int>(h_descs.size());
    h_descs.push_back(d);
    enzo::batch::append_batch_tiles(h_gather_tiles, static_cast<std::int32_t>(idx_g),
                                    static_cast<std::int32_t>(nact));
    enzo::batch::append_batch_tiles(h_scatter_tiles, static_cast<std::int32_t>(idx_g),
                                    static_cast<std::int32_t>(pot_sz));
  }

  Real *d_buf_a = static_cast<Real *>(enzo::device_pool::alloc_device_slab(cplx_bytes));
  Real *d_buf_b = static_cast<Real *>(enzo::device_pool::alloc_device_slab(cplx_bytes));

  enzo::staging::StagingPack pack;
  const auto s_desc = pack.reserve(h_descs);
  const auto s_gt = pack.reserve(h_gather_tiles);
  const auto s_st = pack.reserve(h_scatter_tiles);
  pack.allocate();
  pack.copy_in(s_desc, h_descs);
  pack.copy_in(s_gt, h_gather_tiles);
  pack.copy_in(s_st, h_scatter_tiles);
  pack.upload(0, enzo::target::FieldGroupIndex::kCount);

  const auto *d_desc = pack.device_ptr(s_desc);
  const auto *d_gt = pack.device_ptr(s_gt);
  const auto *d_st = pack.device_ptr(s_st);

  /* 1) Gather local L0 GravitatingMassField interiors into contiguous complex buffer d_buf_a. */
  if (!h_gather_tiles.empty()) {
    enzo::batch::for_each_tiled_batch<256>(
        d_gt, h_gather_tiles.size(),
        [d_desc, d_buf_a, n0, n1](std::int32_t gi, std::int32_t c_i32) noexcept {
          const L0FftGridDesc g = d_desc[gi];
          const int c = static_cast<int>(c_i32);
          const int nact = g.act0 * g.act1 * g.act2;
          if (c < nact) {
            int i = 0, j = 0, k = 0;
            enzo::geo::unflatten_3d_plane(c, g.act0, g.act0 * g.act1, i, j, k);
            const std::size_t sidx = enzo::geo::grid_offset_3d(
                i + g.gstart0, j + g.gstart1, k + g.gstart2, g.gdim0, g.gdim1);
            const std::size_t didx =
                enzo::geo::grid_offset_3d(i + g.dstart0, j + g.dstart1, k + g.dstart2, n0, n1);
            d_buf_a[2u * didx] = g.d_gmf[sidx];
            d_buf_a[2u * didx + 1u] = Real(0.0);
          }
        });
  }

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    const int my_count = rank_counts[static_cast<std::size_t>(MyProcessorNumber)];
    std::vector<int> displs(static_cast<std::size_t>(NumberOfProcessors), 0);
    std::size_t tot_all = 0;
    for (int r = 0; r < NumberOfProcessors; ++r) {
      displs[static_cast<std::size_t>(r)] = static_cast<int>(tot_all);
      tot_all += static_cast<std::size_t>(rank_counts[static_cast<std::size_t>(r)]);
    }

    enzo::mpi::SendRecvSlabPair<Real> send_slab(static_cast<std::size_t>(my_count), /*on_dev=*/true);
    if (my_count > 0) {
      h_local_pack_boxes = boxes_by_rank[static_cast<std::size_t>(MyProcessorNumber)];
      enzo::staging::StagingPack lpack;
      const auto s_lb = lpack.reserve(h_local_pack_boxes);
      lpack.allocate();
      lpack.copy_in(s_lb, h_local_pack_boxes);
      lpack.upload(0, enzo::target::FieldGroupIndex::kCount);
      const auto *d_lb = lpack.device_ptr(s_lb);
      Real *d_send = send_slab.device_ptr();
      enzo::batch::for_each_tiled_batch<256>(
          d_gt, h_gather_tiles.size(),
          [d_desc, d_lb, d_send](std::int32_t gi, std::int32_t c_i32) noexcept {
            const L0FftGridDesc g = d_desc[gi];
            const int c = static_cast<int>(c_i32);
            const int nact = g.act0 * g.act1 * g.act2;
            if (c < nact) {
              int i = 0, j = 0, k = 0;
              enzo::geo::unflatten_3d_plane(c, g.act0, g.act0 * g.act1, i, j, k);
              const std::size_t sidx = enzo::geo::grid_offset_3d(
                  i + g.gstart0, j + g.gstart1, k + g.gstart2, g.gdim0, g.gdim1);
              d_send[d_lb[gi].buf_off + static_cast<std::size_t>(c)] = g.d_gmf[sidx];
            }
          });
      send_slab.sync_d2h(0, enzo::target::FieldGroupIndex::kGravMass);
    }

    Real *h_all = static_cast<Real *>(enzo::device_pool::alloc_host_slab(tot_all * sizeof(Real)));
    MPI_Allgatherv(send_slab.mpi_ptr(), my_count, enzo::mpi_type<Real>(), h_all, rank_counts.data(),
                   displs.data(), enzo::mpi_type<Real>(), MPI_COMM_WORLD);

    /* Upload ONLY remote ranks' contiguous slices (local grids are already in d_buf_a). */
    const std::size_t remote_elems = tot_all - static_cast<std::size_t>(my_count);
    if (remote_elems > 0) {
      Real *d_rem =
          static_cast<Real *>(enzo::device_pool::alloc_device_slab(remote_elems * sizeof(Real)));
      std::size_t rem_off = 0;
      std::vector<enzo::batch::BatchTile> h_rem_tiles;
      for (int r = 0; r < NumberOfProcessors; ++r) {
        if (r == MyProcessorNumber || rank_counts[static_cast<std::size_t>(r)] <= 0) {
          continue;
        }
        const std::size_t r_cnt = static_cast<std::size_t>(rank_counts[static_cast<std::size_t>(r)]);
        enzo::device_pool::memcpy_h2d(d_rem + rem_off, h_all + displs[static_cast<std::size_t>(r)],
                                      r_cnt * sizeof(Real), 0,
                                      enzo::target::FieldGroupIndex::kGravMass);
        for (L0RemoteBoxDesc rb : boxes_by_rank[static_cast<std::size_t>(r)]) {
          rb.buf_off += rem_off;
          const int idx_r = static_cast<int>(h_remote_scatter_boxes.size());
          h_remote_scatter_boxes.push_back(rb);
          enzo::batch::append_batch_tiles(h_rem_tiles, static_cast<std::int32_t>(idx_r),
                                          static_cast<std::int32_t>(rb.act0 * rb.act1 * rb.act2));
        }
        rem_off += r_cnt;
      }

      if (!h_rem_tiles.empty()) {
        enzo::staging::StagingPack rpack;
        const auto s_rb = rpack.reserve(h_remote_scatter_boxes);
        const auto s_rt = rpack.reserve(h_rem_tiles);
        rpack.allocate();
        rpack.copy_in(s_rb, h_remote_scatter_boxes);
        rpack.copy_in(s_rt, h_rem_tiles);
        rpack.upload(0, enzo::target::FieldGroupIndex::kCount);
        const auto *d_rb = rpack.device_ptr(s_rb);
        const auto *d_rt = rpack.device_ptr(s_rt);
        enzo::batch::for_each_tiled_batch<256>(
            d_rt, h_rem_tiles.size(),
            [d_rb, d_rem, d_buf_a, n0, n1](std::int32_t bi, std::int32_t c_i32) noexcept {
              const L0RemoteBoxDesc rb = d_rb[bi];
              const int c = static_cast<int>(c_i32);
              const int nact = rb.act0 * rb.act1 * rb.act2;
              if (c < nact) {
                int i = 0, j = 0, k = 0;
                enzo::geo::unflatten_3d_plane(c, rb.act0, rb.act0 * rb.act1, i, j, k);
                const std::size_t didx = enzo::geo::grid_offset_3d(
                    i + rb.dstart0, j + rb.dstart1, k + rb.dstart2, n0, n1);
                d_buf_a[2u * didx] = d_rem[rb.buf_off + static_cast<std::size_t>(c)];
                d_buf_a[2u * didx + 1u] = Real(0.0);
              }
            });
      }
      enzo::device_pool::free_device_slab(d_rem, remote_elems * sizeof(Real));
    }
    enzo::device_pool::free_host_slab(h_all, tot_all * sizeof(Real));
  }
#endif  // USE_MPI

  /* 2) Forward 3D Stockham FFT (X -> Y -> Z). */
  const int dev = enzo::target::target_device();
  Real *d_cur = d_buf_a;
  Real *d_tmp = d_buf_b;
  stockham_fft_axis_device(d_cur, d_tmp, n0, n1, n2, 0, Real(-1.0), dev);
  stockham_fft_axis_device(d_cur, d_tmp, n0, n1, n2, 1, Real(-1.0), dev);
  stockham_fft_axis_device(d_cur, d_tmp, n0, n1, n2, 2, Real(-1.0), dev);

  /* 3) Multiply by periodic Green's function combined with 1/(n0*n1*n2) normalization. */
  const Real twopi = Real(2.0) * static_cast<Real>(pi);
  const Real kfac0 = twopi / dom_size0;
  const Real kfac1 = twopi / dom_size1;
  const Real kfac2 = twopi / dom_size2;
  const Real norm_coef = coef / static_cast<Real>(n_tot);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_cur) firstprivate(n_tot, n0, n1, n2, kfac0, kfac1, kfac2, norm_coef)
  for (std::size_t idx = 0; idx < n_tot; ++idx) {
    const std::size_t plane = static_cast<std::size_t>(n0) * static_cast<std::size_t>(n1);
    const int k_raw = static_cast<int>(idx / plane);
    const std::size_t rem = idx - static_cast<std::size_t>(k_raw) * plane;
    const int j_raw = static_cast<int>(rem / static_cast<std::size_t>(n0));
    const int i_raw =
        static_cast<int>(rem - static_cast<std::size_t>(j_raw) * static_cast<std::size_t>(n0));
    const int ii = (i_raw > n0 / 2) ? (i_raw - n0) : i_raw;
    const int jj = (j_raw > n1 / 2) ? (j_raw - n1) : j_raw;
    const int kk = (k_raw > n2 / 2) ? (k_raw - n2) : k_raw;
    const Real kx = static_cast<Real>(ii) * kfac0;
    const Real ky = static_cast<Real>(jj) * kfac1;
    const Real kz = static_cast<Real>(kk) * kfac2;
    const Real ksqr = kx * kx + ky * ky + kz * kz;
    const Real mult = (ksqr == Real(0.0)) ? Real(0.0) : (-norm_coef / ksqr);
    d_cur[2u * idx] *= mult;
    d_cur[2u * idx + 1u] *= mult;
  }

  /* 4) Inverse 3D Stockham FFT (X -> Y -> Z). */
  stockham_fft_axis_device(d_cur, d_tmp, n0, n1, n2, 0, Real(1.0), dev);
  stockham_fft_axis_device(d_cur, d_tmp, n0, n1, n2, 1, Real(1.0), dev);
  stockham_fft_axis_device(d_cur, d_tmp, n0, n1, n2, 2, Real(1.0), dev);

  /* 5) Scatter real part of periodic potential (interior + periodic ghost zones) directly
        into each L0 grid's device PotentialField slab (0 B D2H/H2D). */
  enzo::batch::for_each_tiled_batch<256>(
      d_st, h_scatter_tiles.size(),
      [d_desc, d_cur, n0, n1, n2](std::int32_t gi, std::int32_t c_i32) noexcept {
        const L0FftGridDesc g = d_desc[gi];
        const int c = static_cast<int>(c_i32);
        const int psz = g.gdim0 * g.gdim1 * g.gdim2;
        if (c < psz) {
          int i = 0, j = 0, k = 0;
          enzo::geo::unflatten_3d_plane(c, g.gdim0, g.gdim0 * g.gdim1, i, j, k);
          int gx = (g.dstart0 + i - g.gstart0) % n0;
          if (gx < 0)
            gx += n0;
          int gy = (g.dstart1 + j - g.gstart1) % n1;
          if (gy < 0)
            gy += n1;
          int gz = (g.dstart2 + k - g.gstart2) % n2;
          if (gz < 0)
            gz += n2;
          const std::size_t sidx = enzo::geo::grid_offset_3d(gx, gy, gz, n0, n1);
          g.d_pot[c] = d_cur[2u * sidx];
        }
      });

  enzo::device_pool::free_device_slab(d_buf_b, cplx_bytes);
  enzo::device_pool::free_device_slab(d_buf_a, cplx_bytes);
  return true;
#else
  return false;
#endif
}
