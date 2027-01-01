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
#include "graph/HfLevelCacheSnapshots.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/SbcGraphRuntime.h"
#endif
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

    // Fused drift-plus-CIC path applies to 3D non-Zeus grids with regular particles only
    // (including optional gravitational potential interpolation when ComputePotential != 0).
    const bool want_pot = (ComputePotential != 0);
    const bool has_pot =
        !want_pot || ((PotentialField != NULL || this->GetDevicePotentialField() != nullptr) &&
                      GravitatingMassFieldDimension[0] > 0 &&
                      GravitatingMassFieldDimension[1] > 0 &&
                      GravitatingMassFieldDimension[2] > 0);
    const bool use_fused_cic =
        (NumberOfParticles > 0 && NumberOfActiveParticles == 0 && GridRank == 3 && has_pot &&
         ProblemType != 29 && DiffType == DIFFERENCE_TYPE_NORMAL &&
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
      this->AllocateParticleAccelSlab(NumberOfParticles, want_pot, false);

      const FLOAT le0 = CellLeftEdge[0][0];
      const FLOAT le1 = CellLeftEdge[1][0];
      const FLOAT le2 = CellLeftEdge[2][0];
      const FLOAT fact = FLOAT(1.0) / GravitatingMassFieldCellSize;
      const int dim0 = GridDimension[0];
      const int dim1 = GridDimension[1];
      const int dim2 = GridDimension[2];
      const FLOAT ple0 = want_pot ? GravitatingMassFieldLeftEdge[0] : FLOAT(0.0);
      const FLOAT ple1 = want_pot ? GravitatingMassFieldLeftEdge[1] : FLOAT(0.0);
      const FLOAT ple2 = want_pot ? GravitatingMassFieldLeftEdge[2] : FLOAT(0.0);
      const int pdim0 = want_pot ? GravitatingMassFieldDimension[0] : 1;
      const int pdim1 = want_pot ? GravitatingMassFieldDimension[1] : 1;
      const int pdim2 = want_pot ? GravitatingMassFieldDimension[2] : 1;

      if (enzo::target::gpu_active()) {
        // GPU fused CIC gather: acquire read-only field/particle slabs and overwrite ParticleAccel.
        this->RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
        if (want_pot) {
          this->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
        }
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
        const Real *pot_f = want_pot ? this->GetDevicePotentialField() : nullptr;
        Real *pax = this->GetDeviceParticleAcceleration(0);
        Real *pay = this->GetDeviceParticleAcceleration(1);
        Real *paz = this->GetDeviceParticleAcceleration(2);
        Real *ppot = want_pot ? this->GetDeviceParticleAcceleration(3) : nullptr;
        enzo::exec::ExecPolicy pol;
        pol.allow_gpu = true;
        enzo::exec::parallel_for_1d(NumberOfParticles, pol, [=](int p) {
          enzo::cic::gather_cic_3d_vec3(px[p], py[p], pz[p], vx[p], vy[p], vz[p], half_coef, le0,
                                        le1, le2, fact, dim0, dim1, dim2, ax_f, ay_f, az_f, pax[p],
                                        pay[p], paz[p]);
          if (want_pot && pot_f != nullptr && ppot != nullptr) {
            ppot[p] = enzo::cic::gather_cic_3d_scalar(px[p], py[p], pz[p], vx[p], vy[p], vz[p],
                                                      half_coef, ple0, ple1, ple2, fact, pdim0,
                                                      pdim1, pdim2, pot_f);
          }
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
        const Real *pot_f = want_pot ? PotentialField : nullptr;
        Real *pax = ParticleAcceleration[0];
        Real *pay = ParticleAcceleration[1];
        Real *paz = ParticleAcceleration[2];
        Real *ppot = want_pot ? ParticleAcceleration[3] : nullptr;

        [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
#ifdef _OPENMP
#pragma omp parallel for if (inner_nt > 1 && NumberOfParticles >= 2048) schedule(static)
#endif
        for (int p = 0; p < NumberOfParticles; p++) {
          enzo::cic::gather_cic_3d_vec3(px[p], py[p], pz[p], vx[p], vy[p], vz[p], half_coef, le0,
                                        le1, le2, fact, dim0, dim1, dim2, ax_f, ay_f, az_f, pax[p],
                                        pay[p], paz[p]);
          if (want_pot && pot_f != nullptr && ppot != nullptr) {
            ppot[p] = enzo::cic::gather_cic_3d_scalar(px[p], py[p], pz[p], vx[p], vy[p], vz[p],
                                                      half_coef, ple0, ple1, ple2, fact, pdim0,
                                                      pdim1, pdim2, pot_f);
          }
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

using enzo::accel::GravPotAccelGridDesc;
using enzo::accel::GravRadPresGridDesc;

struct GravAccelLevelCache {
  bool valid = false;
  bool in_use = false;
  int dev = -1;
  int level = -1;
  int num_grids = 0;
  bool do_rpres = false;
  std::uint64_t cache_gen = 0;
  const grid *first_grid = nullptr;
  std::uint64_t first_grid_id = 0;
  std::uint64_t last_use = 0;
  void *d_slab = nullptr;
  std::size_t slab_bytes = 0;
  const GravPotAccelGridDesc *d_pg = nullptr;
  const std::int32_t *d_pt = nullptr;
  std::size_t n_pg = 0;
  std::int32_t pt_tiles = 0;
  const GravRadPresGridDesc *d_rg = nullptr;
  const std::int32_t *d_rt = nullptr;
  std::size_t n_rg = 0;
  std::int32_t rt_tiles = 0;
  std::vector<grid *> grids;
  std::vector<std::uint64_t> grid_ids;
  std::vector<int> gmf_dims;
  std::vector<FLOAT> gmf_le;
  std::vector<FLOAT> gmf_dx;
  std::vector<const Real *> d_pots;
  std::vector<const Real *> d_accs;
  std::vector<const Real *> d_bars;
};
constexpr int kGravAccelCacheSlots = 32;
static GravAccelLevelCache s_grav_cache[kGravAccelCacheSlots];
static std::uint64_t s_grav_lru = 0;
static bool s_grav_evictor_registered = false;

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
  if (level > MaximumGravityRefinementLevel || HydroMethod == Zeus_Hydro || ProblemType == 29) {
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

  // Single-source GPU launchers for Kernel 1 (potential gradient) and Kernel 3 (radiation pressure)
  // supporting both freshly-staged descriptors and persistent VRAM epoch cache hits via a_scale.
  auto launch_grav_accel_kernels =
      [&](const GravPotAccelGridDesc *d_pg, const std::int32_t *d_pt, std::size_t n_pg,
          std::int32_t pt_tiles, Real a_scale, bool run_parts, const GravRadPresGridDesc *d_rg,
          const std::int32_t *d_rt, std::size_t n_rg, std::int32_t rt_tiles) -> bool {
    bool pending_graph_stream = false;
    const bool has_rp = (n_rg > 0 && rt_tiles > 0);
    if (n_pg > 0 && pt_tiles > 0) {
      bool launched = false;
#if defined(ENZO_GPU_GRAPHS)
      const bool chain_after_pot = (run_parts || has_rp);
      launched = enzo::sbc::runtime::try_launch_grav_pot_grad_direct(d_pg, d_pt, n_pg, pt_tiles,
                                                                     a_scale, !chain_after_pot);
      if (launched && chain_after_pot) {
        pending_graph_stream = true;
      }
#endif
      if (!launched) {
        enzo::batch::for_each_tile_offsets_batch<256>(
            d_pt, n_pg, pt_tiles,
            [d_pg, a_scale](std::int32_t grid_idx, std::int32_t idx_i32) noexcept {
              enzo::accel::grav_pot_grad_item(d_pg, grid_idx, idx_i32, a_scale);
            });
      }
    }
    if (run_parts) {
      bool part_direct = false;
      const bool sync_part = !has_rp;
      if (!enzo::particles::InterpolateRankParticleAccelerationsLevel(
              Grids, NumberOfGrids, level, DIFFERENCE_TYPE_NORMAL, sync_part, &part_direct)) {
#if defined(ENZO_GPU_GRAPHS)
        if (pending_graph_stream) {
          enzo::sbc::runtime::sync_direct_stream();
        }
#endif
        return false;
      }
      if (part_direct) {
        pending_graph_stream = !sync_part;
      } else if (pending_graph_stream) {
        // Fallback or zero-particle early return: ensure pot_grad completed if not synced yet.
#if defined(ENZO_GPU_GRAPHS)
        if (!has_rp && !enzo::graph::async_pipeline_enabled()) {
          enzo::sbc::runtime::sync_direct_stream();
          pending_graph_stream = false;
        }
#endif
      }
    }
    if (has_rp) {
      bool launched = false;
#if defined(ENZO_GPU_GRAPHS)
      launched =
          enzo::sbc::runtime::try_launch_grav_rad_pres_direct(d_rg, d_rt, n_rg, rt_tiles, true);
      if (launched) {
        pending_graph_stream = false;
      } else if (pending_graph_stream) {
        enzo::sbc::runtime::sync_direct_stream();
        pending_graph_stream = false;
      }
#endif
      if (!launched) {
        enzo::batch::for_each_tile_offsets_batch<256>(
            d_rt, n_rg, rt_tiles, [d_rg](std::int32_t grid_idx, std::int32_t c_i32) noexcept {
              enzo::accel::grav_rad_pres_item(d_rg, grid_idx, c_i32);
            });
      }
    }
#if defined(ENZO_GPU_GRAPHS)
    if (pending_graph_stream && !enzo::graph::async_pipeline_enabled()) {
      enzo::sbc::runtime::sync_direct_stream();
    }
#endif
    return true;
  };

#ifdef TRANSFER
  const bool do_rpres = (RadiativeTransfer && RadiationPressure);
#else
  const bool do_rpres = false;
#endif

  // 32-slot associative LRU persistent VRAM epoch cache for level gravity acceleration descriptors
  // (stores unscaled gmf_cs in pd.dx/dy/dz so live a_full is applied as a scalar with 0 H2D).
  if (!s_grav_evictor_registered) {
    s_grav_evictor_registered = true;
    enzo::device_pool::register_vram_cache_evictor([]() noexcept {
      for (int si = 0; si < kGravAccelCacheSlots; ++si) {
        GravAccelLevelCache &c = s_grav_cache[si];
        if (c.in_use) {
          continue;
        }
        if (c.d_slab != nullptr) {
          enzo::device_pool::free_device_slab(c.d_slab, c.slab_bytes);
          c.d_slab = nullptr;
          c.slab_bytes = 0;
        }
        c.valid = false;
      }
    });
    enzo::device_pool::register_vram_cache_level_evictor([](int min_level) noexcept {
      for (int si = 0; si < kGravAccelCacheSlots; ++si) {
        GravAccelLevelCache &c = s_grav_cache[si];
        if (c.in_use) {
          continue;
        }
        if (c.level >= min_level || c.level < 0) {
          if (c.d_slab != nullptr) {
            enzo::device_pool::free_device_slab(c.d_slab, c.slab_bytes);
            c.d_slab = nullptr;
            c.slab_bytes = 0;
          }
          c.valid = false;
        }
      }
    });
  }

  const int dev = enzo::target::target_device();
  const std::uint64_t cur_cache_gen = enzo::device_pool::level_epoch_cache_generation(level);
  const int active_slots = enzo::device_pool::vram_cache_max_slots(kGravAccelCacheSlots);
  int cache_slot = -1;
  bool uniform_time = true;
  FLOAT ref_gtime = FLOAT(0.0);
  Real ref_gdt = Real(0.0);
  bool have_ref_t = false;
  for (int gi = 0; gi < NumberOfGrids; ++gi) {
    grid *g = Grids[gi];
    if (g == NULL || g->ReturnProcessorNumber() != MyProcessorNumber)
      continue;
    if (!have_ref_t) {
      ref_gtime = g->ReturnTime();
      ref_gdt = g->ReturnTimeStep();
      have_ref_t = true;
    } else if (g->ReturnTime() != ref_gtime || g->ReturnTimeStep() != ref_gdt) {
      uniform_time = false;
      break;
    }
  }
  const bool can_cache_grav = (uniform_time && have_ref_t && Grids[0] != NULL);
  if (can_cache_grav) {
    const grid *fg = Grids[0];
    const std::uint64_t fg_id = fg->GetGridInstanceID();
    std::uint64_t oldest = ~std::uint64_t(0);
    int evict = 0;
    for (int si = 0; si < active_slots; ++si) {
      const GravAccelLevelCache &cand = s_grav_cache[si];
      if (!cand.valid ||
          cand.cache_gen != enzo::device_pool::level_epoch_cache_generation(cand.level)) {
        evict = si;
        oldest = 0;
      } else if (cand.last_use < oldest) {
        oldest = cand.last_use;
        evict = si;
      }
      if (cand.valid && cand.dev == dev && cand.cache_gen == cur_cache_gen && cand.level == level &&
          cand.num_grids == NumberOfGrids && cand.do_rpres == do_rpres && cand.first_grid == fg &&
          cand.first_grid_id == fg_id) {
        cache_slot = si;
        break;
      }
    }
    if (cache_slot < 0) {
      cache_slot = evict;
    }
    GravAccelLevelCache &c = s_grav_cache[cache_slot];
    if (c.valid && c.dev == dev && c.cache_gen == cur_cache_gen && c.level == level &&
        c.num_grids == NumberOfGrids && c.do_rpres == do_rpres && c.first_grid == fg &&
        c.first_grid_id == fg_id) {
      bool hit = true;
      for (int gi = 0; gi < NumberOfGrids; ++gi) {
        grid *g = Grids[gi];
        const std::size_t gu = static_cast<std::size_t>(gi);
        if (g != c.grids[gu]) {
          hit = false;
          break;
        }
        if (g == NULL) {
          continue;
        }
        if (g->GetGridInstanceID() != c.grid_ids[gu]) {
          hit = false;
          break;
        }
        if (g->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        if (c.d_pots[gu] != nullptr) {
          if (g->GetDevicePotentialField() != c.d_pots[gu] ||
              g->GetDeviceAccelSlab() != c.d_accs[gu] ||
              g->ReturnGravitatingMassFieldDimension(0) != c.gmf_dims[gu * 3u + 0u] ||
              g->ReturnGravitatingMassFieldDimension(1) != c.gmf_dims[gu * 3u + 1u] ||
              g->ReturnGravitatingMassFieldDimension(2) != c.gmf_dims[gu * 3u + 2u] ||
              g->ReturnGravitatingMassFieldLeftEdge(0) != c.gmf_le[gu * 3u + 0u] ||
              g->ReturnGravitatingMassFieldLeftEdge(1) != c.gmf_le[gu * 3u + 1u] ||
              g->ReturnGravitatingMassFieldLeftEdge(2) != c.gmf_le[gu * 3u + 2u] ||
              g->ReturnGravitatingMassFieldCellSize() != c.gmf_dx[gu] ||
              !g->GetDeviceState().is_device_valid(enzo::target::FieldGroupIndex::kPotential)) {
            hit = false;
            break;
          }
        } else if (g->ReturnNumberOfParticles() > 0 || g->ReturnNumberOfBaryonFields() > 0) {
          // Particles or baryons entered a grid that was empty when cached: must rebuild.
          hit = false;
          break;
        }
        if (c.d_bars[gu] != nullptr) {
          if (g->GetDeviceBaryonSlab() != c.d_bars[gu] ||
              !g->GetDeviceState().is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
            hit = false;
            break;
          }
        } else if (do_rpres && g->ReturnNumberOfBaryonFields() > 0) {
          hit = false;
          break;
        }
      }
      if (hit) {
        enzo::device_pool::ScopedCacheSlotPin grav_pin(c.in_use);
        c.last_use = ++s_grav_lru;
        FLOAT a_full_cur = 1.0, dadt_cur = 0.0;
        if (ComovingCoordinates) {
          if (CosmologyComputeExpansionFactor(ref_gtime + 0.5 * ref_gdt, &a_full_cur, &dadt_cur) ==
              FAIL) {
            ENZO_FAIL("EnzoComputeLevelGravityAccelBatch: CosmologyComputeExpansionFactor failed.");
          }
        }
        for (int gi = 0; gi < NumberOfGrids; ++gi) {
          grid *g = Grids[gi];
          const std::size_t gu = static_cast<std::size_t>(gi);
          if (g == NULL || g->ReturnProcessorNumber() != MyProcessorNumber)
            continue;
          if (c.d_pots[gu] != nullptr) {
            g->RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kWriteOverwrite);
          }
          if (c.d_bars[gu] != nullptr) {
            g->RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kReadWrite);
          }
        }
        return launch_grav_accel_kernels(c.d_pg, c.d_pt, c.n_pg, c.pt_tiles,
                                         static_cast<Real>(a_full_cur), has_local_particles, c.d_rg,
                                         c.d_rt, c.n_rg, c.rt_tiles);
      }
    }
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
  if (do_rpres)
    h_rp_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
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
      pd.dx = static_cast<Real>(can_cache_grav ? gmf_cs : (a_full * gmf_cs));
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

  // Step 3: Pack Potential and RadPressure descriptors and tile offsets (persisting in VRAM cache).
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

  const std::size_t grav_cache_budget =
      enzo::device_pool::vram_cache_budget_bytes(0.02, std::size_t(64) * 1024u * 1024u);
  if (can_cache_grav && cache_slot >= 0 && grav_cache_budget > 0u &&
      pack.total_bytes() <= grav_cache_budget) {
    const std::size_t sbytes = pack.total_bytes();
    GravAccelLevelCache &c = s_grav_cache[cache_slot];
    if (c.d_slab != nullptr) {
      enzo::device_pool::free_device_slab(c.d_slab, c.slab_bytes);
      c.d_slab = nullptr;
      c.slab_bytes = 0;
    }
    void *d_raw = (sbytes > 0) ? enzo::device_pool::alloc_device_slab(sbytes) : nullptr;
    if (d_raw != nullptr) {
      pack.upload_to(d_raw, 0, enzo::target::FieldGroupIndex::kCount);
    }
    auto *db = static_cast<char *>(d_raw);
    c.valid = true;
    c.dev = dev;
    c.level = level;
    c.num_grids = NumberOfGrids;
    c.do_rpres = do_rpres;
    c.cache_gen = cur_cache_gen;
    c.first_grid = Grids[0];
    c.first_grid_id = Grids[0]->GetGridInstanceID();
    c.last_use = ++s_grav_lru;
    c.d_slab = d_raw;
    c.slab_bytes = sbytes;
    c.d_pg = has_pot ? reinterpret_cast<const GravPotAccelGridDesc *>(db + s_pg.offset) : nullptr;
    c.d_pt = has_pot ? reinterpret_cast<const std::int32_t *>(db + s_pt.offset) : nullptr;
    c.n_pg = has_pot ? h_pot_grids.size() : 0u;
    c.pt_tiles = has_pot ? h_pot_toffs.back() : 0;
    c.d_rg = has_rp ? reinterpret_cast<const GravRadPresGridDesc *>(db + s_rg.offset) : nullptr;
    c.d_rt = has_rp ? reinterpret_cast<const std::int32_t *>(db + s_rt.offset) : nullptr;
    c.n_rg = has_rp ? h_rp_grids.size() : 0u;
    c.rt_tiles = has_rp ? h_rp_toffs.back() : 0;
    c.grids.assign(Grids, Grids + NumberOfGrids);
    c.grid_ids.assign(static_cast<std::size_t>(NumberOfGrids), 0u);
    c.gmf_dims.assign(static_cast<std::size_t>(NumberOfGrids) * 3u, 0);
    c.gmf_le.assign(static_cast<std::size_t>(NumberOfGrids) * 3u, FLOAT(0.0));
    c.gmf_dx.assign(static_cast<std::size_t>(NumberOfGrids), FLOAT(0.0));
    c.d_pots.assign(static_cast<std::size_t>(NumberOfGrids), nullptr);
    c.d_accs.assign(static_cast<std::size_t>(NumberOfGrids), nullptr);
    c.d_bars.assign(static_cast<std::size_t>(NumberOfGrids), nullptr);
    for (int gi = 0; gi < NumberOfGrids; ++gi) {
      grid *g = Grids[gi];
      if (g == NULL)
        continue;
      const std::size_t gu = static_cast<std::size_t>(gi);
      c.grid_ids[gu] = g->GetGridInstanceID();
      if (g->ReturnProcessorNumber() != MyProcessorNumber)
        continue;
      if (g->ReturnNumberOfParticles() > 0 || g->ReturnNumberOfBaryonFields() > 0) {
        c.d_pots[gu] = g->GetDevicePotentialField();
        c.d_accs[gu] = g->GetDeviceAccelSlab();
        for (int d = 0; d < 3; ++d) {
          c.gmf_dims[gu * 3u + static_cast<std::size_t>(d)] =
              g->ReturnGravitatingMassFieldDimension(d);
          c.gmf_le[gu * 3u + static_cast<std::size_t>(d)] =
              g->ReturnGravitatingMassFieldLeftEdge(d);
        }
        c.gmf_dx[gu] = g->ReturnGravitatingMassFieldCellSize();
      }
      if (do_rpres && g->ReturnNumberOfBaryonFields() > 0) {
        c.d_bars[gu] = g->GetDeviceBaryonSlab();
      }
    }
    return launch_grav_accel_kernels(c.d_pg, c.d_pt, c.n_pg, c.pt_tiles, static_cast<Real>(a_full),
                                     any_particles, c.d_rg, c.d_rt, c.n_rg, c.rt_tiles);
  }

  pack.upload(0, enzo::target::FieldGroupIndex::kCount);
  const Real non_cached_a_scale = can_cache_grav ? static_cast<Real>(a_full) : Real(1.0);
  return launch_grav_accel_kernels(
      has_pot ? pack.device_ptr(s_pg) : nullptr, has_pot ? pack.device_ptr(s_pt) : nullptr,
      has_pot ? h_pot_grids.size() : 0u, has_pot ? h_pot_toffs.back() : 0, non_cached_a_scale,
      any_particles, has_rp ? pack.device_ptr(s_rg) : nullptr,
      has_rp ? pack.device_ptr(s_rt) : nullptr, has_rp ? h_rp_grids.size() : 0u,
      has_rp ? h_rp_toffs.back() : 0);
}

namespace enzo::graph {

bool get_cached_grav_accel_level([[maybe_unused]] int level, [[maybe_unused]] int num_grids,
                                 [[maybe_unused]] const grid *first_grid,
                                 GravAccelCacheSnap &out) noexcept {
  out = GravAccelCacheSnap{};
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (level < 0 || num_grids <= 0 || first_grid == nullptr) {
    return false;
  }
  const int dev = enzo::target::target_device();
  const std::uint64_t cur_gen = enzo::device_pool::level_epoch_cache_generation(level);
  const std::uint64_t fg_id = first_grid->GetGridInstanceID();
  const int active_slots = enzo::device_pool::vram_cache_max_slots(kGravAccelCacheSlots);
  for (int si = 0; si < active_slots; ++si) {
    const auto &c = s_grav_cache[si];
    if (c.valid && c.dev == dev && c.cache_gen == cur_gen && c.level == level &&
        c.num_grids == num_grids && c.first_grid == first_grid && c.first_grid_id == fg_id) {
      out.valid = true;
      out.d_pg = c.d_pg;
      out.d_pt = c.d_pt;
      out.n_pg = static_cast<std::int32_t>(c.n_pg);
      out.pt_tiles = c.pt_tiles;
      out.d_rg = c.d_rg;
      out.d_rt = c.d_rt;
      out.n_rg = static_cast<std::int32_t>(c.n_rg);
      out.rt_tiles = c.rt_tiles;
      out.do_rpres = c.do_rpres;
      return true;
    }
  }
  return false;
#endif
}

}  // namespace enzo::graph
