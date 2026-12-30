/***********************************************************************
/
/  EVOLVE LEVEL HELPER ROUTINES
/
/  PURPOSE:
/    Implements helper routines used by EvolveLevel(): per-grid hydro
/    stage dispatch, VRAM-pressure-gated eviction of inactive coarse
/    OldBaryonField/OldAccel device slabs, ancestor hierarchy-rebuild
/    lookahead, and default event-hook stubbing.
/
************************************************************************/

#include "preincludes.h"

#include <cstdlib>
#include <cstring>

#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "EvolveLevelHelpers.h"
#include "global_data.h"
#include "EnzoHydroConfig.h"
#include "graph/EvolveLevelHostFree.h"

#ifndef NEW_PROBLEM_TYPES
void RunEventHooks(const char *, HierarchyEntry *[], TopGridData &) {}
#endif

// Dispatches a single hydro/MHD update stage on `this_grid` for the current
// `HydroMethod`: single-stage `SolveHydroEquations` for non-RK methods, or
// 1st/2nd step for `HD_RK`/`MHD_RK`. On RK stage > 0, also applies non-ideal
// MHD terms (ambipolar diffusion, resistivity) and viscosity when enabled.
void AdvanceGridHydroStage(grid *this_grid, int stage, int cycle_number, fluxes *subgrid_fluxes[],
                           int num_subgrids, int level, ExternalBoundary *Exterior) {
  if (!enzo::hydro::is_active(HydroMethod)) {
    return;
  }
  if (!IsRungeKuttaHydro(HydroMethod, MHD_CT_Method)) {
    this_grid->SolveHydroEquations(cycle_number, num_subgrids, subgrid_fluxes, level);
    return;
  }
  if (stage == 0) {
    if (HydroMethod == HD_RK) {
      this_grid->RungeKutta2_1stStep(subgrid_fluxes, num_subgrids, level, Exterior);
    } else if (HydroMethod == MHD_RK) {
      this_grid->MHDRK2_1stStep(subgrid_fluxes, num_subgrids, level, Exterior);
    }
  } else {
    if (HydroMethod == HD_RK) {
      this_grid->RungeKutta2_2ndStep(subgrid_fluxes, num_subgrids, level, Exterior);
    } else if (HydroMethod == MHD_RK) {
      this_grid->MHDRK2_2ndStep(subgrid_fluxes, num_subgrids, level, Exterior);
      if (UseAmbipolarDiffusion) {
        this_grid->AddAmbipolarDiffusion();
      }
      if (UseResistivity) {
        this_grid->AddResistivity();
      }
    }
    if (UseViscosity) {
      this_grid->AddViscosity();
    }
  }
}

// Reclaims device VRAM held by inactive `OldBaryonField`/`OldAccel` slabs (and
// `GravMass` when `discard_device` is true) on `target_level`.
//
// Policy is controlled by `ENZO_EVICT_INACTIVE_OLD_FIELDS` (0=spillover off,
// auto/1=VRAM-pressure gated, other=always evict) and `ENZO_EVICT_LOW_WATER_MB`.
// When the watermark env var is unset, auto mode sizes it to the estimated
// baryon-slab demand of finer levels (`>= target_level + 2`).
//
// Algorithm steps:
//   Step 1: Parse cached eviction mode and low-watermark environment settings.
//   Step 2: Sum rank-local resident bytes for the target field-group mask.
//   Step 3: If spilling live data, trim free caches and test pressure policy.
//   Step 4: Evict/discard matching slabs on local grids and record stats.
//
// Residency invariants: no-op when GPU offload is inactive, under unified
// memory, or when `target_level` holds zero resident bytes in the mask.
void EvictInactiveLevelOldFields(LevelHierarchyEntry *LevelArray[], int target_level,
                                 bool discard_device, std::size_t min_level_bytes) {
  if (target_level < 0 || target_level >= MAX_DEPTH_OF_HIERARCHY ||
      LevelArray[target_level] == NULL) {
    return;
  }
  // Always discard transient parent dense-output slopes on level exit when active (CPU, UM, and GPU).
  if (discard_device && HighOrderParams.amr_high_order_time_interp != 0) {
    for (LevelHierarchyEntry *t = LevelArray[target_level]; t != NULL; t = t->NextGridThisLevel) {
      grid *g = t->GridData;
      if (g != NULL && g->ReturnProcessorNumber() == MyProcessorNumber) {
        g->EvictDenseOutputSlopes(/*discard_device=*/true);
      }
    }
  }
  if (!enzo::target::gpu_active() || enzo::target::unified_memory_compiled()) {
    return;
  }
  // Step 1: Parse and cache eviction mode and optional low-watermark env vars.
  static const int evict_mode = []() noexcept -> int {
    const char *env = std::getenv("ENZO_EVICT_INACTIVE_OLD_FIELDS");
    if (env == nullptr || env[0] == '\0' || std::strcmp(env, "auto") == 0) {
      return 1;  // auto: VRAM-pressure-gated D2H spillover (dead discard gated on ample VRAM)
    }
    if (env[0] == '0') {
      return 0;  // disable D2H spillover
    }
    return 2;  // explicit "1"/"2": always evict regardless of VRAM headroom
  }();
  static const long long env_low_water_mb = []() noexcept -> long long {
    const char *env = std::getenv("ENZO_EVICT_LOW_WATER_MB");
    if (env != nullptr && env[0] != '\0') {
      char *end = nullptr;
      const long long mb = std::strtoll(env, &end, 10);
      if (end != env && mb >= 0) {
        return mb;
      }
    }
    return -1;
  }();
  if (!discard_device && evict_mode == 0) {
    return;
  }
  // On large-VRAM GPUs with ample free headroom, retain dead OldBaryons/OldAccel/GravMass slabs
  // across EvolveLevel re-entries (matching retain_gmfp_gpu) so thousands of level slabs do not
  // churn on every level exit/re-entry and PPM/MG/PDF pointer caches stay warm.
  if (discard_device && evict_mode != 2) {
    std::size_t free_bytes = 0, total_bytes = 0;
    if (enzo::device_pool::query_vram_info_cached(0, &free_bytes, &total_bytes) &&
        total_bytes >= (std::size_t(24) << 30)) {
      // Match EvolveLevel's `retain_gmfp_gpu` (8 GiB floor), and always retain compact
      // host-free-eligible fine levels (`< 512 MiB` total) whenever >= 4 GiB VRAM is free so
      // `kOldBaryons`/`kOldAccel`/`kGravMass` stay resident across EvolveLevel re-entries.
      const std::size_t retain_floor =
          enzo::graph::is_level_host_free_eligible(target_level)
              ? (std::size_t(4) << 30)
              : std::min(std::size_t(8) << 30, total_bytes / std::size_t(8));
      if (free_bytes >= retain_floor) {
        return;
      }
    }
  }
  // Step 2: Build the target field-group mask (`kGravMass` only on dead
  // discard) and tally rank-local resident device bytes on `target_level`.
  const std::uint32_t mask =
      discard_device
          ? (enzo::target::kOldBaryons | enzo::target::kOldAccel | enzo::target::kGravMass)
          : (enzo::target::kOldBaryons | enzo::target::kOldAccel);
  std::size_t resident_bytes = 0;
  for (LevelHierarchyEntry *t = LevelArray[target_level]; t != NULL; t = t->NextGridThisLevel) {
    grid *g = t->GridData;
    if (g != NULL && g->ReturnProcessorNumber() == MyProcessorNumber) {
      const auto &ds = g->GetDeviceState();
      resident_bytes += ds.device_bytes(enzo::target::FieldGroupIndex::kOldBaryons);
      resident_bytes += ds.device_bytes(enzo::target::FieldGroupIndex::kOldAccel);
      resident_bytes += g->GetDeviceDenseOutputSlopeBytes();
      if (discard_device) {
        resident_bytes += ds.device_bytes(enzo::target::FieldGroupIndex::kGravMass);
      }
    }
  }
  if (resident_bytes == 0) {
    return;
  }
  // Step 3: For lossless D2H spillover, compute finer-level watermark, trim
  // idle cached device slabs first, and re-check VRAM pressure before evicting.
  if (!discard_device) {
    static bool s_pressure_evict_active = false;
    std::size_t free_bytes = 0, total_bytes = 0;
    bool vram_ok = enzo::device_pool::query_vram_info_cached(0, &free_bytes, &total_bytes);
    long long eff_low_water_mb = env_low_water_mb;
    if (eff_low_water_mb < 0 && vram_ok && total_bytes > 0) {
      // Scale eviction watermark to the actual VRAM demand of finer levels (>= target_level + 2)
      // plus bounded workspace and physical HBM headroom, capped by the default 20% watermark.
      std::size_t finer_baryon_bytes = 0;
      for (int fl = target_level + 2; fl < MAX_DEPTH_OF_HIERARCHY; ++fl) {
        for (LevelHierarchyEntry *ft = LevelArray[fl]; ft != NULL; ft = ft->NextGridThisLevel) {
          grid *fg = ft->GridData;
          if (fg != NULL && fg->ReturnProcessorNumber() == MyProcessorNumber) {
            const std::size_t d_b =
                fg->GetDeviceState().device_bytes(enzo::target::FieldGroupIndex::kBaryons);
            if (d_b > 0) {
              finer_baryon_bytes += d_b;
            } else {
              const int nf = fg->ReturnNumberOfBaryonFields();
              const std::size_t st = static_cast<std::size_t>(fg->GetBaryonFieldStride());
              if (nf > 0 && st > 0) {
                finer_baryon_bytes += static_cast<std::size_t>(nf) * st * sizeof(Real);
              }
            }
          }
        }
      }
      constexpr std::size_t kMiB = 1024ull * 1024ull;
      const std::size_t eff_low = enzo::device_pool::compute_finer_level_evict_low_water_bytes(
          total_bytes, finer_baryon_bytes);
      eff_low_water_mb = static_cast<long long>(eff_low / kMiB);
    }
    bool probe_state = s_pressure_evict_active;
    if (vram_ok &&
        enzo::device_pool::should_pressure_evict_old_fields(
            evict_mode, free_bytes, total_bytes, resident_bytes, min_level_bytes, vram_ok,
            eff_low_water_mb, &probe_state) &&
        enzo::device_pool::stats().dev_cached_bytes >= (64ull * 1024ull * 1024ull)) {
      // Reclaim idle cached device slabs before deciding to D2H-evict live parent fields.
      enzo::device_pool::trim_device_free_caches();
      vram_ok = enzo::device_pool::query_vram_info_cached(0, &free_bytes, &total_bytes);
    }
    if (!enzo::device_pool::should_pressure_evict_old_fields(
            evict_mode, free_bytes, total_bytes, resident_bytes, min_level_bytes, vram_ok,
            eff_low_water_mb, &s_pressure_evict_active)) {
      return;
    }
  }
  // Step 4: Evict or discard selected device slabs on local grids and update
  // device-pool eviction accounting after lossless spillover.
  std::size_t freed_bytes = 0;
  for (LevelHierarchyEntry *t = LevelArray[target_level]; t != NULL; t = t->NextGridThisLevel) {
    grid *g = t->GridData;
    if (g != NULL && g->ReturnProcessorNumber() == MyProcessorNumber) {
      freed_bytes += g->EvictFromDevice(mask, discard_device);
      freed_bytes += g->EvictDenseOutputSlopes(discard_device);
    }
  }
  if (freed_bytes > 0 && !discard_device) {
    enzo::device_pool::record_pressure_eviction(freed_bytes);
    enzo::device_pool::trim_device_free_caches();
  }
}

// Returns true if any coarser ancestor `a` in `[0, level - 1]` will execute
// `RebuildHierarchy` on return from `level` (`StepsSinceRebuildHierarchy[a] + 1
// >= skip`). Stops early if an intermediate ancestor still has subcycles left.
bool AncestorWillRebuildHierarchy(int level) noexcept {
  for (int a = level - 1; a >= 0; a--) {
    const int skip = (RebuildHierarchyCycleSkip[a] > 1) ? RebuildHierarchyCycleSkip[a] : 1;
    if (StepsSinceRebuildHierarchy[a] + 1 >= skip) {
      return true;
    }
    if (a > 0 && dtThisLevelSoFar[a] < dtThisLevel[a - 1]) {
      return false;
    }
  }
  return false;
}
