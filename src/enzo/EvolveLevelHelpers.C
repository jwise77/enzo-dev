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

#ifndef NEW_PROBLEM_TYPES
void RunEventHooks(const char *, HierarchyEntry *[], TopGridData &) {}
#endif

void AdvanceGridHydroStage(grid *this_grid, int stage, int cycle_number,
                           fluxes *subgrid_fluxes[], int num_subgrids, int level,
                           ExternalBoundary *Exterior) {
  if (!enzo::hydro::is_active(HydroMethod)) {
    return;
  }
  if (!IsRungeKuttaHydro(HydroMethod)) {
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

void EvictInactiveLevelOldFields(LevelHierarchyEntry *LevelArray[], int target_level,
                                 bool discard_device, std::size_t min_level_bytes) {
  if (target_level < 0 || target_level >= MAX_DEPTH_OF_HIERARCHY ||
      LevelArray[target_level] == NULL || !enzo::target::gpu_active() ||
      enzo::target::unified_memory_compiled()) {
    return;
  }
  static const int evict_mode = []() noexcept -> int {
    const char *env = std::getenv("ENZO_EVICT_INACTIVE_OLD_FIELDS");
    if (env == nullptr || env[0] == '\0' || std::strcmp(env, "auto") == 0) {
      return 1;  // auto: VRAM-pressure-gated D2H spillover (dead discard always enabled)
    }
    if (env[0] == '0') {
      return 0;  // disable D2H spillover (dead discard at level exit still runs)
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
      if (discard_device) {
        resident_bytes += ds.device_bytes(enzo::target::FieldGroupIndex::kGravMass);
      }
    }
  }
  if (resident_bytes == 0) {
    return;
  }
  if (!discard_device) {
    static bool s_pressure_evict_active = false;
    std::size_t free_bytes = 0, total_bytes = 0;
    bool vram_ok = enzo::device_pool::query_vram_info(&free_bytes, &total_bytes);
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
      vram_ok = enzo::device_pool::query_vram_info(&free_bytes, &total_bytes);
    }
    if (!enzo::device_pool::should_pressure_evict_old_fields(
            evict_mode, free_bytes, total_bytes, resident_bytes, min_level_bytes, vram_ok,
            eff_low_water_mb, &s_pressure_evict_active)) {
      return;
    }
  }
  std::size_t freed_bytes = 0;
  for (LevelHierarchyEntry *t = LevelArray[target_level]; t != NULL; t = t->NextGridThisLevel) {
    grid *g = t->GridData;
    if (g != NULL && g->ReturnProcessorNumber() == MyProcessorNumber) {
      freed_bytes += g->EvictFromDevice(mask, discard_device);
    }
  }
  if (freed_bytes > 0 && !discard_device) {
    enzo::device_pool::record_pressure_eviction(freed_bytes);
    enzo::device_pool::trim_device_free_caches();
  }
}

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
