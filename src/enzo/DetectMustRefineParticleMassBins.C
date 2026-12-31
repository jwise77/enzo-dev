/***********************************************************************
/
/  DETECT DM PARTICLE IC GRID LEVELS FOR DYNAMIC REFINEMENT
/
/  PURPOSE:
/    Auto-detect discrete DM / must-refine particle IC grid levels across
/    all grids and MPI ranks using the integer birth level stored in
/    ParticleAttribute[DM_BIRTH_GRID_LEVEL_ATTR_INDEX], then assign each
/    bin a target AMR level:
/      - Bin 0 .. N-2 (coarse/intermediate zoom shells):
/          MustRefineParticlesRefineToLevel - (N - 1 - bin)
/      - Bin N-1 (finest zoom shell):
/          MaximumRefinementLevel
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <algorithm>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "MustRefineParticleMassBins.h"
#include "particles/RankParticleStore.h"

namespace {

void AddUniqueLevel(std::vector<int> &levels, int lev) {
  if (lev < 0) {
    return;
  }
  if (std::find(levels.begin(), levels.end(), lev) == levels.end()) {
    levels.push_back(lev);
  }
}

}  // namespace

// Detects unique dark-matter / must-refine particle IC grid levels across all grids and MPI
// ranks and assigns each mass bin its dynamic target AMR refinement level.
//
// Purpose & Pipeline Role:
//   Called once during hierarchy initialization and restart (EvolveHierarchy / EvolveLevel) when
//   MustRefineParticlesNumMassBins > 0 so CellFlaggingMethod = 8 dynamically follows each DM
//   particle's birth IC level rather than over-refining coarse outer zoom shells.
//
// Governing AMR Mapping:
//   Sorted birth IC levels bin = 0 .. N-1 (read from ParticleAttribute[3], integer birth level):
//     - Outer/intermediate zoom shells (bin < N-1):
//         target_level = MustRefineParticlesRefineToLevel - (N - 1 - bin)
//     - Finest zoom shell (bin == N-1):
//         target_level = MaximumRefinementLevel
//
// Algorithm Steps:
//   Step 1: Collect unique non-negative DM/MRP birth IC levels on this MPI rank from
//           RankParticleStore (or directly from local grids before store ingestion).
//   Step 2: Gather unique birth IC levels across all MPI ranks via MPI_Allgather/Allgatherv
//           and sort ascending.
//   Step 3: Validate the detected bin count against MustRefineParticlesNumMassBins and populate
//           MustRefineParticlesMassBinICLevel / MustRefineParticlesBinTargetLevel.
//
// MPI / Residency Invariants:
//   Globally rank-symmetric collective under USE_MPI (all ranks enter MPI_Allgather/Allgatherv
//   together). Performs read-only host inspection of particle types and birth-level attributes.
int DetectMustRefineParticleMassBins(LevelHierarchyEntry *LevelArray[],
                                     TopGridData * /*MetaData*/) {
  if (MustRefineParticlesNumMassBins <= 0 || MustRefineParticlesMassBinsDetected) {
    return SUCCESS;
  }

  // Step 1: Collect unique non-negative DM/MRP birth IC levels on this MPI rank.
  std::vector<int> local_levels;
  auto &store = enzo::particles::RankParticleStore::instance();
  if (store.is_initialized()) {
    if (store.num_attrs() > DM_BIRTH_GRID_LEVEL_ATTR_INDEX) {
      store.require_on_host(0, enzo::target::AccessMode::kReadOnly);
      const enzo::particles::RankParticleSoAView hv = store.host_view();
      const Real *birth_attr = hv.attr[DM_BIRTH_GRID_LEVEL_ATTR_INDEX];
      if (hv.type != nullptr && birth_attr != nullptr) {
        for (int s = 0; s < hv.num_particles; ++s) {
          const int pt = hv.type[s];
          if (pt == PARTICLE_TYPE_DARK_MATTER || pt == PARTICLE_TYPE_MUST_REFINE) {
            const Real raw = birth_attr[s];
            if (raw >= Real(0)) {
              AddUniqueLevel(local_levels, static_cast<int>(raw + Real(0.5)));
            }
          }
        }
      }
    }
    // Fall back to direct grid particle arrays when called before RankParticleStore ingestion.
  } else if (LevelArray != nullptr && NumberOfParticleAttributes > DM_BIRTH_GRID_LEVEL_ATTR_INDEX) {
    for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
      if (LevelArray[lvl] == nullptr) {
        if (lvl > 0) {
          break;
        }
        continue;
      }
      for (LevelHierarchyEntry *le = LevelArray[lvl]; le != nullptr; le = le->NextGridThisLevel) {
        grid *g = le->GridData;
        if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        const int npart = g->ReturnNumberOfParticles();
        if (npart <= 0) {
          continue;
        }
        g->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
        const int *pt = g->GetParticleTypeHost();
        const Real *birth_attr = g->GetParticleAttributeHost(DM_BIRTH_GRID_LEVEL_ATTR_INDEX);
        if (pt == nullptr || birth_attr == nullptr) {
          continue;
        }
        for (int i = 0; i < npart; ++i) {
          if (pt[i] == PARTICLE_TYPE_DARK_MATTER || pt[i] == PARTICLE_TYPE_MUST_REFINE) {
            const Real raw = birth_attr[i];
            if (raw >= Real(0)) {
              AddUniqueLevel(local_levels, static_cast<int>(raw + Real(0.5)));
            }
          }
        }
      }
    }
  }

  // Step 2: Gather unique birth IC levels across all MPI ranks and sort ascending.
  std::vector<int> global_levels;
#ifdef USE_MPI
  int local_count = static_cast<int>(local_levels.size());
  std::vector<int> all_counts(static_cast<std::size_t>(NumberOfProcessors), 0);
  MPI_Allgather(&local_count, 1, MPI_INT, all_counts.data(), 1, MPI_INT, MPI_COMM_WORLD);

  int total_recv = 0;
  std::vector<int> displs(static_cast<std::size_t>(NumberOfProcessors), 0);
  for (int p = 0; p < NumberOfProcessors; ++p) {
    displs[static_cast<std::size_t>(p)] = total_recv;
    total_recv += all_counts[static_cast<std::size_t>(p)];
  }

  std::vector<int> recv_buf(static_cast<std::size_t>(std::max(total_recv, 1)), 0);
  int dummy_send = 0;
  const int *send_ptr = (local_count > 0) ? local_levels.data() : &dummy_send;
  MPI_Allgatherv(send_ptr, local_count, MPI_INT, recv_buf.data(), all_counts.data(), displs.data(),
                 MPI_INT, MPI_COMM_WORLD);

  for (int i = 0; i < total_recv; ++i) {
    AddUniqueLevel(global_levels, recv_buf[static_cast<std::size_t>(i)]);
  }
#else
  global_levels = local_levels;
#endif

  std::sort(global_levels.begin(), global_levels.end());

  // Step 3: Validate detected bin count and assign per-bin target AMR levels.
  const int global_count = static_cast<int>(global_levels.size());
  if (global_count != MustRefineParticlesNumMassBins) {
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr,
                  "DetectMustRefineParticleMassBins: MISMATCH -- expected {} IC grid levels "
                  "but detected {}.\n",
                  MustRefineParticlesNumMassBins, global_count);
      for (int i = 0; i < global_count; ++i) {
        enzo::print(stderr, "  Detected bin {}: IC grid level = {}\n", i,
                    global_levels[static_cast<std::size_t>(i)]);
      }
    }
    ENZO_FAIL(
        "DetectMustRefineParticleMassBins: number of detected DM IC grid levels != "
        "MustRefineParticlesNumMassBins");
  }

  const int n_bins = MustRefineParticlesNumMassBins;
  for (int bin = 0; bin < n_bins; ++bin) {
    MustRefineParticlesMassBinICLevel[bin] = global_levels[static_cast<std::size_t>(bin)];
    if (bin == n_bins - 1) {
      MustRefineParticlesBinTargetLevel[bin] = MaximumRefinementLevel;
    } else {
      MustRefineParticlesBinTargetLevel[bin] =
          MustRefineParticlesRefineToLevel - (n_bins - 1 - bin);
    }
  }

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print("DetectMustRefineParticleMassBins: Detected {} IC grid levels:\n", n_bins);
    for (int bin = 0; bin < n_bins; ++bin) {
      enzo::print("  Bin {}: IC grid level = {}, target AMR level = {}\n", bin,
                  MustRefineParticlesMassBinICLevel[bin], MustRefineParticlesBinTargetLevel[bin]);
    }
  }

  MustRefineParticlesMassBinsDetected = TRUE;
  return SUCCESS;
}
