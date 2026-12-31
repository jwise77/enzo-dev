/***********************************************************************
/
/  COMMUNICATION ROUTINE: UPDATE STAR PARTICLE COUNT
/
/  written by: Greg Bryan
/  date:       June, 1999
/  modified1:  Robert Harkness
/  date:       March, 2005
/
/  modified2:  Ji-hoon Kim
/  date:       November, 2009
/
/              Now this new routines can correctly assigns indices to new
/              particles (whether they are star or DM) and keep track
/              of NumberOfStarParticles and NumberOfOtherParticles.
/              This function has to have the arguments
/              Total(Star)ParticleCountPrevious, which can be achieved
/              by RecordTotalParticleCount. (check StarParticleInitialize)
/
/  PURPOSE:
/    This routines keeps track of the number of new star particles.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <algorithm>
#include <cstdint>
#include <stdio.h>
#include <string.h>
#include <vector>
#include "performance.h"
#include "ErrorExceptions.h"
#include "lb/EnzoLB5Diag.h"
#include "lb/EnzoLBTimer.h"
#include "macros_and_parameters.h"
#include "mpi/EnzoMpi.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarChemicalTable.h"

namespace {
struct GridParticleDelta {
  std::int32_t grid_idx;
  std::int32_t new_np;
  std::int32_t born_star;
  std::int32_t born_other;
  std::int32_t del_star;
  std::int32_t del_other;
};

int CommunicationUpdateStarParticleCountImpl(HierarchyEntry *Grids[], TopGridData *MetaData,
                                             int NumberOfGrids,
                                             int TotalStarParticleCountPrevious[],
                                             const int *extra_flags_in, int *extra_flags_out,
                                             int num_extra_flags) {
  LCAPERF_START("UpdateStarParticleCount");

  // Step 1: Enforce monotonic NextParticleID floor and handle single-rank fast path.
  auto &store = enzo::particles::RankParticleStore::instance();
  const PINT min_valid_next_id = std::max<PINT>(
      {PINT(0),
       std::max<PINT>(0, NumberOfStarParticles) + std::max<PINT>(0, NumberOfOtherParticles),
       (NextActiveParticleID == INT_UNDEFINED) ? PINT(0) : NextActiveParticleID,
       (MetaData != nullptr && MetaData->NumberOfParticles > 0) ? MetaData->NumberOfParticles
                                                                : PINT(0)});
  if (NextParticleID == INT_UNDEFINED || NextParticleID < min_valid_next_id) {
    NextParticleID = min_valid_next_id;
  }

  if (NumberOfProcessors == 1) {
    for (int k = 0; k < num_extra_flags; ++k) {
      extra_flags_out[k] = extra_flags_in[k];
    }
    // Consume per-grid deletion deltas and assign IDs in deterministic grid order.
    PINT net_live_delta = 0;
    for (int g = 0; g < NumberOfGrids; g++) {
      grid *gd = Grids[g]->GridData;
      int del_star = 0;
      int del_other = 0;
      store.consume_grid_deletion_deltas(gd, del_star, del_other);
      if (del_star != 0 || del_other != 0) {
        NumberOfStarParticles -= static_cast<PINT>(del_star);
        NumberOfOtherParticles -= static_cast<PINT>(del_other);
        net_live_delta -= static_cast<PINT>(del_star + del_other);
      }
      const int cur_np = gd->ReturnNumberOfParticles();
      const int prev_np = gd->ReturnRecordedNumberOfParticles();
      if (cur_np != prev_np || del_star != 0 || del_other != 0 ||
          gd->ReturnNumberOfStarParticles() != TotalStarParticleCountPrevious[g] ||
          gd->ReturnHasNewParticlesForIndex()) {
        const PINT before_id = NextParticleID;
        gd->SetNewParticleIndex(NumberOfStarParticles, NumberOfOtherParticles, NextParticleID);
        net_live_delta += (NextParticleID - before_id);
      }
    }
    if (MetaData != nullptr && net_live_delta != 0) {
      MetaData->NumberOfParticles += net_live_delta;
    }
    enzo::particles::RankStarChemicalTable::instance().clear_pending_grid_births();
    LCAPERF_STOP("UpdateStarParticleCount");
    return SUCCESS;
  }

  /* Collect owned grids with births, deletions, or particle/star count shifts.
     Births and deletions are tracked independently so simultaneous same-grid
     births and deletions (cur_np == prev_np) never mask unindexed births. */
  // Step 2: Consume local deletion deltas and record changed owned grids.
  std::vector<GridParticleDelta> local_deltas;
  for (int g = 0; g < NumberOfGrids; g++) {
    grid *gd = Grids[g]->GridData;
    if (gd->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    int del_star = 0;
    int del_other = 0;
    store.consume_grid_deletion_deltas(gd, del_star, del_other);

    const int cur_np = gd->ReturnNumberOfParticles();
    const int cur_nsp = gd->ReturnNumberOfStarParticles();
    const int prev_np = gd->ReturnRecordedNumberOfParticles();
    const int prev_nsp = TotalStarParticleCountPrevious[g];
    if (cur_np != prev_np || cur_nsp != prev_nsp || del_star != 0 || del_other != 0 ||
        gd->ReturnHasNewParticlesForIndex()) {
      // Count unindexed particles so balanced births/deletions still trigger ID assignment.
      int born_star = 0;
      int born_other = 0;
      gd->CountUnindexedParticles(born_star, born_other);
      if (cur_np != prev_np || born_star != 0 || born_other != 0 || del_star != 0 ||
          del_other != 0) {
        GridParticleDelta d{};
        d.grid_idx = static_cast<std::int32_t>(g);
        d.new_np = static_cast<std::int32_t>(cur_np);
        d.born_star = static_cast<std::int32_t>(born_star);
        d.born_other = static_cast<std::int32_t>(born_other);
        d.del_star = static_cast<std::int32_t>(del_star);
        d.del_other = static_cast<std::int32_t>(del_other);
        local_deltas.push_back(d);
      } else {
        gd->SetNewParticleIndex(NumberOfStarParticles, NumberOfOtherParticles, NextParticleID);
      }
    }
  }

#ifdef USE_MPI
#ifdef MPI_INSTRUMENTATION
  starttime = MPI_Wtime();
#endif

  // Step 3: Reduce changed-grid count (plus optional StarParticleFinalize flags) in one
  // collective MPI_Allreduce and exit early if no grid changed.
  int local_n = static_cast<int>(local_deltas.size());
  int global_n = local_n;
  constexpr int kMaxExtraFlags = 4;
  int loc_vec[1 + kMaxExtraFlags] = {};
  int glb_vec[1 + kMaxExtraFlags] = {};
  loc_vec[0] = local_n;
  const int n_ex = (num_extra_flags > 0 && extra_flags_in != nullptr && extra_flags_out != nullptr)
                       ? std::min(num_extra_flags, kMaxExtraFlags)
                       : 0;
  for (int k = 0; k < n_ex; ++k) {
    loc_vec[1 + k] = extra_flags_in[k];
  }
  {
    enzo::lb5diag::ScopedCommTimer diag_timer(
        enzo::lb5diag::COMM_MPI_ALLREDUCE, -1,
        static_cast<std::uint64_t>(1 + n_ex) * sizeof(int), 1,
        enzo::lb5diag::COMM_EL_STARIF_COMM);
    MPI_Allreduce(loc_vec, glb_vec, 1 + n_ex, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  }
  global_n = glb_vec[0];
  for (int k = 0; k < n_ex; ++k) {
    extra_flags_out[k] = glb_vec[1 + k];
  }

  if (global_n == 0) {
#ifdef MPI_INSTRUMENTATION
    endtime = MPI_Wtime();
    timer[11] += endtime - starttime;
    counter[11]++;
    GlobalCommunication += endtime - starttime;
    CommunicationTime += endtime - starttime;
#endif /* MPI_INSTRUMENTATION */
    enzo::particles::RankStarChemicalTable::instance().clear_pending_grid_births();
    LCAPERF_STOP("UpdateStarParticleCount");
    return SUCCESS;
  }

  // Step 4: Gather per-rank GridParticleDelta arrays into a global buffer.
  std::vector<int> recv_counts(static_cast<std::size_t>(NumberOfProcessors), 0);
  {
    enzo::lb5diag::ScopedCommTimer diag_timer(
        enzo::lb5diag::COMM_MPI_ALLGATHER, -1,
        static_cast<std::uint64_t>(NumberOfProcessors) * sizeof(int), 1,
        enzo::lb5diag::COMM_EL_STARIF_COMM);
    MPI_Allgather(&local_n, 1, MPI_INT, recv_counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
  }

  std::vector<int> displs(static_cast<std::size_t>(NumberOfProcessors), 0);
  for (int r = 1; r < NumberOfProcessors; r++) {
    displs[static_cast<std::size_t>(r)] =
        displs[static_cast<std::size_t>(r - 1)] + recv_counts[static_cast<std::size_t>(r - 1)];
  }

  std::vector<GridParticleDelta> all_deltas(static_cast<std::size_t>(global_n));
  const MPI_Datatype mpi_delta = enzo::mpi::contiguous_type<GridParticleDelta>();
  {
    enzo::lb5diag::ScopedCommTimer diag_timer(
        enzo::lb5diag::COMM_MPI_ALLGATHER, -1,
        static_cast<std::uint64_t>(global_n) * sizeof(GridParticleDelta), 1,
        enzo::lb5diag::COMM_EL_STARIF_COMM);
    MPI_Allgatherv(local_n > 0 ? local_deltas.data() : nullptr, local_n, mpi_delta,
                   all_deltas.data(), recv_counts.data(), displs.data(), mpi_delta, MPI_COMM_WORLD);
  }

#ifdef MPI_INSTRUMENTATION
  endtime = MPI_Wtime();
  timer[11] += endtime - starttime;
  counter[11]++;
  GlobalCommunication += endtime - starttime;
  CommunicationTime += endtime - starttime;
#endif /* MPI_INSTRUMENTATION */

  // Step 5: Sort deltas by grid_idx so all ranks advance counters identically.
  std::sort(all_deltas.begin(), all_deltas.end(),
            [](const GridParticleDelta &a, const GridParticleDelta &b) {
              return a.grid_idx < b.grid_idx;
            });

  // Apply deletions before assigning local IDs or advancing remote rank counters.
  PINT net_live_delta = 0;
  for (const GridParticleDelta &d : all_deltas) {
    grid *gd = Grids[d.grid_idx]->GridData;
    NumberOfStarParticles -= static_cast<PINT>(d.del_star);
    NumberOfOtherParticles -= static_cast<PINT>(d.del_other);
    net_live_delta += static_cast<PINT>(d.born_star + d.born_other - d.del_star - d.del_other);
    if (gd->ReturnProcessorNumber() == MyProcessorNumber) {
      gd->SetNewParticleIndex(NumberOfStarParticles, NumberOfOtherParticles, NextParticleID);
    } else {
      NumberOfStarParticles += static_cast<PINT>(d.born_star);
      NumberOfOtherParticles += static_cast<PINT>(d.born_other);
      NextParticleID += static_cast<PINT>(d.born_star + d.born_other);
      gd->SetNumberOfParticles(d.new_np);
    }
  }
  if (MetaData != nullptr && net_live_delta != 0) {
    MetaData->NumberOfParticles += net_live_delta;
  }
#else
  for (int k = 0; k < num_extra_flags; ++k) {
    extra_flags_out[k] = extra_flags_in[k];
  }
  // Non-MPI build fallback: apply local deletions and assign IDs directly.
  PINT net_live_delta = 0;
  for (const GridParticleDelta &d : local_deltas) {
    NumberOfStarParticles -= static_cast<PINT>(d.del_star);
    NumberOfOtherParticles -= static_cast<PINT>(d.del_other);
    net_live_delta += static_cast<PINT>(d.born_star + d.born_other - d.del_star - d.del_other);
    Grids[d.grid_idx]->GridData->SetNewParticleIndex(NumberOfStarParticles, NumberOfOtherParticles,
                                                     NextParticleID);
  }
  if (MetaData != nullptr && net_live_delta != 0) {
    MetaData->NumberOfParticles += net_live_delta;
  }
#endif
  enzo::particles::RankStarChemicalTable::instance().clear_pending_grid_births(); /* USE_MPI */

  LCAPERF_STOP("UpdateStarParticleCount");

  return SUCCESS;
}
}  // namespace

int CommunicationUpdateStarParticleCount(HierarchyEntry *Grids[], TopGridData *MetaData,
                                         int NumberOfGrids, int TotalStarParticleCountPrevious[]) {
  return CommunicationUpdateStarParticleCountImpl(Grids, MetaData, NumberOfGrids,
                                                  TotalStarParticleCountPrevious, nullptr, nullptr,
                                                  0);
}

int CommunicationUpdateStarParticleCountFused(HierarchyEntry *Grids[], TopGridData *MetaData,
                                              int NumberOfGrids,
                                              int TotalStarParticleCountPrevious[],
                                              const int extra_flags_in[2], int extra_flags_out[2]) {
  return CommunicationUpdateStarParticleCountImpl(Grids, MetaData, NumberOfGrids,
                                                  TotalStarParticleCountPrevious, extra_flags_in,
                                                  extra_flags_out, 2);
}
