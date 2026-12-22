/***********************************************************************
/
/  UNIT & MULTI-RANK MPI TEST SUITE: PR 10A MONOTONIC 64-BIT PARTICLE
/  IDS, TRUE TOMBSTONE DELETION, & .deleted_particles HDF5 ARCHIVE
/
/  Covers (at 1, 2, and 4 MPI ranks):
/    1. Simultaneous same-grid births + deletions (cur_np == prev_np!),
/       births-only, and deletions-only grids across distributed ranks:
/       verifies rank-count-invariant 64-bit PINT ID assignment
/       (1P == 2P == 4P), monotonic NextParticleID (zero ID reuse), and
/       exact NumberOfStarParticles + NumberOfOtherParticles == live total
/    2. Single-file-per-output <name>.deleted_particles HDF5 ledger:
/       verifies gathered root attributes, sorted (death_time, id) order,
/       exact pre-explosion stellar_mass_msun (never tiny_number),
/       merged_into_id, deletion_reason, and ledger clearing across dumps
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <hdf5.h>
#include <unistd.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#define DEFINE_STORAGE
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "units.h"
#include "flowdefs.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "CosmologyParameters.h"
#include "Star.h"
#include "StarParticleData.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE
#undef EXTERN

#include "EnzoDevicePool.h"
#include "EnzoTraits.h"
#include "h5utilities.h"
#include "particles/RankParticleStore.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);
void RecordTotalStarParticleCount(HierarchyEntry *Grids[], int NumberOfGrids,
                                  int TotalStarParticleCountPrevious[]);
int CommunicationUpdateStarParticleCount(HierarchyEntry *Grids[], TopGridData *MetaData,
                                         int NumberOfGrids, int TotalStarParticleCountPrevious[]);

void my_exit(int status) {
#ifdef USE_MPI
  int init = 0;
  MPI_Initialized(&init);
  if (init) {
    MPI_Abort(MPI_COMM_WORLD, status);
  }
#endif
  std::exit(status);
}

namespace {

int g_failures = 0;

void check(bool cond, const char *msg) {
  if (!cond) {
    std::fprintf(stderr, "[Rank %d] FAIL: %s\n", MyProcessorNumber, msg);
    ++g_failures;
  }
}

void test_simultaneous_births_deletions_and_hdf5_ledger() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = 3;
  meta.Time = Coord(0.5);
  meta.CycleNumber = 42;
  ComovingCoordinates = FALSE;
  NumberOfParticleAttributes = 3;
  StarParticleCreation = 1;
  StarParticleFeedback = 1;
  StarParticleTrueDeletion = TRUE;

  // 4 root grids distributed cyclically across 1, 2, or 4 MPI ranks.
  // Initial particles: 10 per grid = 40 total (8 DM + 2 stars per grid: 32 other + 8 stars, IDs 0..39).
  constexpr int kNumGrids = 4;
  HierarchyEntry *entries[kNumGrids] = {nullptr};
  for (int g = 0; g < kNumGrids; ++g) {
    entries[g] = new HierarchyEntry{};
    if (g > 0) {
      entries[g - 1]->NextGridThisLevel = entries[g];
    }
    grid *gd = new grid;
    int dims[MAX_DIMENSION] = {12, 12, 12};
    FLOAT le[MAX_DIMENSION] = {Coord(0.25) * static_cast<Coord>(g), Coord(0.0), Coord(0.0)};
    FLOAT re[MAX_DIMENSION] = {Coord(0.25) * static_cast<Coord>(g + 1), Coord(1.0), Coord(1.0)};
    const int owner = g % NumberOfProcessors;
    const int init_np = (owner == MyProcessorNumber) ? 10 : 10;
    gd->PrepareGrid(3, dims, le, re, init_np);
    gd->SetGridID(g + 1);
    gd->SetProcessorNumber(owner);
    gd->SetNumberOfParticles(10);
    if (owner == MyProcessorNumber) {
      gd->AllocateNewParticles(10);
      gd->SetNumberOfParticles(10);
      for (int i = 0; i < 10; ++i) {
        for (int d = 0; d < 3; ++d) {
          gd->GetParticlePositionHost(d)[i] = le[d] + Coord(0.02) * static_cast<Coord>(i + 1);
          gd->GetParticleVelocityHost(d)[i] = Real(0.5);
        }
        gd->GetParticleMassHost()[i] = Real(1.0);
        gd->GetParticleNumberHost()[i] = static_cast<PINT>(g * 10 + i);
        // Slots 8 and 9 on each grid are PopIII stars; 0..7 are DM.
        gd->GetParticleTypeHost()[i] =
            (i >= 8) ? PARTICLE_TYPE_SINGLE_STAR : PARTICLE_TYPE_DARK_MATTER;
        for (int a = 0; a < 3; ++a) {
          gd->GetParticleAttributeHost(a)[i] = Real(0.1) * static_cast<Real>(a + 1);
        }
      }
    }
    entries[g]->GridData = gd;
  }

  LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  AddLevel(levels, entries[0], 0);

  NumberOfStarParticles = 8;
  NumberOfOtherParticles = 32;
  meta.NumberOfParticles = 40;
  NextParticleID = INT_UNDEFINED;

  auto &store = enzo::particles::RankParticleStore::instance();
  store.shutdown();
  store.initialize(3, 3);
  store.ingest_hierarchy(levels, 0);
  store.ensure_next_particle_id_initialized(levels, &meta);
  check(NextParticleID == 40, "NextParticleID initialized to 40 across all ranks");

  int prev_star_counts[kNumGrids] = {0};
  RecordTotalStarParticleCount(entries, kNumGrids, prev_star_counts);

  // Perform deterministic mutations on each grid's owning rank:
  // - Grid 0: 1 PISN star deletion (ID 8, 185 Msun!) + 1 new star birth -> cur_np == prev_np == 10!
  // - Grid 1: 1 pre-birth merge deletion (ID 19 merged into 18, 42 Msun) -> cur_np == 9
  // - Grid 2: 2 new births (1 star, 1 split DM) -> cur_np == 12
  // - Grid 3: 1 star deletion (ID 38, 210 Msun) + 2 new star births -> cur_np == 11
  const Coord bpos[3] = {Coord(0.1), Coord(0.2), Coord(0.3)};
  const Real bvel[3] = {Real(1.0), Real(2.0), Real(3.0)};
  const Real battr[3] = {Real(0.5), Real(2.0), Real(0.0)};

  for (int g = 0; g < kNumGrids; ++g) {
    grid *gd = entries[g]->GridData;
    if (gd->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    const int lidx = gd->GetParticleStoreLocalGridIdx();
    if (g == 0) {
      enzo::particles::DeletedParticleRecordPOD rec{};
      rec.id = 8;
      rec.merged_into_id = -1;
      rec.birth_time = Coord(0.1);
      rec.death_time = Coord(0.45);
      rec.stellar_mass_msun = Real(185.0);
      rec.particle_mass = Real(1.0);
      rec.lifetime = Real(0.35);
      rec.metallicity = Real(1.0e-6);
      rec.particle_type = PARTICLE_TYPE_SINGLE_STAR;
      rec.death_level = 0;
      rec.death_cycle = 42;
      rec.reason =
          static_cast<std::uint8_t>(enzo::particles::ParticleDeletionReason::kPairInstabilitySN);
      check(store.delete_special_particle_by_id(8, rec), "Deleted PISN ID 8 on Grid 0");
      store.append_host_particle(0, lidx, bpos, bvel, Real(1.5), INT_UNDEFINED,
                                 PARTICLE_TYPE_SINGLE_STAR, battr);
    } else if (g == 1) {
      enzo::particles::DeletedParticleRecordPOD rec{};
      rec.id = 19;
      rec.merged_into_id = 18;
      rec.birth_time = Coord(0.40);
      rec.death_time = Coord(0.40);
      rec.stellar_mass_msun = Real(42.0);
      rec.particle_mass = Real(1.0);
      rec.lifetime = Real(0.0);
      rec.metallicity = Real(0.0);
      rec.particle_type = -PARTICLE_TYPE_SINGLE_STAR;
      rec.death_level = 0;
      rec.death_cycle = 41;
      rec.reason =
          static_cast<std::uint8_t>(enzo::particles::ParticleDeletionReason::kMergedPreBirth);
      check(store.delete_special_particle_by_id(19, rec), "Deleted merged ID 19 on Grid 1");
    } else if (g == 2) {
      store.append_host_particle(0, lidx, bpos, bvel, Real(1.2), INT_UNDEFINED, PARTICLE_TYPE_STAR,
                                 battr);
      store.append_host_particle(0, lidx, bpos, bvel, Real(0.8), INT_UNDEFINED,
                                 PARTICLE_TYPE_DARK_MATTER, battr);
    } else if (g == 3) {
      enzo::particles::DeletedParticleRecordPOD rec{};
      rec.id = 38;
      rec.merged_into_id = -1;
      rec.birth_time = Coord(0.12);
      rec.death_time = Coord(0.48);
      rec.stellar_mass_msun = Real(210.0);
      rec.particle_mass = Real(1.0);
      rec.lifetime = Real(0.36);
      rec.metallicity = Real(2.0e-6);
      rec.particle_type = PARTICLE_TYPE_SINGLE_STAR;
      rec.death_level = 0;
      rec.death_cycle = 42;
      rec.reason =
          static_cast<std::uint8_t>(enzo::particles::ParticleDeletionReason::kPairInstabilitySN);
      check(store.delete_special_particle_by_id(38, rec), "Deleted PISN ID 38 on Grid 3");
      store.append_host_particle(0, lidx, bpos, bvel, Real(1.1), INT_UNDEFINED,
                                 PARTICLE_TYPE_SINGLE_STAR, battr);
      store.append_host_particle(0, lidx, bpos, bvel, Real(1.3), INT_UNDEFINED,
                                 PARTICLE_TYPE_SINGLE_STAR, battr);
    }
  }

  store.flush_mutations(0, levels);
  CommunicationUpdateStarParticleCount(entries, &meta, kNumGrids, prev_star_counts);

  // Expected global totals regardless of 1, 2, or 4 MPI ranks:
  // Initial: 8 stars, 32 other, total 40, NextParticleID 40.
  // Deletions: 3 stars (IDs 8, 19, 38), 0 other.
  // Births: 4 stars (Grid 0: 1, Grid 2: 1, Grid 3: 2) + 1 other (Grid 2: 1) = 5 births -> IDs 40..44!
  // Final live: NumberOfStarParticles = 8 - 3 + 4 = 9; NumberOfOtherParticles = 32 + 1 = 33;
  // MetaData.NumberOfParticles = 42; NextParticleID = 45!
  check(NumberOfStarParticles == 9, "NumberOfStarParticles == 9 on all ranks");
  check(NumberOfOtherParticles == 33, "NumberOfOtherParticles == 33 on all ranks");
  check(meta.NumberOfParticles == 42, "MetaData.NumberOfParticles == 42 on all ranks");
  check(NextParticleID == 45, "Monotonic NextParticleID == 45 on all ranks (no ID reuse)");

  // Verify exact deterministic PINT IDs assigned on each grid (invariant across 1, 2, 4 ranks!).
  if (entries[0]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
    check(entries[0]->GridData->ReturnNumberOfParticles() == 10, "Grid 0 cur_np == 10");
    check(entries[0]->GridData->GetParticleNumberHost()[9] == 40,
          "Grid 0 same-grid birth assigned exact PINT 40");
  }
  if (entries[2]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
    check(entries[2]->GridData->ReturnNumberOfParticles() == 12, "Grid 2 cur_np == 12");
    check(entries[2]->GridData->GetParticleNumberHost()[10] == 41 &&
              entries[2]->GridData->GetParticleNumberHost()[11] == 42,
          "Grid 2 births assigned exact PINTs 41 and 42");
  }
  if (entries[3]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
    check(entries[3]->GridData->ReturnNumberOfParticles() == 11, "Grid 3 cur_np == 11");
    check(entries[3]->GridData->GetParticleNumberHost()[9] == 43 &&
              entries[3]->GridData->GetParticleNumberHost()[10] == 44,
          "Grid 3 births assigned exact PINTs 43 and 44");
  }

  // Write single-file-per-output deleted-particle HDF5 archive across ranks!
  int root_pid = static_cast<int>(getpid());
#ifdef USE_MPI
  MPI_Bcast(&root_pid, 1, MPI_INT, ROOT_PROCESSOR, MPI_COMM_WORLD);
#endif
  const std::string pid_tag =
      "_np" + std::to_string(NumberOfProcessors) + "_pid" + std::to_string(root_pid);
  const std::string base1 = "/tmp/test_pr10a_del" + pid_tag + "_dump1";
  const std::string del_file1 = base1 + ".deleted_particles";
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::remove(del_file1.c_str());
  }
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  check(store.write_and_clear_deleted_particles(base1.c_str(), meta) == SUCCESS,
        "write_and_clear_deleted_particles succeeded");
  check(store.pending_deleted_ledger_count() == 0, "Ledger cleared on all ranks after output");

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    const hid_t fid = H5Fopen(del_file1.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    check(fid >= 0, "Opened <output>.deleted_particles HDF5 file");
    if (fid >= 0) {
      PINT n_del = 0;
      readAttribute(fid, enzo::hdf5_mem_type<PINT>(), "NumberOfDeletedParticles", &n_del, false);
      check(n_del == 3, "NumberOfDeletedParticles attribute == 3");

      PINT ids[3] = {0, 0, 0};
      PINT merged[3] = {0, 0, 0};
      Real msun[3] = {Real(0), Real(0), Real(0)};
      std::uint8_t reasons[3] = {0, 0, 0};

      auto read_col = [&](const char *dname, hid_t mtype, void *buf) {
        const hid_t dset = H5Dopen(fid, dname);
        check(dset >= 0, dname);
        if (dset >= 0) {
          H5Dread(dset, mtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf);
          H5Dclose(dset);
        }
      };
      read_col("particle_index", enzo::hdf5_mem_type<PINT>(), ids);
      read_col("merged_into_id", enzo::hdf5_mem_type<PINT>(), merged);
      read_col("stellar_mass_msun", enzo::hdf5_mem_type<Real>(), msun);
      read_col("deletion_reason", H5T_NATIVE_UINT8, reasons);

      // Sorted by (death_time, id): (0.40, ID 19), (0.45, ID 8), (0.48, ID 38).
      check(ids[0] == 19 && ids[1] == 8 && ids[2] == 38,
            "Deleted particles sorted by (death_time, id): 19, 8, 38");
      check(merged[0] == 18 && merged[1] == -1 && merged[2] == -1,
            "merged_into_id records survivor 18 and -1 for PISNe");
      check(std::abs(static_cast<double>(msun[0] - Real(42.0))) < 1e-5 &&
                std::abs(static_cast<double>(msun[1] - Real(185.0))) < 1e-4 &&
                std::abs(static_cast<double>(msun[2] - Real(210.0))) < 1e-4,
            "True pre-explosion stellar_mass_msun preserved (never tiny_number)");
      check(reasons[0] == static_cast<std::uint8_t>(
                              enzo::particles::ParticleDeletionReason::kMergedPreBirth) &&
                reasons[1] == static_cast<std::uint8_t>(
                                  enzo::particles::ParticleDeletionReason::kPairInstabilitySN) &&
                reasons[2] == static_cast<std::uint8_t>(
                                  enzo::particles::ParticleDeletionReason::kPairInstabilitySN),
            "Deletion reasons match kMergedPreBirth and kPairInstabilitySN");

      H5Fclose(fid);
      std::remove(del_file1.c_str());
    }
  }

  // Consecutive output with 0 deletions must NOT create a second .deleted_particles file.
  meta.Time = Coord(0.6);
  const std::string base2 = "/tmp/test_pr10a_del" + pid_tag + "_dump2";
  const std::string del_file2 = base2 + ".deleted_particles";
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::remove(del_file2.c_str());
  }
  check(store.write_and_clear_deleted_particles(base2.c_str(), meta) == SUCCESS,
        "Empty ledger output succeeded");
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::FILE *fp = std::fopen(del_file2.c_str(), "rb");
    check(fp == nullptr, "No empty .deleted_particles file written when 0 deletions occurred");
    if (fp != nullptr) {
      std::fclose(fp);
      std::remove(del_file2.c_str());
    }
  }

  store.shutdown();
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    while (levels[l] != nullptr) {
      LevelHierarchyEntry *next = levels[l]->NextGridThisLevel;
      delete levels[l];
      levels[l] = next;
    }
  }
  for (int g = 0; g < kNumGrids; ++g) {
    delete entries[g]->GridData;
    delete entries[g];
  }
}

}  // namespace

int main(int argc, char *argv[]) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &MyProcessorNumber);
  MPI_Comm_size(MPI_COMM_WORLD, &NumberOfProcessors);
#else
  (void)argc;
  (void)argv;
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif

  test_simultaneous_births_deletions_and_hdf5_ledger();

  int global_fail = g_failures;
#ifdef USE_MPI
  MPI_Allreduce(&g_failures, &global_fail, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  MPI_Finalize();
#endif
  if (MyProcessorNumber == 0) {
    enzo::print("test_particle_true_deletion_ids ({} ranks): {}\n", NumberOfProcessors,
                (global_fail == 0) ? "PASS" : "FAIL");
  }
  return (global_fail == 0) ? 0 : 1;
}
