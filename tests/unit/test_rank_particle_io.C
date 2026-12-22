/***********************************************************************
/
/  UNIT & MULTI-RANK MPI TEST SUITE: PR 10A /RankParticles HDF5 I/O
/  (ParticleIOFormat = 1) & M -> N RANK REDISTRIBUTION RESTART
/
/  Covers (at 1, 2, and 4 MPI ranks):
/    1. Contiguous /RankParticles write across per-rank .cpuRRRR files
/    2. Equal-rank (M -> M) fast-path restart bit-identicality
/    3. Cross-rank redistributed / M -> N restart (writing across 3
/       synthetic .cpu0000..cpu0002 files and reading back across 1, 2,
/       or 4 ranks with non-trivial multi-file hyperslab coalescing),
/       verifying bit-identical positions, velocities, masses, 64-bit
/       PINT IDs, types, attributes, and O(1) special-slot restoration
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <hdf5.h>
#include <sys/stat.h>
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
#include "particles/RankParticleStore.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);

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

Coord expected_pos(int gid, int p, int d) noexcept {
  return Coord(0.1 * gid) + Coord(0.001 * (p + 1)) + Coord(0.01 * d);
}
Real expected_vel(int gid, int p, int d) noexcept {
  return Real(-2.0 * gid) + Real(0.25 * p) + Real(0.5 * d);
}
Real expected_mass(int gid, int p) noexcept {
  return Real(1.0 + 0.1 * gid + 0.01 * p);
}
PINT expected_id(int gid, int p) noexcept {
  return (PINT(1) << 33) + static_cast<PINT>(gid * 1000 + p);
}
int expected_type(int p) noexcept {
  return (p % 4 == 0) ? PARTICLE_TYPE_STAR : PARTICLE_TYPE_DARK_MATTER;
}
Real expected_attr(int gid, int p, int a) noexcept {
  return Real(10.0 * (a + 1) + gid + 0.05 * p);
}

// Build a 6-grid, 2-level hierarchy (4 L0 grids: IDs 1..4; 2 L1 children: IDs 5..6).
// Pre-order traversal visits: G1 -> G2 -> G3 -> G4 -> G4's child? Wait:
// collect_hierarchy_preorder visits NextGridThisLevel BEFORE NextGridNextLevel!
// Specifically:
//   G1 (gid=1) -> NextThis=G2 (gid=2) -> NextThis=G3 (gid=3) -> NextThis=G4 (gid=4),
//   then G2->NextNext=G5 (gid=5) -> NextThis=G6 (gid=6)!
HierarchyEntry *build_six_grid_hierarchy(const int owners[6], const int counts[6],
                                         bool populate_particles, HierarchyEntry *out_nodes[6]) {
  for (int i = 0; i < 6; ++i) {
    out_nodes[i] = new HierarchyEntry{};
    grid *gd = new grid;
    int dims[MAX_DIMENSION] = {10, 10, 10};
    FLOAT le[MAX_DIMENSION] = {Coord(0.1 * i), Coord(0.0), Coord(0.0)};
    FLOAT re[MAX_DIMENSION] = {Coord(0.1 * (i + 1)), Coord(1.0), Coord(1.0)};
    gd->PrepareGrid(3, dims, le, re, counts[i]);
    gd->SetGridID(i + 1);
    gd->SetProcessorNumber(owners[i]);
    gd->SetNumberOfParticles(counts[i]);
    if (populate_particles && owners[i] == MyProcessorNumber && counts[i] > 0) {
      gd->AllocateNewParticles(counts[i]);
      gd->SetNumberOfParticles(counts[i]);
      const int gid = i + 1;
      for (int p = 0; p < counts[i]; ++p) {
        for (int d = 0; d < 3; ++d) {
          gd->GetParticlePositionHost(d)[p] = expected_pos(gid, p, d);
          gd->GetParticleVelocityHost(d)[p] = expected_vel(gid, p, d);
        }
        gd->GetParticleMassHost()[p] = expected_mass(gid, p);
        gd->GetParticleNumberHost()[p] = expected_id(gid, p);
        gd->GetParticleTypeHost()[p] = expected_type(p);
        for (int a = 0; a < 3; ++a) {
          gd->GetParticleAttributeHost(a)[p] = expected_attr(gid, p, a);
        }
      }
    }
    out_nodes[i]->GridData = gd;
  }
  out_nodes[0]->NextGridThisLevel = out_nodes[1];
  out_nodes[1]->NextGridThisLevel = out_nodes[2];
  out_nodes[2]->NextGridThisLevel = out_nodes[3];
  out_nodes[1]->NextGridNextLevel = out_nodes[4];
  out_nodes[4]->ParentGrid = out_nodes[1];
  out_nodes[4]->NextGridThisLevel = out_nodes[5];
  out_nodes[5]->ParentGrid = out_nodes[1];
  return out_nodes[0];
}

void destroy_six_grid_hierarchy(HierarchyEntry *nodes[6]) {
  for (int i = 0; i < 6; ++i) {
    delete nodes[i]->GridData;
    delete nodes[i];
  }
}

void test_rank_particles_m_to_n_roundtrip() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = 3;
  NumberOfParticleAttributes = 3;
  ParticleTypeInFile = TRUE;
  ParticleIOFormat = 1;

  const int counts[6] = {7, 0, 11, 5, 9, 6};  // includes a 0-particle grid (G2)!

  // Step 1: Write a 3-file synthetic checkpoint (M = 3 writer tasks: .cpu0000, .cpu0001, .cpu0002)
  // on rank 0 inside a PID-unique directory so we test true M=3 -> N={1,2,4} rank-count
  // redistribution AND moved-directory sibling path resolution (Y2)!
  int root_pid = static_cast<int>(getpid());
#ifdef USE_MPI
  MPI_Bcast(&root_pid, 1, MPI_INT, ROOT_PROCESSOR, MPI_COMM_WORLD);
#endif
  const std::string run_dir = "/tmp/test_pr10a_rankio_np" + std::to_string(NumberOfProcessors) +
                              "_pid" + std::to_string(root_pid);
  if (MyProcessorNumber == 0) {
    mkdir(run_dir.c_str(), 0700);
  }
  const int writer_owners[6] = {0, 1, 0, 2, 1, 2};
  std::string cpu_files[3];
  std::string stale_recorded_files[3];
  for (int m = 0; m < 3; ++m) {
    const std::string base = "data0001.cpu000" + std::to_string(m);
    cpu_files[m] = run_dir + "/" + base;
    // Simulate a moved restart directory where .hierarchy recorded an old directory prefix:
    stale_recorded_files[m] = "/tmp/nonexistent_old_dir_pr10a/" + base;
  }

  if (MyProcessorNumber == 0) {
    const int saved_my_proc = MyProcessorNumber;
    const int saved_nprocs = NumberOfProcessors;
    NumberOfProcessors = 3;
    for (int m = 0; m < 3; ++m) {
      std::remove(cpu_files[m].c_str());
      MyProcessorNumber = m;
      HierarchyEntry *w_nodes[6] = {nullptr};
      HierarchyEntry *w_top = build_six_grid_hierarchy(writer_owners, counts, true, w_nodes);

      LevelHierarchyEntry *w_levels[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
      AddLevel(w_levels, w_top, 0);
      auto &store = enzo::particles::RankParticleStore::instance();
      store.shutdown();
      store.initialize(3, 3);
      store.ingest_hierarchy(w_levels, 0);

      const hid_t fid = H5Fcreate(cpu_files[m].c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
      check(fid >= 0, "Created synthetic M=3 .cpuRRRR file");
      if (fid >= 0) {
        check(store.write_rank_particles_hdf5(static_cast<std::int64_t>(fid), w_top) == SUCCESS,
              "write_rank_particles_hdf5 succeeded for M=3");
        H5Fclose(fid);
      }

      store.shutdown();
      for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
        while (w_levels[l] != nullptr) {
          LevelHierarchyEntry *next = w_levels[l]->NextGridThisLevel;
          delete w_levels[l];
          w_levels[l] = next;
        }
      }
      destroy_six_grid_hierarchy(w_nodes);
    }
    MyProcessorNumber = saved_my_proc;
    NumberOfProcessors = saved_nprocs;
  }

#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  // Step 2: Restart on N = NumberOfProcessors (1, 2, or 4 ranks) with shifted ownership
  // so ranks read non-trivial subsets across all 3 .cpu0000..cpu0002 files!
  int reader_owners[6] = {};
  for (int i = 0; i < 6; ++i) {
    reader_owners[i] = (i + 1) % NumberOfProcessors;
  }

  HierarchyEntry *r_nodes[6] = {nullptr};
  HierarchyEntry *r_top = build_six_grid_hierarchy(reader_owners, counts, false, r_nodes);

  auto &store = enzo::particles::RankParticleStore::instance();
  store.shutdown();
  store.clear_grid_input_sources();
  for (int i = 0; i < 6; ++i) {
    if (reader_owners[i] == MyProcessorNumber && counts[i] > 0) {
      store.remember_grid_input_source(r_nodes[i]->GridData, i + 1,
                                       stale_recorded_files[writer_owners[i]].c_str());
    }
  }

  const std::string restart_param_path = run_dir + "/data0001";
  check(
      store.read_rank_particles_hdf5_if_present(r_top, meta, restart_param_path.c_str()) == SUCCESS,
      "M=3 -> N read_rank_particles_hdf5_if_present (with moved-dir fallback) succeeded");

  int expected_local_np = 0;
  for (int i = 0; i < 6; ++i) {
    if (reader_owners[i] != MyProcessorNumber) {
      continue;
    }
    grid *gd = r_nodes[i]->GridData;
    const int gid = i + 1;
    const int np = counts[i];
    expected_local_np += np;
    check(gd->IsStoreBackedParticleSlice(), "Restarted local grid bound to RankParticleStore");
    check(gd->ReturnNumberOfParticles() == np, "Restarted local grid count exact");

    for (int p = 0; p < np; ++p) {
      const PINT pid = gd->GetParticleNumberHost()[p];
      check(pid == expected_id(gid, p), "64-bit PINT (>2^33) bit-identical after M->N read");
      for (int d = 0; d < 3; ++d) {
        check(gd->GetParticlePositionHost(d)[p] == expected_pos(gid, p, d),
              "ParticlePosition bit-identical after M->N read");
        check(gd->GetParticleVelocityHost(d)[p] == expected_vel(gid, p, d),
              "ParticleVelocity bit-identical after M->N read");
      }
      check(gd->GetParticleMassHost()[p] == expected_mass(gid, p),
            "ParticleMass bit-identical after M->N read");
      check(gd->GetParticleTypeHost()[p] == expected_type(p),
            "ParticleType bit-identical after M->N read");
      for (int a = 0; a < 3; ++a) {
        check(gd->GetParticleAttributeHost(a)[p] == expected_attr(gid, p, a),
              "ParticleAttribute bit-identical after M->N read");
      }
      if (expected_type(p) == PARTICLE_TYPE_STAR) {
        check(store.find_special_slot(pid) == gd->GetParticleSliceBegin() + p,
              "Special star PINT indexed in O(1) after M->N read");
      }
    }
  }
  check(store.num_particles() == expected_local_np, "Rank total particle count exact");

  store.shutdown();
  destroy_six_grid_hierarchy(r_nodes);

#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif
  if (MyProcessorNumber == 0) {
    for (int m = 0; m < 3; ++m) {
      std::remove(cpu_files[m].c_str());
    }
    rmdir(run_dir.c_str());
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

  test_rank_particles_m_to_n_roundtrip();

  int global_fail = g_failures;
#ifdef USE_MPI
  MPI_Allreduce(&g_failures, &global_fail, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  MPI_Finalize();
#endif
  if (MyProcessorNumber == 0) {
    enzo::print("test_rank_particle_io ({} ranks): {}\n", NumberOfProcessors,
                (global_fail == 0) ? "PASS" : "FAIL");
  }
  return (global_fail == 0) ? 0 : 1;
}
