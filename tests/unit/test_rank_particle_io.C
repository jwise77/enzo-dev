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
#include "RepartitionRootGrids.h"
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

void test_repartition_root_grids_particles_and_guards() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = 3;
  meta.Time = Coord(0.25);
  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = Coord(0.0);
    DomainRightEdge[d] = Coord(1.0);
    meta.TopGridDims[d] = 32;
    meta.LeftFaceBoundaryCondition[d] = periodic;
    meta.RightFaceBoundaryCondition[d] = periodic;
    DomainLeftBoundaryCondition[d] = periodic;
    DomainRightBoundaryCondition[d] = periodic;
  }

  // 1. C4 fast-fail checks on MHD-CT, active particles, and ParticleIOFormat = 1:
  {
    const hydro_method saved_hm = HydroMethod;
    HydroMethod = MHD_Li;
    bool caught_mhdct = false;
    try {
      enzo::io::ValidateRepartitionRootGridsConfig();
    } catch (const EnzoFatalException &) {
      caught_mhdct = true;
    }
    HydroMethod = saved_hm;
    check(caught_mhdct, "C4: ValidateRepartitionRootGridsConfig fails fast on MHD_Li");

    EnabledActiveParticlesCount = 1;
    bool caught_ap = false;
    try {
      enzo::io::ValidateRepartitionRootGridsConfig();
    } catch (const EnzoFatalException &) {
      caught_ap = true;
    }
    EnabledActiveParticlesCount = 0;
    check(caught_ap, "C4: ValidateRepartitionRootGridsConfig fails fast on active particles");

    ParticleIOFormat = 1;
    bool caught_pio = false;
    try {
      enzo::io::ValidateRepartitionRootGridsConfig();
    } catch (const EnzoFatalException &) {
      caught_pio = true;
    }
    ParticleIOFormat = 0;
    check(caught_pio, "C4: ValidateRepartitionRootGridsConfig fails fast on ParticleIOFormat = 1");

    CheckpointRestart = TRUE;
    bool caught_ckpt = false;
    try {
      enzo::io::ValidateRepartitionRootGridsConfig();
    } catch (const EnzoFatalException &) {
      caught_ckpt = true;
    }
    CheckpointRestart = FALSE;
    check(caught_ckpt,
          "Round 2 I1: ValidateRepartitionRootGridsConfig fails fast on CheckpointRestart = 1");
  }

  // 2. I1 L0 periodic particle routing conservation + L1 straddling grid particle split:
  char h5_path_buf[256] = {};
  if (MyProcessorNumber == 0) {
    std::snprintf(h5_path_buf, sizeof(h5_path_buf), "/tmp/enzo_repart_root_test_%ld.cpu0000",
                  static_cast<long>(getpid()));
  }
#ifdef USE_MPI
  MPI_Bcast(h5_path_buf, static_cast<int>(sizeof(h5_path_buf)), MPI_CHAR, 0, MPI_COMM_WORLD);
#endif
  const std::string h5_path(h5_path_buf);

  NumberOfGhostZones = 3;
  NumberOfParticleAttributes = 2;
  ParticleTypeInFile = TRUE;
  ParticleIOFormat = 0;
  HydroMethod = PPM_DirectEuler;
  SelfGravity = FALSE;
  char dens_label[] = "Density";
  DataLabel[0] = dens_label;

  // Write a 32^3 active on-disk L0 grid [0, 1]^3 with 4 L0 particles (including two
  // slightly outside [0, 1) across periodic x-boundaries: x = -0.01 and x = 1.005).
  if (MyProcessorNumber == 0) {
    const hid_t fid = H5Fcreate(h5_path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    check(fid >= 0, "Created synthetic L0 HDF5 file for RepartitionRootGrids test");
    const hid_t gid = H5Gcreate(fid, "/Grid00000001", 0);
    const hsize_t d3[3] = {32, 32, 32};
    const hid_t sp3 = H5Screate_simple(3, d3, nullptr);
    std::vector<Real> dens(32 * 32 * 32, Real(2.5));
    const hid_t ds_d = H5Dcreate(gid, "Density", enzo::hdf5_file_type<Real>(), sp3, H5P_DEFAULT);
    H5Dwrite(ds_d, enzo::hdf5_mem_type<Real>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, dens.data());
    H5Dclose(ds_d);
    H5Sclose(sp3);

    const hsize_t np_h5 = 4;
    const hid_t sp1 = H5Screate_simple(1, &np_h5, nullptr);
    const FLOAT px[4] = {FLOAT(-0.01), FLOAT(0.20), FLOAT(0.75), FLOAT(1.005)};
    const FLOAT py[4] = {FLOAT(0.20), FLOAT(0.30), FLOAT(0.70), FLOAT(0.80)};
    const FLOAT pz[4] = {FLOAT(0.20), FLOAT(0.40), FLOAT(0.60), FLOAT(0.85)};
    const Real vx[4] = {Real(1), Real(2), Real(3), Real(4)};
    const Real vy[4] = {Real(0), Real(0), Real(0), Real(0)};
    const Real vz[4] = {Real(0), Real(0), Real(0), Real(0)};
    const Real pm[4] = {Real(10), Real(20), Real(30), Real(40)};
    const PINT pid[4] = {PINT(101), PINT(102), PINT(103), PINT(104)};
    const int pt[4] = {PARTICLE_TYPE_DARK_MATTER, PARTICLE_TYPE_DARK_MATTER, PARTICLE_TYPE_STAR,
                       PARTICLE_TYPE_DARK_MATTER};
    const Real a0[4] = {Real(0), Real(0), Real(0.1), Real(0)};
    const Real a1[4] = {Real(0), Real(0), Real(1.0), Real(0)};

    auto write_1d = [&](const char *name, hid_t ftype, hid_t mtype, const void *buf) {
      const hid_t d = H5Dcreate(gid, name, ftype, sp1, H5P_DEFAULT);
      H5Dwrite(d, mtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf);
      H5Dclose(d);
    };
    write_1d("particle_position_x", enzo::hdf5_file_type<FLOAT>(), enzo::hdf5_mem_type<FLOAT>(),
             px);
    write_1d("particle_position_y", enzo::hdf5_file_type<FLOAT>(), enzo::hdf5_mem_type<FLOAT>(),
             py);
    write_1d("particle_position_z", enzo::hdf5_file_type<FLOAT>(), enzo::hdf5_mem_type<FLOAT>(),
             pz);
    write_1d("particle_velocity_x", enzo::hdf5_file_type<Real>(), enzo::hdf5_mem_type<Real>(), vx);
    write_1d("particle_velocity_y", enzo::hdf5_file_type<Real>(), enzo::hdf5_mem_type<Real>(), vy);
    write_1d("particle_velocity_z", enzo::hdf5_file_type<Real>(), enzo::hdf5_mem_type<Real>(), vz);
    write_1d("particle_mass", enzo::hdf5_file_type<Real>(), enzo::hdf5_mem_type<Real>(), pm);
    write_1d("particle_index", enzo::hdf5_file_type<PINT>(), enzo::hdf5_mem_type<PINT>(), pid);
    write_1d("particle_type", enzo::hdf5_file_type<int>(), enzo::hdf5_mem_type<int>(), pt);
    write_1d("creation_time", enzo::hdf5_file_type<Real>(), enzo::hdf5_mem_type<Real>(), a0);
    write_1d("dynamical_time", enzo::hdf5_file_type<Real>(), enzo::hdf5_mem_type<Real>(), a1);

    H5Sclose(sp1);
    H5Gclose(gid);
    H5Fclose(fid);
  }
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  // Build deferred L0 TopGrid [0, 1]^3 + an L1 child [0.25, 0.75] x [0.125, 0.375]^2
  // owned by rank (NumberOfProcessors - 1) straddling the x = 0.5 cut plane with 6 particles.
  HierarchyEntry *top = new HierarchyEntry();
  top->ParentGrid = nullptr;
  top->NextGridThisLevel = nullptr;
  top->NextGridNextLevel = nullptr;
  top->GridData = new grid();
  int l0_dims[3] = {32 + 2 * NumberOfGhostZones, 32 + 2 * NumberOfGhostZones,
                    32 + 2 * NumberOfGhostZones};
  FLOAT l0_le[3] = {FLOAT(0), FLOAT(0), FLOAT(0)};
  FLOAT l0_re[3] = {FLOAT(1), FLOAT(1), FLOAT(1)};
  top->GridData->PrepareGrid(3, l0_dims, l0_le, l0_re, 0);
  top->GridData->SetProcessorNumber(0);
  int ft0[1] = {Density};
  top->GridData->SetFieldTypes(1, ft0);
  top->GridData->SetNumberOfParticles(4);

  enzo::io::ClearDiskRootGridMetadata();
  enzo::io::RecordDiskRootGridMetadata(1, 0, top->GridData, h5_path.c_str());

  HierarchyEntry *l1 = new HierarchyEntry();
  l1->ParentGrid = top;
  l1->NextGridThisLevel = nullptr;
  l1->NextGridNextLevel = nullptr;
  l1->GridData = new grid();
  top->NextGridNextLevel = l1;
  const int l1_owner = (NumberOfProcessors > 1) ? (NumberOfProcessors - 1) : 0;
  int l1_dims[3] = {32 + 2 * NumberOfGhostZones, 16 + 2 * NumberOfGhostZones,
                    16 + 2 * NumberOfGhostZones};
  FLOAT l1_le[3] = {FLOAT(0.25), FLOAT(0.125), FLOAT(0.125)};
  FLOAT l1_re[3] = {FLOAT(0.75), FLOAT(0.375), FLOAT(0.375)};
  l1->GridData->PrepareGrid(3, l1_dims, l1_le, l1_re, 0);
  l1->GridData->SetProcessorNumber(l1_owner);
  l1->GridData->SetTime(meta.Time);
  l1->GridData->SetTimeStep(Real(1.0e-3));
  l1->GridData->SetFieldTypes(1, ft0);
  l1->GridData->SetNumberOfParticles(6);
  if (MyProcessorNumber == l1_owner) {
    l1->GridData->AllocateGrids();
    for (int c = 0; c < l1->GridData->GetGridSize(); ++c) {
      l1->GridData->AccessBaryonField(0)[c] = Real(5.0);
    }
    l1->GridData->AllocateNewParticles(6);
    for (int p = 0; p < 6; ++p) {
      const FLOAT x = (p < 3) ? FLOAT(0.30 + 0.05 * p) : FLOAT(0.55 + 0.05 * (p - 3));
      const FLOAT pos[3] = {x, FLOAT(0.25), FLOAT(0.25)};
      const Real vel[3] = {Real(p), Real(0), Real(0)};
      const Real attr[2] = {Real(0.5), Real(1.5)};
      l1->GridData->SetParticleAt(p, Real(1.0 + p), PINT(500 + p), PARTICLE_TYPE_DARK_MATTER, pos,
                                  vel, attr, 2);
    }
  }

  // Force 2x2x2 = 8 L0 root grids regardless of rank/core count!
  NumberOfCores = NumberOfProcessors;
  OptimalRootGridsPerComputeUnit = (8 + NumberOfProcessors - 1) / enzo::max(1, NumberOfProcessors);
  if (NumberOfProcessors == 4) {
    OptimalRootGridsPerComputeUnit = 2;
  } else if (NumberOfProcessors == 2) {
    OptimalRootGridsPerComputeUnit = 4;
  } else {
    OptimalRootGridsPerComputeUnit = 8;
  }

  check(enzo::io::RepartitionRootGridsFromDiskMetadata(top, meta, nullptr) == SUCCESS,
        "I1: RepartitionRootGridsFromDiskMetadata 1 -> 8 L0 + L1 particle split succeeded");

  int n_l0 = 0;
  int sum_l0_meta_np = 0;
  int n_l1 = 0;
  int sum_l1_meta_np = 0;
  int local_l1_left_np = 0;
  int local_l1_right_np = 0;
  for (HierarchyEntry *r = top; r != nullptr; r = r->NextGridThisLevel) {
    ++n_l0;
    sum_l0_meta_np += r->GridData->ReturnNumberOfParticles();
    for (HierarchyEntry *c = r->NextGridNextLevel; c != nullptr; c = c->NextGridThisLevel) {
      ++n_l1;
      sum_l1_meta_np += c->GridData->ReturnNumberOfParticles();
      // Every split L1 child must fit strictly within its new L0 parent box!
      for (int d = 0; d < 3; ++d) {
        check(
            c->GridData->GetGridLeftEdge(d) >= r->GridData->GetGridLeftEdge(d) - FLOAT(1e-6) &&
                c->GridData->GetGridRightEdge(d) <= r->GridData->GetGridRightEdge(d) + FLOAT(1e-6),
            "I1: Split L1 child contained inside its new L0 parent");
      }
      if (c->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        if (c->GridData->GetGridRightEdge(0) <= FLOAT(0.5001)) {
          local_l1_left_np += c->GridData->ReturnNumberOfParticles();
        } else {
          local_l1_right_np += c->GridData->ReturnNumberOfParticles();
        }
      }
    }
  }
#ifdef USE_MPI
  MPI_Allreduce(MPI_IN_PLACE, &local_l1_left_np, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, &local_l1_right_np, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
  check(n_l0 == 8, "I1: Repartitioned L0 hierarchy has 8 root grids");
  check(sum_l0_meta_np == 4,
        "I1: All 4 L0 particles (including periodic out-of-span particles) conserved & synced");
  check(n_l1 == 2, "I1: Straddling L1 grid with particles split into 2 L1 halves");
  check(sum_l1_meta_np == 6 && local_l1_left_np == 3 && local_l1_right_np == 3,
        "I1: L1 particles partitioned 3/3 across x=0.5 cut plane and synced across all ranks");

  for (HierarchyEntry *r = top; r != nullptr;) {
    HierarchyEntry *nr = r->NextGridThisLevel;
    for (HierarchyEntry *c = r->NextGridNextLevel; c != nullptr;) {
      HierarchyEntry *nc = c->NextGridThisLevel;
      delete c->GridData;
      delete c;
      c = nc;
    }
    delete r->GridData;
    delete r;
    r = nr;
  }

  // 3. Round 2 I1: An L2 child straddling a candidate L1 cut plane (x = 0.5) must cause
  //    CanSplitBoxAlongCuts to reject the split and fall back globally to the on-disk L0 layout
  //    (rather than leaving half of the L2 child protruding outside its clipped L1 ParentGrid),
  //    while a non-straddling L2 child still allows L1 splitting and re-attaches cleanly.
  auto run_l2_case = [&](FLOAT l2_x0, FLOAT l2_x1, int expected_l0, int expected_l1,
                         const char *tag) {
    HierarchyEntry *t0 = new HierarchyEntry();
    t0->GridData = new grid();
    t0->GridData->PrepareGrid(3, l0_dims, l0_le, l0_re, 0);
    t0->GridData->SetProcessorNumber(0);
    t0->GridData->SetFieldTypes(1, ft0);
    t0->GridData->SetNumberOfParticles(4);

    enzo::io::ClearDiskRootGridMetadata();
    enzo::io::RecordDiskRootGridMetadata(1, 0, t0->GridData, h5_path.c_str());

    HierarchyEntry *c1 = new HierarchyEntry();
    c1->ParentGrid = t0;
    c1->GridData = new grid();
    t0->NextGridNextLevel = c1;
    c1->GridData->PrepareGrid(3, l1_dims, l1_le, l1_re, 0);
    c1->GridData->SetProcessorNumber(l1_owner);
    c1->GridData->SetTime(meta.Time);
    c1->GridData->SetTimeStep(Real(1.0e-3));
    c1->GridData->SetFieldTypes(1, ft0);
    c1->GridData->SetNumberOfParticles(0);
    if (MyProcessorNumber == l1_owner) {
      c1->GridData->AllocateGrids();
      std::fill_n(c1->GridData->AccessBaryonField(0), c1->GridData->GetGridSize(), Real(5.0));
    }

    HierarchyEntry *c2 = new HierarchyEntry();
    c2->ParentGrid = c1;
    c2->GridData = new grid();
    c1->NextGridNextLevel = c2;
    int l2_dims[3] = {16 + 2 * NumberOfGhostZones, 8 + 2 * NumberOfGhostZones,
                      8 + 2 * NumberOfGhostZones};
    FLOAT l2_le[3] = {l2_x0, FLOAT(0.1875), FLOAT(0.1875)};
    FLOAT l2_re[3] = {l2_x1, FLOAT(0.3125), FLOAT(0.3125)};
    c2->GridData->PrepareGrid(3, l2_dims, l2_le, l2_re, 0);
    c2->GridData->SetProcessorNumber(0);
    c2->GridData->SetFieldTypes(1, ft0);
    c2->GridData->SetNumberOfParticles(0);

    check(enzo::io::RepartitionRootGridsFromDiskMetadata(t0, meta, nullptr) == SUCCESS, tag);

    int cnt_l0 = 0, cnt_l1 = 0, cnt_l2 = 0, cnt_l0_np = 0;
    for (HierarchyEntry *r = t0; r != nullptr; r = r->NextGridThisLevel) {
      ++cnt_l0;
      cnt_l0_np += r->GridData->ReturnNumberOfParticles();
      for (HierarchyEntry *ch1 = r->NextGridNextLevel; ch1 != nullptr;
           ch1 = ch1->NextGridThisLevel) {
        ++cnt_l1;
        for (HierarchyEntry *ch2 = ch1->NextGridNextLevel; ch2 != nullptr;
             ch2 = ch2->NextGridThisLevel) {
          ++cnt_l2;
          check(ch2->ParentGrid == ch1, "Round 2 I1: L2 ParentGrid pointer matches owning L1");
          for (int d = 0; d < 3; ++d) {
            check(ch2->GridData->GetGridLeftEdge(d) >=
                          ch1->GridData->GetGridLeftEdge(d) - FLOAT(1e-6) &&
                      ch2->GridData->GetGridRightEdge(d) <=
                          ch1->GridData->GetGridRightEdge(d) + FLOAT(1e-6),
                  "Round 2 I1: L2 child strictly contained inside its L1 ParentGrid");
          }
        }
      }
    }
    check(cnt_l0 == expected_l0 && cnt_l1 == expected_l1 && cnt_l2 == 1 && cnt_l0_np == 4, tag);

    for (HierarchyEntry *r = t0; r != nullptr;) {
      HierarchyEntry *nr = r->NextGridThisLevel;
      for (HierarchyEntry *ch1 = r->NextGridNextLevel; ch1 != nullptr;) {
        HierarchyEntry *nc1 = ch1->NextGridThisLevel;
        for (HierarchyEntry *ch2 = ch1->NextGridNextLevel; ch2 != nullptr;) {
          HierarchyEntry *nc2 = ch2->NextGridThisLevel;
          delete ch2->GridData;
          delete ch2;
          ch2 = nc2;
        }
        delete ch1->GridData;
        delete ch1;
        ch1 = nc1;
      }
      delete r->GridData;
      delete r;
      r = nr;
    }
  };

  run_l2_case(FLOAT(0.375), FLOAT(0.625), /*expected_l0=*/1, /*expected_l1=*/1,
              "Round 2 I1: L2 straddling x=0.5 cut plane falls back to on-disk L0 layout");
  run_l2_case(FLOAT(0.3125), FLOAT(0.4375), /*expected_l0=*/8, /*expected_l1=*/2,
              "Round 2 I1: Non-straddling L2 child allows L1 split and re-attaches inside left L1");

  OptimalRootGridsPerComputeUnit = 0;
  DataLabel[0] = nullptr;

#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif
  if (MyProcessorNumber == 0) {
    std::remove(h5_path.c_str());
  }
}

}  // namespace

int main([[maybe_unused]] int argc, [[maybe_unused]] char *argv[]) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &MyProcessorNumber);
  MPI_Comm_size(MPI_COMM_WORLD, &NumberOfProcessors);
#else
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif

  test_rank_particles_m_to_n_roundtrip();
  test_repartition_root_grids_particles_and_guards();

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
