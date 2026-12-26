/***********************************************************************
/
/  UNIT & MULTI-RANK MPI/GPU TEST SUITE: PR 10B RANKPARTICLEREBIN & NBX
/
/  Covers (at 1, 2, and 4 MPI ranks on CPU & discrete GPU):
/    1. Coarse prefix [0, level_offsets_[1]) invariance during fine-level
/       RebinAndMigrateRankParticles(min_level=1), subcycling boundary
/       retention, periodic wrap, L0/L1/L2 refinement mass scaling (8x / 1/8x),
/       and 1P == 2P == 4P rank-invariant particle ownership & kinematics
/    2. Split-phase ClassifySubgridParticles -> post-classify LoadBalancing
/       processor reassignment -> single-hop CommitClassifiedParticles
/    3. Static-nested subgrid staging (keep_local_on_static = true -> false)
/       binding zero-copy proxy slices with 0 premature MPI hops
/    4. 30-bit 3D Morton radix sorting (count >= 64) vs. exact arrival-order
/       preservation + special_id_to_slot_ consistency
/    5. Discrete GPU residency & zero-host-bounce permutation verification
/    6. Whole-grid MigrateLoadBalancedGridSlices batch CSR splicing with
/       live finer-level tail preservation
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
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
#include "EnzoTarget.h"
#include "ActiveParticle.h"
#include "ActiveParticle_SmartStar.h"
#include "mpi/EnzoMpi.h"
#include "particles/RankActiveParticleTable.h"
#include "particles/RankParticleRebin.h"
#include "particles/RankParticleStore.h"

int SetDefaultGlobalValues(TopGridData &MetaData);

void my_exit(int status) {
  std::exit(status);
}

#define CHECK(cond)                                                                 \
  do {                                                                              \
    if (!(cond)) {                                                                  \
      std::fprintf(stderr, "[rank %d] CHECK FAILED at %s:%d: %s\n",                 \
                   static_cast<int>(MyProcessorNumber), __FILE__, __LINE__, #cond); \
      std::abort();                                                                 \
    }                                                                               \
  } while (0)

namespace {

inline std::uint32_t ref_dilate10(std::uint32_t x) noexcept {
  x &= 0x000003FFu;
  x = (x | (x << 16)) & 0x030000FFu;
  x = (x | (x << 8)) & 0x0300F00Fu;
  x = (x | (x << 4)) & 0x030C30C3u;
  x = (x | (x << 2)) & 0x09249249u;
  return x;
}

inline std::uint32_t ref_morton30(const Coord pos[3], grid &g) noexcept {
  std::uint32_t ic[3] = {0u, 0u, 0u};
  for (int d = 0; d < 3; ++d) {
    const int adim = g.GetGridEndIndex(d) - g.GetGridStartIndex(d) + 1;
    const Coord cw = g.GetCellWidthSafe(d);
    const Real inv_dx = static_cast<Real>(Coord(1.0) / cw);
    const Real rel = static_cast<Real>(pos[d] - g.GetGridLeftEdge(d)) * inv_dx;
    int idx = static_cast<int>(rel);
    if (idx < 0) {
      idx = 0;
    } else if (idx >= adim) {
      idx = adim - 1;
    }
    ic[d] = static_cast<std::uint32_t>(idx);
  }
  return ref_dilate10(ic[0]) | (ref_dilate10(ic[1]) << 1) | (ref_dilate10(ic[2]) << 2);
}

void init_grid_box(grid &g, int proc, int gid, const int active_dims[3], const FLOAT left[3],
                   const FLOAT right[3]) {
  const int ngh = NumberOfGhostZones;
  int dims[3] = {active_dims[0] + 2 * ngh, active_dims[1] + 2 * ngh, active_dims[2] + 2 * ngh};
  g.SetProcessorNumber(proc);
  g.SetGridID(gid);
  g.PrepareGrid(3, dims, const_cast<FLOAT *>(left), const_cast<FLOAT *>(right), 0);
}

struct GlobalParticleSnap {
  PINT id;
  int level;
  int grid_id;
  int type;
  Coord pos[3];
  Real vel[3];
  Real mass;
  Real attr0;
};

std::vector<GlobalParticleSnap> gather_all_store_particles(LevelHierarchyEntry *LevelArray[]) {
  auto &store = enzo::particles::RankParticleStore::instance();
  store.require_on_host(0, enzo::target::AccessMode::kReadOnly);

  std::vector<GlobalParticleSnap> local_snaps;
  for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    for (LevelHierarchyEntry *le = LevelArray[lvl]; le != nullptr; le = le->NextGridThisLevel) {
      grid *g = le->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      const int np = g->ReturnNumberOfParticles();
      for (int i = 0; i < np; ++i) {
        GlobalParticleSnap s{};
        s.id = g->GetParticleNumberHost()[i];
        s.level = lvl;
        s.grid_id = g->GetGridID();
        s.type = g->GetParticleTypeHost()[i];
        for (int d = 0; d < 3; ++d) {
          s.pos[d] = g->GetParticlePositionHost(d)[i];
          s.vel[d] = g->GetParticleVelocityHost(d)[i];
        }
        s.mass = g->GetParticleMassHost()[i];
        s.attr0 = (NumberOfParticleAttributes > 0 && g->GetParticleAttributeHost(0) != nullptr)
                      ? g->GetParticleAttributeHost(0)[i]
                      : Real(0);
        local_snaps.push_back(s);
      }
    }
  }

  std::vector<GlobalParticleSnap> all_snaps;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    const int loc_n = static_cast<int>(local_snaps.size());
    std::vector<int> counts(static_cast<std::size_t>(NumberOfProcessors), 0);
    MPI_Allgather(&loc_n, 1, MPI_INT, counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    std::vector<int> byte_counts(static_cast<std::size_t>(NumberOfProcessors), 0);
    std::vector<int> byte_displs(static_cast<std::size_t>(NumberOfProcessors), 0);
    int tot = 0;
    for (int r = 0; r < NumberOfProcessors; ++r) {
      byte_displs[static_cast<std::size_t>(r)] = tot * static_cast<int>(sizeof(GlobalParticleSnap));
      byte_counts[static_cast<std::size_t>(r)] =
          counts[static_cast<std::size_t>(r)] * static_cast<int>(sizeof(GlobalParticleSnap));
      tot += counts[static_cast<std::size_t>(r)];
    }
    all_snaps.resize(static_cast<std::size_t>(tot));
    MPI_Allgatherv(local_snaps.data(), loc_n * static_cast<int>(sizeof(GlobalParticleSnap)),
                   MPI_BYTE, all_snaps.data(), byte_counts.data(), byte_displs.data(), MPI_BYTE,
                   MPI_COMM_WORLD);
  } else
#endif
  {
    all_snaps = local_snaps;
  }

  std::sort(all_snaps.begin(), all_snaps.end(),
            [](const GlobalParticleSnap &a, const GlobalParticleSnap &b) { return a.id < b.id; });
  return all_snaps;
}

// ============================================================================
// Test 1: Prefix invariance (min_level=1), subcycling retention, periodic wrap,
//         multi-level mass scaling (L0/L1/L2), and multi-rank NBX placement
// ============================================================================
void test_multilevel_prefix_invariance_and_nbx(const TopGridData &meta) {
  // 4 L0 grids split 1 x 2 x 2 across y and z (matches Enzo_Dims_create(4, 3) reversed).
  const int ad_l0[3] = {16, 8, 8};
  const int ad_l1[3] = {8, 8, 8};
  const int ad_l2[3] = {8, 8, 8};

  grid l0[4], l1[2], l2[1];
  HierarchyEntry he_l0[4], he_l1[2], he_l2[1];
  LevelHierarchyEntry le_l0[4], le_l1[2], le_l2[1];
  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {nullptr};

  for (int i = 0; i < 4; ++i) {
    const int iy = i % 2;
    const int iz = i / 2;
    const FLOAT gl[3] = {FLOAT(0.0), FLOAT(0.5 * iy), FLOAT(0.5 * iz)};
    const FLOAT gr[3] = {FLOAT(1.0), FLOAT(0.5 * (iy + 1)), FLOAT(0.5 * (iz + 1))};
    init_grid_box(l0[i], i % NumberOfProcessors, i, ad_l0, gl, gr);
    he_l0[i].GridData = &l0[i];
    he_l0[i].ParentGrid = nullptr;
    he_l0[i].NextGridThisLevel = (i + 1 < 4) ? &he_l0[i + 1] : nullptr;
    he_l0[i].NextGridNextLevel = nullptr;
    le_l0[i].GridData = &l0[i];
    le_l0[i].GridHierarchyEntry = &he_l0[i];
    le_l0[i].NextGridThisLevel = (i + 1 < 4) ? &le_l0[i + 1] : nullptr;
  }

  // L1[0] inside L0[0] ([0.25, 0.5] x [0.25, 0.5] x [0.25, 0.5]), owned by rank (1 % P)
  // L1[1] inside L0[1] ([0.25, 0.5] x [0.50, 0.75] x [0.25, 0.5]), owned by rank (2 % P)
  {
    const FLOAT l10_l[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
    const FLOAT l10_r[3] = {FLOAT(0.50), FLOAT(0.50), FLOAT(0.50)};
    init_grid_box(l1[0], 1 % NumberOfProcessors, 0, ad_l1, l10_l, l10_r);
    he_l0[0].NextGridNextLevel = &he_l1[0];
    he_l1[0].GridData = &l1[0];
    he_l1[0].ParentGrid = &he_l0[0];
    he_l1[0].NextGridThisLevel = nullptr;
    he_l1[0].NextGridNextLevel = &he_l2[0];

    const FLOAT l11_l[3] = {FLOAT(0.25), FLOAT(0.50), FLOAT(0.25)};
    const FLOAT l11_r[3] = {FLOAT(0.50), FLOAT(0.75), FLOAT(0.50)};
    init_grid_box(l1[1], 2 % NumberOfProcessors, 1, ad_l1, l11_l, l11_r);
    he_l0[1].NextGridNextLevel = &he_l1[1];
    he_l1[1].GridData = &l1[1];
    he_l1[1].ParentGrid = &he_l0[1];
    he_l1[1].NextGridThisLevel = nullptr;
    he_l1[1].NextGridNextLevel = nullptr;

    le_l1[0].GridData = &l1[0];
    le_l1[0].GridHierarchyEntry = &he_l1[0];
    le_l1[0].NextGridThisLevel = &le_l1[1];
    le_l1[1].GridData = &l1[1];
    le_l1[1].GridHierarchyEntry = &he_l1[1];
    le_l1[1].NextGridThisLevel = nullptr;
  }

  // L2[0] inside L1[0] ([0.375, 0.50] x [0.375, 0.50] x [0.375, 0.50]), owned by rank (3 % P)
  {
    const FLOAT l20_l[3] = {FLOAT(0.375), FLOAT(0.375), FLOAT(0.375)};
    const FLOAT l20_r[3] = {FLOAT(0.500), FLOAT(0.500), FLOAT(0.500)};
    init_grid_box(l2[0], 3 % NumberOfProcessors, 0, ad_l2, l20_l, l20_r);
    he_l2[0].GridData = &l2[0];
    he_l2[0].ParentGrid = &he_l1[0];
    he_l2[0].NextGridThisLevel = nullptr;
    he_l2[0].NextGridNextLevel = nullptr;

    le_l2[0].GridData = &l2[0];
    le_l2[0].GridHierarchyEntry = &he_l2[0];
    le_l2[0].NextGridThisLevel = nullptr;
  }

  LevelArray[0] = &le_l0[0];
  LevelArray[1] = &le_l1[0];
  LevelArray[2] = &le_l2[0];

  // Populate canary L0 particles on L0[0] (including a special STAR particle ID=101,
  // and a periodic-wrap particle ID=102 at z = -0.04 -> wraps to z = 0.96 -> L0[2]).
  if (l0[0].ReturnProcessorNumber() == MyProcessorNumber) {
    l0[0].AllocateNewParticles(2);
    l0[0].SetNumberOfParticles(2);
    l0[0].GetParticleNumberHost()[0] = 101;
    l0[0].GetParticleTypeHost()[0] = PARTICLE_TYPE_STAR;
    l0[0].GetParticlePositionHost(0)[0] = FLOAT(0.10);
    l0[0].GetParticlePositionHost(1)[0] = FLOAT(0.10);
    l0[0].GetParticlePositionHost(2)[0] = FLOAT(0.10);
    l0[0].GetParticleVelocityHost(0)[0] = Real(1.25);
    l0[0].GetParticleVelocityHost(1)[0] = Real(-0.5);
    l0[0].GetParticleVelocityHost(2)[0] = Real(0.75);
    l0[0].GetParticleMassHost()[0] = Real(2.0);
    l0[0].GetParticleAttributeHost(0)[0] = Real(0.42);

    l0[0].GetParticleNumberHost()[1] = 102;
    l0[0].GetParticleTypeHost()[1] = PARTICLE_TYPE_DARK_MATTER;
    l0[0].GetParticlePositionHost(0)[1] = FLOAT(0.10);
    l0[0].GetParticlePositionHost(1)[1] = FLOAT(0.20);
    l0[0].GetParticlePositionHost(2)[1] = FLOAT(-0.04);  // wraps to z=0.96 on min_level=0!
    l0[0].GetParticleVelocityHost(0)[1] = Real(0.1);
    l0[0].GetParticleVelocityHost(1)[1] = Real(0.2);
    l0[0].GetParticleVelocityHost(2)[1] = Real(0.3);
    l0[0].GetParticleMassHost()[1] = Real(1.5);
    l0[0].GetParticleAttributeHost(0)[1] = Real(0.11);
  }

  // Populate L1[0] with 3 particles:
  //   ID=201: moved into L2[0] ([0.42, 0.42, 0.42]) -> should move L1->L2 with mass * 8
  //   ID=202: crossed sibling face into L1[1] ([0.30, 0.55, 0.30]) -> moves L1[0]->L1[1], mass * 1
  //   ID=203: stepped slightly outside L1[0] into unrefined L0[0] ([0.22, 0.30, 0.30]):
  //           during subcycle rebin (min_level=1) must stay on L1[0], then on min_level=0
  //           must move up to L0[0] with mass * (1/8)!
  if (l1[0].ReturnProcessorNumber() == MyProcessorNumber) {
    l1[0].AllocateNewParticles(3);
    l1[0].SetNumberOfParticles(3);
    const PINT ids[3] = {201, 202, 203};
    const int types[3] = {PARTICLE_TYPE_STAR, PARTICLE_TYPE_DARK_MATTER, PARTICLE_TYPE_DARK_MATTER};
    const FLOAT px[3] = {FLOAT(0.42), FLOAT(0.30), FLOAT(0.22)};
    const FLOAT py[3] = {FLOAT(0.42), FLOAT(0.55), FLOAT(0.30)};
    const FLOAT pz[3] = {FLOAT(0.42), FLOAT(0.30), FLOAT(0.30)};
    for (int i = 0; i < 3; ++i) {
      l1[0].GetParticleNumberHost()[i] = ids[i];
      l1[0].GetParticleTypeHost()[i] = types[i];
      l1[0].GetParticlePositionHost(0)[i] = px[i];
      l1[0].GetParticlePositionHost(1)[i] = py[i];
      l1[0].GetParticlePositionHost(2)[i] = pz[i];
      l1[0].GetParticleVelocityHost(0)[i] = Real(0.5 * (i + 1));
      l1[0].GetParticleVelocityHost(1)[i] = Real(0.0);
      l1[0].GetParticleVelocityHost(2)[i] = Real(0.0);
      l1[0].GetParticleMassHost()[i] = Real(8.0);
      l1[0].GetParticleAttributeHost(0)[i] = Real(1.0 + i);
    }
  }

  // Populate L2[0] with 1 particle ID=301 that drifted out of L2[0] into L1[1] ([0.30, 0.60, 0.30])
  // -> moves L2[0] -> L1[1] across levels AND across sibling parent trees with mass * (1/8)!
  if (l2[0].ReturnProcessorNumber() == MyProcessorNumber) {
    l2[0].AllocateNewParticles(1);
    l2[0].SetNumberOfParticles(1);
    l2[0].GetParticleNumberHost()[0] = 301;
    l2[0].GetParticleTypeHost()[0] = PARTICLE_TYPE_MUST_REFINE;
    l2[0].GetParticlePositionHost(0)[0] = FLOAT(0.30);
    l2[0].GetParticlePositionHost(1)[0] = FLOAT(0.60);
    l2[0].GetParticlePositionHost(2)[0] = FLOAT(0.30);
    l2[0].GetParticleVelocityHost(0)[0] = Real(-0.25);
    l2[0].GetParticleVelocityHost(1)[0] = Real(0.25);
    l2[0].GetParticleVelocityHost(2)[0] = Real(0.0);
    l2[0].GetParticleMassHost()[0] = Real(64.0);
    l2[0].GetParticleAttributeHost(0)[0] = Real(9.5);
  }

  auto &store = enzo::particles::RankParticleStore::instance();
  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(LevelArray, 0);

  // Record L0 prefix snapshot on L0[0]'s owner to verify min_level=1 leaves L0 untouched!
  const int l0_count_before = store.host_view().level_offsets[1];
  FLOAT l0_z1_before = FLOAT(0);
  if (l0[0].ReturnProcessorNumber() == MyProcessorNumber) {
    CHECK(l0_count_before == 2);
    l0_z1_before = l0[0].GetParticlePositionHost(2)[1];
    CHECK(std::abs(static_cast<double>(l0_z1_before - FLOAT(-0.04))) < 1e-12);
  }

  // Step 1A: Subcycle rebin at min_level = 1 (L0 prefix MUST NOT wrap or move!).
  enzo::particles::RebinOptions opts1;
  opts1.mode = enzo::particles::RebinMode::kFullHierarchy;
  opts1.force_morton_sort = 0;
  CHECK(enzo::particles::RebinAndMigrateRankParticles(LevelArray, &meta, 1, opts1) == SUCCESS);

  CHECK(store.host_view().level_offsets[1] == l0_count_before);
  if (l0[0].ReturnProcessorNumber() == MyProcessorNumber) {
    // ID=102 on L0[0] was NOT wrapped because min_level=1 left [0, level_offsets_[1]) untouched!
    CHECK(std::abs(static_cast<double>(l0[0].GetParticlePositionHost(2)[1] - FLOAT(-0.04))) <
          1e-12);
    CHECK(store.find_special_slot(101) == 0);
  }

  auto snaps_sub = gather_all_store_particles(LevelArray);
  CHECK(snaps_sub.size() == 6);
  // Check subcycle placements:
  // ID 201 -> L2[0] (mass = 8 * 8 = 64)
  // ID 202 -> L1[1] (mass = 8)
  // ID 203 -> retained on L1[0] during subcycle (mass = 8)
  // ID 301 -> L1[1] (mass = 64 / 8 = 8)
  for (const auto &s : snaps_sub) {
    if (s.id == 201) {
      CHECK(s.level == 2 && s.grid_id == 0);
      CHECK(std::abs(static_cast<double>(s.mass) - 64.0) < 1e-5);
    } else if (s.id == 202) {
      CHECK(s.level == 1 && s.grid_id == 1);
      CHECK(std::abs(static_cast<double>(s.mass) - 8.0) < 1e-5);
    } else if (s.id == 203) {
      CHECK(s.level == 1 && s.grid_id == 0);
      CHECK(std::abs(static_cast<double>(s.mass) - 8.0) < 1e-5);
    } else if (s.id == 301) {
      CHECK(s.level == 1 && s.grid_id == 1);
      CHECK(std::abs(static_cast<double>(s.mass) - 8.0) < 1e-5);
    }
  }
  // Verify special_id_to_slot_ finds ID=201 on L2[0]'s rank and ID=301 on L1[1]'s rank!
  if (l2[0].ReturnProcessorNumber() == MyProcessorNumber) {
    const int slot201 = store.find_special_slot(201);
    CHECK(slot201 >= 0 && store.host_view().id[slot201] == 201);
  } else {
    CHECK(store.find_special_slot(201) < 0);
  }
  if (l1[1].ReturnProcessorNumber() == MyProcessorNumber) {
    const int slot301 = store.find_special_slot(301);
    CHECK(slot301 >= 0 && store.host_view().id[slot301] == 301);
  }

  // Step 1B: Root-level rebin at min_level = 0 (ID=102 wraps to z=0.96 -> L0[2], ID=203 ascends
  // L1[0] -> L0[0] with mass = 8 / 8 = 1.0!).
  CHECK(enzo::particles::RebinAndMigrateRankParticles(LevelArray, &meta, 0, opts1) == SUCCESS);

  auto snaps_full = gather_all_store_particles(LevelArray);
  CHECK(snaps_full.size() == 6);
  for (const auto &s : snaps_full) {
    if (s.id == 101) {
      CHECK(s.level == 0 && s.grid_id == 0);
      CHECK(std::abs(static_cast<double>(s.mass) - 2.0) < 1e-6);
    } else if (s.id == 102) {
      CHECK(s.level == 0 && s.grid_id == 2);
      CHECK(std::abs(static_cast<double>(s.pos[2] - Coord(0.96))) < 1e-6);
      CHECK(std::abs(static_cast<double>(s.mass) - 1.5) < 1e-6);
    } else if (s.id == 201) {
      CHECK(s.level == 2 && s.grid_id == 0);
      CHECK(std::abs(static_cast<double>(s.mass) - 64.0) < 1e-5);
    } else if (s.id == 202) {
      CHECK(s.level == 1 && s.grid_id == 1);
      CHECK(std::abs(static_cast<double>(s.mass) - 8.0) < 1e-5);
    } else if (s.id == 203) {
      CHECK(s.level == 0 && s.grid_id == 0);
      CHECK(std::abs(static_cast<double>(s.mass) - 1.0) < 1e-6);
    } else if (s.id == 301) {
      CHECK(s.level == 1 && s.grid_id == 1);
      CHECK(std::abs(static_cast<double>(s.mass) - 8.0) < 1e-5);
    }
  }

  store.shutdown();
}

// ============================================================================
// Test 2 & 3: Split-phase ClassifySubgridParticles -> post-classify LB
//             reassignment -> single-hop CommitClassifiedParticles, plus
//             keep_local_on_static static-nested staging & flush
// ============================================================================
void test_split_phase_preplacement_and_static_staging(const TopGridData &meta) {
  const int ad_l0[3] = {16, 16, 16};
  const int ad_l1[3] = {8, 8, 8};

  grid root_g, sg0, sg1;
  HierarchyEntry he_root{}, he_sg0{}, he_sg1{};
  LevelHierarchyEntry le_root{}, le_sg0{}, le_sg1{};
  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {nullptr};

  const FLOAT rl[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT rr[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  const FLOAT s0l[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT s0r[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
  const FLOAT s1l[3] = {FLOAT(0.50), FLOAT(0.50), FLOAT(0.50)};
  const FLOAT s1r[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(0.75)};

  // Initially root_g, sg0, and sg1 are ALL on rank 0 (just like FindSubgrids + ShareGrids!).
  init_grid_box(root_g, 0, 0, ad_l0, rl, rr);
  init_grid_box(sg0, 0, 0, ad_l1, s0l, s0r);
  init_grid_box(sg1, 0, 1, ad_l1, s1l, s1r);

  if (MyProcessorNumber == 0) {
    root_g.AllocateNewParticles(12);
    root_g.SetNumberOfParticles(12);
    for (int i = 0; i < 12; ++i) {
      root_g.GetParticleNumberHost()[i] = 500 + i;
      root_g.GetParticleTypeHost()[i] =
          (i % 4 == 0) ? PARTICLE_TYPE_STAR : PARTICLE_TYPE_DARK_MATTER;
      // 3 stay on root_g, 4 enter sg0, 5 enter sg1.
      const FLOAT c = (i < 3) ? FLOAT(0.90) : ((i < 7) ? FLOAT(0.10) : FLOAT(0.60));
      for (int d = 0; d < 3; ++d) {
        root_g.GetParticlePositionHost(d)[i] = c;
        root_g.GetParticleVelocityHost(d)[i] = Real(0.1 * i);
      }
      root_g.GetParticleMassHost()[i] = Real(1.0);
      root_g.GetParticleAttributeHost(0)[i] = Real(2.0 * i);
    }
  }

  he_root.GridData = &root_g;
  he_root.NextGridNextLevel = &he_sg0;
  he_sg0.GridData = &sg0;
  he_sg0.ParentGrid = &he_root;
  he_sg0.NextGridThisLevel = &he_sg1;
  he_sg1.GridData = &sg1;
  he_sg1.ParentGrid = &he_root;

  le_root.GridData = &root_g;
  le_root.GridHierarchyEntry = &he_root;
  le_sg0.GridData = &sg0;
  le_sg0.GridHierarchyEntry = &he_sg0;
  le_sg0.NextGridThisLevel = &le_sg1;
  le_sg1.GridData = &sg1;
  le_sg1.GridHierarchyEntry = &he_sg1;

  LevelArray[0] = &le_root;
  LevelArray[1] = nullptr;

  auto &store = enzo::particles::RankParticleStore::instance();
  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(LevelArray, 0);

  // Add new subgrids onto LevelArray[1] and run Phase A (ClassifySubgridParticles).
  LevelArray[1] = &le_sg0;
  enzo::particles::SubgridClassifyState state;
  CHECK(enzo::particles::ClassifySubgridParticles(LevelArray, &meta, 0, state, 0) == SUCCESS);
  if (MyProcessorNumber == 0) {
    CHECK(state.subgrid_local_particle_counts.size() == 2);
    CHECK(state.subgrid_local_particle_counts[0] == 4);
    CHECK(state.subgrid_local_particle_counts[1] == 5);
    // Zero movement happened in Phase A!
    CHECK(root_g.ReturnNumberOfParticles() == 12);
    CHECK(sg0.ReturnNumberOfParticles() == 0);
    CHECK(sg1.ReturnNumberOfParticles() == 0);
  }

  // Reassign sg0 -> rank (1 % P) and sg1 -> rank ((P - 1) % P) AFTER Phase A!
  const int p_sg0 = 1 % NumberOfProcessors;
  const int p_sg1 = (NumberOfProcessors - 1) % NumberOfProcessors;
  sg0.SetProcessorNumber(p_sg0);
  sg1.SetProcessorNumber(p_sg1);

  // First test static-nested staging (keep_local_on_static = true): 0 MPI sends!
  enzo::particles::RebinStats st_static{};
  CHECK(enzo::particles::CommitClassifiedParticles(LevelArray, &meta, 0, state, true, &st_static) ==
        SUCCESS);
  CHECK(st_static.sent_remote == 0 && st_static.received_remote == 0);
  if (MyProcessorNumber == 0) {
    CHECK(root_g.ReturnNumberOfParticles() == 3);
    CHECK(sg0.ReturnNumberOfParticles() == 4 && sg0.IsStoreBackedParticleSlice());
    CHECK(sg1.ReturnNumberOfParticles() == 5 && sg1.IsStoreBackedParticleSlice());
  }

  // Now flush static-nested staging (keep_local_on_static = false) across all levels:
  // particles on proxy sg0/sg1 jump in 1 NBX hop to p_sg0 and p_sg1, and proxy slices unbind!
  enzo::particles::RebinOptions flush_opts;
  flush_opts.mode = enzo::particles::RebinMode::kFullHierarchy;
  flush_opts.keep_local_on_static = false;
  flush_opts.force_morton_sort = 0;
  enzo::particles::RebinStats st_flush{};
  CHECK(enzo::particles::RebinAndMigrateRankParticles(LevelArray, &meta, 0, flush_opts,
                                                      &st_flush) == SUCCESS);
  if (NumberOfProcessors > 1 && MyProcessorNumber == 0) {
    const int expected_sent = ((p_sg0 != 0) ? 4 : 0) + ((p_sg1 != 0) ? 5 : 0);
    CHECK(st_flush.sent_remote == expected_sent);
    if (p_sg0 != 0) {
      CHECK(!sg0.IsStoreBackedParticleSlice() && sg0.ReturnNumberOfParticles() == 4);
    }
    if (p_sg1 != 0) {
      CHECK(!sg1.IsStoreBackedParticleSlice() && sg1.ReturnNumberOfParticles() == 5);
    }
  }
  if (MyProcessorNumber == p_sg0) {
    CHECK(sg0.ReturnNumberOfParticles() == 4 && sg0.IsStoreBackedParticleSlice());
    for (int i = 0; i < 4; ++i) {
      CHECK(std::abs(static_cast<double>(sg0.GetParticleMassHost()[i]) - 8.0) < 1e-6);
    }
  }
  if (MyProcessorNumber == p_sg1) {
    CHECK(sg1.ReturnNumberOfParticles() == 5 && sg1.IsStoreBackedParticleSlice());
    for (int i = 0; i < 5; ++i) {
      CHECK(std::abs(static_cast<double>(sg1.GetParticleMassHost()[i]) - 8.0) < 1e-6);
    }
    CHECK(store.find_special_slot(508) >= 0);
  }

  store.shutdown();
}

// ============================================================================
// Test 4 & 5: 30-bit Morton radix sort vs. arrival-order parity + discrete GPU
//             residency & zero-host-bounce permutation check
// ============================================================================
void test_morton_sort_and_gpu_residency(const TopGridData &meta) {
  const int ad_l0[3] = {16, 16, 16};
  grid g0;
  HierarchyEntry he0{};
  LevelHierarchyEntry le0{};
  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {nullptr};

  const FLOAT gl[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT gr[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  init_grid_box(g0, 0, 0, ad_l0, gl, gr);
  he0.GridData = &g0;
  le0.GridData = &g0;
  le0.GridHierarchyEntry = &he0;
  LevelArray[0] = &le0;

  constexpr int kN = 128;
  if (MyProcessorNumber == 0) {
    g0.AllocateNewParticles(kN);
    g0.SetNumberOfParticles(kN);
    for (int i = 0; i < kN; ++i) {
      // Descending diagonal positions so arrival order is strictly reverse Morton order!
      const FLOAT frac = FLOAT(kN - 1 - i) / FLOAT(kN);
      const FLOAT coord = FLOAT(0.02) + FLOAT(0.96) * frac;
      g0.GetParticleNumberHost()[i] = 1000 + i;
      g0.GetParticleTypeHost()[i] = (i % 16 == 0) ? PARTICLE_TYPE_STAR : PARTICLE_TYPE_DARK_MATTER;
      for (int d = 0; d < 3; ++d) {
        g0.GetParticlePositionHost(d)[i] = coord;
        g0.GetParticleVelocityHost(d)[i] = Real(0.01 * i);
      }
      g0.GetParticleMassHost()[i] = Real(1.0);
      g0.GetParticleAttributeHost(0)[i] = Real(i);
    }
  }

  auto &store = enzo::particles::RankParticleStore::instance();
  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(LevelArray, 0);

  // 4A. force_morton_sort = 0 -> exact arrival order [1000, 1001, ..., 1127] preserved!
  enzo::particles::RebinOptions arrival_opts;
  arrival_opts.mode = enzo::particles::RebinMode::kFullHierarchy;
  arrival_opts.force_morton_sort = 0;
  CHECK(enzo::particles::RebinAndMigrateRankParticles(LevelArray, &meta, 0, arrival_opts) ==
        SUCCESS);
  if (MyProcessorNumber == 0) {
    g0.RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
    for (int i = 0; i < kN; ++i) {
      CHECK(g0.GetParticleNumberHost()[i] == static_cast<PINT>(1000 + i));
    }
  }

  // 4B & 5. Stage on GPU when active, then run force_morton_sort = 1 -> monotonic 30-bit Morton
  // keys and zero full-slab D2H bounce!
  if (enzo::target::gpu_active() && MyProcessorNumber == 0) {
    store.require_on_device(0, enzo::target::AccessMode::kReadWrite);
  }
  const auto st_before = enzo::device_pool::stats();

  enzo::particles::RebinOptions morton_opts;
  morton_opts.mode = enzo::particles::RebinMode::kFullHierarchy;
  morton_opts.force_morton_sort = 1;
  enzo::particles::RebinStats mstats{};
  CHECK(enzo::particles::RebinAndMigrateRankParticles(LevelArray, &meta, 0, morton_opts, &mstats) ==
        SUCCESS);

  const auto st_after = enzo::device_pool::stats();
  if (MyProcessorNumber == 0) {
    if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
      CHECK(mstats.ran_on_device);
      CHECK(store.level_residency(0) == enzo::target::Residency::kDeviceValid);
      const std::size_t d2h_delta =
          st_after.groups[static_cast<std::size_t>(enzo::target::FieldGroupIndex::kParticles)]
              .d2h_bytes -
          st_before.groups[static_cast<std::size_t>(enzo::target::FieldGroupIndex::kParticles)]
              .d2h_bytes;
      const std::size_t full_soa_bytes =
          static_cast<std::size_t>(kN) *
          (3 * sizeof(Coord) + 4 * sizeof(Real) + sizeof(PINT) + sizeof(int));
      // Only compact classification metadata (dst_loc_idx + mass_scale + stayed + morton_key)
      // was read D2H; full SoA channels stayed 100% on device!
      CHECK(d2h_delta < full_soa_bytes / 2);
    }

    // Verify host special_id_to_slot_ was remapped on host BEFORE calling RequireOnHost!
    for (int i = 0; i < kN; i += 16) {
      CHECK(store.find_special_slot(1000 + i) >= 0);
    }

    g0.RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
    std::uint32_t prev_key = 0u;
    PINT prev_id = -1;
    for (int i = 0; i < kN; ++i) {
      Coord p[3] = {g0.GetParticlePositionHost(0)[i], g0.GetParticlePositionHost(1)[i],
                    g0.GetParticlePositionHost(2)[i]};
      const std::uint32_t key = ref_morton30(p, g0);
      const PINT cur_id = g0.GetParticleNumberHost()[i];
      CHECK(key >= prev_key);
      if (i > 0 && key == prev_key) {
        // Stable radix sort must preserve exact arrival order within the same Morton cell!
        CHECK(cur_id > prev_id);
      }
      prev_key = key;
      prev_id = cur_id;
      if (g0.GetParticleTypeHost()[i] == PARTICLE_TYPE_STAR) {
        CHECK(store.find_special_slot(cur_id) == i);
      }
    }
    // Cell (0,0,0) must come first (key == 0) and cell (15,15,15) last (prev_key > 0).
    Coord p_first[3] = {g0.GetParticlePositionHost(0)[0], g0.GetParticlePositionHost(1)[0],
                        g0.GetParticlePositionHost(2)[0]};
    CHECK(ref_morton30(p_first, g0) == 0u && prev_key > 0u);
  }

  store.shutdown();
}

// ============================================================================
// Test 6: MigrateLoadBalancedGridSlices whole-grid batch splicing with live
//         finer-level tail preservation
// ============================================================================
void test_migrate_load_balanced_grid_slices() {
  if (NumberOfProcessors <= 1) {
    return;
  }
  const int ad[3] = {8, 8, 8};
  grid g_l0, g_l1a, g_l1b, g_l2;
  HierarchyEntry he_l0{}, he_l1a{}, he_l1b{}, he_l2{};
  LevelHierarchyEntry le_l0{}, le_l1a{}, le_l1b{}, le_l2{};
  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {nullptr};

  const FLOAT b0_l[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT b0_r[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  const FLOAT b1a_l[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT b1a_r[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
  const FLOAT b1b_l[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
  const FLOAT b1b_r[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  const FLOAT b2_l[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT b2_r[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};

  init_grid_box(g_l0, 0, 0, ad, b0_l, b0_r);
  init_grid_box(g_l1a, 0, 0, ad, b1a_l, b1a_r);
  init_grid_box(g_l1b, 1, 1, ad, b1b_l, b1b_r);
  init_grid_box(g_l2, 1, 0, ad, b2_l, b2_r);

  if (MyProcessorNumber == 0) {
    g_l0.AllocateNewParticles(2);
    g_l0.SetNumberOfParticles(2);
    for (int i = 0; i < 2; ++i) {
      g_l0.GetParticleNumberHost()[i] = 10 + i;
      g_l0.GetParticleTypeHost()[i] = PARTICLE_TYPE_DARK_MATTER;
      g_l0.GetParticleMassHost()[i] = Real(1.0);
      for (int d = 0; d < 3; ++d) {
        g_l0.GetParticlePositionHost(d)[i] = FLOAT(0.8);
        g_l0.GetParticleVelocityHost(d)[i] = Real(0.0);
      }
    }
    g_l1a.AllocateNewParticles(3);
    g_l1a.SetNumberOfParticles(3);
    for (int i = 0; i < 3; ++i) {
      g_l1a.GetParticleNumberHost()[i] = 20 + i;
      g_l1a.GetParticleTypeHost()[i] = (i == 1) ? PARTICLE_TYPE_STAR : PARTICLE_TYPE_DARK_MATTER;
      g_l1a.GetParticleMassHost()[i] = Real(4.0);
      for (int d = 0; d < 3; ++d) {
        g_l1a.GetParticlePositionHost(d)[i] = FLOAT(0.3);
        g_l1a.GetParticleVelocityHost(d)[i] = Real(1.0);
      }
    }
  }
  if (MyProcessorNumber == 1) {
    g_l1b.AllocateNewParticles(2);
    g_l1b.SetNumberOfParticles(2);
    for (int i = 0; i < 2; ++i) {
      g_l1b.GetParticleNumberHost()[i] = 30 + i;
      g_l1b.GetParticleTypeHost()[i] = PARTICLE_TYPE_DARK_MATTER;
      g_l1b.GetParticleMassHost()[i] = Real(4.0);
      for (int d = 0; d < 3; ++d) {
        g_l1b.GetParticlePositionHost(d)[i] = FLOAT(0.7);
        g_l1b.GetParticleVelocityHost(d)[i] = Real(2.0);
      }
    }
    g_l2.AllocateNewParticles(2);
    g_l2.SetNumberOfParticles(2);
    for (int i = 0; i < 2; ++i) {
      g_l2.GetParticleNumberHost()[i] = 40 + i;
      g_l2.GetParticleTypeHost()[i] = (i == 0) ? PARTICLE_TYPE_STAR : PARTICLE_TYPE_DARK_MATTER;
      g_l2.GetParticleMassHost()[i] = Real(32.0);
      for (int d = 0; d < 3; ++d) {
        g_l2.GetParticlePositionHost(d)[i] = FLOAT(0.1);
        g_l2.GetParticleVelocityHost(d)[i] = Real(0.0);
      }
    }
  }

  he_l0.GridData = &g_l0;
  he_l0.NextGridNextLevel = &he_l1a;
  he_l1a.GridData = &g_l1a;
  he_l1a.ParentGrid = &he_l0;
  he_l1a.NextGridThisLevel = &he_l1b;
  he_l1a.NextGridNextLevel = &he_l2;
  he_l1b.GridData = &g_l1b;
  he_l1b.ParentGrid = &he_l0;
  he_l2.GridData = &g_l2;
  he_l2.ParentGrid = &he_l1a;

  le_l0.GridData = &g_l0;
  le_l0.GridHierarchyEntry = &he_l0;
  le_l1a.GridData = &g_l1a;
  le_l1a.GridHierarchyEntry = &he_l1a;
  le_l1a.NextGridThisLevel = &le_l1b;
  le_l1b.GridData = &g_l1b;
  le_l1b.GridHierarchyEntry = &he_l1b;
  le_l2.GridData = &g_l2;
  le_l2.GridHierarchyEntry = &he_l2;

  LevelArray[0] = &le_l0;
  LevelArray[1] = &le_l1a;
  LevelArray[2] = &le_l2;

  auto &store = enzo::particles::RankParticleStore::instance();
  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(LevelArray, 0);

  // Move g_l1a from rank 0 -> rank 1 and g_l1b from rank 1 -> rank 0 while g_l2 stays on rank 1!
  HierarchyEntry *l1_entries[2] = {&he_l1a, &he_l1b};
  const int new_procs[2] = {1, 0};
  CHECK(enzo::particles::MigrateLoadBalancedGridSlices(l1_entries, new_procs, 2) == SUCCESS);
  g_l1a.SetProcessorNumber(1);
  g_l1b.SetProcessorNumber(0);

  if (MyProcessorNumber == 0) {
    CHECK(g_l0.ReturnNumberOfParticles() == 2);
    CHECK(g_l1a.ReturnNumberOfParticles() == 3 && !g_l1a.IsStoreBackedParticleSlice());
    CHECK(g_l1b.ReturnNumberOfParticles() == 2 && g_l1b.IsStoreBackedParticleSlice());
    CHECK(g_l1b.GetParticleNumberHost()[0] == 30 && g_l1b.GetParticleNumberHost()[1] == 31);
    CHECK(store.find_special_slot(21) < 0);
  } else if (MyProcessorNumber == 1) {
    CHECK(g_l1a.ReturnNumberOfParticles() == 3 && g_l1a.IsStoreBackedParticleSlice());
    CHECK(g_l1b.ReturnNumberOfParticles() == 2 && !g_l1b.IsStoreBackedParticleSlice());
    CHECK(g_l2.ReturnNumberOfParticles() == 2 && g_l2.IsStoreBackedParticleSlice());
    CHECK(g_l2.GetParticleNumberHost()[0] == 40 && g_l2.GetParticleNumberHost()[1] == 41);
    // Both g_l1a's star (ID=21) and shifted g_l2's star (ID=40) must resolve in O(1)!
    const int s21 = store.find_special_slot(21);
    const int s40 = store.find_special_slot(40);
    CHECK(s21 >= 0 && store.host_view().id[s21] == 21);
    CHECK(s40 >= 0 && store.host_view().id[s40] == 40);
  }

  store.shutdown();
}

// ============================================================================
// Test 7 (C4 regression): 2D (GridRank == 2) min_level = 1 subcycle rebin with
// non-empty coarse prefix (sb > 0) and cross-rank SparseExchangeNBX on CPU & GPU
// ============================================================================
void test_2d_subcycle_cross_rank_gpu_and_cpu(const TopGridData &base_meta) {
  TopGridData meta2d = base_meta;
  meta2d.TopGridRank = 2;
  meta2d.TopGridDims[0] = 16;
  meta2d.TopGridDims[1] = 16;
  meta2d.TopGridDims[2] = 1;
  NumberOfParticleAttributes = 2;

  const int p0 = 0;
  const int p1 = (NumberOfProcessors > 1) ? 1 : 0;
  const int ngh = NumberOfGhostZones;

  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  HierarchyEntry he_l0{}, he_l1a{}, he_l1b{};
  LevelHierarchyEntry le_l0{}, le_l1a{}, le_l1b{};
  grid g_l0, g_l1a, g_l1b;

  auto prep2d = [&](grid &g, int proc, int gid, int nx, int ny, FLOAT lx, FLOAT ly, FLOAT rx,
                    FLOAT ry) {
    int dims[3] = {nx + 2 * ngh, ny + 2 * ngh, 1};
    FLOAT left[3] = {lx, ly, FLOAT(0.0)};
    FLOAT right[3] = {rx, ry, FLOAT(1.0)};
    g.SetProcessorNumber(proc);
    g.SetGridID(gid);
    g.PrepareGrid(2, dims, left, right, 0);
  };

  prep2d(g_l0, p0, 0, 16, 16, FLOAT(0.0), FLOAT(0.0), FLOAT(1.0), FLOAT(1.0));
  prep2d(g_l1a, p0, 0, 16, 16, FLOAT(0.0), FLOAT(0.0), FLOAT(0.5), FLOAT(0.5));
  prep2d(g_l1b, p1, 1, 16, 16, FLOAT(0.5), FLOAT(0.0), FLOAT(1.0), FLOAT(0.5));

  // Populate non-empty L0 prefix on rank p0 (so sb > 0 when min_level = 1!).
  if (MyProcessorNumber == p0) {
    g_l0.AllocateNewParticles(2);
    g_l0.SetNumberOfParticles(2);
    for (int i = 0; i < 2; ++i) {
      g_l0.GetParticlePositionHost(0)[i] = FLOAT(0.2 + 0.5 * i);
      g_l0.GetParticlePositionHost(1)[i] = FLOAT(0.8);
      g_l0.GetParticleVelocityHost(0)[i] = Real(1.0);
      g_l0.GetParticleVelocityHost(1)[i] = Real(2.0);
      g_l0.GetParticleMassHost()[i] = Real(5.0);
      g_l0.GetParticleNumberHost()[i] = 700 + i;
      g_l0.GetParticleTypeHost()[i] = PARTICLE_TYPE_DARK_MATTER;
      g_l0.GetParticleAttributeHost(0)[i] = Real(11.0);
      g_l0.GetParticleAttributeHost(1)[i] = Real(22.0);
    }

    // Place 2 particles on g_l1a: one staying in g_l1a, one crossing into g_l1b on rank p1!
    g_l1a.AllocateNewParticles(2);
    g_l1a.SetNumberOfParticles(2);
    g_l1a.GetParticlePositionHost(0)[0] = FLOAT(0.25);
    g_l1a.GetParticlePositionHost(1)[0] = FLOAT(0.25);
    g_l1a.GetParticlePositionHost(0)[1] = FLOAT(0.75);  // crosses into g_l1b!
    g_l1a.GetParticlePositionHost(1)[1] = FLOAT(0.25);
    for (int i = 0; i < 2; ++i) {
      g_l1a.GetParticleVelocityHost(0)[i] = Real(3.0 + i);
      g_l1a.GetParticleVelocityHost(1)[i] = Real(-4.0 - i);
      g_l1a.GetParticleMassHost()[i] = Real(20.0);
      g_l1a.GetParticleNumberHost()[i] = 800 + i;
      g_l1a.GetParticleTypeHost()[i] = PARTICLE_TYPE_STAR;
      g_l1a.GetParticleAttributeHost(0)[i] = Real(33.0 + i);
      g_l1a.GetParticleAttributeHost(1)[i] = Real(44.0 + i);
    }
  }

  he_l0.GridData = &g_l0;
  he_l0.NextGridNextLevel = &he_l1a;
  he_l1a.GridData = &g_l1a;
  he_l1a.ParentGrid = &he_l0;
  he_l1a.NextGridThisLevel = &he_l1b;
  he_l1b.GridData = &g_l1b;
  he_l1b.ParentGrid = &he_l0;

  le_l0.GridData = &g_l0;
  le_l0.GridHierarchyEntry = &he_l0;
  le_l1a.GridData = &g_l1a;
  le_l1a.GridHierarchyEntry = &he_l1a;
  le_l1a.NextGridThisLevel = &le_l1b;
  le_l1b.GridData = &g_l1b;
  le_l1b.GridHierarchyEntry = &he_l1b;

  LevelArray[0] = &le_l0;
  LevelArray[1] = &le_l1a;

  auto &store = enzo::particles::RankParticleStore::instance();
  store.initialize(2, NumberOfParticleAttributes);
  store.ingest_hierarchy(LevelArray, 0);

  if (enzo::target::gpu_active()) {
    store.require_on_device(0, enzo::target::AccessMode::kReadWrite);
  }

  enzo::particles::RebinOptions opts;
  opts.mode = enzo::particles::RebinMode::kFullHierarchy;
  opts.force_morton_sort = 0;
  opts.sync_remote_counts = true;
  enzo::particles::RebinStats st{};
  CHECK(enzo::particles::RebinAndMigrateRankParticles(LevelArray, &meta2d, /*min_level=*/1, opts,
                                                      &st) == SUCCESS);
  if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled() &&
      MyProcessorNumber == p0) {
    CHECK(st.ran_on_device);
  }

  store.require_on_host(0, enzo::target::AccessMode::kReadOnly);
  CHECK(g_l1a.ReturnNumberOfParticles() == 1);
  CHECK(g_l1b.ReturnNumberOfParticles() == 1);
  if (MyProcessorNumber == p0) {
    CHECK(g_l0.ReturnNumberOfParticles() == 2);
    CHECK(g_l1a.GetParticleNumberHost()[0] == 800);
  }
  if (MyProcessorNumber == p1) {
    CHECK(g_l1b.GetParticleNumberHost()[0] == 801);
    CHECK(std::abs(g_l1b.GetParticlePositionHost(0)[0] - FLOAT(0.75)) < FLOAT(1e-12));
    CHECK(std::abs(g_l1b.GetParticlePositionHost(1)[0] - FLOAT(0.25)) < FLOAT(1e-12));
    CHECK(std::abs(g_l1b.GetParticleVelocityHost(0)[0] - Real(4.0)) < Real(1e-12));
    CHECK(std::abs(g_l1b.GetParticleVelocityHost(1)[0] - Real(-5.0)) < Real(1e-12));
    CHECK(std::abs(g_l1b.GetParticleAttributeHost(1)[0] - Real(45.0)) < Real(1e-12));
    CHECK(store.find_special_slot(801) >= 0);
  }

  store.shutdown();
  NumberOfParticleAttributes = 3;
}

// ============================================================================
// Test 8 (C3 regression): Subcycle min_level = 1 left-domain-edge ghost-zone
// retention (unrefined opposite face) + boundary child AABB non-descent
// ============================================================================
void test_subcycle_boundary_ghost_retention_and_child_clamp(const TopGridData &meta) {
  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  HierarchyEntry he_l0{}, he_l1{}, he_l2{};
  LevelHierarchyEntry le_l0{}, le_l1{}, le_l2{};
  grid g_l0, g_l1, g_l2;

  const int d16[3] = {16, 16, 16};
  const int d8[3] = {8, 8, 8};
  const FLOAT l0_l[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT l0_r[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  // L1 covers [0.0, 0.25]^3 touching DomainLeftEdge = 0; opposite face [0.75, 1.0] has NO L1 grid!
  const FLOAT l1_l[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT l1_r[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
  // L2 child covers [0.0, 0.125]^3 touching L1's left boundary face si[0] == par.start_index[0]!
  const FLOAT l2_l[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT l2_r[3] = {FLOAT(0.125), FLOAT(0.125), FLOAT(0.125)};

  init_grid_box(g_l0, 0, 0, d16, l0_l, l0_r);
  init_grid_box(g_l1, 0, 0, d8, l1_l, l1_r);
  init_grid_box(g_l2, 0, 0, d8, l2_l, l2_r);

  if (MyProcessorNumber == 0) {
    // Particle stepped from L1 into left ghost zone x = -0.002 across periodic x = 0 edge!
    g_l1.AllocateNewParticles(1);
    g_l1.SetNumberOfParticles(1);
    g_l1.GetParticlePositionHost(0)[0] = FLOAT(-0.002);
    g_l1.GetParticlePositionHost(1)[0] = FLOAT(0.0625);
    g_l1.GetParticlePositionHost(2)[0] = FLOAT(0.0625);
    for (int d = 0; d < 3; ++d) {
      g_l1.GetParticleVelocityHost(d)[0] = Real(-0.1);
    }
    g_l1.GetParticleMassHost()[0] = Real(8.0);
    g_l1.GetParticleNumberHost()[0] = 9001;
    g_l1.GetParticleTypeHost()[0] = PARTICLE_TYPE_DARK_MATTER;
    for (int a = 0; a < NumberOfParticleAttributes; ++a) {
      g_l1.GetParticleAttributeHost(a)[0] = Real(0.0);
    }
  }

  he_l0.GridData = &g_l0;
  he_l0.NextGridNextLevel = &he_l1;
  he_l1.GridData = &g_l1;
  he_l1.ParentGrid = &he_l0;
  he_l1.NextGridNextLevel = &he_l2;
  he_l2.GridData = &g_l2;
  he_l2.ParentGrid = &he_l1;

  le_l0.GridData = &g_l0;
  le_l0.GridHierarchyEntry = &he_l0;
  le_l1.GridData = &g_l1;
  le_l1.GridHierarchyEntry = &he_l1;
  le_l2.GridData = &g_l2;
  le_l2.GridHierarchyEntry = &he_l2;

  LevelArray[0] = &le_l0;
  LevelArray[1] = &le_l1;
  LevelArray[2] = &le_l2;

  auto &store = enzo::particles::RankParticleStore::instance();
  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(LevelArray, 0);

  if (enzo::target::gpu_active()) {
    store.require_on_device(0, enzo::target::AccessMode::kReadWrite);
  }

  // Subcycle rebin at min_level = 1: particle must stay on L1 with unwrapped x = -0.002 and mass 8!
  enzo::particles::RebinOptions sub_opts;
  sub_opts.mode = enzo::particles::RebinMode::kFullHierarchy;
  sub_opts.sync_remote_counts = true;
  CHECK(enzo::particles::RebinAndMigrateRankParticles(LevelArray, &meta, /*min_level=*/1,
                                                      sub_opts) == SUCCESS);

  store.require_on_host(0, enzo::target::AccessMode::kReadOnly);
  CHECK(g_l1.ReturnNumberOfParticles() == 1);
  CHECK(g_l2.ReturnNumberOfParticles() == 0);
  if (MyProcessorNumber == 0) {
    CHECK(std::abs(g_l1.GetParticlePositionHost(0)[0] - FLOAT(-0.002)) < FLOAT(1e-12));
    CHECK(std::abs(g_l1.GetParticleMassHost()[0] - Real(8.0)) < Real(1e-12));
  }

  // Subsequent root-level rebin at min_level = 0 MUST wrap x = -0.002 -> +0.998 onto L0 with mass 1!
  CHECK(enzo::particles::RebinAndMigrateRankParticles(LevelArray, &meta, /*min_level=*/0,
                                                      sub_opts) == SUCCESS);
  store.require_on_host(0, enzo::target::AccessMode::kReadOnly);
  CHECK(g_l0.ReturnNumberOfParticles() == 1);
  CHECK(g_l1.ReturnNumberOfParticles() == 0);
  CHECK(g_l2.ReturnNumberOfParticles() == 0);
  if (MyProcessorNumber == 0) {
    CHECK(std::abs(g_l0.GetParticlePositionHost(0)[0] - FLOAT(0.998)) < FLOAT(1e-12));
    CHECK(std::abs(g_l0.GetParticleMassHost()[0] - Real(1.0)) < Real(1e-12));
  }

  store.shutdown();
}

// ============================================================================
// Test 9 (C1 & C2 regression): MoveAllActiveParticles level collapse +
// SyncRemoteGridParticleCounts for Particles, Stars, and ActiveParticles
// ============================================================================
struct SmartStarTestBridge : public ActiveParticleType_SmartStar {
  static ActiveParticleType_SmartStar *Create(PINT id, int lvl, int gid, Real mass,
                                              const FLOAT p[3]) {
    auto *ss = new ActiveParticleType_SmartStar();
    auto *acc = static_cast<SmartStarTestBridge *>(ss);
    acc->type = ss->GetEnabledParticleID();
    acc->Identifier = id;
    acc->level = lvl;
    acc->GridID = gid;
    acc->Mass = mass;
    acc->oldmass = mass;
    acc->BirthTime = Real(0.0);
    acc->ParticleClass = POPIII;
    for (int d = 0; d < 3; ++d) {
      acc->pos[d] = p[d];
      acc->vel[d] = Real(0.0);
    }
    acc->AccretionRadius = FLOAT(0.02);
    acc->InfluenceRadius = Real(0.04);
    acc->RadiationLifetime = 1.0;
    acc->StellarAge = 0.1;
    acc->TimeIndex = -1;
    return ss;
  }
};

void test_move_all_active_particles_and_remote_count_sync(const TopGridData &md) {
  if (EnabledActiveParticlesCount == 0) {
    SmartStarSpin = static_cast<Real>(0.674351);
    PopIIIInitialMassFunction = 0;
    PopIIISupernovaRadius = static_cast<Real>(10.0);
    char ss_name[] = "SmartStar";
    EnableActiveParticleType(ss_name);
  }
  CHECK(EnabledActiveParticlesCount >= 1);

  const int p0 = 0;
  const int p1 = (NumberOfProcessors > 1) ? 1 : 0;

  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  HierarchyEntry he_l0{}, he_l1{}, he_l2{};
  LevelHierarchyEntry le_l0{}, le_l1{}, le_l2{};
  grid g_l0, g_l1, g_l2;

  const int d16[3] = {16, 16, 16};
  const int d8[3] = {8, 8, 8};
  const FLOAT l0_l[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT l0_r[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  const FLOAT l1_l[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
  const FLOAT l1_r[3] = {FLOAT(0.50), FLOAT(0.50), FLOAT(0.50)};
  const FLOAT l2_l[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
  const FLOAT l2_r[3] = {FLOAT(0.375), FLOAT(0.375), FLOAT(0.375)};

  // Place coarse ancestor g_l0 on rank p0 and fine grids g_l1, g_l2 on rank p1!
  init_grid_box(g_l0, p0, 0, d16, l0_l, l0_r);
  init_grid_box(g_l1, p1, 0, d8, l1_l, l1_r);
  init_grid_box(g_l2, p1, 0, d8, l2_l, l2_r);

  if (MyProcessorNumber == p1) {
    g_l1.SetNumberOfStars(3);
    const FLOAT ap_pos[3] = {FLOAT(0.30), FLOAT(0.30), FLOAT(0.30)};
    auto *ap0 = SmartStarTestBridge::Create(5001, /*lvl=*/2, /*gid=*/0, Real(640.0), ap_pos);
    auto *ap1 = SmartStarTestBridge::Create(5002, /*lvl=*/2, /*gid=*/0, Real(128.0), ap_pos);
    g_l2.AddActiveParticle(ap0);
    g_l2.AddActiveParticle(ap1);
    delete ap0;
    delete ap1;
    CHECK(g_l2.ReturnNumberOfActiveParticles() == 2);
  } else {
    g_l1.SetNumberOfStars(0);
    g_l2.SetNumberOfActiveParticles(0);
  }

  he_l0.GridData = &g_l0;
  he_l0.NextGridNextLevel = &he_l1;
  he_l1.GridData = &g_l1;
  he_l1.ParentGrid = &he_l0;
  he_l1.NextGridNextLevel = &he_l2;
  he_l2.GridData = &g_l2;
  he_l2.ParentGrid = &he_l1;

  le_l0.GridData = &g_l0;
  le_l0.GridHierarchyEntry = &he_l0;
  le_l1.GridData = &g_l1;
  le_l1.GridHierarchyEntry = &he_l1;
  le_l2.GridData = &g_l2;
  le_l2.GridHierarchyEntry = &he_l2;

  LevelArray[0] = &le_l0;
  LevelArray[1] = &le_l1;
  LevelArray[2] = &le_l2;

  // Verify SyncRemoteGridParticleCounts propagates Stars, ActiveParticles, and TypeCounts to p0!
  CHECK(enzo::particles::SyncRemoteGridParticleCounts(LevelArray, 0) == SUCCESS);
  CHECK(g_l1.ReturnNumberOfStars() == 3);
  CHECK(g_l2.ReturnNumberOfActiveParticles() == 2);

  // Verify RankActiveParticleTable stash_levels_for_rebuild + RebinAndMigrateRankParticles
  // collapses L2 -> L1 (mass * 1/8, level 2 -> 1) on owner rank p1!
  auto &store = enzo::particles::RankParticleStore::instance();
  store.shutdown();
  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(LevelArray, 0);

  enzo::particles::RankActiveParticleTable::instance().stash_levels_for_rebuild(LevelArray, 2);
  LevelArray[2] = nullptr;
  he_l1.NextGridNextLevel = nullptr;
  enzo::particles::RebinOptions collapse_opts;
  collapse_opts.mode = enzo::particles::RebinMode::kFullHierarchy;
  collapse_opts.keep_local_on_static = false;
  collapse_opts.sync_remote_counts = true;
  CHECK(enzo::particles::RebinAndMigrateRankParticles(LevelArray, &md, 1, collapse_opts) ==
        SUCCESS);
  CHECK(g_l1.ReturnNumberOfActiveParticles() == 2);
  if (MyProcessorNumber == p1) {
    CHECK(g_l2.ReturnNumberOfActiveParticles() == 0);
    CHECK(g_l1.ReturnActiveParticles()[0]->ReturnLevel() == 1);
    CHECK(std::abs(g_l1.ReturnActiveParticles()[0]->ReturnMass() - Real(80.0)) < Real(1e-10));
    CHECK(std::abs(g_l1.ReturnActiveParticles()[1]->ReturnMass() - Real(16.0)) < Real(1e-10));
    g_l1.DeleteActiveParticles();
  }
  enzo::particles::RankActiveParticleTable::instance().clear();
  store.shutdown();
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

  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = 3;
  meta.TopGridDims[0] = 16;
  meta.TopGridDims[1] = 16;
  meta.TopGridDims[2] = 16;
  DomainLeftEdge[0] = DomainLeftEdge[1] = DomainLeftEdge[2] = FLOAT(0.0);
  DomainRightEdge[0] = DomainRightEdge[1] = DomainRightEdge[2] = FLOAT(1.0);
  RefineBy = 2;
  NumberOfParticleAttributes = 3;

  enzo::target::initialize_device_runtime(MyProcessorNumber);

  test_multilevel_prefix_invariance_and_nbx(meta);
  test_split_phase_preplacement_and_static_staging(meta);
  test_morton_sort_and_gpu_residency(meta);
  test_migrate_load_balanced_grid_slices();
  test_2d_subcycle_cross_rank_gpu_and_cpu(meta);
  test_subcycle_boundary_ghost_retention_and_child_clamp(meta);
  test_move_all_active_particles_and_remote_count_sync(meta);

  if (MyProcessorNumber == 0) {
    std::printf("test_rank_particle_rebin_nbx: ALL TESTS PASSED (ranks=%d, gpu_active=%d)\n",
                static_cast<int>(NumberOfProcessors), enzo::target::gpu_active() ? 1 : 0);
  }

  enzo::particles::RankParticleStore::instance().shutdown();
  enzo::device_pool::shutdown();
#ifdef USE_MPI
  enzo::mpi::free_registered_types();
  MPI_Finalize();
#endif
  return 0;
}
