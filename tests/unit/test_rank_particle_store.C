/***********************************************************************
/
/  UNIT TEST SUITE: PR 10A RANKPARTICLESTORE CORE & GPU MIRRORING
/
/  Covers:
/    1. Multi-level (L0..L2) CSR offsets, ancestor_local_idx tables, and
/       non-owning grid::Particle* slice view rebinding across capacity growth
/    2. Partial-level mid-step append_host_particle + mark_deleted_slot +
/       flush_mutations(min_level=1) leaving L0 untouched
/    3. O(1) special_id_to_slot lookup, SortParticlesByNumber refresh,
/       demotion unregistration, read_special_kinematics, and GPU/host
/       PendingMirrorPatchPOD scatter via flush_pending_device_mirrors
/    4. Partial-level unbind_to_standalone_slabs -> ingest_hierarchy
/       round-trip (host and device residency)
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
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
    std::fprintf(stderr, "FAIL: %s\n", msg);
    ++g_failures;
  }
}

grid *make_test_grid(int id, int level, Coord x0, Coord x1, int np, PINT base_id, int special_mod) {
  grid *g = new grid;
  int dims[MAX_DIMENSION] = {16, 16, 16};
  FLOAT le[MAX_DIMENSION] = {x0, Coord(0.0), Coord(0.0)};
  FLOAT re[MAX_DIMENSION] = {x1, Coord(1.0), Coord(1.0)};
  g->PrepareGrid(3, dims, le, re, np);
  g->SetGridID(id);
  g->SetProcessorNumber(MyProcessorNumber);
  if (np > 0) {
    g->AllocateNewParticles(np);
    g->SetNumberOfParticles(np);
    for (int i = 0; i < np; ++i) {
      for (int d = 0; d < 3; ++d) {
        g->GetParticlePositionHost(d)[i] =
            le[d] + Coord(0.01) * static_cast<Coord>((i + 1 + d) % 50);
        g->GetParticleVelocityHost(d)[i] = Real(0.1) * static_cast<Real>(i + d + 1);
      }
      g->GetParticleMassHost()[i] = Real(1.0) + Real(0.01) * static_cast<Real>(i);
      g->GetParticleNumberHost()[i] = base_id + static_cast<PINT>(i);
      const bool is_special = (special_mod > 0) && ((i % special_mod) == 0);
      g->GetParticleTypeHost()[i] = is_special ? PARTICLE_TYPE_STAR : PARTICLE_TYPE_DARK_MATTER;
      for (int a = 0; a < NumberOfParticleAttributes; ++a) {
        g->GetParticleAttributeHost(a)[i] = Real(10.0 * (a + 1)) + static_cast<Real>(i);
      }
    }
  }
  (void)level;
  return g;
}

void free_hierarchy(HierarchyEntry *node) {
  if (node == nullptr) {
    return;
  }
  free_hierarchy(node->NextGridThisLevel);
  free_hierarchy(node->NextGridNextLevel);
  delete node->GridData;
  delete node;
}

void free_levels(LevelHierarchyEntry *levels[]) {
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    while (levels[l] != nullptr) {
      LevelHierarchyEntry *next = levels[l]->NextGridThisLevel;
      delete levels[l];
      levels[l] = next;
    }
  }
}

void test_csr_growth_mutations_and_mirrors() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = 3;
  NumberOfParticleAttributes = 3;
  StarParticleCreation = 1;
  StarParticleFeedback = 1;

  // Build 3-level hierarchy: L0 (g0: 20p), L1 (g1: 30p, g2: 25p), L2 (g3 under g1: 15p).
  auto *h0 = new HierarchyEntry{};
  auto *h1 = new HierarchyEntry{};
  auto *h2 = new HierarchyEntry{};
  auto *h3 = new HierarchyEntry{};
  h0->GridData = make_test_grid(1, 0, Coord(0.0), Coord(1.0), 20, 100, 5);
  h1->GridData = make_test_grid(2, 1, Coord(0.0), Coord(0.5), 30, 1000, 6);
  h2->GridData = make_test_grid(3, 1, Coord(0.5), Coord(1.0), 25, 2000, 5);
  h3->GridData = make_test_grid(4, 2, Coord(0.1), Coord(0.4), 15, 3000, 3);

  h0->NextGridNextLevel = h1;
  h1->ParentGrid = h0;
  h1->NextGridThisLevel = h2;
  h2->ParentGrid = h0;
  h1->NextGridNextLevel = h3;
  h3->ParentGrid = h1;

  LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  AddLevel(levels, h0, 0);

  auto &store = enzo::particles::RankParticleStore::instance();
  store.shutdown();
  store.initialize(3, 3);
  store.ingest_hierarchy(levels, 0);

  check(store.num_particles() == 90, "Initial total particle count == 90");
  check(store.num_local_grids() == 4, "Initial local grid count == 4");
  const auto hv0 = store.host_view();
  check(hv0.level_offsets[0] == 0 && hv0.level_offsets[1] == 20 && hv0.level_offsets[2] == 75 &&
            hv0.level_offsets[3] == 90,
        "CSR level_offsets match L0=20, L1=55, L2=15");
  check(h0->GridData->IsStoreBackedParticleSlice() && h3->GridData->IsStoreBackedParticleSlice(),
        "All local grids bound to RankParticleStore");

  // Verify ancestor_local_idx chain for L2 grid g3 -> L1 g1 -> L0 g0.
  const int g0_lidx = h0->GridData->GetParticleStoreLocalGridIdx();
  const int g1_lidx = h1->GridData->GetParticleStoreLocalGridIdx();
  const int g3_lidx = h3->GridData->GetParticleStoreLocalGridIdx();
  const auto *geom = store.host_grid_geom();
  check(geom[g3_lidx].ancestor_local_idx[2] == g3_lidx &&
            geom[g3_lidx].ancestor_local_idx[1] == g1_lidx &&
            geom[g3_lidx].ancestor_local_idx[0] == g0_lidx,
        "L2 grid ancestor_local_idx maps L2->g3, L1->g1, L0->g0");

  // Verify O(1) special_id_to_slot excludes DM particles and indexes star particles.
  check(store.find_special_slot(100) == 0, "Special star PINT 100 indexed at slot 0");
  check(store.find_special_slot(101) == -1, "Dark-matter PINT 101 excluded from special table");
  check(store.find_special_slot(3003) == h3->GridData->GetParticleSliceBegin() + 3,
        "Special star PINT 3003 indexed at exact L2 slice offset");

  // Force capacity growth via large batch of staged appends on L2 + tombstones on L1 (g1),
  // while leaving L0 [0, 20) untouched!
  const Coord l0_saved_x0 = h0->GridData->GetParticlePositionHost(0)[0];
  const int g1_begin = h1->GridData->GetParticleSliceBegin();
  store.mark_deleted_slot(g1_begin);      // first particle of g1 (PINT 1000, special star)
  store.mark_deleted_slot(g1_begin + 1);  // second particle of g1 (PINT 1001, DM)
  for (int k = 0; k < 700; ++k) {
    const Coord p[3] = {Coord(0.2), Coord(0.25), Coord(0.3)};
    const Real v[3] = {Real(1.0), Real(2.0), Real(3.0)};
    const Real a[3] = {Real(0.5), Real(1.5), Real(0.02)};
    const int ptype = (k % 100 == 0) ? PARTICLE_TYPE_STAR : PARTICLE_TYPE_DARK_MATTER;
    store.append_host_particle(2, g3_lidx, p, v, Real(2.5), PINT(50000 + k), ptype, a);
  }
  store.flush_mutations(1, levels);

  check(store.num_particles() == 90 - 2 + 700, "Post-flush count == 788");
  check(h0->GridData->ReturnNumberOfParticles() == 20, "L0 particle count unchanged");
  check(h0->GridData->GetParticlePositionHost(0) == store.host_view().pos[0],
        "L0 grid view rebound cleanly after capacity growth");
  check(h0->GridData->GetParticlePositionHost(0)[0] == l0_saved_x0,
        "L0 prefix data preserved across L1/L2 flush and growth");
  check(h1->GridData->ReturnNumberOfParticles() == 28, "g1 lost 2 deleted particles");
  check(h3->GridData->ReturnNumberOfParticles() == 715, "g3 gained 700 appended particles");
  check(store.find_special_slot(1000) == -1, "Deleted special PINT 1000 removed from hash table");
  check(store.find_special_slot(50600) >= 0, "Newly appended special PINT 50600 indexed in O(1)");

  // Test SortParticlesByNumber refreshing special_id_to_slot_ on reversed IDs.
  const int g2_slot_before = store.find_special_slot(2005);
  check(g2_slot_before >= 0, "PINT 2005 present before sort");
  // Swap two entries inside g2's slice then sort back by number.
  std::swap(h2->GridData->GetParticleNumberHost()[0], h2->GridData->GetParticleNumberHost()[5]);
  std::swap(h2->GridData->GetParticleTypeHost()[0], h2->GridData->GetParticleTypeHost()[5]);
  h2->GridData->SortParticlesByNumber();
  const int g2_slot_after = store.find_special_slot(2005);
  check(g2_slot_after >= 0 && store.host_view().id[g2_slot_after] == 2005,
        "SortParticlesByNumber keeps special_id_to_slot exact");

  // Test O(1) mirror_update_special (host + device residency if GPU/host_target is active).
  store.require_level_on_device(2, enzo::target::AccessMode::kReadWrite);
  const Coord m_pos[3] = {Coord(0.33), Coord(0.44), Coord(0.55)};
  const Real m_vel[3] = {Real(-1.5), Real(2.25), Real(-3.75)};
  const Real m_attr[3] = {Real(1.25), Real(9.5), Real(0.015)};
  const bool mirrored = store.mirror_update_special(50600, h3->GridData, m_pos, m_vel, Real(42.0),
                                                    PARTICLE_TYPE_STAR, m_attr);
  check(mirrored, "mirror_update_special found PINT 50600");
  store.flush_pending_device_mirrors();
  store.require_level_on_host(2, enzo::target::AccessMode::kReadOnly);

  Coord rd_pos[3] = {};
  Real rd_vel[3] = {};
  check(store.read_special_kinematics(50600, h3->GridData, rd_pos, rd_vel),
        "read_special_kinematics succeeded");
  check(std::abs(static_cast<double>(rd_pos[0] - m_pos[0])) < 1e-6 &&
            std::abs(static_cast<double>(rd_vel[2] - m_vel[2])) < 1e-6,
        "Mirrored kinematics match on host after device flush");
  const int s50600 = store.find_special_slot(50600);
  check(s50600 >= 0 && std::abs(static_cast<double>(store.host_view().mass[s50600] - Real(42.0))) <
                           1e-6,
        "Mirrored mass matches on host after device flush");

  // Demote PINT 50600 to dark matter -> verify automatic unregistration from special table.
  store.mirror_update_special(50600, h3->GridData, m_pos, m_vel, Real(42.0),
                              PARTICLE_TYPE_DARK_MATTER, m_attr);
  check(store.find_special_slot(50600) == -1,
        "Demoted PARTICLE_TYPE_DARK_MATTER unregistered from special table");

  // Test partial-level unbind_to_standalone_slabs(1) -> ingest_hierarchy(1) round-trip.
  store.unbind_to_standalone_slabs(levels, 1);
  check(h0->GridData->IsStoreBackedParticleSlice(), "L0 stayed store-backed across L1+ unbind");
  check(!h1->GridData->IsStoreBackedParticleSlice() && !h3->GridData->IsStoreBackedParticleSlice(),
        "L1 and L2 materialized standalone slabs");
  check(h3->GridData->ReturnNumberOfParticles() == 715,
        "Materialized L2 grid kept all 715 particles");

  store.ingest_hierarchy(levels, 1);
  check(store.num_particles() == 788, "Re-ingested L1+ restored total 788 particles");
  check(h1->GridData->IsStoreBackedParticleSlice() && h3->GridData->IsStoreBackedParticleSlice(),
        "L1 and L2 rebound to RankParticleStore");

  store.shutdown();
  free_levels(levels);
  free_hierarchy(h0);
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
  enzo::target::initialize_device_runtime(MyProcessorNumber);

  test_csr_growth_mutations_and_mirrors();

  enzo::device_pool::shutdown();
#ifdef USE_MPI
  MPI_Finalize();
#endif
  if (g_failures == 0) {
    enzo::print("test_rank_particle_store: PASS\n");
    return 0;
  }
  enzo::print(stderr, "test_rank_particle_store: FAIL ({} failures)\n", g_failures);
  return 1;
}
